"""
Streaming OP2 writer: write results one table (or one element type) at a time,
so the whole model's results never have to be held in memory at once.

Example
-------
>>> with OP2StreamWriter('out.op2', nastran_format='nx', size=8) as writer:
...     writer.write_params(model.params)
...     writer.write_geometry(model)
...     writer.write_grid_point_weight(weight)
...     writer.write_matrix('KGG', kgg, form=6)  # dense or scipy sparse
...     for subcase_results in result_generator():  # one subcase at a time
...         writer.write_results(subcase_results)
...         del subcase_results  # freed before the next subcase is built
...     with writer.open_table('OES1X') as tbl:
...         tbl.write_result(cquad4_stress); del cquad4_stress
...         tbl.write_result(chexa_stress);  del chexa_stress

"""
from __future__ import annotations
import inspect
import os
from struct import Struct
from typing import BinaryIO, Optional, Any, TYPE_CHECKING

import numpy as np
from cpylog import get_logger

from pyNastran.utils import PathLike, PurePath
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_interface.write_utils import (
    TrashWriter, interlace_bytes, pack_markers, pack_record,
)
from pyNastran.op2.writer.op2_writer import (
    write_op2_header, write_geom, write_params, write_units,
    write_trim_tables, write_ovg, write_trmbu, write_trmbd,
    apply_default_keys, _table_name_str,
    PRETABLES, TABLE_ORDER,
)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.result_objects.matrix import Matrix

# matrix precision (tout) -> (32-bit value dtype, nterms_per_nvalue)
TOUT_TO_DTYPE_WORDS = {
    1: ('float32', 1),
    2: ('float64', 2),
    3: ('complex64', 2),
    4: ('complex128', 4),
}

# 64-bit OP2 promotes float32 (tout=1/3) to float64 / complex128
TOUT_TO_DTYPE_WORDS_64 = {
    1: ('float64', 1),
    2: ('float64', 2),
    3: ('complex128', 2),
    4: ('complex128', 4),
}

_TABLE_ORDER_INDEX = {
    name: idx for idx, name in enumerate(PRETABLES + TABLE_ORDER)
}


class OP2TableWriter:
    """
    Context manager for writing one OP2 result table incrementally.

    Returned by ``OP2StreamWriter.open_table(table_name)``. Each call to
    ``write_result(result)`` writes one result object (e.g., one element type
    or one time/frequency chunk) into the open table and advances ``itable``.
    Exiting the ``with`` block writes the table footer ``[0]``.
    """
    def __init__(self, writer: OP2StreamWriter, table_name: str) -> None:
        self._writer = writer
        self.table_name = table_name
        self.itable = -1
        self.case_count = 0
        self._closed = False

    def write_result(self, result: Any) -> int:
        """
        Writes a single result object into this open table.

        Parameters
        ----------
        result : Any
            a pyNastran OP2 result object implementing ``write_op2``

        Returns
        -------
        itable : int
            the updated negative OP2 table record marker

        """
        if self._closed:
            raise RuntimeError(f'OP2TableWriter for {self.table_name!r} is closed')
        if self._writer.is_closed:
            raise RuntimeError('the OP2StreamWriter is closed')

        writer = self._writer
        element_name = ''
        if hasattr(result, 'element_name'):
            element_name = ' - ' + result.element_name

        if hasattr(result, 'write_op2'):
            if writer.size == 8:
                sig = inspect.signature(result.write_op2)
                if 'size' not in sig.parameters:
                    raise NotImplementedError(
                        f'64-bit OP2 writing is not supported for '
                        f'{result.__class__.__name__} (table_name={self.table_name!r}{element_name})')

            writer._ensure_header()
            writer.fop2_ascii.write('-' * 60 + '\n')
            size_kwargs = {} if writer.size == 4 else {'size': writer.size}
            self.itable = result.write_op2(
                writer.op2_file, writer.fop2_ascii, self.itable, True,
                writer.date, is_mag_phase=False, endian=writer.endian,
                **size_kwargs)
        elif hasattr(result, 'element_name') and result.element_name in ['CBAR', 'CBEND']:
            writer.log.warning('skipping:\n%s' % result)
            return self.itable
        else:
            raise NotImplementedError(
                f'{result.__class__.__name__}.write_op2 is not implemented '
                f'(table_name={getattr(result, "table_name", self.table_name)!r}{element_name})')

        assert self.itable is not None, f'{result.__class__.__name__} itable is None'
        self.case_count += 1
        if writer.size == 4:
            writer.op2_file.write(writer.struct_9i.pack(
                4, self.itable, 4,
                4, 1, 4,
                4, 0, 4,
            ))
        else:
            writer.op2_file.write(pack_markers([self.itable, 1, 0], writer.size))
        return self.itable

    def close(self) -> None:
        """Writes the table footer (if any results were written) and closes the table."""
        if self._closed:
            return
        self._closed = True
        writer = self._writer
        if writer._active_table is self:
            writer._active_table = None
        if self.case_count > 0:
            writer.op2_file.write(writer.footer_bytes)
            writer.total_case_count += self.case_count
            writer.table_names.append(self.table_name)
            writer._has_results = True

    def __enter__(self) -> OP2TableWriter:
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        if exc_type is None:
            self.close()
        elif not self._closed:
            self._closed = True
            if self._writer._active_table is self:
                self._writer._active_table = None


class OP2StreamWriter:
    """
    Writes an OP2 file incrementally (header -> params/units -> geometry ->
    grid point weight -> matrices/matpool/trim/flutter/results -> EOF).

    Unlike ``OP2.write_op2``, which needs every result loaded in one OP2
    object, each call here writes directly to disk, so the caller can free
    result objects before building the next ones. Peak memory is the single
    result object (or table) currently being written.

    Attributes
    ----------
    total_case_count : int
        number of result objects written
    table_names : list[str]
        table names written, in order (a name repeats once per subcase)
    size : int
        word size in bytes: 4 (32-bit) or 8 (64-bit NX)
    nastran_format : str
        'msc', 'nx', or 'optistruct'

    Notes
    -----
    - Header is written automatically on initialization.
    - ``write_params``, ``write_units``, and ``write_geometry`` must be called
      before any results, grid point weight, or matrices.
    - Matrices (``write_matrix`` / ``write_matpool``) may be written before
      results, interleaved between subcases, or after results.
    - Use ``open_table(table_name)`` to stream one element type (or chunk) at
      a time into a single OP2 table.
    - ``write_results(results)`` groups by ``(subcase_id, table_name)`` so
      results are written subcase-by-subcase (e.g., SC1 disp, SC1 stress,
      SC2 disp, SC2 stress), with eigenvalues (LAMA) placed before eigenvectors
      when ``sort_tables=True``.
    - If an exception leaves the ``with`` block, the file is closed without
      the end-of-file marker (and deleted if ``delete_on_error=True``).

    """
    def __init__(self, op2_filename: PathLike | BinaryIO,
                 post: int=-1,
                 endian: bytes=b'<',
                 nastran_format: str='msc',
                 nastran_revision: Optional[str]='',
                 date: Optional[tuple[int, int, int]]=None,
                 size: int=4,
                 delete_on_error: bool=False,
                 lazy: bool=False,
                 log: Any=None, debug: Optional[bool]=False) -> None:
        """
        Opens the file and writes the OP2 header (or defers until first write if ``lazy=True``).

        Parameters
        ----------
        op2_filename : PathLike | BinaryIO
            the OP2 to write; an open binary file is written to but not closed
        post : int; default=-1
            the PARAM,POST flag (-1 or -2)
        endian : bytes; default=b'<'
            little endian is strongly recommended
        nastran_format : str; default='msc'
            Nastran flavor of the header: 'msc', 'nx', or 'optistruct'
        nastran_revision : str | None; default=''
            NX version string in the header ('' -> '8.5'); Femap skips some
            results if it is too old
        date : (month, day, year); default=None -> today
            date written to the header and table headers
        size : int; default=4
            4: 32-bit OP2
            8: 64-bit NX OP2 (PARAM,OP2FMT,64)
        delete_on_error : bool; default=False
            if True and an exception exits the ``with`` block, remove the
            incomplete output file (only when ``op2_filename`` is a path)
        lazy : bool; default=False
            if True, defer opening ``op2_filename`` and writing the OP2 header
            until the first table, weight, geometry, or matrix is written;
            closing without writing anything leaves no empty file on disk
        log : SimpleLogger; default=None
            the logger
        debug : bool/None; default=False
            used to set the logger if no logger is passed in

        """
        assert nastran_format in {'msc', 'nx', 'optistruct'}, nastran_format
        if size == 8:
            if endian != b'<':
                raise NotImplementedError('64-bit OP2 writing only supports little endian')
            if nastran_format != 'nx':
                raise NotImplementedError('64-bit OP2 writing only supports NX')
            if post != -1:
                raise NotImplementedError(f'64-bit OP2 writing requires post=-1; post={post}')
        else:
            assert size == 4, size

        self.log = get_logger(log, debug)
        self.nastran_format = nastran_format
        self.size = size
        self.endian = endian
        self._post = post
        self._lazy = lazy
        self._header_written = False
        self.struct_3i = Struct(endian + b'3i')
        self.struct_9i = Struct(endian + b'9i')
        self.footer_bytes = (
            self.struct_3i.pack(4, 0, 4) if size == 4 else pack_markers([0], size)
        )
        self.fop2_ascii = TrashWriter()
        self.total_case_count = 0
        self.table_names: list[str] = []
        self.is_closed = False
        self._has_results = False
        self._active_table: Optional[OP2TableWriter] = None
        self._delete_on_error = delete_on_error
        self._matrix_num = 101  # Nastran numbers OUTPUT2 matrices 101, 102, ...

        if isinstance(op2_filename, (str, PurePath)):
            self._filename: Optional[PathLike] = op2_filename
            self.op2_file: Optional[BinaryIO] = None if lazy else open(op2_filename, 'wb')
            self._close_file = True
        else:
            assert hasattr(op2_filename, 'write'), f'op2_filename={op2_filename}'
            self._filename = None
            self.op2_file = op2_filename
            self._close_file = False

        # write_op2_header reads the format flags and date off an OP2 object
        rev = '' if nastran_revision is None else nastran_revision
        self._nastran_revision = rev
        header_model = OP2(debug=None, log=self.log, mode=nastran_format, revision=rev)
        if date is not None:
            header_model.date = date
        self._header_model = header_model
        self.date = header_model.date
        if not lazy:
            self._ensure_header()

    @property
    def has_written(self) -> bool:
        """True once the file has been opened and the OP2 header has been written."""
        return self._header_written

    def _ensure_header(self) -> None:
        """Opens the file (if lazy) and writes the OP2 header once."""
        if self._header_written:
            return
        if self.op2_file is None:
            assert self._filename is not None
            self.op2_file = open(self._filename, 'wb')
        write_op2_header(
            self._header_model, self.op2_file, self.fop2_ascii, self.struct_3i,
            nastran_revision=self._nastran_revision, post=self._post,
            endian=self.endian, size=self.size)
        self.date = self._header_model.date  # the header sets today's date if unset
        self._header_written = True

    def write_params(self, params: dict[str, Any]) -> None:
        """Writes the ``PVT0`` table (PARAM cards)."""
        self._check_open()
        if self._has_results:
            raise RuntimeError('params must be written before results/matrices')
        if not params:
            return
        self._ensure_header()
        write_params(self.op2_file, self.fop2_ascii, self._header_model, params,
                     endian=self.endian, size=self.size)
        self.table_names.append('PVT0')

    def write_units(self, dti_units: Any) -> None:
        """Writes the ``UNITS`` table (``DTI,UNITS``)."""
        self._check_open()
        if self._has_results:
            raise RuntimeError('units must be written before results/matrices')
        if dti_units is None:
            return
        self._ensure_header()
        write_units(self.op2_file, self.fop2_ascii, self._header_model, dti_units,
                    endian=self.endian, size=self.size)
        if self.size == 4:
            self.table_names.append('UNITS')

    def write_geometry(self, model: BDF | OP2,
                       skips: Optional[set[str]]=None,
                       op2_flags: Optional[dict[str, dict[str, bool]]]=None,
                       nastran_format: Optional[str]=None) -> None:
        """
        Writes the geometry tables (GEOM1-4, EPT, MPT, DYNAMIC, EDT, EDOM, DIT, CONTACT).

        Supports both legacy ``BDF`` / ``OP2Geom`` and vectorized ``bdfv`` / ``op2v``
        models (detected via ``hasattr(model, 'grid')``).

        Parameters
        ----------
        model : BDF | OP2Geom | BDFv
            the model holding the cards
        skips : set[str]; default=None -> write all
            geometry tables to skip (e.g., {'EDOM', 'DIT'})
        op2_flags : dict; default=None
            card options (see ``OP2.write_op2``)
        nastran_format : str | None; default=None -> self.nastran_format
            card layout to write: 'msc', 'nx', or 'optistruct'

        """
        self._check_open()
        if self._has_results:
            raise RuntimeError('geometry must be written before the results')
        if skips is None:
            skips = set()
        if op2_flags is None:
            op2_flags = {}
        if nastran_format is None:
            nastran_format = self.nastran_format
        op2_flags_default = {
            'MAT10': {'include_alpha': False,},
            'RBAR': {'include_tref': False,},
        }
        op2_flags = apply_default_keys(op2_flags, op2_flags_default)
        self._ensure_header()
        if hasattr(model, 'grid'):
            from pyNastran.op2v.geom_writer.geom1_writer import write_geomv
            write_geomv(set(skips), self.op2_file, self.fop2_ascii, model,
                        op2_flags=op2_flags, endian=self.endian,
                        nastran_format=nastran_format, size=self.size)
        else:
            write_geom(set(skips), self.op2_file, self.fop2_ascii, op2_flags, model,
                       endian=self.endian, nastran_format=nastran_format,
                       size=self.size)

    def write_grid_point_weight(self, weight: Any) -> int:
        """
        Writes one or more ``OGPWG`` grid point weight tables.

        Parameters
        ----------
        weight : GridPointWeight | dict[Any, GridPointWeight]
            a single ``GridPointWeight`` or ``op2.grid_point_weight`` dict

        Returns
        -------
        count : int
            number of OGPWG tables written

        """
        self._check_open()
        if weight is None:
            return 0
        weights = [w for w in (weight.values() if isinstance(weight, dict) else [weight])
                   if w is not None]
        if not weights:
            return 0
        self._ensure_header()
        count = 0
        for w in weights:
            w.write_op2(self.op2_file, self.fop2_ascii, self.date,
                        endian=self.endian, size=self.size)
            self.table_names.append('OGPWG')
            count += 1
        if count:
            self._has_results = True
        return count

    def write_trim_tables(self, trim: Any,
                          skips: Optional[set[str]]=None) -> int:
        """Writes SOL 144 aero trim tables (e.g., ``op2.op2_results.trim``)."""
        self._check_open()
        if trim is None:
            return 0
        trim_attrs = (
            'aero_pressure', 'aero_force', 'variables',
            'control_surface_position_hinge_moment',
            'derivatives', 'hinge_moment_derivatives',
        )
        if not any(bool(getattr(trim, attr, None)) for attr in trim_attrs):
            return 0
        self._ensure_header()
        skip_set = set() if skips is None else set(skips)
        naero, aero_table_names = write_trim_tables(
            self.op2_file, self.fop2_ascii, trim, skip_set,
            endian=self.endian, size=self.size)
        if naero:
            self.total_case_count += naero
            self.table_names.extend(aero_table_names)
            self._has_results = True
        return naero

    def write_flutter(self, vg_vf_response: dict[int, Any]) -> int:
        """Writes SOL 145 flutter ``OVG`` table (``op2.op2_results.vg_vf_response``)."""
        self._check_open()
        if not vg_vf_response:
            return 0
        self._ensure_header()
        nflutter = write_ovg(self.op2_file, self.fop2_ascii, vg_vf_response,
                             size=self.size)
        if nflutter:
            self.total_case_count += nflutter
            self.table_names.append('OVG')
            self._has_results = True
        return nflutter

    def write_trmb(self, trmbu: Any=None, trmbd: Any=None) -> int:
        """
        Writes NX SOL 401/402 ``TRMBU`` and/or ``TRMBD`` tables.

        Parameters
        ----------
        trmbu : dict[int, TRMBU] | TRMBU | None
            undeformed material-to-basic transform table(s)
        trmbd : dict[int, TRMBD] | TRMBD | None
            deformed material-to-basic transform table(s)

        Returns
        -------
        count : int
            total IDENT/DATA block pairs written

        """
        self._check_open()
        if not trmbu and not trmbd:
            return 0
        self._ensure_header()
        total = 0
        if trmbu:
            trmbu_dict = trmbu if isinstance(trmbu, dict) else {
                int(getattr(trmbu, 'isubcase', 1)): trmbu}
            n_u = write_trmbu(self.op2_file, self.fop2_ascii, trmbu_dict,
                              size=self.size)
            if n_u:
                total += n_u
                self.table_names.append('TRMBU')
        if trmbd:
            trmbd_dict = trmbd if isinstance(trmbd, dict) else {
                int(getattr(trmbd, 'isubcase', 1)): trmbd}
            n_d = write_trmbd(self.op2_file, self.fop2_ascii, trmbd_dict,
                              size=self.size)
            if n_d:
                total += n_d
                self.table_names.append('TRMBD')
        if total:
            self.total_case_count += total
            self._has_results = True
        return total

    def open_table(self, table_name: str) -> OP2TableWriter:
        """
        Opens a result table for incremental writing (one element type or chunk
        at a time).

        Example
        -------
        >>> with writer.open_table('OES1X') as tbl:
        ...     tbl.write_result(cquad4_stress)
        ...     del cquad4_stress
        ...     tbl.write_result(chexa_stress)

        """
        self._check_open()
        tbl = OP2TableWriter(self, table_name)
        self._active_table = tbl
        return tbl

    def write_table(self, table_name: str | Any,
                    results: Optional[Any]=None) -> int:
        """
        Writes one complete table (e.g., OUGV1 for one subcase).

        Accepts either ``write_table(table_name, results)`` (where ``results``
        is a single result object or a list/tuple of result objects) or
        ``write_table(result)`` (auto-resolving ``table_name`` from the result).

        Parameters
        ----------
        table_name : str | result
            the OP2 table name (e.g., 'OUGV1', 'OES1X', 'LAMA'), or a single
            result object when ``results`` is omitted
        results : list[result] | result | None; default=None
            result object(s) in this table (e.g., all element types)

        Returns
        -------
        case_count : int
            number of result objects written

        """
        self._check_open()
        if results is None:
            if isinstance(table_name, (str, bytes)):
                return 0
            result_obj = table_name
            if result_obj is None:
                return 0
            table_name = getattr(result_obj, 'op2_table_name', None)
            if table_name is None:
                table_name = _table_name_str(result_obj.table_name)
            result_list = [result_obj]
        elif isinstance(results, (list, tuple)):
            result_list = [r for r in results if r is not None]
        else:
            result_list = [results]

        if len(result_list) == 0:
            return 0
        with self.open_table(table_name) as tbl:
            for result in result_list:
                tbl.write_result(result)
        return tbl.case_count

    def write_result(self, result: Any) -> int:
        """
        Writes a single result object as one complete OP2 table.

        Parameters
        ----------
        result : Any
            a pyNastran OP2 result object implementing ``write_op2``

        Returns
        -------
        case_count : int
            1 if written, 0 if ``result`` is None or skipped

        """
        return self.write_table(result)

    def write_results(self, results: list[Any],
                      sort_tables: bool=False) -> int:
        """
        Groups results by ``(subcase_id, table_name)`` and writes one table per
        group.

        Subcases are written in the order they first appear (e.g., SC1 disp,
        SC1 stress, SC2 disp, SC2 stress). Within each subcase, tables are
        written in first-seen order by default (``sort_tables=False``), or
        ordered using ``PRETABLES + TABLE_ORDER`` when ``sort_tables=True``
        (placing ``LAMA`` before eigenvectors).

        Parameters
        ----------
        results : list[result]
            result objects (e.g., displacement, stress, RealEigenvalues)
        sort_tables : bool; default=False
            sort tables within each subcase by standard OP2 table order

        Returns
        -------
        case_count : int
            number of result objects written

        """
        self._check_open()
        if not results:
            return 0

        # Find default subcase for eigenvalue objects whose isubcase is None
        default_subcase = 1
        for result in results:
            sid = getattr(result, 'isubcase', None)
            if isinstance(sid, integer_types):
                default_subcase = int(sid)
                break

        # Preserve subcase encounter order
        subcases: dict[Any, dict[str, list[Any]]] = {}
        for result in results:
            sid = getattr(result, 'isubcase', None)
            if sid is None:
                sid = default_subcase
            # a SORT2 table stored as SORT1 is written as SORT2 (e.g., OUGV2)
            table_name = getattr(result, 'op2_table_name', None)
            if table_name is None:
                table_name = _table_name_str(result.table_name)
            subcase_tables = subcases.setdefault(sid, {})
            subcase_tables.setdefault(table_name, []).append(result)

        case_count = 0
        for unused_sid, tables in subcases.items():
            table_items = list(tables.items())
            if sort_tables and len(table_items) > 1:
                n_known = len(_TABLE_ORDER_INDEX)
                table_items.sort(
                    key=lambda item: _TABLE_ORDER_INDEX.get(item[0], n_known))
            for table_name, table_results in table_items:
                case_count += self.write_table(table_name, table_results)
        return case_count

    def write_matrix(self, name: str, matrix: np.ndarray | Any | Matrix,
                     form: Optional[int]=None,
                     tout: Optional[int]=None) -> None:
        """
        Writes a matrix datablock, as from ``OUTPUT2 KGG//0/12``.

        Supports both 32-bit (``size=4``) and 64-bit NX (``size=8``) OP2 files.
        May be called before results, between subcases, or after results.

        Parameters
        ----------
        name : str
            matrix name (up to 8 characters; e.g., 'KGG')
        matrix : np.ndarray | scipy sparse | Matrix
            2D dense array, scipy sparse matrix, or a pyNastran ``Matrix``
            (e.g., from ``op2.matrices``; its ``form`` is used if form is None)
        form : int; default=None
            1=square, 2=rectangular, 6=symmetric
            None -> 1 if square, else 2 (pass form=6 for a symmetric KGG/MGG)
        tout : int; default=None -> from the dtype
            1=real float32, 2=real float64, 3=complex64, 4=complex128;
            integer/bool data defaults to 2. For ``size=8``, float32/complex64
            values are promoted to float64/complex128 on disk.

        Notes
        -----
        - Each column is written as strings of consecutive nonzero rows,
          like Nastran; zeros (including explicit sparse zeros) are dropped.
          A null column is written with no strings, which pyNastran and
          pyyeti read back as a zero column.
        - Only one column is converted at a time, so a scipy sparse matrix in
          CSC form isn't copied. Other sparse formats (CSR, COO, LIL, ...) are
          converted to CSC once, which doubles peak memory, and a warning is
          logged; pass CSC for large matrices (for a symmetric CSR matrix,
          ``kgg_csr.T`` is CSC without a copy).
        - Word 5 of the trailer (largest number of nonzero words in a column)
          counts stored values, so it can be high when a sparse matrix holds
          explicit zeros. Nastran doesn't need it to read the matrix.
        - Matrix names in ``DENSE_MATRICES`` (e.g., KELM, QHHL) are read back
          by pyNastran as dense arrays; others come back sparse.

        """
        self._check_open()
        if hasattr(matrix, 'is_matpool'):  # pyNastran Matrix
            if matrix.is_matpool:
                raise NotImplementedError(
                    f'{name}: use write_matpool() for MATPOOL matrices')
            if form is None and isinstance(matrix.form, int):
                form = matrix.form
            matrix = matrix.data

        assert len(name) <= 8, f'matrix name={name!r} is too long'
        name_bytes = b'%-8s' % name.encode('ascii')
        is_sparse = hasattr(matrix, 'tocsc')
        if is_sparse:
            sparse_format = getattr(matrix, 'format', '')
            if sparse_format != 'csc':
                self.log.warning(
                    f'{name}: converting a {sparse_format.upper()} matrix '
                    f'(shape={matrix.shape}, nnz={matrix.nnz}) to CSC makes a full '
                    f'copy; pass a CSC matrix to avoid it')
            matrix = matrix.tocsc()  # no copy if it's already CSC
        else:
            matrix = np.asarray(matrix)
        if matrix.ndim != 2:
            raise ValueError(f'{name}: matrix must be 2D; shape={matrix.shape}')
        mrows, ncols = matrix.shape

        if form is None:
            form = 1 if mrows == ncols else 2
        if form not in {1, 2, 6}:
            raise NotImplementedError(f'{name}: form={form}; supported forms are 1, 2, 6')
        if form in {1, 6} and mrows != ncols:
            raise ValueError(f'{name}: form={form} requires a square matrix; shape={matrix.shape}')
        if tout is None:
            tout = _get_tout(matrix.dtype)

        size = self.size
        dtype, words_per_value = (
            TOUT_TO_DTYPE_WORDS[tout] if size == 4 else TOUT_TO_DTYPE_WORDS_64[tout]
        )

        if is_sparse:
            nnz_per_column = np.diff(matrix.indptr)
        else:
            nnz_per_column = np.count_nonzero(matrix, axis=0)
        nnz = int(nnz_per_column.sum())
        max_words = int(nnz_per_column.max()) * words_per_value if ncols else 0
        density = int(nnz / (mrows * ncols) * 10000) if mrows * ncols else 0

        self._ensure_header()
        endian = self.endian
        op2_file = self.op2_file
        rec_len_struct = Struct(endian + b'i')
        int_struct = Struct(endian + (b'i' if size == 4 else b'q'))

        if size == 4:
            op2_file.write(_markers(endian, [2]))
            op2_file.write(Struct(endian + b'i 8s i').pack(8, name_bytes, 8))
            op2_file.write(_markers(endian, [-1, 7]))
            op2_file.write(Struct(endian + b'9i').pack(
                28, self._matrix_num, ncols, mrows, form, tout, max_words, density, 28))
            op2_file.write(_markers(endian, [-2, 1, 0, 4]))
            op2_file.write(Struct(endian + b'i 8s 3i').pack(16, name_bytes, 170, 170, 16))
        else:
            op2_file.write(b''.join([
                pack_markers([2], 8),
                pack_record(b'8s', [name_bytes], 8),
                pack_markers([-1, 7], 8),
                pack_record(b'7i', [self._matrix_num, ncols, mrows, form, tout,
                                    max_words, density], 8),
                pack_markers([-2, 1, 0, 4], 8),
                pack_record(b'8s 2i', [name_bytes, 170, 170], 8),
            ]))

        value_dtype = np.dtype(dtype).newbyteorder(endian.decode('ascii'))
        itable = -3
        for jcol in range(ncols):
            if is_sparse:
                i0, i1 = matrix.indptr[jcol], matrix.indptr[jcol + 1]
                rows = matrix.indices[i0:i1]
                values = matrix.data[i0:i1]
                isort = np.argsort(rows)  # CSC indices may be unsorted
                rows, values = rows[isort], values[isort]
                inonzero = values != 0
                rows, values = rows[inonzero], values[inonzero]
            else:
                column = matrix[:, jcol]
                rows = np.flatnonzero(column)
                values = column[rows]

            if size == 4:
                op2_file.write(_markers(endian, [itable, 1, 1]))
            else:
                op2_file.write(pack_markers([itable, 1, 1], 8))
            if len(rows):
                values = values.astype(value_dtype, copy=False)
                # split into strings of consecutive rows
                istarts = np.flatnonzero(np.diff(rows) != 1) + 1
                for row_values, row_start in zip(np.split(values, istarts),
                                                 rows[np.r_[0, istarts]]):
                    nwords = len(row_values) * words_per_value
                    row_bytes = row_values.tobytes()
                    record_bytes = size + len(row_bytes)
                    if size == 4:
                        op2_file.write(_markers(endian, [nwords]))
                    else:
                        op2_file.write(pack_markers([nwords], 8))
                    op2_file.write(rec_len_struct.pack(record_bytes))
                    op2_file.write(int_struct.pack(int(row_start) + 1))  # 1-based row
                    op2_file.write(row_bytes)
                    op2_file.write(rec_len_struct.pack(record_bytes))
            itable -= 1

        # end of the matrix; the table footer [0] follows
        if size == 4:
            op2_file.write(_markers(endian, [itable, 1, 0]))
        else:
            op2_file.write(pack_markers([itable, 1, 0], 8))
        op2_file.write(self.footer_bytes)
        self._matrix_num += 1
        self.table_names.append(name)
        self._has_results = True

    def write_matpool(self, name: str,
                      dmig: Any=None,
                      *,
                      form: Optional[int]=None,
                      ncols: int=0,
                      gcj: Optional[np.ndarray]=None,
                      gci: Optional[np.ndarray]=None,
                      values: Optional[np.ndarray]=None) -> None:
        """
        Writes a 32-bit or 64-bit ``MATPOOL`` table containing a real float64
        ``DMIG`` record ``(114, 1, 120)``.

        Pass either a ``pyNastran.bdf.cards.dmig.DMIG`` card via ``dmig`` or
        explicit ``form``, ``ncols``, ``gcj``, ``gci``, ``values`` arrays.
        """
        self._check_open()
        size = self.size
        idtype = np.int32 if size == 4 else np.int64

        if dmig is not None:
            if form is None:
                form = int(getattr(dmig, 'matrix_form', getattr(dmig, 'ifo', 1)))
            if ncols == 0:
                ncols = int(getattr(dmig, 'ncols', 0) or 0)
            gcj = np.asarray(dmig.GCj, dtype=idtype)
            gci = np.asarray(dmig.GCi, dtype=idtype)
            values = np.asarray(dmig.Real, dtype=np.float64)
            if not name:
                name = dmig.name
        else:
            if form is None or gcj is None or gci is None or values is None:
                raise ValueError('pass either dmig or (form, gcj, gci, values)')
            gcj = np.asarray(gcj, dtype=idtype)
            gci = np.asarray(gci, dtype=idtype)
            values = np.asarray(values, dtype=np.float64)

        assert len(name) <= 8, f'MATPOOL matrix name={name!r} is too long'
        name_bytes = b'%-8s' % name.encode('ascii')
        endian = self.endian
        dbl_struct = Struct(endian + b'd')
        if size == 4:
            name_field = name_bytes
            header_struct = Struct(endian + b'8s 7i')
            col_hdr_struct = Struct(endian + b'2i')
            entry_struct = Struct(endian + b'2i d')
            code_s = Struct(endian + b'3i')
            q_struct = None
        else:
            name_field = interlace_bytes(name_bytes)
            header_struct = Struct(endian + b'16s 7q')
            col_hdr_struct = Struct(endian + b'2q')
            entry_struct = Struct(endian + b'2q d')
            code_s = Struct(endian + b'3q')
            q_struct = Struct(endian + b'q')
        end_col = col_hdr_struct.pack(-1, -1)

        chunks = [
            header_struct.pack(
                name_field, 0, int(form), 2, 2, 0, 0, int(ncols),
            )
        ]
        n_entries = len(values)
        if n_entries:
            vals = np.ascontiguousarray(values, dtype=np.float64).copy()
            if size == 4:
                i32 = vals.view(np.int32).reshape(-1, 2)
                bad = (i32[:, 0] == -1) | (i32[:, 1] == -1)
            else:
                bad = vals.view(np.int64) == -1
            if np.any(bad):
                vals[bad] = np.nextafter(vals[bad], np.inf)

            endian_str = endian.decode('ascii') if isinstance(endian, bytes) else endian
            idtype_e = np.dtype(f'{endian_str}i{size}')
            fdtype_e = np.dtype(f'{endian_str}f8')
            entry_dtype = np.dtype([('nid', idtype_e), ('dof', idtype_e), ('val', fdtype_e)])
            entries = np.empty(n_entries, dtype=entry_dtype)
            entries['nid'] = gci[:, 0]
            entries['dof'] = gci[:, 1]
            entries['val'] = vals
            entries_mv = memoryview(entries.tobytes())
            entry_nbytes = entry_dtype.itemsize

            change = np.empty(n_entries, dtype=bool)
            change[0] = True
            if n_entries > 1:
                change[1:] = (gcj[1:, 0] != gcj[:-1, 0]) | (gcj[1:, 1] != gcj[:-1, 1])
            starts = np.flatnonzero(change)
            ends = np.empty_like(starts)
            ends[:-1] = starts[1:]
            ends[-1] = n_entries

            col_hdrs_mv = memoryview(np.ascontiguousarray(gcj[starts], dtype=idtype_e).tobytes())
            hdr_nbytes = 2 * size
            for icol, (start, end) in enumerate(zip(starts.tolist(), ends.tolist())):
                chunks.append(col_hdrs_mv[icol * hdr_nbytes:(icol + 1) * hdr_nbytes])
                chunks.append(entries_mv[start * entry_nbytes:end * entry_nbytes])
                chunks.append(end_col)
        chunks.append(end_col)
        block = b''.join(chunks)

        self._ensure_header()
        op2_file = self.op2_file
        int_s = Struct(endian + b'i')
        payload = code_s.pack(114, 1, 120) + block
        nwords = len(payload) // size
        nbytes = len(payload)
        if size == 4:
            op2_file.write(_markers(endian, [2]))
            op2_file.write(Struct(endian + b'i 8s i').pack(8, b'MATPOOL ', 8))
            op2_file.write(_markers(endian, [-1, 7]))
            op2_file.write(Struct(endian + b'9i').pack(28, 104, 32768, 0, 0, 0, 0, 0, 28))
            op2_file.write(_markers(endian, [-2, 1, 0, 2]))
            op2_file.write(Struct(endian + b'i 8s i').pack(8, b'MATPOOL ', 8))
            op2_file.write(_markers(endian, [-3, 1, 0, nwords]))
            op2_file.write(int_s.pack(nbytes))
            op2_file.write(payload)
            op2_file.write(int_s.pack(nbytes))
            op2_file.write(_markers(endian, [-4, 1, 0, 3]))
            op2_file.write(int_s.pack(12))
            op2_file.write(code_s.pack(0, 0, 0))
            op2_file.write(int_s.pack(12))
            op2_file.write(_markers(endian, [-5, 1, 0, 0]))
        else:
            op2_file.write(b''.join([
                pack_markers([2], 8),
                pack_record(b'8s', [b'MATPOOL '], 8),
                pack_markers([-1, 7], 8),
                pack_record(b'7i', [104, 32768, 0, 0, 0, 0, 0], 8),
                pack_markers([-2, 1, 0, 2], 8),
                pack_record(b'8s', [b'MATPOOL '], 8),
                pack_markers([-3, 1, 0, nwords], 8),
                int_s.pack(nbytes),
                payload,
                int_s.pack(nbytes),
                pack_markers([-4, 1, 0, 3], 8),
                pack_record(b'3i', [0, 0, 0], 8),
                pack_markers([-5, 1, 0, 0], 8),
            ]))

        self.table_names.append('MATPOOL')
        self._has_results = True

    def flush(self) -> None:
        """Flushes the underlying binary file buffer."""
        self._check_open()
        if self.op2_file is not None:
            self.op2_file.flush()

    def close(self) -> None:
        """Writes the end-of-file marker and closes the file (if we opened it)."""
        if self.is_closed:
            return
        if self._active_table is not None:
            raise RuntimeError(
                f'cannot close OP2StreamWriter while table {self._active_table.table_name!r} is open')
        if self._header_written and self.op2_file is not None:
            self.op2_file.write(self.footer_bytes)
        self._close()

    def _close(self) -> None:
        """closes the file without writing the end-of-file marker"""
        if self._close_file and self.op2_file is not None:
            self.op2_file.close()
        self.fop2_ascii.close()
        self.is_closed = True

    def _check_open(self) -> None:
        if self.is_closed:
            raise RuntimeError('the OP2StreamWriter is closed')
        if self._active_table is not None:
            raise RuntimeError(
                f'table {self._active_table.table_name!r} is currently open; '
                f'close it before calling other writer methods')

    def __enter__(self) -> OP2StreamWriter:
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        if exc_type is None:
            self.close()
        elif not self.is_closed:
            self._active_table = None
            # leave the file incomplete (no end marker) so it isn't mistaken
            # for a good OP2, and remove it if requested
            self._close()
            if self._delete_on_error and self._filename is not None:
                try:
                    os.remove(self._filename)
                except OSError:
                    pass


def _markers(endian: bytes, values: list[int]) -> bytes:
    """packs each value as a 1-word Fortran record: [4, value, 4]"""
    nvalues = len(values)
    words = []
    for value in values:
        words.extend([4, value, 4])
    return Struct(endian + b'%ii' % (3 * nvalues)).pack(*words)


def _get_tout(dtype: np.dtype) -> int:
    """gets the OP2 matrix precision (tout) from the numpy dtype"""
    if dtype == np.float32:
        return 1
    if dtype == np.complex64:
        return 3
    if np.issubdtype(dtype, np.complexfloating):
        return 4
    if np.issubdtype(dtype, np.number) or dtype == np.bool_:
        return 2
    raise TypeError(f'unsupported matrix dtype={dtype}')
