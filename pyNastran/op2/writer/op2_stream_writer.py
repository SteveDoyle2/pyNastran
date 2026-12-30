"""
Streaming OP2 writer: write results one table (or one element type) at a time,
so the whole model's results never have to be held in memory at once.

Example
-------
>>> with OP2StreamWriter('out.op2', nastran_format='nx', size=8) as writer:
...     writer.write_params(model.params)
...     writer.write_geometry(model)
...     writer.write(weight)
...     writer.write(Matrix('KGG', 6, kgg))  # dense or scipy sparse
...     for subcase_results in result_generator():  # one subcase at a time
...         writer.write_results(subcase_results)
...         del subcase_results  # freed before the next subcase is built
...     with writer.open_table('OES1X') as tbl:
...         tbl.write_result(cquad4_stress); del cquad4_stress
...         tbl.write_result(chexa_stress);  del chexa_stress

"""
from __future__ import annotations
import copy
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
    from pyNastran.op2.result_objects.op2_objects import ScalarObject
    from pyNastran.op2.tables.lama_eigenvalues.lama_objects import (
        RealEigenvalues, ComplexEigenvalues,
    )
    OP2Result = ScalarObject | RealEigenvalues | ComplexEigenvalues | Matrix

_TABLE_ORDER_INDEX = {
    name: idx for idx, name in enumerate(PRETABLES + TABLE_ORDER)
}

# Primary per-step factor attribute(s) by OP2 analysis_code
_ANALYSIS_CODE_FACTOR_ATTRS: dict[int, tuple[str, ...]] = {
    1: ('lsdvmns',),
    2: ('modes',),
    5: ('freqs',),
    6: ('dts', 'times'),
    7: ('lsdvmns',),
    8: ('lsdvmns',),
    9: ('modes',),
    10: ('lftsfqs', 'load_steps'),
    11: ('lsdvmns',),
}

# Auxiliary per-step parameters allowed via **params in write_step
# (primary factor attributes like modes/times/dts/freqs are passed via dt)
_AUX_STEP_PARAMS: tuple[str, ...] = (
    'eigns', 'mode_cycles', 'eigrs', 'eigis', 'cycles', 'damping',
)


def _expected_data_rows(result: Any) -> Optional[int]:
    """Returns the expected row count (axis 1 of ``data``) from ``result``'s ID array."""
    for attr in ('node_gridtype', 'element_node', 'element_layer'):
        val = getattr(result, attr, None)
        if isinstance(val, np.ndarray) and val.ndim == 2 and val.shape[0] > 0:
            return int(val.shape[0])
    ne = getattr(result, 'node_element', None)
    if isinstance(ne, np.ndarray):
        if ne.ndim == 2 and ne.shape[0] > 0:
            return int(ne.shape[0])
        if ne.ndim == 3 and ne.shape[1] > 0:
            return int(ne.shape[1])
    el = getattr(result, 'element', None)
    if isinstance(el, np.ndarray):
        if el.ndim == 1 and el.shape[0] > 0:
            return int(el.shape[0])
        if el.ndim == 2 and el.shape[1] > 0:
            return int(el.shape[1])
    ntotal = getattr(result, 'ntotal', None)
    if isinstance(ntotal, integer_types) and ntotal > 0:
        return int(ntotal)
    return None


def _is_writable_attr(obj: Any, attr: str) -> bool:
    """True if ``obj`` has ``attr`` and it is not a read-only property."""
    if not hasattr(obj, attr):
        return False
    cls_attr = getattr(type(obj), attr, None)
    if isinstance(cls_attr, property) and cls_attr.fset is None:
        return False
    return True


def _coerce_dt_array(dt_values: Any, result: Any, size: int) -> np.ndarray:
    """Converts ``dt_values`` (1D sequence) to an ndarray matching the result's factor dtype."""
    analysis_code = getattr(result, 'analysis_code', None)
    existing = getattr(result, '_times', None)
    existing_dtype = existing.dtype if isinstance(existing, np.ndarray) else None

    if analysis_code in (5, 6, 10):
        if existing_dtype is not None and existing_dtype.kind == 'f':
            return np.asarray(dt_values, dtype=existing_dtype)
        return np.asarray(dt_values, dtype=np.float64 if size == 8 else np.float32)

    if existing_dtype is not None and existing_dtype.kind in ('i', 'u', 'f'):
        return np.asarray(dt_values, dtype=existing_dtype)
    return np.asarray(dt_values)


def _apply_step_params(obj: Any, result: Any, ntimes: int, size: int,
                       params: dict[str, Any]) -> None:
    """Applies auxiliary per-step 1D numpy array overrides (e.g. eigns, mode_cycles, eigrs, eigis)."""
    if not params:
        return
    for key, val in params.items():
        if key not in _AUX_STEP_PARAMS:
            raise TypeError(
                f'unexpected step parameter {key!r}; expected one of '
                f'{list(_AUX_STEP_PARAMS)}')
        if not isinstance(val, np.ndarray):
            raise TypeError(
                f'param {key!r} must be a 1D numpy.ndarray; got {type(val).__name__}')
        existing = getattr(result, key, None)
        existing_dtype = existing.dtype if isinstance(existing, np.ndarray) else None
        if existing_dtype is not None and existing_dtype.kind == 'f':
            arr = np.asarray(val, dtype=existing_dtype)
        else:
            arr = np.asarray(val, dtype=np.float64 if size == 8 else np.float32)
        if arr.ndim != 1 or arr.size != ntimes:
            raise ValueError(
                f'param {key!r} must be a 1D array with length ntimes={ntimes}; got shape={arr.shape}')
        if not _is_writable_attr(obj, key):
            raise AttributeError(
                f'{result.__class__.__name__} has no writable step attribute {key!r}')
        setattr(obj, key, arr)


def _broadcast_step_id_arrays(obj: Any, ntimes: int) -> None:
    """Broadcasts length-1 per-step ID arrays (e.g. GPF ``node_element`` / ESE ``element``) to ``ntimes``."""
    if ntimes <= 1:
        return
    ne = getattr(obj, 'node_element', None)
    if isinstance(ne, np.ndarray) and ne.ndim == 3 and ne.shape[0] == 1:
        obj.node_element = np.broadcast_to(ne, (ntimes, ne.shape[1], ne.shape[2]))
    enames = getattr(obj, 'element_names', None)
    if isinstance(enames, np.ndarray) and enames.ndim == 2 and enames.shape[0] == 1:
        obj.element_names = np.broadcast_to(enames, (ntimes, enames.shape[1]))
    ntotals = getattr(obj, '_ntotals', None)
    if isinstance(ntotals, list) and len(ntotals) == 1:
        obj._ntotals = [ntotals[0]] * ntimes
    el = getattr(obj, 'element', None)
    if isinstance(el, np.ndarray) and el.ndim == 2 and el.shape[0] == 1:
        obj.element = np.broadcast_to(el, (ntimes, el.shape[1]))


def _stamp_step_attrs(result: Any, dt_arr: np.ndarray, size: int,
                      data: Optional[np.ndarray]=None,
                      params: Optional[dict[str, Any]]=None) -> Any:
    """Shallow-clones ``result`` and stamps ``dt_arr`` (plus optional ``data`` and ``params``)."""
    obj = copy.copy(result)
    if data is not None:
        obj.data = data
    obj._times = dt_arr
    obj.ntimes = int(dt_arr.size)
    _broadcast_step_id_arrays(obj, obj.ntimes)
    analysis_code = getattr(result, 'analysis_code', None)
    for attr in _ANALYSIS_CODE_FACTOR_ATTRS.get(analysis_code, ()):
        if _is_writable_attr(obj, attr):
            setattr(obj, attr, dt_arr)
    if analysis_code != 1:
        dt_scalar = dt_arr[0].item() if dt_arr.size > 0 else None
        if hasattr(result, 'data_code') and isinstance(result.data_code, dict):
            dc = dict(result.data_code)
            dc['nonlinear_factor'] = dt_scalar
            obj.data_code = dc
        if _is_writable_attr(obj, 'nonlinear_factor'):
            obj.nonlinear_factor = dt_scalar
    if params:
        _apply_step_params(obj, result, obj.ntimes, size, params)
    return obj


def _prepare_step_result(dt: Any, result: Any, data: np.ndarray, size: int,
                         params: Optional[dict[str, Any]]=None) -> Any:
    """
    Returns a shallow clone of ``result`` with ``data`` (2D ``(nrow, ncol)`` or
    3D ``(nsteps, nrow, ncol)``), ``dt``, and optional ``params`` stamped on it
    without mutating ``result`` in place.
    """
    if data is None:
        raise ValueError('data is required for write_step')
    raw_arr = np.asarray(data)
    res_data = getattr(result, 'data', None)
    is_complex = (
        bool(getattr(result, 'is_complex', False))
        or (isinstance(res_data, np.ndarray) and res_data.dtype.kind == 'c')
        or raw_arr.dtype.kind == 'c'
    )
    target_dtype = (
        (np.complex64 if size == 4 else np.complex128)
        if is_complex else
        (np.float32 if size == 4 else np.float64)
    )
    arr = np.asarray(raw_arr, dtype=target_dtype)
    if arr.ndim == 2:
        arr = arr[np.newaxis, :, :]
    elif arr.ndim != 3:
        raise ValueError(
            f'data must be 2D (nrow, ncol) or 3D (nsteps, nrow, ncol); got shape={arr.shape}')
    expected_rows = _expected_data_rows(result)
    if expected_rows is not None and arr.shape[1] != expected_rows:
        raise ValueError(
            f'data has {arr.shape[1]} rows, expected {expected_rows} '
            f'for {result.__class__.__name__}')
    ntimes = int(arr.shape[0])
    if dt is None:
        obj = copy.copy(result)
        obj.data = arr
        obj.ntimes = ntimes
        _broadcast_step_id_arrays(obj, ntimes)
        if params:
            _apply_step_params(obj, result, ntimes, size, params)
        return obj
    is_seq = isinstance(dt, (np.ndarray, list, tuple))
    if is_seq:
        dt_arr = _coerce_dt_array(dt, result, size)
        if dt_arr.ndim != 1 or dt_arr.size != ntimes:
            raise ValueError(
                f'dt array must be 1D with length ntimes={ntimes}; got shape={dt_arr.shape}')
        return _stamp_step_attrs(result, dt_arr, size, data=arr, params=params)
    if ntimes != 1:
        raise ValueError(
            f'scalar dt={dt!r} requires 1 step in data; got shape={arr.shape}')
    dt_arr = _coerce_dt_array([dt], result, size)
    return _stamp_step_attrs(result, dt_arr, size, data=arr, params=params)


class OP2TableWriter:
    """
    Context manager for writing one OP2 result table incrementally.

    Returned by ``OP2StreamWriter.open_table()``. Each call to
    ``write_result(result)`` writes one result object (e.g., one element type
    or one time/frequency chunk) into the open table and advances ``itable``.
    Exiting the ``with`` block writes the table footer ``[0]``.
    """
    def __init__(self, writer: OP2StreamWriter,
                 table_name: Optional[str]=None) -> None:
        self._writer = writer
        self.table_name: Optional[str] = table_name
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
        res_table_name = getattr(result, 'op2_table_name', None)
        if res_table_name is None and hasattr(result, 'table_name'):
            res_table_name = _table_name_str(result.table_name)
        if self.table_name is None:
            self.table_name = res_table_name
        elif res_table_name is not None and res_table_name != self.table_name:
            raise ValueError(
                f'cannot write {result.__class__.__name__} '
                f'(table_name={res_table_name!r}) into open table {self.table_name!r}')

        element_name = ''
        if hasattr(result, 'element_name'):
            element_name = ' - ' + result.element_name

        if hasattr(result, 'write_op2'):
            writer._ensure_header()
            writer.fop2_ascii.write('-' * 60 + '\n')
            self.itable = result.write_op2(
                writer.op2_file, writer.fop2_ascii, self.itable, True,
                writer.date, is_mag_phase=False, endian=writer.endian,
                size=writer.size)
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

    def write_step(self, dt: Any, result: Any,
                   data: np.ndarray,
                   **params: Any) -> int:
        """
        Writes one or more steps for ``dt`` into this open table.

        Parameters
        ----------
        dt : float | int | np.ndarray | Sequence | None
            the step value (e.g., time, frequency, load step, or mode) or 1D
            sequence of step values for multi-step / chunked streaming
        result : Any
            a pyNastran OP2 result template implementing ``write_op2`` (or None,
            which is a no-op; ``result.data`` may be empty)
        data : np.ndarray
            step array (2D ``(nrow, ncol)`` or 3D ``(nsteps, nrow, ncol)``) to
            write using ``result``'s metadata/IDs without mutating ``result``
        **params : np.ndarray
            optional per-step 1D numpy array overrides using the plural
            attribute names (e.g. ``eigns=np.array([100.0]),
            mode_cycles=np.array([1.59])`` for modal, or
            ``eigrs=np.array([-0.5]), eigis=np.array([10.0])`` for complex
            modes).

        Returns
        -------
        itable : int
            the updated negative OP2 table record marker

        Example
        -------
        >>> with writer.open_table() as table:
        ...     for dt in times:
        ...         table.write_step(dt, disp_obj, u_k)
        ...         table.write_step(dt, accel_obj, a_k)

        """
        if self._closed:
            raise RuntimeError(f'OP2TableWriter for {self.table_name!r} is closed')
        if self._writer.is_closed:
            raise RuntimeError('the OP2StreamWriter is closed')
        if result is None:
            return self.itable
        if getattr(result, 'is_op2_sort2', False):
            raise NotImplementedError(
                f'write_step is only supported for SORT1 tables; '
                f'{result.__class__.__name__} is SORT2 '
                f'(use write/write_results with all steps)')
        step_obj = _prepare_step_result(
            dt, result, data, self._writer.size, params=params or None)
        return self.write_result(step_obj)

    def _close(self) -> None:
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
            self._close()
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
    - ``write_params``, ``write_geometry``, and ``DTI_UNITS`` (via ``write()``)
      must be written before any results, grid point weight, or matrices.
    - Matrices (``Matrix`` / ``DMIG``) may be written via ``write()`` before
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
        self._auto_table: Optional[OP2TableWriter] = None
        self._auto_table_key: Optional[tuple[Any, str]] = None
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

    @property
    def has_results(self) -> bool:
        """True once any result, step, weight, or matrix has been written (False after params/units/geometry)."""
        return (
            self._has_results
            or (self._active_table is not None and self._active_table.case_count > 0)
        )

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

    def _write_units(self, dti_units: Any) -> int:
        """Writes the ``UNITS`` table (``DTI,UNITS``)."""
        self._check_open()
        if self._has_results:
            raise RuntimeError('units must be written before results/matrices')
        if dti_units is None:
            return 0
        self._ensure_header()
        write_units(self.op2_file, self.fop2_ascii, self._header_model, dti_units,
                    endian=self.endian, size=self.size)
        if self.size == 4:
            self.table_names.append('UNITS')
            return 1
        return 0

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

    def _write_grid_point_weight(self, weight: Any) -> int:
        """Writes an ``OGPWG`` grid point weight table."""
        self._check_open()
        if weight is None:
            return 0
        self._ensure_header()
        weight.write_op2(self.op2_file, self.fop2_ascii, self.date,
                         endian=self.endian, size=self.size)
        self.table_names.append('OGPWG')
        self._has_results = True
        return 1

    def _write_trim_tables(self, trim: Any,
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

    def _write_flutter(self, resp: Any) -> int:
        """Writes a SOL 145 flutter ``OVG`` table for a ``FlutterResponse``."""
        self._check_open()
        if resp is None:
            return 0
        self._ensure_header()
        subcase_id = int(getattr(resp, 'subcase', getattr(resp, 'isubcase', 1)))
        nflutter = write_ovg(self.op2_file, self.fop2_ascii, {subcase_id: resp},
                             size=self.size)
        if nflutter:
            self.total_case_count += nflutter
            self.table_names.append('OVG')
            self._has_results = True
        return nflutter

    def _write_trmb(self, trmbu: Any=None, trmbd: Any=None) -> int:
        """Writes an NX SOL 401/402 ``TRMBU`` or ``TRMBD`` table."""
        self._check_open()
        if not trmbu and not trmbd:
            return 0
        self._ensure_header()
        total = 0
        if trmbu is not None:
            n_u = write_trmbu(
                self.op2_file, self.fop2_ascii,
                {int(getattr(trmbu, 'isubcase', 1)): trmbu},
                size=self.size)
            if n_u:
                total += n_u
                self.table_names.append('TRMBU')
        if trmbd is not None:
            n_d = write_trmbd(
                self.op2_file, self.fop2_ascii,
                {int(getattr(trmbd, 'isubcase', 1)): trmbd},
                size=self.size)
            if n_d:
                total += n_d
                self.table_names.append('TRMBD')
        if total:
            self.total_case_count += total
            self._has_results = True
        return total

    def _close_auto_table(self) -> None:
        if self._auto_table is not None:
            tbl = self._auto_table
            self._auto_table = None
            self._auto_table_key = None
            tbl._close()

    def write(self, result: Any, **kwargs: Any) -> int:
        """
        Writes a single OP2 object: result table, ``DTI_UNITS``,
        ``GridPointWeight``, ``TRMBU``/``TRMBD``, ``Matrix`` (``OUTPUT2``),
        ``DMIG`` (``MATPOOL``), or SOL 144 ``Trim`` container.

        Consecutive ``write(result)`` calls for standard OP2 result objects
        with the same ``(isubcase, table_name)`` append into the same open
        table until the table/subcase changes or the writer is closed.

        Parameters
        ----------
        result : ScalarObject | RealEigenvalues | ComplexEigenvalues |
                 DTI_UNITS | GridPointWeight | TRMBU | TRMBD | Matrix |
                 DMIG | Trim | None
            the OP2 object to write
        **kwargs : Any
            optional type-specific options (e.g., ``tout`` for ``Matrix`` /
            ``DMIG``, ``skips`` for ``Trim``)

        Returns
        -------
        count : int
            number of tables/objects written

        """
        if self.is_closed:
            raise RuntimeError('the OP2StreamWriter is closed')
        if result is None:
            return 0
        cls_name = result.__class__.__name__
        if cls_name == 'DTI_UNITS':
            return self._write_units(result)
        if cls_name == 'GridPointWeight':
            return self._write_grid_point_weight(result)
        if cls_name == 'FlutterResponse':
            return self._write_flutter(result)
        if cls_name == 'TRMBU':
            return self._write_trmb(trmbu=result)
        if cls_name == 'TRMBD':
            return self._write_trmb(trmbd=result)
        if getattr(result, 'type', None) == 'DMIG':
            self._write_matpool(result, **kwargs)
            return 1
        if hasattr(result, 'is_matpool'):
            self._write_matrix(result, **kwargs)
            return 1
        if hasattr(result, 'aero_pressure') and hasattr(result, 'aero_force'):
            return self._write_trim_tables(result, **kwargs)

        table_name = getattr(result, 'op2_table_name', None)
        if table_name is None:
            table_name = _table_name_str(result.table_name)
        sid = getattr(result, 'isubcase', None)
        key = (0 if sid is None else int(sid), table_name)
        if self._auto_table is not None and self._auto_table_key != key:
            self._close_auto_table()
        if self._auto_table is None:
            self._auto_table = self.open_table()
            self._auto_table_key = key
        self._auto_table.write_result(result)
        return 1

    def open_table(self, table_name: Optional[str | bytes]=None) -> OP2TableWriter:
        """
        Opens a result table for incremental writing (one element type or chunk
        at a time).

        Parameters
        ----------
        table_name : str | bytes | None; default=None
            optional OP2 table name (e.g., 'OUGV1', 'OES1X'); if omitted,
            inferred from the first result written into the table

        Example
        -------
        >>> with writer.open_table('OES1X') as tbl:
        ...     tbl.write_result(cquad4_stress)
        ...     del cquad4_stress
        ...     tbl.write_result(chexa_stress)

        """
        self._check_open()
        name = None if table_name is None else _table_name_str(table_name)
        tbl = OP2TableWriter(self, name)
        self._active_table = tbl
        return tbl

    def write_results(self, *results: OP2Result | list[OP2Result],
                      sort_tables: bool=False) -> int:
        """
        Groups results by ``(isubcase, table_name)`` and writes them in
        ascending ``isubcase`` order.

        Accepts either variadic arguments (``write_results(r1, r2, ...)``) or
        a single list/tuple (``write_results([r1, r2, ...])``). Results without
        a subcase ID (``isubcase=None``, e.g., eigenvalues) default to subcase
        ``0`` and are written first. Within each subcase, duplicate
        ``table_name`` entries are pruned to first-seen order by default
        (``sort_tables=False``), or ordered using ``PRETABLES + TABLE_ORDER``
        when ``sort_tables=True``. Tables are never compressed across subcase
        IDs; call ``write(result)`` separately for fine-grained ordering control.

        Parameters
        ----------
        *results : ScalarObject | RealEigenvalues | ComplexEigenvalues | list
            result objects (e.g., displacement, stress, RealEigenvalues)
        sort_tables : bool; default=False
            sort tables within each subcase by standard OP2 table order

        Returns
        -------
        case_count : int
            number of result objects written

        """
        self._check_open()
        if len(results) == 1 and isinstance(results[0], (list, tuple)):
            result_list = list(results[0])
        else:
            result_list = list(results)
        if not result_list:
            return 0

        # Group by isubcase (None -> 0, sorted ascending); within each subcase,
        # preserve first-seen table_name order and coalesce duplicates.
        subcases: dict[int, dict[str, list[Any]]] = {}
        for result in result_list:
            sid = getattr(result, 'isubcase', None)
            sid_key = 0 if sid is None else int(sid)
            # a SORT2 table stored as SORT1 is written as SORT2 (e.g., OUGV2)
            table_name = getattr(result, 'op2_table_name', None)
            if table_name is None:
                table_name = _table_name_str(result.table_name)
            subcases.setdefault(sid_key, {}).setdefault(table_name, []).append(result)

        case_count = 0
        for sid_key in sorted(subcases):
            table_items = list(subcases[sid_key].items())
            if sort_tables and len(table_items) > 1:
                n_known = len(_TABLE_ORDER_INDEX)
                table_items.sort(
                    key=lambda item: _TABLE_ORDER_INDEX.get(item[0], n_known))
            for _table_name, table_results in table_items:
                with self.open_table() as tbl:
                    for result in table_results:
                        tbl.write_result(result)
                case_count += tbl.case_count
        return case_count

    def _write_matrix(self, mat_obj: Matrix,
                      tout: Optional[int]=None) -> None:
        """Writes a ``Matrix`` datablock, as from ``OUTPUT2 KGG//0/12``."""
        self._check_open()
        self._ensure_header()
        itable = mat_obj.write_op2(
            self.op2_file, self.fop2_ascii, -1, True, self.date,
            endian=self.endian, size=self.size, tout=tout,
            matrix_num=self._matrix_num, log=self.log,
        )
        if self.size == 4:
            self.op2_file.write(_markers(self.endian, [itable, 1, 0]))
        else:
            self.op2_file.write(pack_markers([itable, 1, 0], 8))
        self.op2_file.write(self.footer_bytes)
        self._matrix_num += 1
        self.table_names.append(mat_obj.name)
        self._has_results = True

    def _write_matpool(self, dmig: Any, *, tout: int=0) -> None:
        """
        Writes a 32-bit or 64-bit ``MATPOOL`` table containing a real or complex
        ``DMIG`` record ``(114, 1, 120)``.
        """
        self._check_open()
        size = self.size
        idtype = np.int32 if size == 4 else np.int64
        if tout is None:
            tout = 0
        if tout not in {0, 1, 2, 3, 4}:
            raise ValueError(
                f'MATPOOL tout={tout!r}; expected 0=auto, 1=float32, 2=float64, 3=complex64, 4=complex128')

        name = dmig.name
        form = int(getattr(dmig, 'matrix_form', getattr(dmig, 'ifo', 1)))
        ncols = int(getattr(dmig, 'ncols', 0) or 0)
        gcj = np.asarray(dmig.GCj, dtype=idtype)
        gci = np.asarray(dmig.GCi, dtype=idtype)
        dmig_complex = getattr(dmig, 'Complex', None)
        has_complex = bool(getattr(dmig, 'is_complex', False)) or (
            dmig_complex is not None and len(dmig_complex) > 0)
        if tout == 0:
            dmig_tout = int(getattr(dmig, 'tout', 0) or 0)
            if dmig_tout in {1, 2, 3, 4}:
                tout = dmig_tout
            elif size == 4:
                tout = 3 if has_complex else 1
            else:
                tout = 4 if has_complex else 2
        im_arr: Optional[np.ndarray] = None
        if has_complex:
            re_raw = np.asarray(dmig.Real, dtype=np.float64)
            im_raw = np.asarray(dmig_complex, dtype=np.float64)
            if getattr(dmig, 'polar', 0):
                rad = np.deg2rad(im_raw)
                re_arr = re_raw * np.cos(rad)
                im_arr = re_raw * np.sin(rad)
            else:
                re_arr = re_raw
                im_arr = im_raw
        else:
            re_arr = np.asarray(dmig.Real)
            if tout in {3, 4}:
                im_arr = np.zeros(re_arr.shape, dtype=np.float64)

        is_complex = tout in {3, 4}
        val_fdtype = np.float32 if (size == 4 and tout in {1, 3}) else np.float64

        assert len(name) <= 8, f'MATPOOL matrix name={name!r} is too long'
        name_bytes = b'%-8s' % name.encode('ascii')
        endian = self.endian
        if size == 4:
            name_field = name_bytes
            header_struct = Struct(endian + b'8s 7i')
            col_hdr_struct = Struct(endian + b'2i')
            code_s = Struct(endian + b'3i')
        else:
            name_field = interlace_bytes(name_bytes)
            header_struct = Struct(endian + b'16s 7q')
            col_hdr_struct = Struct(endian + b'2q')
            code_s = Struct(endian + b'3q')
        end_col = col_hdr_struct.pack(-1, -1)

        chunks = [
            header_struct.pack(
                name_field, 0, int(form), int(tout), int(tout), 0, 0, int(ncols),
            )
        ]
        n_entries = len(re_arr)
        if n_entries:
            change = np.empty(n_entries, dtype=bool)
            change[0] = True
            if n_entries > 1:
                change[1:] = (gcj[1:, 0] != gcj[:-1, 0]) | (gcj[1:, 1] != gcj[:-1, 1])
            starts = np.flatnonzero(change)
            if starts.size > 1:
                col_keys = gcj[starts]
                if len(np.unique(col_keys, axis=0)) < starts.size:
                    order = np.lexsort((gcj[:, 1], gcj[:, 0]))
                    gcj = gcj[order]
                    gci = gci[order]
                    re_arr = re_arr[order]
                    if im_arr is not None:
                        im_arr = im_arr[order]
                    change[0] = True
                    change[1:] = (gcj[1:, 0] != gcj[:-1, 0]) | (gcj[1:, 1] != gcj[:-1, 1])
                    starts = np.flatnonzero(change)

            re_vals = _nudge_matpool_sentinel(
                np.ascontiguousarray(re_arr, dtype=val_fdtype).copy(), size)

            endian_str = endian.decode('ascii') if isinstance(endian, bytes) else endian
            idtype_e = np.dtype(f'{endian_str}i{size}')
            fdtype_e = np.dtype(f'{endian_str}f{np.dtype(val_fdtype).itemsize}')
            if is_complex:
                assert im_arr is not None
                im_vals = _nudge_matpool_sentinel(
                    np.ascontiguousarray(im_arr, dtype=val_fdtype).copy(), size)
                entry_dtype = np.dtype([
                    ('nid', idtype_e), ('dof', idtype_e),
                    ('re', fdtype_e), ('im', fdtype_e),
                ])
                entries = np.empty(n_entries, dtype=entry_dtype)
                entries['nid'] = gci[:, 0]
                entries['dof'] = gci[:, 1]
                entries['re'] = re_vals
                entries['im'] = im_vals
            else:
                entry_dtype = np.dtype([
                    ('nid', idtype_e), ('dof', idtype_e), ('val', fdtype_e),
                ])
                entries = np.empty(n_entries, dtype=entry_dtype)
                entries['nid'] = gci[:, 0]
                entries['dof'] = gci[:, 1]
                entries['val'] = re_vals
            entries_mv = memoryview(entries.tobytes())
            entry_nbytes = entry_dtype.itemsize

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
        if nbytes > 2_147_483_647:
            raise OverflowError(
                f'MATPOOL {name!r} record is {nbytes} bytes, exceeding the 2 GiB OP2 record limit')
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

    def close(self) -> None:
        """Writes the end-of-file marker and closes the file (if we opened it)."""
        if self.is_closed:
            return
        self._close_auto_table()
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
        self._close_auto_table()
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
            self._auto_table = None
            self._auto_table_key = None
            self._active_table = None
            # leave the file incomplete (no end marker) so it isn't mistaken
            # for a good OP2, and remove it if requested
            self._close()
            if self._delete_on_error and self._filename is not None:
                try:
                    os.remove(self._filename)
                except OSError:
                    pass


def _nudge_matpool_sentinel(vals: np.ndarray, size: int) -> np.ndarray:
    """Nudges float values whose bit pattern contains a ``-1`` MATPOOL end-of-column word."""
    if size == 4:
        if vals.dtype == np.float32:
            bad = vals.view(np.int32) == -1
            if np.any(bad):
                vals[bad] = np.nextafter(vals[bad], np.float32(np.inf))
        else:
            i32 = vals.view(np.int32).reshape(-1, 2)
            bad = (i32[:, 0] == -1) | (i32[:, 1] == -1)
            if np.any(bad):
                vals[bad] = np.nextafter(vals[bad], np.inf)
    else:
        bad = vals.view(np.int64) == -1
        if np.any(bad):
            vals[bad] = np.nextafter(vals[bad], np.inf)
    return vals


def _markers(endian: bytes, values: list[int]) -> bytes:
    """packs each value as a 1-word Fortran record: [4, value, 4]"""
    nvalues = len(values)
    words = []
    for value in values:
        words.extend([4, value, 4])
    return Struct(endian + b'%ii' % (3 * nvalues)).pack(*words)
