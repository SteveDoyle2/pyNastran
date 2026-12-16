"""
Streaming OP2 writer: write results one table at a time, so the whole
model's results never have to be held in memory at once.

Example
-------
>>> with OP2StreamWriter('out.op2', mode='nx') as writer:
...     for subcase_results in result_generator():  # one subcase at a time
...         writer.write_results(subcase_results)
...         del subcase_results  # freed before the next subcase is built
...     writer.write_matrix('KGG', kgg, form=6)  # dense or scipy sparse

"""
from __future__ import annotations
from struct import Struct
from typing import BinaryIO, Optional, Any, TYPE_CHECKING

import numpy as np
from cpylog import get_logger

from pyNastran.utils import PathLike, PurePath
from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_interface.write_utils import TrashWriter
from pyNastran.op2.writer.op2_writer import (
    write_op2_header, write_geom, apply_default_keys,
    _write_results_for_table, _table_name_str)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.result_objects.matrix import Matrix

# matrix precision (tout) -> (value dtype, 4-byte words per value)
TOUT_TO_DTYPE_WORDS = {
    1: ('float32', 1),
    2: ('float64', 2),
    3: ('complex64', 2),
    4: ('complex128', 4),
}


class OP2StreamWriter:
    """
    Writes an OP2 file incrementally (header -> geometry -> result tables -> end).

    Unlike ``OP2.write_op2``, which needs every result loaded in one OP2
    object, each call here writes a complete table to disk, so the caller
    can free the result objects before building the next ones. Peak memory
    is the results passed to a single ``write_table``/``write_results`` call
    (each result object is itself written one time step at a time).

    Attributes
    ----------
    total_case_count : int
        number of result objects written
    table_names : list[str]
        table names written, in order (a name repeats once per subcase)

    Notes
    -----
    - All the results for one table (e.g., OES1X for subcase 1 holds the
      CQUAD4 and CTRIA3 stress) must be passed in one call; each call closes
      its table. Writing the same table name again (e.g., for the next
      subcase) starts a new table, which is what ``write_op2`` does as well.
    - Write the eigenvalue table (LAMA) before the eigenvectors of that
      subcase, as Nastran does.
    - Geometry must be written before any results.
    - If an exception leaves the ``with`` block, the file is closed without
      the end-of-file marker, so it is incomplete and should be discarded.

    """
    def __init__(self, op2_filename: PathLike | BinaryIO,
                 mode: str='msc',
                 nastran_revision: str='',
                 date: Optional[tuple[int, int, int]]=None,
                 post: int=-1,
                 endian: bytes=b'<',
                 log: Any=None, debug: Optional[bool]=False) -> None:
        """
        Opens the file and writes the OP2 header.

        Parameters
        ----------
        op2_filename : PathLike | BinaryIO
            the OP2 to write; an open binary file is written to but not closed
        mode : str; default='msc'
            Nastran flavor of the header: 'msc', 'nx', or 'optistruct'
        nastran_revision : str; default=''
            NX version string in the header ('' -> '8.5'); Femap skips some
            results if it is too old
        date : (month, day, year); default=None -> today
            date written to the header and table headers
        post : int; default=-1
            the PARAM,POST flag (-1 or -2)
        endian : bytes; default=b'<'
            little endian is strongly recommended
        log : SimpleLogger; default=None
            the logger
        debug : bool/None; default=False
            used to set the logger if no logger is passed in

        """
        assert mode in {'msc', 'nx', 'optistruct'}, mode
        self.log = get_logger(log, debug)
        self.endian = endian
        self.struct_3i = Struct(endian + b'3i')
        self.struct_9i = Struct(endian + b'9i')
        self.footer_bytes = self.struct_3i.pack(4, 0, 4)
        self.fop2_ascii = TrashWriter()
        self.total_case_count = 0
        self.table_names = []
        self.is_closed = False
        self._has_results = False
        self._matrix_num = 101  # Nastran numbers OUTPUT2 matrices 101, 102, ...

        if isinstance(op2_filename, (str, PurePath)):
            self.op2_file = open(op2_filename, 'wb')
            self._close_file = True
        else:
            assert hasattr(op2_filename, 'write'), f'op2_filename={op2_filename}'
            self.op2_file = op2_filename
            self._close_file = False

        # write_op2_header reads the format flags and date off an OP2 object
        header_model = OP2(debug=None, log=self.log, mode=mode, revision=nastran_revision)
        if date is not None:
            header_model.date = date
        write_op2_header(header_model, self.op2_file, self.fop2_ascii, self.struct_3i,
                         nastran_revision=nastran_revision, post=post, endian=endian)
        self.date = header_model.date  # the header sets today's date if unset

    def write_geometry(self, model: BDF | OP2,
                       skips: Optional[set[str]]=None,
                       op2_flags: Optional[dict[str, dict[str, bool]]]=None,
                       nastran_format: str='nx') -> None:
        """
        Writes the geometry tables (GEOM1-4, EPT, MPT, DYNAMIC, EDT, EDOM, DIT).

        Parameters
        ----------
        model : BDF | OP2Geom
            the model holding the cards
        skips : set[str]; default=None -> write all
            geometry tables to skip (e.g., {'EDOM', 'DIT'})
        op2_flags : dict; default=None
            card options (see ``OP2.write_op2``)
        nastran_format : str; default='nx'
            card layout to write: 'msc', 'nx', or 'optistruct'

        """
        self._check_open()
        if self._has_results:
            raise RuntimeError('geometry must be written before the results')
        if skips is None:
            skips = set()
        if op2_flags is None:
            op2_flags = {}
        op2_flags_default = {
            'MAT10': {'include_alpha': False,},
            'RBAR': {'include_tref': False,},
        }
        op2_flags = apply_default_keys(op2_flags, op2_flags_default)
        write_geom(set(skips), self.op2_file, self.fop2_ascii, op2_flags, model,
                   endian=self.endian, nastran_format=nastran_format)

    def write_table(self, table_name: str, results: list[Any]) -> int:
        """
        Writes one complete table (e.g., OUGV1 for one subcase).

        Parameters
        ----------
        table_name : str
            the OP2 table name (e.g., 'OUGV1', 'OES1X', 'LAMA')
        results : list[result]
            every result object in this table (e.g., all element types)

        Returns
        -------
        case_count : int
            number of result objects written

        """
        self._check_open()
        if len(results) == 0:
            return 0
        case_count = _write_results_for_table(
            self.op2_file, self.fop2_ascii, table_name, results,
            [], self.endian, self.log, self.struct_9i, self.date)
        if case_count:
            self.op2_file.write(self.footer_bytes)  # close the table
            self.total_case_count += case_count
            self.table_names.append(table_name)
            self._has_results = True
        return case_count

    def write_results(self, results: list[Any]) -> int:
        """
        Groups the results by table name and writes one table per name.

        Tables are written in the order their first result appears, so pass
        eigenvalues before eigenvectors. Pass the results of one subcase per
        call; results of different subcases that share a table name in one
        call would be written into a single table.

        Parameters
        ----------
        results : list[result]
            result objects (e.g., displacement, stress, RealEigenvalues)

        Returns
        -------
        case_count : int
            number of result objects written

        """
        tables: dict[str, list[Any]] = {}
        for result in results:
            # a SORT2 table stored as SORT1 is written as SORT2 (e.g., OUGV2)
            table_name = getattr(result, 'op2_table_name', None)
            if table_name is None:
                table_name = _table_name_str(result.table_name)
            tables.setdefault(table_name, []).append(result)

        case_count = 0
        for table_name, table_results in tables.items():
            case_count += self.write_table(table_name, table_results)
        return case_count

    def write_matrix(self, name: str, matrix: np.ndarray | Any | Matrix,
                     form: Optional[int]=None,
                     tout: Optional[int]=None) -> None:
        """
        Writes a matrix datablock, as from ``OUTPUT2 KGG//0/12``.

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
            integer/bool data defaults to 2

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

        TODO: MATPOOL (DMIG-style) matrices, forms 3/8/9 and 64-bit (size=8)
        files aren't supported.

        """
        self._check_open()
        if hasattr(matrix, 'is_matpool'):  # pyNastran Matrix
            if matrix.is_matpool:
                raise NotImplementedError(f'{name}: MATPOOL matrices are not supported')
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
        dtype, words_per_value = TOUT_TO_DTYPE_WORDS[tout]

        if is_sparse:
            nnz_per_column = np.diff(matrix.indptr)
        else:
            nnz_per_column = np.count_nonzero(matrix, axis=0)
        nnz = int(nnz_per_column.sum())
        max_words = int(nnz_per_column.max()) * words_per_value if ncols else 0
        density = int(nnz / (mrows * ncols) * 10000) if mrows * ncols else 0

        endian = self.endian
        op2_file = self.op2_file
        int_struct = Struct(endian + b'i')
        op2_file.write(_markers(endian, [2]))
        op2_file.write(Struct(endian + b'i 8s i').pack(8, name_bytes, 8))
        op2_file.write(_markers(endian, [-1, 7]))
        op2_file.write(Struct(endian + b'9i').pack(
            28, self._matrix_num, ncols, mrows, form, tout, max_words, density, 28))
        op2_file.write(_markers(endian, [-2, 1, 0, 4]))
        op2_file.write(Struct(endian + b'i 8s 3i').pack(16, name_bytes, 170, 170, 16))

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

            op2_file.write(_markers(endian, [itable, 1, 1]))
            if len(rows):
                values = values.astype(value_dtype, copy=False)
                # split into strings of consecutive rows
                istarts = np.flatnonzero(np.diff(rows) != 1) + 1
                for row_values, row_start in zip(np.split(values, istarts),
                                                 rows[np.r_[0, istarts]]):
                    nwords = len(row_values) * words_per_value
                    record_bytes = 4 * (nwords + 1)
                    op2_file.write(_markers(endian, [nwords]))
                    op2_file.write(int_struct.pack(record_bytes))
                    op2_file.write(int_struct.pack(row_start + 1))  # 1-based row
                    op2_file.write(row_values.tobytes())
                    op2_file.write(int_struct.pack(record_bytes))
            itable -= 1

        # end of the matrix; the table footer [0] follows
        op2_file.write(_markers(endian, [itable, 1, 0]))
        op2_file.write(self.footer_bytes)
        self._matrix_num += 1
        self.table_names.append(name)
        self._has_results = True

    def close(self) -> None:
        """Writes the end-of-file marker and closes the file (if we opened it)."""
        if self.is_closed:
            return
        self.op2_file.write(self.footer_bytes)
        self._close()

    def _close(self) -> None:
        """closes the file without writing the end-of-file marker"""
        if self._close_file:
            self.op2_file.close()
        self.fop2_ascii.close()
        self.is_closed = True

    def _check_open(self) -> None:
        if self.is_closed:
            raise RuntimeError('the OP2StreamWriter is closed')

    def __enter__(self) -> OP2StreamWriter:
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        if exc_type is None:
            self.close()
        elif not self.is_closed:
            # leave the file incomplete (no end marker) so it isn't mistaken
            # for a good OP2
            self._close()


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
