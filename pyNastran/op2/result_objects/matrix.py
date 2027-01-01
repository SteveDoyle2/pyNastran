"""Defines the Matrix class"""
from __future__ import annotations
from typing import Callable, Optional, TextIO, Any, TYPE_CHECKING
from itertools import count
from struct import Struct
import numpy as np

from pyNastran.utils import object_attributes, object_methods, object_stats
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.utils.scipy_sparse_utils import (
    IS_SCIPY, coo_matrix, csr_matrix, csc_matrix, coo_types, sparse_types,
    get_coo_type, get_csr_type, get_csc_type, is_sparray)
from pyNastran.op2.op2_interface.write_utils import pack_markers, pack_record

from pyNastran.bdf.cards.dmig import DMI, dtype_to_tin_tout_str
from pyNastran.bdf.field_writer import print_card_8, print_card_16, print_card_double

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger


class Matrix:
    """
    Defines a Matrix object that's stored in:
     - op4.matrices
     - op2.matrices

    Attributes
    ----------
    name : str
        the name of the matrix
    data : varies
        dense : np.ndarray
        sparse : coo_matrix
        data is generally initialized by setting the matrix.data attribute externally
    is_matpool : bool
        is this a matpool matrix?  A matpool has (grid, component) values
        similar to a DMIG.  A non-matpool matrix is similar to a DMI.

    """
    def __init__(self, name: str, form: int | str,
                 data: Optional[np.ndarray | coo_matrix]=None):
        """
        Initializes a Matrix

        Parameters
        ----------
        name : str
            the name of the matrix
        form : int
            the matrix type
        is_matpool : bool
            is this a matpool matrix?  A matpool has (grid, component) values
            similar to a DMIG.  A non-matpool matrix is similar to a DMI.

        +------+-----------------+
        | Form | Meaning         |
        +======+=================+
        |  1   | Square          |
        |  2   | Rectangular     |
        |  6   | Symmetric       |
        |  9   | Pseudo identity |
        +------+-----------------+

        """
        self.name = name
        self.data = data
        if isinstance(form, integer_types):
            pass
        else:
            form = form_to_int(form)
        self.form: int = form
        self.is_matpool = False

        # only exist for is_matpool = True; automatically set
        self.col_nid = None
        self.col_dof = None
        self.row_nid = None
        self.row_dof = None
        if not isinstance(name, str):  # pragma: no cover
            raise TypeError(f'name={name!r} must be a string; type={type(name)}')

    @property
    def table_name(self) -> str:
        return self.name

    def write_op2(self, op2_file, op2_ascii, itable: int=-1,
                  new_result: bool=True, date=None,
                  is_mag_phase: bool=False, endian: bytes=b'<',
                  size: int=4, tout: Optional[int]=None,
                  matrix_num: int=101, log: Any=None) -> int:
        """
        Writes this matrix datablock to an OP2 file (as from ``OUTPUT2``).

        Supports both 32-bit (``size=4``) and 64-bit NX (``size=8``) OP2 files.
        Returns the final negative ``itable`` marker so ``OP2TableWriter`` (or
        ``OP2StreamWriter.write`` / ``write_matrix``) writes the trailing
        ``[itable, 1, 0]`` and ``[0]`` table footer markers.
        """
        if self.is_matpool:
            raise NotImplementedError(
                f'{self.name}: use write_matpool() for MATPOOL matrices')

        name = self.name
        assert len(name) <= 8, f'matrix name={name!r} is too long'
        name_bytes = b'%-8s' % name.encode('ascii')

        matrix = self.data
        is_sparse = hasattr(matrix, 'tocsc')
        if is_sparse:
            sparse_format = getattr(matrix, 'format', '')
            if sparse_format != 'csc' and log is not None:
                log.warning(
                    f'{name}: converting a {sparse_format.upper()} matrix '
                    f'(shape={matrix.shape}, nnz={matrix.nnz}) to CSC makes a full '
                    f'copy; pass a CSC matrix to avoid it')
            matrix = matrix.tocsc()  # no copy if already CSC
        else:
            matrix = np.asarray(matrix)
        if matrix.ndim != 2:
            raise ValueError(f'{name}: matrix must be 2D; shape={matrix.shape}')
        mrows, ncols = matrix.shape

        form = self.form
        if form is None:
            form = 1 if mrows == ncols else 2
        if form not in {1, 2, 6}:
            raise NotImplementedError(f'{name}: form={form}; supported forms are 1, 2, 6')
        if form in {1, 6} and mrows != ncols:
            raise ValueError(f'{name}: form={form} requires a square matrix; shape={matrix.shape}')

        if tout is None:
            dt = np.dtype(matrix.dtype)
            if np.issubdtype(dt, np.complexfloating):
                tout = 3 if dt.itemsize <= 8 else 4
            elif np.issubdtype(dt, np.floating):
                tout = 1 if dt.itemsize <= 4 else 2
            else:
                tout = 2

        tout_map = (
            {1: ('float32', 1), 2: ('float64', 2), 3: ('complex64', 2), 4: ('complex128', 4)}
            if size == 4 else
            {1: ('float64', 1), 2: ('float64', 2), 3: ('complex128', 2), 4: ('complex128', 4)}
        )
        dtype, words_per_value = tout_map[tout]

        if is_sparse:
            nnz_per_column = np.diff(matrix.indptr)
        else:
            nnz_per_column = np.count_nonzero(matrix, axis=0)
        nnz = int(nnz_per_column.sum())
        max_words = int(nnz_per_column.max()) * words_per_value if ncols else 0
        density = int(nnz / (mrows * ncols) * 10000) if mrows * ncols else 0

        rec_len_struct = Struct(endian + b'i')
        int_struct = Struct(endian + (b'i' if size == 4 else b'q'))

        def _m32(values: list[int]) -> bytes:
            words = []
            for v in values:
                words.extend((4, v, 4))
            return Struct(endian + f'{3 * len(values)}i'.encode('ascii')).pack(*words)

        if size == 4:
            op2_file.write(_m32([2]))
            op2_file.write(Struct(endian + b'i 8s i').pack(8, name_bytes, 8))
            op2_file.write(_m32([-1, 7]))
            op2_file.write(Struct(endian + b'9i').pack(
                28, matrix_num, ncols, mrows, form, tout, max_words, density, 28))
            op2_file.write(_m32([-2, 1, 0, 4]))
            op2_file.write(Struct(endian + b'i 8s 3i').pack(16, name_bytes, 170, 170, 16))
        else:
            op2_file.write(b''.join([
                pack_markers([2], 8),
                pack_record(b'8s', [name_bytes], 8),
                pack_markers([-1, 7], 8),
                pack_record(b'7i', [matrix_num, ncols, mrows, form, tout,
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
                op2_file.write(_m32([itable, 1, 1]))
            else:
                op2_file.write(pack_markers([itable, 1, 1], 8))
            if len(rows):
                values = values.astype(value_dtype, copy=False)
                istarts = np.flatnonzero(np.diff(rows) != 1) + 1
                for row_values, row_start in zip(np.split(values, istarts),
                                                 rows[np.r_[0, istarts]]):
                    nwords = len(row_values) * words_per_value
                    row_bytes = row_values.tobytes()
                    record_bytes = size + len(row_bytes)
                    if size == 4:
                        op2_file.write(_m32([nwords]))
                    else:
                        op2_file.write(pack_markers([nwords], 8))
                    op2_file.write(rec_len_struct.pack(record_bytes))
                    op2_file.write(int_struct.pack(int(row_start) + 1))  # 1-based row
                    op2_file.write(row_bytes)
                    op2_file.write(rec_len_struct.pack(record_bytes))
            itable -= 1

        return itable

    def set_matpool_data(self,
                         data: np.ndarray,
                         col_nid: np.ndarray, col_dof: np.ndarray,
                         row_nid: np.ndarray, row_dof: np.ndarray) -> None:
        self.is_matpool = True
        self.data = data
        self.col_nid = col_nid
        self.col_dof = col_dof
        self.row_nid = row_nid
        self.row_dof = row_dof

    def symmetric_to_rectangular(self, log: SimpleLogger):
        """enforce symmetry if necessary"""
        if self.shape_str != 'symmetric':
            return
        if not isinstance(self.data, sparse_types):
            return

        matrix = sparse_symmetric_to_rectangular(self.name, self.data, log)
        self.data = matrix

        # matrix is symmetric, but is not stored as symmetric
        self.form = 2  # rectangular

    @property
    def shape_str(self) -> str:
        """gets the matrix description"""
        if self.form == 0:
            return 'N/A'
        if self.form == 1:
            return 'square'
        elif self.form == 2:
            return 'rectangular'
        elif self.form == 6:
            return 'symmetric'
        elif self.form == 9:
            return 'pseudo-identity'
        else:
            raise RuntimeError(f'form = {self.form!r}')

    def export_to_hdf5(self, group, log: SimpleLogger) -> None:
        """exports the object to HDF5 format"""
        from pyNastran.op2.op2_interface.write_utils_hdf5 import export_to_hdf5
        export_to_hdf5(self, group, log)

    def build_dataframe(self) -> None:
        """exports the object to pandas format"""
        import pandas as pd
        matrix = self.data
        if matrix is None:
            return

        if isinstance(matrix, np.ndarray):
            data_frame = pd.DataFrame(data=matrix)
        elif isinstance(matrix, coo_types):
            data = {'row': matrix.row, 'col': matrix.col, 'data' : matrix.data}
            data_frame = pd.DataFrame(data=data).reindex(columns=['row', 'col', 'data'])
        else:
            raise NotImplementedError(type(matrix))
        self.data_frame = data_frame

    def write(self, mat: TextIO, print_full: bool=True) -> None:
        """writes to the F06"""
        mat.write(str(self) + '\n')

        matrix = self.data
        if self.data is None:
            skip_msg = f'skipping {self.name!r} because data is None\n\n'
            mat.write(skip_msg.encode('ascii'))
            return
        if isinstance(matrix, coo_types):
            if print_full:
                for row, col, value in zip(matrix.row, matrix.col, matrix.data):
                    mat.write(f'({row:d}, {col:d}) {value}\n')
            else:
                mat.write(str(matrix))
        else:
            mat.write('name=%r; shape=%s; form=%d; Type=%r\n' % (
                self.name, str(self.data.shape).replace('L', ''),
                self.form, self.shape_str))
            if print_full:
                np.savetxt(mat, self.data, fmt='%.18e', delimiter=',')
            #f06.write(str(matrix))
            #print('WARNING: matrix type=%s does not support writing' % type(matrix))
        mat.write('\n\n')

    def get_stats(self, mode: str='public', keys_to_skip=None,
                  filter_properties: bool=False):
        if keys_to_skip is None:
            keys_to_skip = []

        my_keys_to_skip = ['object_methods', 'object_attributes',]
        return object_stats(self, mode, keys_to_skip=keys_to_skip+my_keys_to_skip,
                            filter_properties=filter_properties)

    def object_attributes(self, mode: str='public', keys_to_skip=None,
                          filter_properties: bool=False):
        if keys_to_skip is None:
            keys_to_skip = []

        my_keys_to_skip = ['object_methods', 'object_attributes',]
        return object_attributes(self, mode=mode, keys_to_skip=keys_to_skip+my_keys_to_skip,
                                 filter_properties=filter_properties)

    def object_methods(self, mode: str='public', keys_to_skip=None):
        if keys_to_skip is None:
            keys_to_skip = []
        my_keys_to_skip = []

        my_keys_to_skip = ['object_methods', 'object_attributes',]
        return object_methods(self, mode=mode, keys_to_skip=keys_to_skip+my_keys_to_skip)

    def __repr__(self) -> str:
        header = f'Matrix[{self.name!r}];'
        end = ''
        if self.data is None:
            shape = 'data=None; '
            class_name = '<NoneType>'
            dtype = '<NoneType>; '
        else:
            class_name = str(type(self.data)).replace('<class ', '').replace('>', '').replace("'", '') + ';'
            if 'sparse' in class_name:
                density = self.data.count_nonzero() / self.data.size
                end = '(density=%.2f)' % density
            shape = ' shape=%s;' % str(self.data.shape).replace('L', '')
            dtype = '%s;' % self.data.dtype
        msg = '%-18s %-18s type=%-33s dtype=%-10s desc=%s%s' % (
            header, shape, class_name, dtype, self.shape_str, end)
        return msg

    @property
    def dtype_str(self) -> str:
        assert isinstance(self.data, (np.ndarray, *sparse_types)), type(self.data)
        return self.data.dtype.name

    @property
    def GCi(self) -> np.ndarray:
        return  self.GCi_GCj[0]

    @property
    def GCj(self) -> np.ndarray:
        return self.GCi_GCj[1]

    @property
    def GCi_GCj(self) -> tuple[np.ndarray, np.ndarray]:
        if isinstance(self.data, np.ndarray):
            # same for real/imaginary
            i, j = np.where(self.data != 0.)
        elif isinstance(self.data, sparse_types):
            # same for real/imaginary
            coo = self.data.tocoo(copy=False)
            i = coo.row
            j = coo.col
        else:
            raise TypeError(self.data)
        return i, j

    def data_i_j(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if isinstance(self.data, np.ndarray):
            i, j = np.where(self.data != 0.)
            data = self.data[i, j]
            #real = data.real[i, j]
            #if is_complex:
                #imag = data.imag[i, j]
        elif isinstance(self.data, coo_types):
            i = self.data.row
            j = self.data.col
            data = self.data.data
            #real = data.real
            #if is_complex:
                #imag = data.imag
        elif isinstance(self.data, sparse_types):
            coo = self.data.tocoo(copy=False)
            i = coo.row
            j = coo.col
            data = coo.data
        else:  # pragma: no cover
            raise TypeError(self.data)
        assert len(data) == len(i)
        assert len(data) == len(j)
        return data, i, j

    @property
    def Real(self) -> np.ndarray:
        return self.data_i_j()[0].real

    @property
    def Complex(self) -> np.ndarray:
        return self.data_i_j()[0].imag

    def to_gcj_gci_form(self):
        """once in matrix form, we need to transform to GCj, GCi, Real/Complex form"""
        assert isinstance(self.col_nid, np.ndarray), self.col_nid
        assert isinstance(self.col_dof, np.ndarray), self.row_dof
        assert isinstance(self.row_nid, np.ndarray), self.col_nid
        assert isinstance(self.row_dof, np.ndarray), self.row_dof

        data = self.data
        nrows, ncols = data.shape

        # fix columns to consider
        #is_real = self.dtype_str in {'float32', 'float64'}

        #sparse_csr = scipy.sparse.csr_matrix(self.data)
        #sparse_coo = sparse_csr.tocoo()  #  this should be the answer....


        max_cols = (np.abs(data.real) + np.abs(data.imag)).max(axis=1)
        assert ncols == len(max_cols)
        jcols = np.where(max_cols > 0.)[0]
        GCj = []

        ncol = len(jcols)
        col_nidj = self.col_nid[jcols]
        col_dofj = self.col_dof[jcols]
        GCj = np.vstack([col_nidj, col_dofj]).ravel(ncol, 2).T
        #print(f'GCj = {GCj}')

        GCi_out = []
        GCj_out = []
        for j, gcj in zip(jcols, GCj):
            # print(f'gcj = {gcj}')
            dataj = self.data[:, j]
            abs_dataj = np.abs(dataj.real) + np.abs(dataj.imag)
            irows = np.where(abs_dataj > 0)[0]
            nrow = len(irows)

            row_nidi = self.row_nid[irows]
            row_dofi = self.row_dof[irows]
            GCi = np.vstack([row_nidi, row_dofi]).ravel(nrow, 2).T
            # print(f'GCi = {GCi}')
            GCj_out.append([gcj] * nrow)
            GCi_out.append(GCi)
        GCi_out_array = np.array(GCi_out, dtype='int32')
        GCj_out_array = np.array(GCi_out, dtype='int32')
        return GCi_out_array, GCj_out_array

    @property
    def tin(self) -> int:
        tin_str = dtype_to_tin_tout_str(self.data)
        tin_str_to_tin = {
            'float32': 1,
            'float64': 2,
            'complex64': 3,
            'complex128': 4,
        }
        tin = tin_str_to_tin[tin_str]
        return tin

    @property
    def is_real(self) -> bool:
        """
        1-Real, Single Precision
        2=Real, Double Precision
        3=Complex, Single
        4=Complex, Double
        """
        return self.tin in {1, 2}

    @property
    def is_complex(self) -> bool:
        return not self.is_real

    @property
    def is_sparse(self) -> bool:
        # scipy is optional, so don't use scipy.sparse.issparse
        return isinstance(self.data, sparse_types)

    @property
    def is_dense(self) -> bool:
        return not self.is_sparse

    def to_sparse(self, sparse_type: str='coo',
                  use_sparray: Optional[bool]=None) -> None:
        if isinstance(self.data, np.ndarray):
            dtype = self.data.dtype
            data_array, i, j = self.data_i_j()
            if sparse_type == 'coo':
                data = get_coo_type(use_sparray)(
                    (data_array, (i, j)), shape=self.shape, dtype=dtype, copy=False)
            elif sparse_type == 'csr':
                data = get_csr_type(use_sparray)(
                    (data_array, (i, j)), shape=self.shape, dtype=dtype, copy=False)
            elif sparse_type == 'csc':
                data = get_csc_type(use_sparray)(
                    (data_array, (i, j)), shape=self.shape, dtype=dtype, copy=False)
            else:  # pragma: no cover
                raise ValueError(f'sparse_type={sparse_type!r}; supports=[coo, csr, csc]')
            self.data = data

        elif isinstance(self.data, sparse_types):
            self.data = self.data.todense()
        else:
            raise TypeError(self.data)

    def to_dense(self) -> None:
        if isinstance(self.data, np.ndarray):
            pass
        elif isinstance(self.data, sparse_types):
            self.data = self.data.todense()
        else:
            raise TypeError(self.data)

    @property
    def shape(self) -> tuple[int, int]:
        str(self.data)
        # print(f'data = {self.data}')
        return self.data.shape

    def write_dmi(self, size: int=8) -> str:
        """
        DMI Notes:
         - Additional Forms:
           - 3 = Diagonal matrix (elements on the diagonal are stored in a column vector having m rows)
           - 4 = Lower triangular factor
           - 5 = Upper triangular factor
           - 8 = Identity matrix (m = number of rows, n = m)
         - The total number of DMIs and DTIs may not exceed 1000.
         - For symmetric matrices, the entire matrix must be input.
         - Form 7 matrices may not be defined on this entry.
         - Form 3 matrices are converted to Form 6 matrices, which may be used by any module.
         - The DMIG entry is more convenient for matrices with rows and columns that are
           referenced by grid or scalar point degrees-of-freedom.
        """
        #if self.shape_str == 'symmetric':
            #raise ValueError('call symmetric_to_rectangular before writing a DMI')
        msg_list = [
            '\n$' + '-' * 80,
            '\n$ %s Matrix %s\n' % ('DMI', self.name),
        ]
        nrows, ncols = self.shape

        tin = self.tin
        tout = tin

        list_fields = ['DMI', self.name, 0, self.form, tin,
                       tout, None, nrows, ncols]
        msg_list.append(print_card_8(list_fields))

        func_small: Callable[list[Any]] = print_card_8 if size == 8 else print_card_16
        func: Callable[list[Any]] = func_small if tin in {1, 3} else print_card_double

        tout = self.tin
        nrows, ncols = self.shape
        data_array, GCi, GCj = self.data_i_j()
        if self.is_complex:
            dmi = DMI(self.name, matrix_form=self.form,
                      tin=self.tin, tout=tout,
                      nrows=nrows, ncols=ncols,
                      GCj=GCj, GCi=GCi,
                      Real=data_array.real, Complex=data_array.imag)
            msg_list.extend(dmi._get_complex_fields(func))
        else:
            dmi = DMI(self.name, matrix_form=self.form,
                      tin=self.tin, tout=tout,
                      nrows=nrows, ncols=ncols,
                      GCj=GCj, GCi=GCi,
                      Real=data_array, Complex=None)
            msg_list.extend(dmi._get_real_fields(func))
        msg = ''.join(msg_list)
        return msg


def sparse_symmetric_to_rectangular(name: str, matrix: sparse_types,
                                    log: SimpleLogger) -> coo_matrix:
    """
    Expands a sparse matrix flagged as symmetric (form=6) into the full matrix.

    Parameters
    ----------
    name : str
        the matrix name (used for logging)
    matrix : coo_matrix / csr_matrix / csc_matrix
        the matrix; may store only the upper or lower triangle
    log : SimpleLogger
        the logger

    Returns
    -------
    matrix : coo_matrix
        the full (rectangular-stored) symmetric matrix

    Notes
    -----
    If both triangles are populated and differ, the matrix is averaged
    with its transpose and a warning is logged.
    Requires scipy.
    """
    if not IS_SCIPY:
        return _sparse_symmetric_to_rectangular_no_scipy(name, matrix, log)

    import scipy.sparse  # scipy is an optional pyNastran dependency
    # get the upper and lower triangular matrices
    upper_tri = scipy.sparse.triu(matrix)
    lower_tri = scipy.sparse.tril(matrix)

    # extracts a [1, 2, 3, ..., n] off the diagonal of the matrix
    # and make it a diagonal matrix
    if is_sparray(matrix):
        diagi = scipy.sparse.diags_array(upper_tri.diagonal())
    else:
        diagi = scipy.sparse.diags(upper_tri.diagonal())

    # Check to see which triangle is populated.
    # If they both are, make sure they're equal
    # or average them and throw a warning
    lnnz = (lower_tri - diagi).nnz
    unnz = (upper_tri - diagi).nnz
    assert isinstance(lnnz, int), type(lnnz)
    assert isinstance(unnz, int), type(unnz)

    # both upper and lower triangle are populated
    if lnnz > 0 and unnz > 0:
        upper_tri_t = upper_tri.T
        # sparse == returns a sparse bool matrix (ambiguous truth value);
        # count the mismatches instead
        if (lower_tri != upper_tri_t).nnz == 0:
            matrix = upper_tri + upper_tri_t - diagi
        else:
            log.warning(
                f'Matrix {name!r} marked as symmetric does not contain '
                'symmetric data.  Data will be symmetrized by averaging.')
            matrix = (matrix + matrix.T) / 2.
    elif lnnz > 0:
        #  lower triangle is populated
        matrix = lower_tri + lower_tri.T - diagi
    elif unnz > 0:
        #  upper triangle is populated
        matrix = upper_tri + upper_tri.T - diagi
    else:
        # matrix is diagonal (or null)
        matrix = diagi
    # sparse arithmetic returns csr; keep coo like the rest of the op2 reader
    # (Matrix.write and build_dataframe only handle coo)
    return matrix.tocoo()


def _coo_sum_duplicates(row: np.ndarray, col: np.ndarray,
                        data: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sums duplicate (row, col) entries and drops explicit zeros."""
    if len(data) == 0:
        return row, col, data
    order = np.lexsort((col, row))
    row = row[order]
    col = col[order]
    data = data[order]
    is_new = np.empty(len(data), dtype=bool)
    is_new[0] = True
    is_new[1:] = (row[1:] != row[:-1]) | (col[1:] != col[:-1])
    if not np.all(is_new):
        idx = np.flatnonzero(is_new)
        row = row[idx]
        col = col[idx]
        data = np.add.reduceat(data, idx)
    nz = data != 0
    return row[nz], col[nz], data[nz]


def _sparse_symmetric_to_rectangular_no_scipy(name: str, matrix: coo_matrix,
                                              log: SimpleLogger) -> coo_matrix:
    """Pure-NumPy fallback for ``sparse_symmetric_to_rectangular`` without SciPy."""
    row = np.asarray(matrix.row, dtype=np.int64)
    col = np.asarray(matrix.col, dtype=np.int64)
    data = np.asarray(matrix.data)
    row, col, data = _coo_sum_duplicates(row, col, data)

    is_upper = row < col
    is_lower = row > col
    unnz = int(np.count_nonzero(is_upper))
    lnnz = int(np.count_nonzero(is_lower))

    if lnnz > 0 and unnz > 0:
        u_row_t = col[is_upper]
        u_col_t = row[is_upper]
        u_data = data[is_upper]
        u_order = np.lexsort((u_col_t, u_row_t))
        u_row_t = u_row_t[u_order]
        u_col_t = u_col_t[u_order]
        u_data = u_data[u_order]

        l_row = row[is_lower]
        l_col = col[is_lower]
        l_data = data[is_lower]
        is_equal = (
            len(l_data) == len(u_data)
            and np.array_equal(l_row, u_row_t)
            and np.array_equal(l_col, u_col_t)
            and np.array_equal(l_data, u_data)
        )
        if is_equal:
            out_row, out_col, out_data = row, col, data
        else:
            log.warning(
                f'Matrix {name!r} marked as symmetric does not contain '
                'symmetric data.  Data will be symmetrized by averaging.')
            cat_row = np.concatenate([row, col])
            cat_col = np.concatenate([col, row])
            cat_data = np.concatenate([data, data])
            out_row, out_col, out_data = _coo_sum_duplicates(cat_row, cat_col, cat_data)
            out_data = out_data / 2.
    elif lnnz > 0:
        out_row = np.concatenate([row, col[is_lower]])
        out_col = np.concatenate([col, row[is_lower]])
        out_data = np.concatenate([data, data[is_lower]])
    elif unnz > 0:
        out_row = np.concatenate([row, col[is_upper]])
        out_col = np.concatenate([col, row[is_upper]])
        out_data = np.concatenate([data, data[is_upper]])
    else:
        out_row, out_col, out_data = row, col, data

    return coo_matrix((out_data, (out_row, out_col)),
                      shape=matrix.shape, dtype=out_data.dtype)

def form_to_int(form: str) -> int:
    """gets the matrix description"""
    assert isinstance(form, str), form
    if form == 'N/A':
        return 0
    if form == 'square':
        return 1
    elif form == 'rectangular':
        return 2
    elif form == 'symmetric':
        return 6
    elif form == 'pseudo-identity':
        return 9
    raise RuntimeError(f'form = {form!r}')  # pragma: no cover
