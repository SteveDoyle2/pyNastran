from __future__ import annotations
from struct import Struct, unpack
from typing import TYPE_CHECKING

import numpy as np
#import scipy  # type: ignore
from pyNastran.utils.scipy_sparse_utils import coo_matrix, get_coo_type

#from pyNastran.utils.numpy_utils import integer_types

from pyNastran.op2.errors import FortranMarkerError
from pyNastran.op2.op2_interface.read_matrix_matpool import read_matrix_matpool
from pyNastran.op2.result_objects.matrix import Matrix
#from pyNastran.op2.result_objects.matrix_dict import MatrixDict

from pyNastran.op2.op2_interface.utils import (
    mapfmt, # reshape_bytes_block,
    #reshape_bytes_block_size,
)


if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.op2.op2_interface.op2_reader import OP2Reader
    from pyNastran.op2.op2 import OP2


DENSE_MATRICES = [
    b'KELM', b'MELM', b'BELM',
    b'KELMP', b'MELMP',

    b'EFMASSS', b'EFMFACS', b'EFMFSMS',
    b'MEFMASS', b'MEFWTS', b'MPFACS', b'RBMASSS',

    b'QHJL', b'QHJA', b'QHJ',
    b'QHHL', b'QHHA',
]
def read_matrix_mat(op2_reader: OP2Reader, matrix_name: str | None=None) -> None:
    """
    Reads a matrix in "standard" form.  The forms are::
        standard:
            Return a matrix that looks similar to a matrix found
            in the OP4.  Created by:
            ``ASSIGN output2='model.op2', UNIT=12,UNFORMATTED,DELETE``
            ``OUTPUT2 KGG//0/12``
        matpool:
            Return a matrix that looks similar to a DMIG matrix
            (e.g., it contains the node id and DOF).  Created by:
            ``ASSIGN output2='model.op2', UNIT=12,UNFORMATTED,DELETE``
            ``TODO: add the magic keyword...``
            ``OUTPUT2 KGG//0/12``

    Matrix Trailer:
    +------+---------------------------------------------------+
    | Word | Contents                                          |
    +======+===================================================+
    |  1   | Number of columns in matrix                       |
    |  2   | Number of rows in matrix                          |
    |  3   | Form of the matrix                                |
    |  4   | Type of matrix                                    |
    |  5   | Largest number of nonzero words among all columns |
    |  6   | Density of the matrix multiplied by 10000         |
    |  7   | Size in blocks                                    |
    |  8   | Maximum string length over all strings            |
    |  9   | Number of strings                                 |
    |  10  | Average bandwidth                                 |
    |  11  | Maximum bandwidth                                 |
    |  12  | Number of null columns                            |
    +------+---------------------------------------------------+

    +------+--------------------------------+
    | Form | Meaning                        |
    +======+================================+
    |  1   | Square                         |
    |  2   | Rectangular                    |
    |  3   | Diagonal                       |
    |  4   | Lower triangular factor        |
    |  5   | Upper triangular factor        |
    |  6   | Symmetric                      |
    |  8   | Identity                       |
    |  9   | Pseudo identity                |
    |  10  | Cholesky factor                |
    |  11  | Trapezoidal factor             |
    |  13  | Sparse lower triangular factor |
    |  15  | Sparse upper triangular factor |
    +------+--------------------------------+

    +------+---------------------------+
    | Type | Meaning                   |
    +======+===========================+
    |  1   | Real, single precision    |
    |  2   | Real, double precision    |
    |  3   | Complex, single precision |
    |  4   | Complex, double precision |
    +------+---------------------------+

    Parameters
    ----------
    op2_reader : OP2Reader
        the reader positioned at the start of the table
    matrix_name : str; default=None
        the key in op2.matrices; None uses the table name.
        EXTDB tables (EXTSEOUT DMIGOP2) store every matrix under the table
        name EXTDB, so the name comes from the XSOP2DIR directory instead.

    """
    op2: OP2 = op2_reader.op2
    log: SimpleLogger = op2_reader.log
    endian = op2_reader._endian
    size = op2_reader.size

    allowed_forms = [1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 13, 15]
    #op2_reader.log.debug('----------------------------------------------------------------')
    table_name = op2_reader._read_table_name(rewind=False, stop_on_failure=True)
    op2_reader.read_markers([-1])
    data = op2_reader._read_record()

    # old-bad
    #matrix_num, form, mrows, ncols, tout, nvalues, g = unpack(endian + b'7i', data)

    fmt1 = mapfmt(endian + b'7i', size)
    #           good   good   good  good  ???    ???
    matrix_num, ncols, mrows, form, tout, nvalues, g = unpack(fmt1, data)
    #print('g =', g)

    utable_name = table_name.decode('utf-8') if matrix_name is None else matrix_name

    # matrix_num is a counter (101, 102, 103, ...)
    # 101 will be the first matrix 'A' (matrix_num=101),
    # then we'll read a new matrix 'B' (matrix_num=102),
    # etc.
    #
    # the matrix is Mrows x Ncols
    #
    # it has nvalues in it
    #
    # tout is the precision of the matrix
    # 0 - set precision by cell
    # 1 - real, single precision (float32)
    # 2 - real, double precision (float64)
    # 3 - complex, single precision (complex64)
    # 4 - complex, double precision (complex128)

    # form (bad name)
    # 1 - column matrix
    # 2 - factor matrix
    # 3 - factor matrix
    if tout == 1:
        dtype = 'float32'
    elif tout == 2:
        dtype = 'float64'
    elif tout == 3:
        dtype = 'complex64'
    elif tout == 4:
        dtype = 'complex128'
    else:
        dtype = '???'
        msg = ('unexpected tout for %s: matrix_num=%s form=%s '
               'mrows=%s ncols=%s tout=%s nvalues=%s g=%s'  % (
                   table_name, matrix_num, form, mrows, ncols, tout, nvalues, g))
        log.warning(msg)
        raise RuntimeError(msg)
    if size == 8:
        # NX 64-bit OP2s (PARAM,OP2FMT,64) keep tout=1/3 in the trailer, but the
        # values are 8-byte words (unpacked as doubles); don't truncate them
        dtype = {'float32': 'float64', 'complex64': 'complex128'}.get(dtype, dtype)

    m = Matrix(utable_name, form=form)
    op2.matrices[utable_name] = m

    #op2_reader.log.error('name=%r matrix_num=%s form=%s mrows=%s '
    #               'ncols=%s tout=%s nvalues=%s g=%s' % (
    #                   table_name, matrix_num, form, mrows, ncols, tout, nvalues, g))
    if form == 1:
        if ncols != mrows:
            log.warning('unexpected size for %s; form=%s mrows=%s ncols=%s' % (
                table_name, form, mrows, ncols))
    elif form not in allowed_forms:
        log.error('name=%r matrix_num=%s form=%s mrows=%s '
                  'ncols=%s tout=%s nvalues=%s g=%s' % (
                      table_name, matrix_num, form, mrows, ncols,
                      tout, nvalues, g))
        raise RuntimeError('form=%s; allowed=%s' % (form, allowed_forms))

    if size == 4:
        log.debug('name=%r matrix_num=%s form=%s mrows=%s ncols=%s tout=%s '
                  'nvalues=%s g=%s' % (
                      table_name, matrix_num, form, mrows, ncols, tout, nvalues, g))
    else:
        #if tout == 1:
            #tout = 2
        log.info('name=%r matrix_num=%s form=%s mrows=%s ncols=%s tout=%s '
                 'nvalues=%s g=%s' % (
                     table_name, matrix_num, form, mrows, ncols, tout, nvalues, g))

    op2_reader.read_3_markers([-2, 1, 0])
    data = op2_reader._read_record()
    if size == 4:
        if len(data) == 16:
            unused_name, ai, bi = unpack(endian + b'8s 2i', data)
            assert ai == 170, ai
            assert bi == 170, bi
        else:
            log.warning('unexpected matrix length=%s' % len(data))
            #op2_reader.log.warning(op2_reader.show_data(data, types='if'))
    elif size == 8:
        if len(data) == 32:
            unused_name, ai, bi = unpack(endian + b'16s 2q', data)
            # name isn't mapped
            assert ai == 170, ai
            assert bi == 170, bi
        else:
            log.warning('unexpected matrix length=%s' % len(data))
            #op2_reader.log.warning(op2_reader.show_data(data, types='ifsqd', endian=None))
    else:
        raise RuntimeError(size)

    GCi, GCj, reals = _read_matrix_strings(op2_reader, tout, store=True)
    use_sparray = getattr(op2, 'use_sparray', None)
    matrix = _cast_matrix_mat(
        GCi, GCj, mrows, ncols, reals, tout, dtype, log,
        use_sparray=use_sparray)
    if table_name in DENSE_MATRICES:
        matrix = matrix.toarray()
    m.data = matrix
    if matrix is not None:
        op2.matrices[utable_name] = m


def _skip_matrix_mat(op2_reader: OP2Reader) -> None:
    """
    Skips a matrix in "standard" form.

    Notes
    -----
    see read_matrix_mat

    """
    unused_table_name = op2_reader._read_table_name(rewind=False, stop_on_failure=True)
    op2_reader.read_markers([-1])
    data = op2_reader._read_record()
    fmt1 = mapfmt(op2_reader._endian + b'7i', op2_reader.size)
    tout = unpack(fmt1, data)[4]

    op2_reader.read_3_markers([-2, 1, 0])
    unused_data = op2_reader._skip_record()
    _read_matrix_strings(op2_reader, tout, store=False)


def _read_matrix_strings(op2_reader: OP2Reader, tout: int,
                         store: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Reads the column records of a "standard" form matrix (records -3, -4, ...).

    Each column is a record of "strings": a run of consecutive nonzero
    terms stored as ``[irow_start, value1, value2, ...]``.

    Parameters
    ----------
    op2_reader : OP2Reader
        the reader positioned at the first column record (marker -3)
    tout : int
        matrix precision (1=float32, 2=float64, 3=complex64, 4=complex128)
    store : bool
        False: walk the strings without keeping the data (skip)

    Returns
    -------
    GCi / GCj : (nterms, ) int ndarray
        1-based row/column of each term (empty if store=False)
    reals : (nterms, ) or (2*nterms, ) float ndarray
        values; complex matrices are interleaved real/imag pairs

    Notes
    -----
    This is the hot loop for large matrices (e.g., a 52k-DOF KAA has ~600k
    strings), so it doesn't go through ``read_block``/``get_marker1``:
     - each string is read with 2 file reads; the trailing block length and
       the next marker are read with the data, so there are no peek/seek calls
     - values are kept as raw bytes and converted once with np.frombuffer
     - the column/row indices are built with np.repeat after the loop
    The negative marker that ends a column is "un-read" with a single seek.

    """
    op2: OP2 = op2_reader.op2
    f = op2.f
    size = op2_reader.size
    endian = op2_reader._endian
    is_debug = bool(op2_reader.debug_file)

    # a marker is the block [4, value, 4] (size=4) or [8, value, 8] (size=8);
    # the block length prefix is always a 4-byte int
    marker_struct = Struct(endian + (b'i' if size == 4 else b'q'))
    nmarker = 4 + size + 4
    nbyte_struct = Struct(endian + b'i')
    int_struct = marker_struct
    markers3_struct = Struct(endian + (b'3i 3i 3i' if size == 4 else b'iqi iqi iqi'))

    # bytes per term: size=8 promotes float32 (tout=1/3) to float64
    nbytes_per_term = {
        4: {1: 4, 2: 8, 3: 8, 4: 16},
        8: {1: 8, 2: 8, 3: 16, 4: 16},
    }[size][tout]
    nterms_per_nvalue = {1: 1, 2: 2, 3: 2, 4: 4}[tout]  # nterms = nvalues // x
    value_dtype = np.dtype((endian.decode('latin1') +
                            ('f8' if (size == 8 or tout in {2, 4}) else 'f4')))
    nvalues_per_term = 2 if tout in {3, 4} else 1

    istarts = []
    nterms_list = []
    columns = []
    chunks = []
    itable = -3
    jj = 1
    while True:
        # [itable, 1, one]
        data = f.read(3 * nmarker)
        markers = markers3_struct.unpack(data)
        imarker, one_marker, one = markers[1], markers[4], markers[7]
        if imarker != itable or one_marker != 1:
            raise FortranMarkerError(
                f'expected markers=[{itable}, 1]; actual=[{imarker}, {one_marker}]; '
                f'table_name={op2.table_name!r}; iloc={f.tell()}')
        if is_debug:
            op2_reader.binary_debug.write(f'  read_markers -> [{itable}, 1]; one={one}\n')

        if not one:
            data = f.read(nmarker)
            nvalues = marker_struct.unpack_from(data, 4)[0]
            assert nvalues == 0, nvalues
            break

        data = f.read(nmarker)
        nvalues = marker_struct.unpack_from(data, 4)[0]
        while nvalues >= 0:
            ndata = nbyte_struct.unpack(f.read(4))[0]
            nread = ndata + 4 + nmarker
            block = f.read(nread)  # data + trailing length + next marker
            if len(block) != nread:
                raise FortranMarkerError(
                    f'unexpected end of file; table_name={op2.table_name!r}')

            nterms = nvalues // nterms_per_nvalue
            if ndata != size + nterms * nbytes_per_term:
                raise FortranMarkerError(
                    f'nvalues={nvalues} tout={tout} implies {nterms} terms, but '
                    f'ndata={ndata}; table_name={op2.table_name!r}')
            if store:
                istart = int_struct.unpack_from(block, 0)[0]
                istarts.append(istart)
                nterms_list.append(nterms)
                columns.append(jj)
                chunks.append(block[size:ndata])
                if is_debug:
                    values = np.frombuffer(block[size:ndata], dtype=value_dtype).tolist()
                    op2_reader.binary_debug.write(
                        f'  GCi = {list(range(istart, istart + nterms))}\n')
                    op2_reader.binary_debug.write(f'  GCj = {[jj] * nterms}\n')
                    op2_reader.binary_debug.write(f'  reals/imags = {values}\n')
            nvalues = marker_struct.unpack_from(block, ndata + 4 + 4)[0]

        # the negative marker is the start of the next column record
        f.seek(-nmarker, 1)
        jj += 1
        itable -= 1
    op2.n = f.tell()

    if not store:
        empty = np.zeros(0, dtype='int32')
        return empty, empty, np.zeros(0, dtype=value_dtype)

    nterms_array = np.array(nterms_list, dtype='int64')
    nterms_total = int(nterms_array.sum())
    # offset of each term within its string: 0, 1, ..., nterms-1
    string_offsets = np.repeat(np.cumsum(nterms_array) - nterms_array, nterms_array)
    GCi = (np.repeat(np.array(istarts, dtype='int64'), nterms_array) +
           np.arange(nterms_total, dtype='int64') - string_offsets)
    GCj = np.repeat(np.array(columns, dtype='int64'), nterms_array)
    reals = np.frombuffer(b''.join(chunks), dtype=value_dtype)
    assert len(GCi) == len(GCj), f'nGCi={len(GCi)} nGCj={len(GCj)}'
    assert len(GCi) * nvalues_per_term == len(reals), (
        f'tout={tout} nGCi*{nvalues_per_term}={len(GCi) * nvalues_per_term} '
        f'nreals={len(reals)}')
    return GCi, GCj, reals

def read_matrix(op2_reader: OP2Reader, table_name: bytes,
                matrix_name: str | None=None) -> None:
    """
    General method for reading matrices and MATPOOL matrices

    Parameters
    ----------
    op2_reader : OP2Reader
        the reader positioned at the start of the table
    table_name : bytes
        the table name
    matrix_name : str; default=None
        the key in op2.matrices for a "standard" matrix (see read_matrix_mat)

    Note
    ----
    Matrices are read on read_mode = 1

    .. todo:: Doesn't support checking matrices vs. MATPOOLs

    """
    # it'd be nice to read in read_mode=2 just for faster dev time
    # for adding new tables when matrices exist, but the code fails
    #read_mode_to_read_matrix = 1

    #op2: OP2 = op2_reader.op2
    #i = op2.f.tell()
    # if we skip on read_mode=1, we don't get debugging
    # if we just use read_mode=2, some tests fail
    #
    op2: OP2 = op2_reader.op2
    mat_type = _check_matrix_type(op2_reader)
    if mat_type == 'matrix':
        # read_mode=1 already stored the matrix (op2.matrices isn't reset
        # between passes), so read_mode=2 jumps to the end of the table
        key = (op2.op2_filename, op2.f.tell())
        table_end = op2_reader.matrix_table_ends.get(key)
        if op2.read_mode == 2 and table_end is not None:
            op2_reader._goto(table_end)
        else:
            read_matrix_mat(op2_reader, matrix_name=matrix_name)
            op2_reader.matrix_table_ends[key] = op2.f.tell()
    else:
        read_matrix_matpool(op2_reader)

    return
    #from traceback import format_exc
    #if op2.read_mode != read_mode_to_read_matrix and not op2_reader.debug_file:
        #try:
            #op2_reader._skip_matrix_mat()  # doesn't work for matpools
        #except MemoryError:  # pragma: no cover
            #raise
        #except(RuntimeError, AssertionError, ValueError):
            #raise
            #op2_reader._goto(i)
            #op2_reader._skip_table(table_name)
        #return

    #try:
    #    op2_reader._read_matrix_mat()
    #    return
    #except MemoryError:  # pragma: no cover
    #    raise
    #except(RuntimeError, AssertionError, ValueError):
    #    pass # op2_reader.log.error(str(format_exc()))

    # read matpool matrix
    #op2_reader._goto(i)
    #try:
    #    read_matrix_matpool(op2_reader)
    #    return
    #except(RuntimeError, AssertionError, ValueError):
    #    op2_reader.log.error(str(format_exc()))

    # I give up
    #op2_reader._goto(i)
    #op2_reader._skip_table(op2.table_name)

def _check_matrix_type(op2_reader: OP2Reader) -> str:
    op2: OP2 = op2_reader.op2
    i = op2.f.tell()
    table_name = op2_reader._read_table_name(rewind=False, stop_on_failure=True)
    unused_utable_name = table_name.decode('utf-8')
    #print(utable_name)
    op2_reader.read_markers([-1])

    # (104, 32768, 0, 0, 0, 0, 0)
    data = op2_reader._read_record()
    ints = np.frombuffer(data, dtype=op2.idtype8)
    op2_reader._goto(i)

    zeros = ints[2:]
    if np.abs(zeros).sum() == 0:
        return 'matpool'
    return 'matrix'

def _cast_matrix_mat(GCi: np.ndarray, GCj: np.ndarray,
                     mrows: int, ncols: int,
                     reals: np.ndarray,
                     tout: int,
                     dtype: str, log: SimpleLogger,
                     use_sparray: bool | None=None) -> np.ndarray:
    """helper method for _read_matrix_mat"""
    #assert max(GCi) <= mrows, 'GCi=%s GCj=%s mrows=%s' % (GCi, GCj, mrows)
    #assert max(GCj) <= ncols, 'GCi=%s GCj=%s ncols=%s' % (GCi, GCj, ncols)

    # we subtract 1 to the indicides to account for Fortran
    GCi = np.array(GCi, dtype='int32') - 1
    GCj = np.array(GCj, dtype='int32') - 1
    coo_cls = get_coo_type(use_sparray)
    try:
        if dtype == '???':
            matrix = None
            log.warning('what is the dtype?')
        elif tout in {1, 2}:
            # real
            real_array = np.array(reals, dtype=dtype)
            matrix = coo_cls(
                (real_array, (GCi, GCj)),
                shape=(mrows, ncols), dtype=dtype)
            #log.info(f'created {op2_reader.table_name} (real)')
        elif tout in {3, 4}:
            # complex
            real_array = np.array(reals, dtype=dtype)
            nvalues_matrix = real_array.shape[0] // 2
            real_complex = real_array.reshape((nvalues_matrix, 2))
            real_imag = real_complex[:, 0] + real_complex[:, 1]*1j
            #if op2_reader.binary_debug:
                #op2_reader.binary_debug.write('reals = %s' % real_complex[:, 0])
                #op2_reader.binary_debug.write('imags = %s' % real_complex[:, 1])
                #op2_reader.binary_debug.write('real_imag = %s' % real_imag)
            matrix = coo_cls(
                (real_imag, (GCi, GCj)),
                shape=(mrows, ncols), dtype=dtype)
            #msg = 'created %s (complex)' % op2_reader.table_name
            #log.debug(msg)
            #raise RuntimeError(msg)
        else:
            raise RuntimeError('this should never happen')
    except ValueError:
        log.warning('shape=(%s, %s)' % (mrows, ncols))
        log.warning('cant make a coo/sparse matrix...trying dense')

        if dtype == '???':
            matrix = None
            log.warning('what is the dtype?')
        else:
            real_array = np.array(reals, dtype=dtype)
            log.debug('shape=%s mrows=%s ncols=%s' % (
                str(real_array.shape), mrows, ncols))
            if len(reals) == mrows * ncols:
                real_array = real_array.reshape(mrows, ncols)
                log.info(f'created dense matrix shape=({mrows}, {ncols})')
            else:
                log.warning(f'cant reshape because invalid sizes : shape={real_array.shape} expected=({mrows}, {ncols})')

            matrix = real_array
    return matrix
