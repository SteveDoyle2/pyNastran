"""
OP2 writer shared by the random (PSD / RMS / NO / ATO / CRM) stress and strain tables
(also used by other one-record-per-element tables, e.g., the nonlinear ones).

Every supported layout is one record per element of ``num_wide`` words,
``[eid_device, values...]``: the values of the element's rows written one
after the other (plate fibers: ``fiber_distance`` then the columns of each
fiber row).
"""
from __future__ import annotations
from struct import pack
from typing import Any, BinaryIO, TextIO

import numpy as np

from pyNastran.op2.errors import SixtyFourBitError
from pyNastran.op2.op2_interface.write_utils import (
    view_idtype_as_fdtype, view_ints_as_fdtype, strings_as_float64, pack_table4_header, FDTYPE8)
from pyNastran.op2.result_objects.op2_objects import _write_table_header, get_sort2_table_name
from pyNastran.op2.writer.utils import fdtype_from_data


class RandomSort2Mixin:
    """
    SORT2 table naming for the random tables written by ``write_random_rows``

    A SORT2 table (e.g., OESPSD2) is stored as SORT1 by the reader, but keeps
    ``data_code['table_name']`` / ``sort_method=2``; it is written back as
    SORT2, so it re-reads into the same result key.
    """
    @property
    def is_op2_sort2(self) -> bool:
        """should the table be written to OP2 as SORT2 (stored as SORT1)?"""
        if self.data_code.get('sort_method', 1) == 2 or getattr(self, 'sort_method', 1) == 2:
            return True
        sort_bits = getattr(self, 'sort_bits', None)
        if sort_bits is not None and len(sort_bits) >= 2 and sort_bits[1] == 1:
            return True
        return False

    @property
    def op2_table_name(self) -> str:
        """the table name to write (e.g., OESPSD2 for a SORT2 OESPSD1)"""
        if self.is_op2_sort2:
            return get_sort2_table_name(self.data_code.get('table_name', self.table_name_str))
        return self.table_name_str


def write_random_rows(obj: Any, op2_file: BinaryIO, op2_ascii: TextIO, itable: int,
                      new_result: bool, date: Any, element_ids: np.ndarray,
                      values: np.ndarray, size: int=4) -> int:
    """Write a random OES table: one ``[eid_device, values...]`` record per element.

    Parameters
    ----------
    obj : OES_Object
        The table (codes, header, ``num_wide``, ``device_code``).
    op2_file, op2_ascii : file
        Binary output and its ASCII log.
    itable : int
        Table counter (-1 = write the table header first).
    new_result : bool
        First subcase/time of this table.
    date : tuple
        OP2 date.
    element_ids : np.ndarray
        (nelements,) element IDs, in record order.
    values : np.ndarray
        (ntimes, nelements, num_wide - 1) the words after ``eid_device``.
    size : int
        4: 32-bit words; 8: 64-bit words (float64 values; NX PARAM,OP2FMT,64).

    Returns
    -------
    int
        The table counter after the last record.

    Notes
    -----
    A table read as SORT2 (e.g., OESPSD2; ``obj.is_op2_sort2``) is written as
    SORT2: one record per element (IDENT word 5 = ``eid_device``) of
    ``[freq, values...]`` rows; the rest are SORT1 (as NX writes OESPSD1 /
    OESXRMS1 / OESXNO1 / OSTRRMS1 ...).
    """
    is_op2_sort2 = getattr(obj, 'is_op2_sort2', False)
    if itable == -1:
        if is_op2_sort2:
            subtable_name = getattr(obj, 'subtable_name', b'OUG1    ')
            _write_table_header(op2_file, op2_ascii, date, obj.op2_table_name, subtable_name,
                                size=size)
        else:
            obj._write_table_header(op2_file, op2_ascii, date, size=size)
        itable = -3
    if not obj.is_sort1 and not is_op2_sort2:
        raise NotImplementedError(f'{obj.class_name}: SORT2 writing')
    element_ids = np.asarray(element_ids)
    if size == 4 and element_ids.max() > 99999999:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; '
                                f'max id={element_ids.max()}')
    ntimes, nelements, nvalues = values.shape
    ntotali = obj.num_wide
    assert nvalues + 1 == ntotali, f'{obj.class_name}: {nvalues + 1} words; num_wide={ntotali}'
    fdtype = fdtype_from_data(values, obj.size) if size == 4 else FDTYPE8
    if is_op2_sort2:
        return _write_random_rows_sort2(obj, op2_file, op2_ascii, itable, new_result,
                                        element_ids, values, fdtype, size=size)
    ntotal = ntotali * nelements
    data_out = np.empty((nelements, ntotali), dtype=fdtype)
    data_out[:, 0] = view_ints_as_fdtype(element_ids * 10 + obj.device_code, fdtype, size)
    op2_ascii.write(f'  ntimes = {ntimes}\nnelements={nelements:d}\n')
    for itime in range(ntimes):
        obj._write_table_3(op2_file, op2_ascii, new_result, itable, itime, size=size)
        itable -= 1
        header = [4, itable, 4,
                  4, 1, 4,
                  4, 0, 4,
                  4, ntotal, 4,
                  4 * ntotal]
        if size == 4:
            op2_file.write(pack(f'{len(header)}i', *header))
        else:
            op2_file.write(pack_table4_header(itable, ntotal, size))
        op2_ascii.write(f'r4 [4, {itable:d}, 4]\nr4 [4, {4 * ntotal:d}, 4]\n')
        data_out[:, 1:] = values[itime]
        op2_file.write(data_out)
        itable -= 1
        header = [size * ntotal,]
        op2_file.write(pack('i', *header))
        op2_ascii.write(f'footer = {header}\n')
        new_result = False
    return itable


def _write_random_rows_sort2(obj: Any, op2_file: BinaryIO, op2_ascii: TextIO, itable: int,
                             new_result: bool, element_ids: np.ndarray, values: np.ndarray,
                             fdtype: np.dtype, size: int=4) -> int:
    """
    Writes a SORT2 random table: one IDENT/DATA pair per element with a
    ``[freq/time, values...]`` row per frequency/time

    See ``write_random_rows`` for the parameters.
    """
    if obj.analysis_code not in (5, 6):
        raise NotImplementedError(f'{obj.class_name}: SORT2 analysis_code={obj.analysis_code}')
    times = obj.freqs if obj.analysis_code == 5 else obj._times
    ntimes, nelements, nvalues = values.shape
    ntotal = ntimes * (nvalues + 1)
    data_out = np.empty((ntimes, nvalues + 1), dtype=fdtype)
    data_out[:, 0] = times
    op2_ascii.write(f'  SORT2 ntimes = {ntimes}\nnelements={nelements:d}\n')
    for ielement, eid in enumerate(element_ids.tolist()):
        obj._write_table_3(op2_file, op2_ascii, new_result, itable, 0, size=size,
                           sort2_id=eid * 10 + obj.device_code)
        itable -= 1
        header = [4, itable, 4,
                  4, 1, 4,
                  4, 0, 4,
                  4, ntotal, 4,
                  4 * ntotal]
        if size == 4:
            op2_file.write(pack(f'{len(header)}i', *header))
        else:
            op2_file.write(pack_table4_header(itable, ntotal, size))
        op2_ascii.write(f'r4 [4, {itable:d}, 4]; SORT2 eid={eid}\n')
        data_out[:, 1:] = values[:, ielement, :]
        op2_file.write(data_out)
        itable -= 1
        op2_file.write(pack('i', size * ntotal))
        new_result = False
    return itable


def solid_values(obj: Any, size: int=4) -> tuple[np.ndarray, np.ndarray]:
    """
    Random solid rows (center + corners) as the words after ``eid_device``

    ``[cid, 'GRID', nnodes, (grid, columns...) * (nnodes + 1)]`` with the
    center first (grid=0) and ``nnodes`` corners; the columns are
    ``[oxx, oyy, ozz, txy, tyz, txz]`` (PSD/ATO/CRM; num_wide = 4 + 7 * (nnodes + 1))
    or ``[..., von_mises]`` (OESXRMS1/OESXNO1; num_wide = 4 + 8 * (nnodes + 1)).

    Returns
    -------
    element_ids : np.ndarray
        (nelements,) element ids
    values : np.ndarray
        (ntimes, nelements, num_wide - 1) the words after ``eid_device``;
        ``size=8`` gives float64 words (ints as int64, 'GRID' as 'GRID    ')
    """
    nnodes = obj.nnodes_per_element
    npoint = nnodes + 1
    ntimes, nrows, ncol = obj.data.shape
    assert nrows % npoint == 0, (nrows, npoint)
    nelements = nrows // npoint
    eids = obj.element_node[::npoint, 0]
    nids = obj.element_node[:, 1].reshape(nelements, npoint)
    cid_eids = obj.element_cid[:, 0]
    if cid_eids.shape == eids.shape and np.array_equal(cid_eids, eids):
        cids = obj.element_cid[:, 1]
    else:
        order = np.argsort(cid_eids)
        sorted_eids = cid_eids[order]
        idx = np.searchsorted(sorted_eids, eids)
        if (len(sorted_eids) == 0 or np.any(idx >= len(sorted_eids)) or
                not np.array_equal(sorted_eids[idx], eids)):
            missing = eids[
                (idx >= len(sorted_eids)) |
                (sorted_eids[np.minimum(idx, max(len(sorted_eids) - 1, 0))] != eids)
            ] if len(sorted_eids) else eids
            raise KeyError(f'Missing element_cid for eids={missing[:10]}')
        cids = obj.element_cid[order[idx], 1]

    fdtype = words_dtype(size)
    nwords = 3 + npoint * (1 + ncol)
    values = np.empty((ntimes, nelements, nwords), dtype=fdtype)
    values[:, :, 0] = view_ints_as_fdtype(cids, fdtype, size)
    values[:, :, 1] = bytes_word(b'GRID', size)
    values[:, :, 2] = view_ints_as_fdtype(np.full(nelements, nnodes), fdtype, size)
    data = obj.data.reshape(ntimes, nelements, npoint, ncol)
    for ipoint in range(npoint):
        col = 3 + ipoint * (1 + ncol)
        values[:, :, col] = view_ints_as_fdtype(np.ascontiguousarray(nids[:, ipoint]), fdtype, size)
        values[:, :, col + 1:col + 1 + ncol] = data[:, :, ipoint, :]
    return eids, values


def bytes_word(value: bytes, size: int=4) -> np.floating:
    """
    A 4-character OP2 string (e.g., b'GRID') as one float word

    Parameters
    ----------
    value : bytes
        the 4 characters
    size : int
        4: float32 word; 8: float64 word ('GRID    '; NX interlaced)

    Returns
    -------
    np.floating
        the word to put in a float record
    """
    assert len(value) == 4, value
    if size == 4:
        return np.frombuffer(value, dtype='<f4')[0]
    return strings_as_float64(np.array([value]), 4)[0, 0]


def words_dtype(size: int=4) -> np.dtype:
    """float dtype of a record of ``size`` byte words (float32 or float64)"""
    return np.dtype('float32') if size == 4 else FDTYPE8


# corner nodes of the plates written with a center + corner layout ('CEN/' records)
PLATE_CORNER_NODES = {64: 4, 82: 4, 144: 4, 70: 3, 75: 3}


def plate_fiber_values(obj: Any, size: int=4) -> tuple[np.ndarray, np.ndarray]:
    """Plate rows (two fibers per point) as the words after ``eid_device`` of each element.

    * centroidal CQUAD4 (33) / CTRIA3 (74): ``[fd1, c..., fd2, c...]``
    * center + corners (CQUAD8 64, CTRIAR 70, CTRIA6 75, CQUADR 82, CQUAD4 144):
      ``['CEN/', nnodes, fd1, c..., fd2, c...]`` then ``[grid, fd1, c..., fd2, c...]`` per
      corner (``nnodes`` = number of corners; num_wide 38/47 for PSD, 46/57 with von Mises)

    Returns ``(element_ids, values)`` with ``values`` (ntimes, nelements, num_wide - 1);
    ``size=8`` gives float64 words (ints as int64, 'CEN/' interlaced as 'CEN/    ').

    Notes
    -----
    The center record's integer after ``'CEN/'`` is read and dropped by the reader (the
    center is stored as node 0); the corner count is written there.
    """
    eids = obj.element_node[:, 0]
    nids = obj.element_node[:, 1]
    ntimes, nrows, ncol = obj.data.shape
    # 32-bit output is float32 (float64 data from a 64-bit OP2 read is downcast)
    fdtype = np.dtype('float32') if size == 4 else FDTYPE8
    fiber = 2 * (1 + ncol)                         # words of one point (two fibers)
    fd = np.asarray(obj.fiber_distance, dtype=fdtype)
    if obj.element_type in (33, 74):
        npoint, nint = 1, 0
    elif obj.element_type in PLATE_CORNER_NODES:
        npoint, nint = PLATE_CORNER_NODES[obj.element_type] + 1, 1
    else:
        raise NotImplementedError(f'{obj.class_name} element_type={obj.element_type}')
    rows_per_element = 2 * npoint
    assert nrows % rows_per_element == 0, (nrows, rows_per_element)
    nelements = nrows // rows_per_element
    nwords = npoint * (nint + fiber) + (1 if nint else 0)    # + 'CEN/'
    values = np.empty((ntimes, nelements, nwords), dtype=fdtype)
    col = 0
    if nint:
        if size == 4:
            values[:, :, 0] = np.frombuffer(b'CEN/', dtype='<i4').view(fdtype)[0]
        else:
            values[:, :, 0] = strings_as_float64(np.array([b'CEN/']), 4)[0, 0]
        col = 1
    for ipoint in range(npoint):
        if nint:
            ints = (np.full(nelements, npoint - 1, dtype='int32') if ipoint == 0 else
                    nids[2 * ipoint::rows_per_element].astype('int32'))
            values[:, :, col] = ints.view(fdtype) if size == 4 else view_ints_as_fdtype(ints, fdtype, size)
            col += 1
        for k in range(2):
            row = 2 * ipoint + k
            values[:, :, col] = fd[row::rows_per_element]
            values[:, :, col + 1:col + 1 + ncol] = obj.data[:, row::rows_per_element, :]
            col += 1 + ncol
    assert col == nwords, (col, nwords)
    return eids[::rows_per_element], values
