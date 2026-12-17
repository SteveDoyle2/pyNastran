"""
OP2 writer shared by the random (PSD / RMS / NO / ATO / CRM) stress and strain tables.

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
from pyNastran.op2.writer.utils import fdtype_from_data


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
    SORT1 only (as NX writes OESPSD1 / OESXRMS1 / OESXNO1 / OSTRRMS1 ...).
    """
    if itable == -1:
        obj._write_table_header(op2_file, op2_ascii, date, size=size)
        itable = -3
    if not obj.is_sort1:
        raise NotImplementedError(f'{obj.class_name}: SORT2 writing')
    element_ids = np.asarray(element_ids)
    if size == 4 and element_ids.max() > 99999999:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; '
                                f'max id={element_ids.max()}')
    ntimes, nelements, nvalues = values.shape
    ntotali = obj.num_wide
    assert nvalues + 1 == ntotali, f'{obj.class_name}: {nvalues + 1} words; num_wide={ntotali}'
    ntotal = ntotali * nelements
    fdtype = fdtype_from_data(values, obj.size) if size == 4 else FDTYPE8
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
