"""
Readers for Nastran superelement, CLA (NAS2CAM), and DRM1/DRM2 OP2 tables.

Supported data blocks:
  - SLIST      : Superelement tree ([seid, downstream_seid])
  - EMAP       : Superelement map & downstream boundary grid IDs (dnids)
  - DNIDS      : Matrix alternative to EMAP (NX Nastran 2021+)
  - USET / USETTAB : Nastran DOF-set bitmask table
  - MAPS       : Upstream-to-downstream A-set permutation/scale matrix
  - XYCDBDRS   : DRM1/DRM2 data recovery request table
  - TUGD, TEFD, TOUGS1, TOUGD1, TOQGS1, TOQGD1, TOEFS1, TOEFD1, TOESS1, TOESD1,
    and DRM2 TOUGV1 : 32-bit and 64-bit data recovery directory tables
"""
from __future__ import annotations
from typing import TYPE_CHECKING

import numpy as np
from pyNastran.op2.op2_interface.read_matrix import read_matrix_mat

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.op2_interface.op2_reader import OP2Reader


# Nastran USET bitmask for the S-set (sb | sg, bits 2 and 3 -> 2 + 4 = 6)
_USET_S_SET_MASK = 2 | 4
_USET_BIT2 = 2

# Record-2 ASCII headers for Nastran data recovery directory tables (T* / TO*)
DR_HEADER_32BIT = b'TYPE  IDCOMP ROW    TYPE  IDCOMP ROW    '
DR_HEADER_64BIT = b'TYPE      ID    COMP     ROW            '


def _read_table_records(op2_reader: OP2Reader) -> tuple[bytes, np.ndarray, list[bytes]]:
    """
    Read a standard OP2 table header, trailer, repeated name, and all body records.

    On ``read_mode == 2``, body records are skipped and an empty list is returned.
    """
    op2: OP2 = op2_reader.op2
    table_name = op2_reader._read_table_name(rewind=False)
    op2.table_name = table_name

    # Trailer record (-1)
    op2_reader.read_markers([-1])
    trailer_bytes = op2_reader._read_record()
    trailer = np.frombuffer(trailer_bytes, dtype=op2.idtype8)

    # Repeated table name record (-2)
    op2_reader.read_3_markers([-2, 1, 0])
    op2_reader._skip_record()

    # Body records (-3, -4, ...) until end-of-table marker 0
    read_or_skip = (
        op2_reader._read_record if op2.read_mode == 1 else op2_reader._skip_record
    )
    records: list[bytes] = []
    itable = -3
    op2_reader.read_3_markers([itable, 1, 0])
    itable -= 1

    while op2_reader.get_marker1(rewind=True) != 0:
        data = read_or_skip()
        if op2.read_mode == 1:
            records.append(data)
        op2_reader.read_3_markers([itable, 1, 0])
        itable -= 1

    op2_reader.read_markers([0])
    return table_name, trailer, records


def read_slist(op2_reader: OP2Reader) -> None:
    """
    Read the ``SLIST`` superelement tree table.

    Stores ``op2.op2_results.slist`` as an ``(nse, 2)`` integer array with
    columns ``[seid, downstream_seid]``.
    """
    op2: OP2 = op2_reader.op2
    _, _, records = _read_table_records(op2_reader)
    if op2.read_mode != 1 or not records:
        return

    slist_ints = np.frombuffer(records[0], dtype=op2.idtype8).copy()
    se_ids = slist_ints[0::7]
    downstream_ids = slist_ints[4::7]
    op2.op2_results.se.tree = np.column_stack((se_ids, downstream_ids))


def read_emap(op2_reader: OP2Reader) -> None:
    """
    Read the ``EMAP`` superelement map table.

    Stores ``op2.op2_results.emap`` with:
      - ``'se_summary'`` : ``(nse, 7)`` int array
        ``[se, bitpos, proc_order, dnse, bitpos_dnse, prim_se, se_type]``
      - ``'dnids'`` : ``dict[int, np.ndarray]`` mapping each upstream ``seid``
        to its downstream boundary grid IDs.
    """
    op2: OP2 = op2_reader.op2
    _, trailer, records = _read_table_records(op2_reader)
    if op2.read_mode != 1 or not records:
        return

    nse = int(trailer[1])
    rec1 = np.frombuffer(records[0], dtype=op2.idtype8)
    se_summary = rec1[: 7 * nse].reshape(-1, 7).copy()

    # Record 1 is the SE summary, record 2 is the SE connectivity table,
    # and records 3..2+nse contain the boundary grid IDs for each SE.
    dnids: dict[int, np.ndarray] = {}
    for rec_bytes in records[2 : 2 + nse]:
        rec = np.frombuffer(rec_bytes, dtype=op2.idtype8)
        seid = int(rec[0])
        if seid == 0:
            continue
        ngrids = int(rec[2])
        dnids[seid] = rec[8 : 8 + ngrids].copy()

    op2.op2_results.se.summary = se_summary
    op2.op2_results.se.downstream_boundary_grids.update(dnids)


def read_dnids(op2_reader: OP2Reader) -> None:
    """
    Read the ``DNIDS`` matrix (alternative to ``EMAP`` for NX Nastran 2021+).

    The matrix is a 1D vector:
    ``[nsupers, seid1, ng1, grid1..gridN, seid2, ng2, ...]``.
    Stores the matrix in ``op2.matrices['DNIDS']`` and unpacks per-SE boundary
    grid IDs into ``op2.op2_results.dnids``.
    """
    op2: OP2 = op2_reader.op2
    read_matrix_mat(op2_reader)
    if op2.read_mode != 1 or 'DNIDS' not in op2.matrices:
        return

    raw = op2.matrices['DNIDS'].data
    if hasattr(raw, 'toarray'):
        raw = raw.toarray()
    values = np.asarray(raw, dtype=np.int64).ravel()

    idx = 1  # values[0] is nsupers
    while idx + 1 < len(values):
        seid = int(values[idx])
        ngrids = int(values[idx + 1])
        op2.op2_results.se.downstream_boundary_grids[seid] = values[
            idx + 2 : idx + 2 + ngrids
        ].copy()
        idx += 2 + ngrids


def read_uset(op2_reader: OP2Reader) -> None:
    """
    Read a ``USET`` or ``USETTAB`` DOF-set bitmask table.

    Clears bit 2 for S-set DOFs (matching Nastran USET conventions), stores
    the latest array in ``op2.op2_results.uset``, and appends each occurrence
    to ``op2.op2_results.uset_list`` for multi-superelement OP2 files.
    """
    op2: OP2 = op2_reader.op2
    _, _, records = _read_table_records(op2_reader)
    if op2.read_mode != 1 or not records:
        return

    uint_dtype = op2_reader._uendian + ('u4' if op2_reader.size == 4 else 'u8')
    uset = np.frombuffer(records[0], dtype=uint_dtype).copy()
    is_s_set = (uset & _USET_S_SET_MASK) != 0
    if np.any(is_s_set):
        uset[is_s_set] &= ~np.array(_USET_BIT2, dtype=uset.dtype)

    op2.op2_results.se.uset = uset
    op2.op2_results.se.uset_list.append(uset)


def read_maps(op2_reader: OP2Reader) -> None:
    """
    Read a ``MAPS`` upstream-to-downstream A-set mapping matrix.

    Stores the matrix in ``op2.matrices['MAPS']`` and appends each occurrence
    to ``op2.op2_results.maps_list`` so multi-superelement files preserve all
    occurrences.
    """
    op2: OP2 = op2_reader.op2
    read_matrix_mat(op2_reader)
    if op2.read_mode == 1 and 'MAPS' in op2.matrices:
        op2.op2_results.se.aset_maps.append(op2.matrices['MAPS'])


def read_xycdbdrs(op2_reader: OP2Reader) -> None:
    """
    Read the ``XYCDBDRS`` data recovery request table written by DRM1/DRM2 DMAPs.

    Stores ``op2.op2_results.drm_tables['XYCDBDRS']`` with:
      - ``'dr'``  : 1D int array of requests in original XYPEAK order
      - ``'drs'`` : ``(n_items, 6)`` int array of sorted requests
        ``[subcase, request_type, id, component, xy_type, dest_code]``
    """
    op2: OP2 = op2_reader.op2
    _, _, records = _read_table_records(op2_reader)
    if op2.read_mode != 1 or len(records) < 2:
        return

    dr = np.frombuffer(records[0], dtype=op2.idtype8).copy()
    drs = np.frombuffer(records[1], dtype=op2.idtype8).reshape(-1, 6).copy()
    op2.op2_results.se.drm_tables['XYCDBDRS'] = {
        'dr': dr,
        'drs': drs,
    }


def parse_dr_directory_record(record_bytes: bytes, endian: str) -> dict | None:
    """
    Parse a 32-bit or 64-bit data recovery directory record (record 2 of ``T*`` / ``TO*``).

    Returns ``None`` if ``record_bytes`` does not start with a recognized
    ``TYPE  IDCOMP ROW`` header.
    """
    prefix = record_bytes[:40]
    if prefix == DR_HEADER_32BIT:
        offset = 40
        int_dtype = np.dtype(endian + 'i4')
    elif prefix == DR_HEADER_64BIT:
        offset = 80
        int_dtype = np.dtype(endian + 'i8')
    else:
        return None

    rows5 = np.frombuffer(record_bytes[offset:], dtype=int_dtype).reshape(-1, 5)
    # Columns: [element_type, id, num_dofs, start_row, 0]
    directory = rows5[:, :4].copy()

    # Expand to [id, dof, element_type] for every recovery row
    expanded_rows = [
        (int(entity_id), dof, int(etype))
        for etype, entity_id, ndof in rows5[:, :3]
        for dof in range(1, int(ndof) + 1)
    ]
    dof_table = (
        np.array(expanded_rows, dtype=np.int64)
        if expanded_rows
        else np.empty((0, 3), dtype=np.int64)
    )
    return {
        'header': prefix,
        'directory': directory,
        'dof_table': dof_table,
    }


def read_data_recovery_table(op2_reader: OP2Reader) -> None:
    """
    Read a 32-bit or 64-bit Nastran data recovery directory table (``TUGD``,
    ``TEFD``, ``TOUGS1``, ``TOUGD1``, ``TOQGS1``, ``TOQGD1``, ``TOEFS1``,
    ``TOEFD1``, ``TOESS1``, ``TOESD1``, DRM2 ``TOUGV1``, etc.).

    Stores the parsed dictionary (``header``, ``directory``, ``dof_table``,
    ``trailer``) in ``op2.op2_results.superelement_tables[name]`` and, for
    ``TO*`` tables, also in ``op2.op2_results.drm_tables[name]``.
    """
    op2: OP2 = op2_reader.op2
    table_name, trailer, records = _read_table_records(op2_reader)
    if op2.read_mode != 1:
        return

    table_name_str = table_name.decode(op2_reader._encoding)
    parsed = None
    if len(records) >= 2:
        parsed = parse_dr_directory_record(records[1], op2_reader._uendian)

    if parsed is None:
        parsed = {
            'trailer': trailer.copy(),
            'raw_records': records,
        }
    else:
        parsed['trailer'] = trailer.copy()

    op2.op2_results.se.tables[table_name_str] = parsed
    if table_name_str.startswith('TO'):
        op2.op2_results.se.drm_tables[table_name_str] = parsed


def is_drm_directory_table_at_cursor(op2_reader: OP2Reader) -> bool:
    """
    Peek ahead from the start of a table to check whether record 2 starts
    with a ``TYPE  IDCOMP ROW`` data-recovery directory header.

    Always rewinds the stream to the original position before returning.
    """
    op2: OP2 = op2_reader.op2
    saved_pos = op2.f.tell()
    saved_n = op2.n
    saved_table_name = op2.table_name
    try:
        op2_reader._read_table_name(rewind=False)
        op2_reader.read_markers([-1])
        op2_reader._skip_record()  # trailer
        op2_reader.read_3_markers([-2, 1, 0])
        op2_reader._skip_record()  # repeated name
        op2_reader.read_3_markers([-3, 1, 0])
        if op2_reader.get_marker1(rewind=True) == 0:
            return False
        op2_reader._skip_record()  # record 1
        op2_reader.read_3_markers([-4, 1, 0])
        if op2_reader.get_marker1(rewind=True) == 0:
            return False
        rec2 = op2_reader._read_record()
        return rec2[:40] in (DR_HEADER_32BIT, DR_HEADER_64BIT)
    except Exception:
        return False
    finally:
        op2.f.seek(saved_pos)
        op2.n = saved_n
        op2.table_name = saved_table_name


def read_tougv1_or_drm(op2_reader: OP2Reader) -> None:
    """
    Dispatch ``TOUGV1`` to either the DRM2 directory reader (when record 2 has
    a ``TYPE  IDCOMP ROW`` header) or the standard OUG temperature reader.
    """
    if is_drm_directory_table_at_cursor(op2_reader):
        read_data_recovery_table(op2_reader)
    else:
        op2_reader.read_results_table()
