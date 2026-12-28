"""
Content-based fallback dispatch for unregistered OP2 data blocks.

This module complements (and does NOT replace) pyNastran's explicit
``MATRIX_TABLES``, ``RESULT_TABLES``, ``GEOM_TABLES``, and ``mapped_tables``
registries. When an OP2 file contains an unregistered data block (e.g., from a
custom DMAP alter or a renamed table), :func:`dispatch_unregistered_block`
peeks at the block's binary record type and headers to route it safely:

  1. ``dbtype > 0`` -> matrix (routed to :func:`read_matrix`)
  2. ``dbtype == 0`` with record-2 ``TYPE  IDCOMP ROW`` header -> data recovery
     directory table (routed to :func:`read_data_recovery_table`)
  3. ``dbtype == 0`` with a 146-word OFP IDENT record -> standard OFP result
     table dispatched by ``table_code = tcode % 1000``

Every content-based dispatch logs a warning so unknown table names remain
visible to developers and users.
"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING

import numpy as np
from pyNastran.op2.op2_interface.read_matrix import read_matrix
from pyNastran.op2.op2_interface.read_superelement_tables import (
    DR_HEADER_32BIT,
    DR_HEADER_64BIT,
    read_data_recovery_table,
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.op2_interface.op2_reader import OP2Reader


# Standard Nastran OFP IDENT record length in words
_OFP_IDENT_NWORDS = 146


def _peek_block_signature(
    op2_reader: OP2Reader,
) -> tuple[Optional[int], bytes, bytes]:
    """
    Peek at the OP2 block at the current stream position and return
    ``(dbtype, rec1_bytes, rec2_bytes)``, always rewinding the stream.

    ``dbtype`` is ``0`` for a table, ``> 0`` for a matrix, or ``None`` if
    the header could not be parsed.
    """
    op2: OP2 = op2_reader.op2
    saved_pos = op2.f.tell()
    saved_n = op2.n
    saved_table_name = op2.table_name

    dbtype: Optional[int] = None
    rec1 = b''
    rec2 = b''
    try:
        op2_reader._read_table_name(rewind=False)
        op2_reader.read_markers([-1])
        op2_reader._skip_record()  # trailer
        op2_reader.read_3_markers([-2, 1, 0])
        op2_reader._skip_record()  # repeated name

        # Markers [-3, 1, dbtype]: dbtype == 0 for table, >0 for matrix
        markers = op2_reader.get_nmarkers(3, rewind=False)
        if len(markers) == 3 and markers[0] == -3 and markers[1] == 1:
            dbtype = markers[2]
            if dbtype == 0 and op2_reader.get_marker1(rewind=True) != 0:
                rec1 = op2_reader._read_record()
                next_markers = op2_reader.get_nmarkers(3, rewind=False)
                if (
                    len(next_markers) == 3
                    and next_markers[0] == -4
                    and op2_reader.get_marker1(rewind=True) != 0
                ):
                    rec2 = op2_reader._read_record()
    except Exception:
        dbtype = None
    finally:
        op2.f.seek(saved_pos)
        op2.n = saved_n
        op2.table_name = saved_table_name

    return dbtype, rec1, rec2


def _get_ofp_reader_pair(op2: OP2, table_code: int):
    """Map a Nastran OFP ``table_code`` (``TCODE % 1000``) to ``(read3, read4)``."""
    readers = op2._op2_readers
    if table_code in (1, 7, 10, 11, 14, 15, 16, 17):
        return (
            readers.reader_oug._read_oug1_3,
            readers.reader_oug._read_oug_4,
            'content-dispatched OUG table',
        )
    if table_code == 2:
        return (
            readers.reader_opg._read_opg1_3,
            readers.reader_opg._read_opg1_4,
            'content-dispatched OPG table',
        )
    if table_code in (3, 39):
        return (
            readers.reader_oqg._read_oqg1_3,
            readers.reader_oqg._read_oqg_4,
            'content-dispatched OQG table',
        )
    if table_code == 4:
        return (
            readers.reader_oef._read_oef1_3,
            readers.reader_oef._read_oef1_4,
            'content-dispatched OEF table',
        )
    if table_code == 5:
        return (
            readers.reader_oes._read_oes1_3,
            readers.reader_oes._read_oes1_4,
            'content-dispatched OES table',
        )
    if table_code == 19:
        return (
            readers.reader_ogpf._read_ogpf1_3,
            readers.reader_ogpf._read_ogpf1_4,
            'content-dispatched OGPFB table',
        )
    return None


def dispatch_unregistered_block(
    op2_reader: OP2Reader,
    table_name: bytes,
    allow_matrices: bool = True,
) -> bool:
    """
    Attempt to dispatch an unregistered OP2 block by inspecting its binary header.

    Returns ``True`` if the block was recognized and read, or ``False`` if it
    could not be identified (leaving the stream rewound at the block start).
    """
    op2: OP2 = op2_reader.op2
    dbtype, rec1, rec2 = _peek_block_signature(op2_reader)
    if dbtype is None:
        return False

    # 1. Matrix block (dbtype > 0)
    if dbtype > 0:
        if not allow_matrices:
            return False
        op2.log.warning(
            f'Unregistered matrix {table_name!r} detected from OP2 header; '
            'reading via read_matrix'
        )
        read_matrix(op2_reader, table_name)
        return True

    # 2. Data recovery directory table (T* / TO*)
    if len(rec2) >= 40 and rec2[:40] in (DR_HEADER_32BIT, DR_HEADER_64BIT):
        op2.log.warning(
            f'Unregistered data-recovery table {table_name!r} detected by header; '
            'reading via read_data_recovery_table'
        )
        read_data_recovery_table(op2_reader)
        return True

    # 3. Standard OFP result table (146-word IDENT record, SORT1)
    if len(rec1) == _OFP_IDENT_NWORDS * op2_reader.size:
        ident = np.frombuffer(rec1, dtype=op2.idtype8)
        tcode = int(ident[1])
        sort_bits_code = tcode // 1000
        table_code = tcode % 1000
        # Only auto-dispatch SORT1 (tcode // 1000 in (0, 1, 4): Real, Complex, Random)
        if sort_bits_code in (0, 1, 4):
            reader_entry = _get_ofp_reader_pair(op2, table_code)
            if reader_entry is not None:
                op2.log.warning(
                    f'Unregistered OFP table {table_name!r} '
                    f'(table_code={table_code}) dispatched by header'
                )
                op2.table_mapper[table_name] = list(reader_entry)
                op2_reader.read_results_table()
                return True

    return False
