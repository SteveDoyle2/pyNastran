"""
Writes NX Nastran TRMBU (undeformed material-to-basic axis-angle) and
TRMBD (deformed material-to-basic axis-angle) OP2 tables.

Supports both 32-bit (``size=4``) and 64-bit (``size=8``) OP2 formats.
"""
from __future__ import annotations
from typing import BinaryIO, TextIO, TYPE_CHECKING

import numpy as np

from pyNastran.op2.op2_interface.read_trmbu_trmbd import (
    TRMBU_STR_TO_ELEMENT_TYPE,
    TRMBD_STR_TO_ELEMENT_TYPE,
)
from pyNastran.op2.op2_interface.write_utils import struct_size
from pyNastran.op2.writer.trim_writer import _write_trim_table, _str_bytes

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.result_objects.op2_results import TRMBU, TRMBD


def _text(value: str | bytes) -> str:
    if isinstance(value, bytes):
        return value.decode('latin1')
    return str(value)


def _pack_ident_record(
    approach_code: int,
    tcode: int,
    element_type: int,
    isubcase: int,
    time_step: float,
    numwde: int,
    title: str,
    subtitle: str,
    label: str,
    size: int = 4,
) -> bytes:
    """Packs the 146-word IDENT record (Table 3) for TRMBU/TRMBD."""
    struct3 = struct_size(b'<4i f 5i 160s 128s 128s 128s', size)
    blank = b'\x00' * 160
    rec = struct3.pack(
        int(approach_code),
        int(tcode),
        int(element_type),
        int(isubcase),
        float(time_step),
        0, 0, 0, 0,
        int(numwde),
        blank,
        _str_bytes(title, 128),
        _str_bytes(subtitle, 128),
        _str_bytes(label, 128),
    )
    assert len(rec) == 146 * size, len(rec)
    return rec


def write_trmbu(
    op2_file: BinaryIO,
    fop2_ascii: TextIO,
    trmbus: dict[int, TRMBU],
    size: int = 4,
) -> int:
    """
    Writes the ``TRMBU`` table for all subcases in ``op2.op2_results.trmbu``.

    Returns the number of IDENT/DATA block pairs written.
    """
    if not trmbus:
        return 0

    idtype, fdtype = ('<i4', '<f4') if size == 4 else ('<i8', '<f8')
    blocks: list[tuple[bytes, bytes]] = []

    for isubcase, trmbu in sorted(trmbus.items()):
        device_code = int(getattr(trmbu, 'device_code', 0))
        analysis_code = int(getattr(trmbu, 'analysis_code', 6))
        approach_code = analysis_code * 10 + device_code
        tcode = int(getattr(trmbu, 'table_code', 91))
        title = _text(getattr(trmbu, 'title', ''))
        subtitle = _text(getattr(trmbu, 'subtitle', ''))
        label = _text(getattr(trmbu, 'label', ''))

        times = np.asarray(trmbu.time, dtype=np.float64)
        for itime, time_step in enumerate(times.tolist()):
            for element, arr in trmbu.eulers.items():
                if element not in TRMBU_STR_TO_ELEMENT_TYPE:
                    raise NotImplementedError(f'TRMBU writer does not support element {element!r}')
                element_type = TRMBU_STR_TO_ELEMENT_TYPE[element]
                step_arr = np.asarray(arr[itime], dtype=np.float64)
                nelems = step_arr.shape[0]
                if nelems == 0:
                    continue

                table3 = _pack_ident_record(
                    approach_code, tcode, element_type, isubcase, time_step,
                    4, title, subtitle, label, size=size,
                )
                table4 = np.zeros((nelems, 4), dtype=idtype)
                table4f = table4.view(fdtype)
                eids = np.rint(step_arr[:, 0]).astype(idtype)
                table4[:, 0] = eids * 10 + device_code
                table4f[:, 1:4] = step_arr[:, 1:4].astype(fdtype)
                blocks.append((table3, table4.tobytes()))

    if not blocks:
        return 0
    return _write_trim_table(op2_file, fop2_ascii, b'TRMBU   ', 101, blocks, size=size)


def write_trmbd(
    op2_file: BinaryIO,
    fop2_ascii: TextIO,
    trmbds: dict[int, TRMBD],
    size: int = 4,
) -> int:
    """
    Writes the ``TRMBD`` table for all subcases in ``op2.op2_results.trmbd``.

    Returns the number of IDENT/DATA block pairs written.
    """
    if not trmbds:
        return 0

    idtype, fdtype = ('<i4', '<f4') if size == 4 else ('<i8', '<f8')
    blocks: list[tuple[bytes, bytes]] = []

    for isubcase, trmbd in sorted(trmbds.items()):
        device_code = int(getattr(trmbd, 'device_code', 0))
        analysis_code = int(getattr(trmbd, 'analysis_code', 6))
        approach_code = analysis_code * 10 + device_code
        tcode = int(getattr(trmbd, 'table_code', 90))
        title = _text(getattr(trmbd, 'title', ''))
        subtitle = _text(getattr(trmbd, 'subtitle', ''))
        label = _text(getattr(trmbd, 'label', ''))

        times = np.asarray(trmbd.time, dtype=np.float64)
        for itime, time_step in enumerate(times.tolist()):
            for element, nodes in trmbd.nodes.items():
                if element not in TRMBD_STR_TO_ELEMENT_TYPE:
                    raise NotImplementedError(f'TRMBD writer does not support element {element!r}')
                element_type, nnodes = TRMBD_STR_TO_ELEMENT_TYPE[element]
                nelems = nodes.shape[0]
                if nelems == 0:
                    continue
                assert nodes.shape[1] == nnodes + 1, (
                    f'{element}: expected {nnodes + 1} node columns (eid + {nnodes} grids), '
                    f'got {nodes.shape[1]}'
                )

                numwde = 1 + 4 * nnodes
                table3 = _pack_ident_record(
                    approach_code, tcode, element_type, isubcase, time_step,
                    numwde, title, subtitle, label, size=size,
                )
                table4 = np.zeros((nelems, numwde), dtype=idtype)
                table4f = table4.view(fdtype)
                table4[:, 0] = nodes[:, 0].astype(idtype) * 10 + device_code

                ex = np.asarray(trmbd.eulersx[element][itime], dtype=fdtype)
                ey = np.asarray(trmbd.eulersy[element][itime], dtype=fdtype)
                ez = np.asarray(trmbd.eulersz[element][itime], dtype=fdtype)
                index = np.arange(1, numwde, 4)
                table4[:, index] = nodes[:, 1:].astype(idtype)
                table4f[:, index + 1] = ex
                table4f[:, index + 2] = ey
                table4f[:, index + 3] = ez
                blocks.append((table3, table4.tobytes()))

    if not blocks:
        return 0
    return _write_trim_table(op2_file, fop2_ascii, b'TRMBD   ', 101, blocks, size=size)
