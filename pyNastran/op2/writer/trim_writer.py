"""writes the static aeroelastic (SOL 144) result tables"""
from __future__ import annotations
from struct import pack, Struct
from typing import BinaryIO, TextIO, TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.f06.f06_tables.trim import AeroPressure


def _write_record(op2_file: BinaryIO, payload: bytes) -> None:
    """writes a Fortran unformatted record: [nbytes, payload, nbytes]"""
    nbytes = len(payload)
    op2_file.write(pack('<i', nbytes) + payload + pack('<i', nbytes))


def _write_int_records(op2_file: BinaryIO, values: list[int]) -> None:
    """writes each value as its own 1-word record (an OP2 marker)"""
    for value in values:
        _write_record(op2_file, pack('<i', value))


def _str_bytes(value: str, nbytes: int) -> bytes:
    """left-justifies a string into nbytes of latin1"""
    return value.encode('latin1')[:nbytes].ljust(nbytes)


def write_oaerop(op2_file: BinaryIO, fop2_ascii: TextIO,
                 aero_pressures: dict[int, AeroPressure],
                 endian: bytes=b'<') -> int:
    """
    Writes the OAEROP (aero box pressure) table

    Parameters
    ----------
    aero_pressures : dict[key, AeroPressure]
        op2.op2_results.trim.aero_pressure
    endian : bytes
        only little endian is supported

    Returns
    -------
    nsubcases : int
        the number of subcases written

    Notes
    -----
    The layout matches NX 2412 (verified byte-for-byte against
    models/bwb/bwb_saero_trim.op2)::

      [2] 'OAEROP  ' [-1] [7] (101,1,0,0,0,0,0) [-2,1,0] [2] 'OAEROP  '
      per subcase (itable = -3, -5, ...):
        [itable,1,0] [146] table 3 (584 bytes)
        [itable-1,1,0] [4*nboxes] table 4 (box_id, label, cp, pressure)
      [itable,1,0] [0]

    Each [n] is a 1-word record; the word count precedes every data record.
    Table 3: acode=12 (statics, device 2), tcode=101, method=0, subcase,
    point_device=0, mach, q, configuration (8s), numwide=4, 0, coord,
    cref, bref, sref, 35 zeros, title, subtitle, label (128s each).
    """
    assert endian == b'<', endian
    if len(aero_pressures) == 0:
        return 0
    table_name = b'OAEROP  '
    fop2_ascii.write('write_oaerop\n')

    _write_int_records(op2_file, [2])
    _write_record(op2_file, table_name)
    _write_int_records(op2_file, [-1, 7])
    _write_record(op2_file, pack('<7i', 101, 1, 0, 0, 0, 0, 0))
    _write_int_records(op2_file, [-2, 1, 0, 2])
    _write_record(op2_file, table_name)

    struct_table3 = Struct('<5i f f 8s i i i 3f 35i 128s 128s 128s')
    itable = -3
    for unused_key, apress in aero_pressures.items():
        table3 = struct_table3.pack(
            12, 101, 0, apress.subcase, 0,
            apress.mach, apress.q, _str_bytes(apress.configuration, 8),
            4, 0, apress.coord,
            apress.cref, apress.bref, apress.sref,
            *([0] * 35),
            _str_bytes(apress.title, 128),
            _str_bytes(apress.subtitle, 128),
            _str_bytes(apress.label, 128))
        _write_int_records(op2_file, [itable, 1, 0, 146])
        _write_record(op2_file, table3)

        nboxes = len(apress.nodes)
        table4 = np.zeros(nboxes, dtype=[('nid', '<i4'), ('label', 'S4'),
                                         ('cp', '<f4'), ('pressure', '<f4')])
        table4['nid'] = apress.nodes
        table4['label'] = [_str_bytes(str(label), 4) for label in apress.box_labels]
        table4['cp'] = apress.cp
        table4['pressure'] = apress.pressure
        _write_int_records(op2_file, [itable - 1, 1, 0, 4 * nboxes])
        _write_record(op2_file, table4.tobytes())
        itable -= 2

    _write_int_records(op2_file, [itable, 1, 0, 0])
    return len(aero_pressures)
