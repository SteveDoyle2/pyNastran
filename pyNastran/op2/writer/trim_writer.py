"""
writes the static aeroelastic (SOL 144) result tables:
 - OAEROP   : aero box pressures      (op2_results.trim.aero_pressure)
 - OAEROF   : aero box forces         (op2_results.trim.aero_force)
 - OAEROTV  : trim variables          (op2_results.trim.variables)
 - OAERCSHM : control surface position & hinge moment
              (op2_results.trim.control_surface_position_hinge_moment)
 - OAEROSCD : stability & control derivatives (op2_results.trim.derivatives)
 - OAEROHMD : hinge moment derivatives (op2_results.trim.hinge_moment_derivatives)

The layout matches NX 2412 (verified byte-for-byte against
models/bwb/bwb_saero_trim.op2, except the
title/subtitle/label text, which pyNastran normalizes on read)::

  [2] name [-1] [7] (header_code,1,0,0,0,0,0) [-2,1,0] [2] name
  per subcase (itable = -3, -5, ...):
    [itable,1,0] [146] table 3 (584 bytes)
    [itable-1,1,0] [nwords] table 4
  [itable,1,0] [0]

Each [n] is a 1-word record; the word count precedes every data record.
64-bit (size=8, NX PARAM,OP2FMT,64): the same records with 8-byte words
(int64/float64; each 4 characters are padded with 4 spaces).
Table 3 words (1-based):
  1 acode=12 (statics), 2 tcode, 3 0, 4 subcase, 5 0, 6 mach, 7 q,
  8-9 configuration ('AEROSG2D'), 10 numwide, 11-50 table-specific
  (zero padded), 51-146 title, subtitle, label (128s each)
"""
from __future__ import annotations
from struct import pack
from typing import BinaryIO, TextIO, TYPE_CHECKING

import numpy as np

from pyNastran.op2.op2_interface.write_utils import interlace_bytes, struct_size

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.f06.f06_tables.trim import (
        AeroPressure, AeroForce, TrimVariables, TrimDerivatives,
        ControlSurfacePositionHingeMoment, HingeMomentDerivatives)
    from pyNastran.op2.result_objects.op2_results import Trim

TABLE3_HEAD_FMT = b'<5i 2f 8s i'  # words 1-10
TRIM_TYPE_INT = {
    'Intercept': 0,
    'Rigid body': 1,
    'Control surface': 2,
    'General control': 3,
}
TRIM_STATUS_INT = {
    'Free': 1,
    'Fixed': 3,
    'Scheduled': 4,
    'Linked': 5,
}


def _write_record(op2_file: BinaryIO, payload: bytes) -> None:
    """writes a Fortran unformatted record: [nbytes, payload, nbytes]"""
    nbytes = len(payload)
    op2_file.write(pack('<i', nbytes) + payload + pack('<i', nbytes))


def _write_int_records(op2_file: BinaryIO, values: list[int], size: int=4) -> None:
    """writes each value as its own 1-word record (an OP2 marker)"""
    fmt = '<i' if size == 4 else '<q'
    for value in values:
        _write_record(op2_file, pack(fmt, value))


def _word_bytes(value: bytes, size: int) -> bytes:
    """32-bit characters -> size=8 interlaced characters ('ABCD' -> 'ABCD    ')"""
    return value if size == 4 else interlace_bytes(value)


def _table4_dtype(fields: list[tuple], size: int) -> np.dtype:
    """
    Maps a 32-bit table 4 record dtype to the size=4/8 dtype
    (<i4 -> <i8, <f4 -> <f8, SN -> S2N); strings must be set with _word_bytes
    """
    if size == 4:
        return np.dtype(fields)
    assert size == 8, size
    fields8 = []
    for field in fields:
        name, dtype = field[:2]
        dtype8 = {'<i4': '<i8', '<f4': '<f8'}.get(dtype)
        if dtype8 is None:
            assert dtype[0] == 'S', dtype
            dtype8 = f'S{2 * int(dtype[1:])}'
        fields8.append((name, dtype8) + tuple(field[2:]))
    return np.dtype(fields8)


def _str_bytes(value: str, nbytes: int) -> bytes:
    """left-justifies a string into nbytes of latin1"""
    return value.encode('latin1')[:nbytes].ljust(nbytes)


def _name_bytes(name: str) -> bytes:
    """8-character trim variable name; pyNastran renames INTERCPT on read"""
    if name == 'INTERCEPT':
        name = 'INTERCPT'
    return _str_bytes(name, 8)


def _table3(tcode: int, obj, numwide: int, words11: tuple[bytes, list],
            size: int=4) -> bytes:
    """
    Builds the 146-word table 3 header

    Parameters
    ----------
    tcode : int
        the table code (101-106)
    obj : AeroPressure, AeroForce, ...
        has subcase, mach, q, configuration, title, subtitle, label
    numwide : int
        words per entry in table 4
    words11 : (fmt, values)
        the 32-bit format and values of the table-specific words starting
        at word 11; zero padded to word 50
    size : int
        4/8 for a 32/64-bit OP2
    """
    head = struct_size(TABLE3_HEAD_FMT, size).pack(
        12, tcode, 0, obj.subcase, 0, obj.mach, obj.q,
        _str_bytes(obj.configuration, 8), numwide)
    fmt11, values11 = words11
    nbytes_middle = 40 * size
    words11_bytes = struct_size(fmt11, size).pack(*values11)
    assert len(words11_bytes) <= nbytes_middle, len(words11_bytes)
    middle = words11_bytes.ljust(nbytes_middle, b'\x00')
    titles = struct_size(b'<128s 128s 128s', size).pack(
        _str_bytes(obj.title, 128), _str_bytes(obj.subtitle, 128),
        _str_bytes(obj.label, 128))
    table3 = head + middle + titles
    assert len(table3) == 146 * size, len(table3)
    return table3


def _sym_refs(obj, cref: float, bref: float, sref: float) -> tuple[bytes, list]:
    """words 11-15 for OAEROP/F/TV/CSHM: symxy, symxz, (chord, span, area)"""
    return b'<2i 3f', [obj.symxy, obj.symxz, cref, bref, sref]


def _write_trim_table(op2_file: BinaryIO, fop2_ascii: TextIO,
                      table_name: bytes, header_code: int,
                      blocks: list[tuple[bytes, bytes]], size: int=4,
                      subtable_name: bytes | None=None) -> int:
    """
    Writes one aero trim table

    Parameters
    ----------
    table_name : bytes
        8 characters (e.g., b'OAEROP  ')
    header_code : int
        word 1 of the 7-word header record (101 or 102 in NX)
    blocks : list[(table3, table4)]
        the packed table 3/4 records for each subcase
    size : int
        4/8 for a 32/64-bit OP2
    subtable_name : bytes; default=None -> table_name
        8 characters of the second name record (e.g., b'OVGX    ' for OVG)

    Returns
    -------
    nblocks : int
        the number of table 3/4 pairs written
    """
    if len(blocks) == 0:
        return 0
    fop2_ascii.write(f'write {table_name.decode("latin1").rstrip()}\n')
    name_bytes = _word_bytes(table_name, size)
    _write_int_records(op2_file, [2], size)
    _write_record(op2_file, name_bytes)
    _write_int_records(op2_file, [-1, 7], size)
    _write_record(op2_file, struct_size(b'<7i', size).pack(header_code, 1, 0, 0, 0, 0, 0))
    _write_int_records(op2_file, [-2, 1, 0, 2], size)
    _write_record(op2_file, name_bytes if subtable_name is None else
                  _word_bytes(subtable_name, size))

    itable = -3
    for table3, table4 in blocks:
        assert len(table4) % size == 0, len(table4)
        _write_int_records(op2_file, [itable, 1, 0, len(table3) // size], size)
        _write_record(op2_file, table3)
        _write_int_records(op2_file, [itable - 1, 1, 0, len(table4) // size], size)
        _write_record(op2_file, table4)
        itable -= 2
    _write_int_records(op2_file, [itable, 1, 0, 0], size)
    return len(blocks)


def write_oaerop(op2_file: BinaryIO, fop2_ascii: TextIO,
                 aero_pressures: dict[int, AeroPressure],
                 endian: bytes=b'<', size: int=4) -> int:
    """
    Writes the OAEROP (aero box pressure) table

    Parameters
    ----------
    aero_pressures : dict[key, AeroPressure]
        op2.op2_results.trim.aero_pressure
    endian : bytes
        only little endian is supported
    size : int
        4/8 for a 32/64-bit OP2

    Returns
    -------
    nsubcases : int
        the number of subcases written

    Notes
    -----
    tcode=101, numwide=4; table 4 per box: (box_id, label, cp, pressure)
    """
    assert endian == b'<', endian
    blocks = []
    for apress in aero_pressures.values():
        table3 = _table3(101, apress, 4,
                         _sym_refs(apress, apress.cref, apress.bref, apress.sref), size)
        table4 = np.zeros(len(apress.nodes), dtype=_table4_dtype([
            ('nid', '<i4'), ('label', 'S4'), ('cp', '<f4'), ('pressure', '<f4')], size))
        table4['nid'] = apress.nodes
        table4['label'] = [_word_bytes(_str_bytes(str(label), 4), size)
                           for label in apress.box_labels]
        table4['cp'] = apress.cp
        table4['pressure'] = apress.pressure
        blocks.append((table3, table4.tobytes()))
    return _write_trim_table(op2_file, fop2_ascii, b'OAEROP  ', 101, blocks, size)


def write_oaerof(op2_file: BinaryIO, fop2_ascii: TextIO,
                 aero_forces: dict[int, AeroForce],
                 endian: bytes=b'<', size: int=4) -> int:
    """
    Writes the OAEROF (aero box force) table

    Notes
    -----
    tcode=102, numwide=8; table 4 per box: (box_id, label, T1-T3, R1-R3)
    """
    assert endian == b'<', endian
    blocks = []
    for aforce in aero_forces.values():
        table3 = _table3(102, aforce, 8,
                         _sym_refs(aforce, aforce.cref, aforce.bref, aforce.sref), size)
        table4 = np.zeros(len(aforce.nodes), dtype=_table4_dtype([
            ('nid', '<i4'), ('label', 'S4'), ('force', '<f4', (6,))], size))
        table4['nid'] = aforce.nodes
        table4['label'] = [_word_bytes(_str_bytes(str(label), 4), size)
                           for label in aforce.force_label]
        table4['force'] = aforce.force
        blocks.append((table3, table4.tobytes()))
    return _write_trim_table(op2_file, fop2_ascii, b'OAEROF  ', 102, blocks, size)


def _trim_variable_codes(trim_vars: TrimVariables) -> tuple[np.ndarray, np.ndarray]:
    """gets the raw OAEROTV type/status codes (e.g., for an F06-built object)"""
    trim_type_int = trim_vars.trim_type_int
    trim_status_int = trim_vars.trim_status_int
    if trim_type_int is None:
        trim_type_int = np.array([TRIM_TYPE_INT[value] for value in trim_vars.trim_type])
    if trim_status_int is None:
        trim_status_int = np.array([TRIM_STATUS_INT[value.capitalize()]
                                    for value in trim_vars.trim_status])
    return trim_type_int, trim_status_int


def write_oaerotv(op2_file: BinaryIO, fop2_ascii: TextIO,
                  variables: dict[int, TrimVariables],
                  endian: bytes=b'<', size: int=4) -> int:
    """
    Writes the OAEROTV (trim variable) table

    Notes
    -----
    tcode=103, numwide=5; table 4 per variable: (name, type, status, value)
    """
    assert endian == b'<', endian
    blocks = []
    for trim_vars in variables.values():
        table3 = _table3(103, trim_vars, 5,
                         _sym_refs(trim_vars, trim_vars.cref, trim_vars.bref, trim_vars.sref),
                         size)
        trim_type_int, trim_status_int = _trim_variable_codes(trim_vars)
        table4 = np.zeros(len(trim_vars.names), dtype=_table4_dtype([
            ('name', 'S8'), ('type', '<i4'), ('status', '<i4'), ('value', '<f4')], size))
        table4['name'] = [_word_bytes(_name_bytes(name), size) for name in trim_vars.names]
        table4['type'] = trim_type_int
        table4['status'] = trim_status_int
        table4['value'] = trim_vars.data
        blocks.append((table3, table4.tobytes()))
    return _write_trim_table(op2_file, fop2_ascii, b'OAEROTV ', 101, blocks, size)


def write_oaercshm(op2_file: BinaryIO, fop2_ascii: TextIO,
                   hinge_moments: dict[int, ControlSurfacePositionHingeMoment],
                   endian: bytes=b'<', size: int=4) -> int:
    """
    Writes the OAERCSHM (control surface position & hinge moment) table

    Notes
    -----
    tcode=104, numwide=8; table 4 per surface: (name, position,
    position lower/upper, hinge moment, hinge moment lower/upper)

    TODO: NX writes a subcase with no hinge moments as a table 3 and an
    empty table 4; the reader stores nothing for those, so they're not written.
    """
    assert endian == b'<', endian
    blocks = []
    for cshm in hinge_moments.values():
        table3 = _table3(104, cshm, 8,
                         _sym_refs(cshm, cshm.chord, cshm.span, cshm.sref), size)
        table4 = np.zeros(len(cshm.names), dtype=_table4_dtype([
            ('name', 'S8'), ('value', '<f4'), ('data', '<f4', (5,))], size))
        table4['name'] = [_word_bytes(_name_bytes(name), size) for name in cshm.names]
        table4['value'] = cshm.trim_values
        table4['data'] = cshm.data
        blocks.append((table3, table4.tobytes()))
    return _write_trim_table(op2_file, fop2_ascii, b'OAERCSHM', 102, blocks, size)


def write_oaeroscd(op2_file: BinaryIO, fop2_ascii: TextIO,
                   derivatives: dict[int, TrimDerivatives],
                   endian: bytes=b'<', size: int=4) -> int:
    """
    Writes the OAEROSCD (stability & control derivative) table

    Notes
    -----
    tcode=106, numwide=38; words 11-14 are symxy and the chord/span/area
    truncated to integers (the QRG says floats)
    table 4 per variable: (name, 6x6 derivatives)
    """
    assert endian == b'<', endian
    blocks = []
    for derivs in derivatives.values():
        words11 = (b'<4i', [derivs.symxy,
                            int(derivs.cref), int(derivs.bref), int(derivs.sref)])
        table3 = _table3(106, derivs, 38, words11, size)
        table4 = np.zeros(len(derivs.names), dtype=_table4_dtype([
            ('name', 'S8'), ('data', '<f4', (6, 6))], size))
        table4['name'] = [_word_bytes(_name_bytes(name), size) for name in derivs.names]
        table4['data'] = derivs.data
        blocks.append((table3, table4.tobytes()))
    return _write_trim_table(op2_file, fop2_ascii, b'OAEROSCD', 101, blocks, size)


def write_oaerohmd(op2_file: BinaryIO, fop2_ascii: TextIO,
                   hinge_moment_derivatives: dict[tuple, HingeMomentDerivatives],
                   endian: bytes=b'<', size: int=4) -> int:
    """
    Writes the OAEROHMD (hinge moment derivative) table

    Notes
    -----
    tcode=105, numwide=7; one table 3/4 pair per (subcase, control surface)
    words 11-16: symxy, AEROS REFC (int), control surface name (8s),
    CREFC flag, CREFS flag (0/1; NX: 1 if 1 <= CREFC < 2; see read_oaerohmd)
    table 4 per variable: (name, rigid, elastic restrained/unrestrained,
    inertial restrained/unrestrained)
    """
    assert endian == b'<', endian
    blocks = []
    for hmd in hinge_moment_derivatives.values():
        words11 = (b'<2i 8s 2i', [hmd.symxy, int(hmd.aeros_chord),
                                  _str_bytes(hmd.cs_name, 8), int(hmd.cref), int(hmd.sref)])
        table3 = _table3(105, hmd, 7, words11, size)
        table4 = np.zeros(len(hmd.names), dtype=_table4_dtype([
            ('name', 'S8'), ('data', '<f4', (5,))], size))
        table4['name'] = [_word_bytes(_name_bytes(name), size) for name in hmd.names]
        table4['data'] = hmd.data
        blocks.append((table3, table4.tobytes()))
    return _write_trim_table(op2_file, fop2_ascii, b'OAEROHMD', 102, blocks, size)


def write_trim_tables(op2_file: BinaryIO, fop2_ascii: TextIO,
                      trim: Trim, skips: set[str],
                      endian: bytes=b'<', size: int=4) -> tuple[int, list[str]]:
    """
    Writes the SOL 144 aero tables in NX order

    Parameters
    ----------
    trim : Trim
        op2.op2_results.trim
    skips : set[str]
        skip a table with 'aero_pressure', 'aero_force', 'trim_variables',
        'control_surface_position_hinge_moment', 'trim_derivatives',
        'hinge_moment_derivatives'
    size : int
        4/8 for a 32/64-bit OP2

    Returns
    -------
    ncases : int
        the number of table 3/4 pairs written
    table_names : list[str]
        the tables that were written
    """
    writers = [
        ('aero_pressure', 'OAEROP', write_oaerop, trim.aero_pressure),
        ('aero_force', 'OAEROF', write_oaerof, trim.aero_force),
        ('trim_variables', 'OAEROTV', write_oaerotv, trim.variables),
        ('control_surface_position_hinge_moment', 'OAERCSHM', write_oaercshm,
         trim.control_surface_position_hinge_moment),
        ('trim_derivatives', 'OAEROSCD', write_oaeroscd, trim.derivatives),
        ('hinge_moment_derivatives', 'OAEROHMD', write_oaerohmd,
         trim.hinge_moment_derivatives),
    ]
    ncases = 0
    table_names = []
    for skip_name, table_name, writer, results in writers:
        if skip_name in skips:
            continue
        nblocks = writer(op2_file, fop2_ascii, results, endian=endian, size=size)
        if nblocks:
            ncases += nblocks
            table_names.append(table_name)
    return ncases, table_names
