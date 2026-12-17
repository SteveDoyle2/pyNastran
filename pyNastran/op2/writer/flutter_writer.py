"""
writes the SOL 145 flutter V-g/V-f table (NX OVG; op2_results.vg_vf_response)

The layout matches NX 2412 (verified against models/op2fmt64/flutter_pk.op2;
see ``read_ovg``)::

  [2] OVG [-1] [7] (101,1,0,0,0,0,0) [-2,1,0] [2] OVGX
  per mode and (mach, density ratio) point (itable = -3, -5, ...):
    [itable,1,0] [146] table 3 (584 bytes)
    [itable-1,1,0] [4*nvelocity] table 4: (velocity, is_complex, damping, freq) per velocity
  [itable,1,0] [0]

One OVG table per subcase (the reader stores one FlutterResponse per table).
64-bit (size=8, NX PARAM,OP2FMT,64): the same records with 8-byte words.
Table 3 words (1-based):
  1 acode=60, 2 tcode=2002, 3 method (1=K, 2=KE, 3=PK, 4=PKNL), 4 subcase,
  5 10*mode, 6 mach, 7 density ratio, 8 kfreq=0.0, 9 format code=1,
  10 numwide=4, 11 mode, 12-50 blank (spaces), 51-146 title, subtitle, label
"""
from __future__ import annotations
from typing import BinaryIO, TextIO, TYPE_CHECKING

import numpy as np

from pyNastran.op2.op2_interface.write_utils import struct_size
from pyNastran.op2.writer.trim_writer import _write_trim_table, _str_bytes

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.f06.flutter_response import FlutterResponse

METHOD_INT = {'K': 1, 'KE': 2, 'PK': 3, 'PKNL': 4}


def _text(value: str | bytes) -> str:
    """the op2 reader stores the subtitle as bytes"""
    if isinstance(value, bytes):
        value = value.decode('latin1')
    return value


def _ovg_blocks(resp: FlutterResponse, subcase_id: int,
                size: int=4) -> list[tuple[bytes, bytes]]:
    """
    Builds the OVG table 3/4 records of one subcase

    Parameters
    ----------
    resp : FlutterResponse
        the flutter result; uses ``results_in`` (the units that were read)
        with the density/mach/velocity/damping/freq columns
    subcase_id : int
        the subcase id
    size : int
        4/8 for a 32/64-bit OP2

    Returns
    -------
    blocks : list[(table3, table4)]
        one pair per mode and (mach, density ratio) point

    Notes
    -----
    The reader concatenates the points of a mode, so a new table 3 is
    started whenever the (mach, density ratio) of consecutive rows changes.
    The is_complex (eigenvector output) flag isn't stored; 0 is written.
    """
    if resp.method not in METHOD_INT:
        raise NotImplementedError(f'OVG method={resp.method!r}')
    if not hasattr(resp, 'idensity') or not hasattr(resp, 'imach'):
        # e.g., a PK FlutterResponse from an f06 (no density/mach columns)
        raise NotImplementedError(
            f'OVG writing requires the density/mach columns; method={resp.method!r}')
    method_int = METHOD_INT[resp.method]
    results = np.asarray(resp.results_in)
    title = _text(getattr(resp, 'title', ''))
    subtitle = _text(resp.subtitle)
    label = _text(resp.label)

    struct3 = struct_size(b'<5i 3f 3i 156s 128s 128s 128s', size)
    idtype, fdtype = ('<i4', '<f4') if size == 4 else ('<i8', '<f8')
    blank = b' ' * 156
    blocks = []
    for imode, mode in enumerate(resp.modes.tolist()):
        results_mode = results[imode]
        rho = results_mode[:, resp.idensity]
        mach = results_mode[:, resp.imach]
        # start of each run of a constant (mach, density ratio)
        is_new = np.ones(len(rho), dtype='bool')
        is_new[1:] = (rho[1:] != rho[:-1]) | (mach[1:] != mach[:-1])
        istarts = np.flatnonzero(is_new).tolist() + [len(rho)]
        for istart, iend in zip(istarts[:-1], istarts[1:]):
            table3 = struct3.pack(
                60, 2002, method_int, subcase_id, 10 * mode,
                mach[istart], rho[istart], 0.0, 1, 4, mode, blank,
                _str_bytes(title, 128), _str_bytes(subtitle, 128),
                _str_bytes(label, 128))
            assert len(table3) == 146 * size, len(table3)

            table4 = np.zeros((iend - istart, 4), dtype=idtype)
            table4f = table4.view(fdtype)
            table4f[:, 0] = results_mode[istart:iend, resp.ivelocity]
            table4f[:, 2] = results_mode[istart:iend, resp.idamping]
            table4f[:, 3] = results_mode[istart:iend, resp.ifreq]
            blocks.append((table3, table4.tobytes()))
    return blocks


def write_ovg(op2_file: BinaryIO, fop2_ascii: TextIO,
              vg_vf_response: dict[int, FlutterResponse],
              size: int=4) -> int:
    """
    Writes the OVG (flutter V-g/V-f) tables

    Parameters
    ----------
    vg_vf_response : dict[subcase_id, FlutterResponse]
        op2.op2_results.vg_vf_response
    size : int
        4/8 for a 32/64-bit OP2

    Returns
    -------
    nblocks : int
        the number of table 3/4 pairs written
    """
    nblocks = 0
    for subcase_id, resp in sorted(vg_vf_response.items()):
        blocks = _ovg_blocks(resp, subcase_id, size=size)
        nblocks += _write_trim_table(op2_file, fop2_ascii, b'OVG     ', 101, blocks,
                                     size=size, subtable_name=b'OVGX    ')
    return nblocks
