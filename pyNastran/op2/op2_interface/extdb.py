"""
Record readers for the EXTDB tables of an ``EXTSEOUT(...,DMIGOP2=unit)`` OP2.

See ``read_extdb.read_extdb`` for the table layout.
"""
from __future__ import annotations
from struct import Struct
from typing import TYPE_CHECKING

import numpy as np
from pyNastran.bdf.bdf_interface.assign_type import nastran_str_to_float
from pyNastran.op2.op2_interface.utils import mapfmt, reshape_bytes_block
from pyNastran.op2.op2_interface.utils_matpool import (
    read_matpool_dmig_4, read_matpool_dmig_8)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.op2_interface.op2_reader import OP2Reader
    from pyNastran.op2.op2 import OP2


def read_extdb_dmig(op2_reader: OP2Reader, xsop2dir_name: str,
                    data: bytes) -> None:
    """
    Reads a DMIG record (MATK, MATM, MATV, ...) into op2.matrices

    Parameters
    ----------
    op2_reader : OP2Reader
        the reader
    xsop2dir_name : str
        the matrix name from XSOP2DIR (e.g., MATK)
    data : bytes
        the record, starting with the DMIG code (114, 1, 120)

    Notes
    -----
    This is the MATPOOL DMIG record, but the DMIG name in it is EXTDB, so
    the matrix is renamed with the XSOP2DIR name.  The matrix is labeled
    with the boundary (grid, component) pairs and the q-set SPOINTs, like
    the KAAX/MAAX/VAX DMIGs that EXTSEOUT(DMIGPCH) punches.

    """
    op2: OP2 = op2_reader.op2
    names_before = set(op2.matrices)
    if op2_reader.size == 4:
        read_matpool_dmig_4(op2, data, 'EXTDB', debug=False)
    else:
        read_matpool_dmig_8(op2, data, 'EXTDB', debug=False)
    new_names = [name for name in op2.matrices if name not in names_before]
    assert len(new_names) == 1, f'xsop2dir_name={xsop2dir_name!r} new_names={new_names}'
    matrix = op2.matrices.pop(new_names[0])
    matrix.name = xsop2dir_name
    op2.matrices[xsop2dir_name] = matrix


def read_extdb_geomx(op2_reader: OP2Reader, data: bytes,
                     endian: bytes, function_map) -> None:
    """this is literally a GEOMx table, but embedded in a EXTRN table"""
    size = op2_reader.size

    struct3i = Struct(mapfmt(endian + b'3i', size))

    factor = op2_reader.factor
    n = 12 * factor
    code = struct3i.unpack(data[:n])
    if code in function_map:
        name, func = function_map[code]
        op2_reader.log.debug(f'code = {code} -> {name}')
        func(data, n)
    else:
        op2_reader.log.error(f'code = {code}')
        raise RuntimeError(code)
    return


def read_extdb_phip(op2_reader: OP2Reader, xsop2dir_name: str,
                    marker: int, data: bytes) -> None:
    """
    Reads the records of an OTM row table (TUG1, TES1, TEF1, ...) into a DTI

    The DTI matches the one that EXTSEOUT(DMIGPCH/MATOP4) punches, so
    ``op2.dti['TUG1']`` == the .pch ``DTI,TUG1``.

    Parameters
    ----------
    op2_reader : OP2Reader
        the reader
    xsop2dir_name : str
        the table name from XSOP2DIR (e.g., TUG1)
    marker : int
        the record marker; record = -marker - 2
        -3 : (i, 0.0) pairs for each column           -> DTI record 1
        -4 : 'TYPE ID COMP ROW' header + 5 ints/row   -> DTI record 2
             (type, id, ncomp, first OTM row, 0); type 1=GRID, 2=SPOINT
             or the element type
        -5 : 32-character rows (etype, eid, z1, z2)   -> DTI record 3
             (TES1/TEE1 fiber distances)
    data : bytes
        the record

    """
    op2: OP2 = op2_reader.op2
    if not op2.make_geom:
        # DTIs are BDF cards; a plain OP2 (read_op2) can't store them
        return
    size = op2_reader.size
    factor = op2_reader.factor
    irecord = -marker - 2
    blank6 = [None] * 6
    if marker == -3:
        # DTI TUG1 1 1 0.0 2 0.0 ... 28 0.0 ENDREC
        ints = np.frombuffer(data, dtype=op2.idtype8)
        floats = np.frombuffer(data, dtype=op2.fdtype8)
        values = ints.tolist()
        values[1::2] = floats[1::2].tolist()
        fields = values + ['ENDREC']
    elif marker == -4:
        # header = 'TYPE  IDCOMP ROW    TYPE  IDCOMP ROW    '
        header_bytes = data[:40 * factor]
        if size == 8:
            header_bytes = reshape_bytes_block(header_bytes)
        header = header_bytes.decode('latin1')
        # 4-character words ('  ID', 'COMP'), not whitespace separated
        words = [header[i:i+4].strip() for i in range(0, len(header), 4)]
        words = [word for word in words if word]

        ints = np.frombuffer(data[40 * factor:], dtype=op2.idtype8)
        ints2 = ints.reshape(len(ints) // 5, 5)
        assert np.abs(ints2[:, 4]).sum() == 0, ints2
        fields = blank6 + words + ints2[:, :4].ravel().tolist() + ['ENDREC']
    elif marker == -5:
        # '33      1       -2.500002.500000' per element
        if size == 8:
            data = reshape_bytes_block(data)
        nrows = len(data) // 32
        fields = blank6[:]
        for irow in range(nrows):
            row = data[irow*32:(irow+1)*32].decode('latin1')
            etype, eid, z1, z2 = (row[i:i+8] for i in range(0, 32, 8))
            # the .pch writes one element per 8-field line
            fields.extend([int(etype), int(eid),
                           nastran_str_to_float(z1.strip()),
                           nastran_str_to_float(z2.strip()),
                           None, None, None, None])
        fields.append('ENDREC')
    else:
        op2.log.warning(f'EXTDB {xsop2dir_name}: skipping record {marker}')
        return
    op2.add_dti(xsop2dir_name, {irecord: fields})
