"""
Table names and sizes of an OP2 from its Fortran record markers, without
reading the data (a quick look at a large file before reading it).

Defines:
 - get_op2_table_sizes(op2_filename) -> (tables, size, endian)
"""
from __future__ import annotations
import os
import struct

from pyNastran.op2.op2_interface.op2_scalar import GEOM_TABLES, MATRIX_TABLES, RESULT_TABLES


def get_op2_table_sizes(op2_filename: str) -> tuple[list[dict], int, str]:
    """
    Table names and sizes from the Fortran record markers, without reading data.

    Parameters
    ----------
    op2_filename : str
        the binary OP2 (OUTPUT2) file

    Returns
    -------
    tables : list[dict]
        {'table', 'kind', 'nbytes'} in file order (a name can repeat)
    size : int
        4 (32-bit) or 8 (64-bit) words
    endian : str
        '<' or '>'

    Notes
    -----
    An OP2 is a sequence of Fortran blocks ``[n, n bytes, n]`` (markers are
    one-word blocks).  A table ends with the markers ``[0] [0]`` and the next
    starts with ``[2]`` + an 8-character name block; the first table follows
    the header's ``[-1] [0]`` (or is the file's first record when an
    OUTPUT2 has no header).  Inside a table every record is
    ``[-k] [1] [0] [nwords] data``, so a 2-word record (``[1] [0] [2]``) is
    not mistaken for a name, nor is the OP2 label (``[7] <28> [2]``).
    Only block lengths are read (data blocks are skipped with ``seek``), so
    a multi-GB file scans in seconds.  A truncated file stops the scan
    (the last table gets the bytes read so far).
    """
    path = op2_filename
    file_size = os.path.getsize(path)
    with open(path, 'rb') as op2_file:
        first = op2_file.read(4)
        if len(first) < 4:
            raise ValueError(f'{path} is not a binary OP2 (too short)')
        endian, size = '<', 0
        for end in ('<', '>'):
            value = struct.unpack(f'{end}i', first)[0]
            if value in (4, 8):
                endian, size = end, value
                break
        if not size:
            raise ValueError(f'{path} is not a binary OP2 (first block length '
                             f'{struct.unpack("<i", first)[0]})')
        int_fmt = f'{endian}i' if size == 4 else f'{endian}q'
        op2_file.seek(0)
        tables: list[dict] = []
        prev3 = prev2 = prev1 = None  # marker values of the three previous blocks
        start = 0
        iblock = -1
        while True:
            iblock += 1
            pos = op2_file.tell()
            head = op2_file.read(4)
            if len(head) < 4:
                break
            nbytes = struct.unpack(f'{endian}i', head)[0]
            if nbytes < 0 or pos + 8 + nbytes > file_size:
                break  # truncated or not a Fortran block
            if nbytes == size:
                value = struct.unpack(int_fmt, op2_file.read(nbytes))[0]
            elif nbytes == 2 * size and prev1 == 2 and (
                    iblock == 1 or (prev2 == 0 and prev3 in (0, -1))):
                data = op2_file.read(nbytes)
                if size == 8:  # 64-bit: two 8-byte words, 4 characters each
                    data = data[:4] + data[8:12]
                name = data.decode('latin1').strip()
                value = None
                if name and all(c.isalnum() or c in '_ ' for c in name):
                    if tables:
                        tables[-1]['nbytes'] = pos - start
                    start = pos
                    tables.append({'table': name, 'nbytes': 0})
            else:
                op2_file.seek(nbytes, 1)
                value = None
            tail = op2_file.read(4)
            if len(tail) < 4 or struct.unpack(f'{endian}i', tail)[0] != nbytes:
                break  # not a Fortran block: stop rather than guess
            prev3, prev2, prev1 = prev2, prev1, value
        if tables:
            tables[-1]['nbytes'] = op2_file.tell() - start
    for table in tables:
        name = table['table'].encode('latin1')
        table['kind'] = ('geometry' if name in GEOM_TABLES else
                         'result' if name in RESULT_TABLES else
                         'matrix' if name in MATRIX_TABLES else 'other')
    return tables, size, endian
