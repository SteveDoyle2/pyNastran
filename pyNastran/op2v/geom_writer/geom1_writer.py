"""
Writes the geometry tables of a vectorized (bdfv/op2v) model.

GRID and CORD1x/CORD2x are written directly from the vectorized arrays.
Everything else (GEOM1 extras, GEOM2, GEOM3, GEOM4, EPT, MPT, DYNAMIC,
EDT, EDOM, DIT, CONTACT) is written by converting the non-GRID/CORD cards
to a non-vectorized BDF and reusing the non-vectorized table writers.
"""
from __future__ import annotations
from struct import pack
from typing import TYPE_CHECKING, BinaryIO, TextIO

import numpy as np

from pyNastran.op2.errors import SixtyFourBitError
from pyNastran.op2.op2_interface.write_utils import pack_markers
from pyNastran.op2.writer.geom1_writer import (
    write_block, write_geom_header, close_geom_table,
    get_geom1_extras, write_geom1_extras, MAX_INT32)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2v.op2_geom import OP2Geom

#: CORDx (icoord, coord_type) -> OP2 key
COORD_KEY_MAP = {
    (1, 'C'): (1701, 17, 6),
    (1, 'R'): (1801, 18, 5),
    (1, 'S'): (1901, 19, 7),
    (2, 'C'): (2001, 20, 9),
    (2, 'R'): (2101, 21, 8),
    (2, 'S'): (2201, 22, 10),
}
COORD_RCS_MAP = {'R': 1, 'C': 2, 'S': 3}

#: the geometry tables written by the non-vectorized writers
NON_GEOM1_TABLES = ['GEOM2', 'GEOM3', 'GEOM4', 'EPT', 'MPT', 'DYNAMIC',
                    'EDT', 'EDOM', 'DIT', 'CONTACT']


def write_geomv(skips: set[str],
                op2_file: BinaryIO, op2_ascii: TextIO, obj: OP2Geom,
                op2_flags: dict[str, dict[str, bool]] | None=None,
                endian: bytes=b'<',
                nastran_format: str='nx',
                size: int=4) -> None:
    """
    Writes the geometry tables for a vectorized model.

    Parameters
    ----------
    skips : set[str]
        tables to skip (e.g., 'GEOM1', 'EPT')
    op2_file : BinaryIO
        the binary OP2 file
    op2_ascii : TextIO
        the debug ascii file
    obj : OP2Geom
        a vectorized model with ``grid``/``coord`` attributes
    op2_flags : dict[str, dict[str, bool]]; default=None -> {}
        the card flags for the GEOM4/MPT writers
    endian : bytes; default=b'<'
        the byte order of the vectorized GRID/CORDx records
    nastran_format : str; default='nx'
        'msc', 'nx', 'optistruct'
    size : int; default=4
        4 : 32-bit OP2, 8 : 64-bit OP2

    Notes
    -----
    The non-GEOM1 tables go through ``bdf_vectorized_to_bdf``, so they
    support whatever that conversion and the non-vectorized writers
    support. The conversion is only done if one of those tables isn't
    skipped.
    """
    # lazy import: pyNastran.op2.writer.op2_writer imports this module
    from pyNastran.op2.writer.op2_writer import write_geom
    if op2_flags is None:
        op2_flags = {}

    write_bdf_tables = any(table not in skips for table in NON_GEOM1_TABLES)
    model = None
    if write_bdf_tables or 'GEOM1' not in skips:
        model = _to_bdf(obj)

    if 'GEOM1' not in skips:
        write_geom1v(op2_file, op2_ascii, obj, model=model,
                     endian=endian, nastran_format=nastran_format, size=size)
    if write_bdf_tables:
        skips2 = set(skips) | {'GEOM1'}
        write_geom(skips2, op2_file, op2_ascii, op2_flags, model,
                   endian=endian, nastran_format=nastran_format, size=size)


def _to_bdf(obj: OP2Geom) -> BDF:
    """converts the non-GRID/CORDx cards to a non-vectorized BDF"""
    from pyNastran.bdfv.to_bdf import bdf_vectorized_to_bdf
    model = bdf_vectorized_to_bdf(obj, include_grid=False)
    return model


def write_geom1v(op2_file: BinaryIO, op2_ascii: TextIO, obj: OP2Geom,
                 model: BDF | None=None,
                 endian: bytes=b'<',
                 nastran_format: str='nx',
                 size: int=4) -> None:
    """
    Writes the GEOM1 table (GRID, CORD1x/CORD2x, ...) for a vectorized model.

    Parameters
    ----------
    op2_file : BinaryIO
        the binary OP2 file
    op2_ascii : TextIO
        the debug ascii file
    obj : OP2Geom
        a vectorized model with ``grid``/``coord`` attributes
    model : BDF; default=None
        the non-vectorized version of obj (without GRID/CORDx) for the
        POINT, FEEDGE, SEBULK, SEELT, SEMPLN, SESET cards
    endian : bytes; default=b'<'
        the byte order of the GRID/CORDx records
    nastran_format : str; default='nx'
        unused
    size : int; default=4
        4 : 32-bit OP2, 8 : 64-bit OP2

    Notes
    -----
    The GRID record is ``'ii 3f 3i'`` (nid, cp, x, y, z, cd, ps, seid)
    and the CORD2x record is ``'4i 9f'``. Each is written as one integer
    block with the floats bit-cast, so a card type is one ``tobytes()``
    call. For size=8, the ints are int64 and the floats are float64.

    The table headers/markers come from the non-vectorized writer,
    which packs in native byte order.

    TODO: CORD3G and GMCORD aren't supported
    """
    grid = getattr(obj, 'grid', None)
    coord = getattr(obj, 'coord', None)
    nnode = 0 if grid is None else len(grid)
    if coord is None:
        icoords = np.array([], dtype='int32')
    else:
        # skip the global coordinate system
        icoords = np.where(coord.coord_id != 0)[0]
    ncoords = len(icoords)

    extras = [] if model is None else get_geom1_extras(model)
    nextras = sum(len(cards) for _card_type, cards, _writer in extras)
    if not (nnode or ncoords or nextras):
        return

    assert size in {4, 8}, size
    idtype = 'int32' if size == 4 else 'int64'
    endian_str = endian.decode('latin1')
    out_dtype = np.dtype(idtype).newbyteorder(endian_str)

    cards_written = {}
    write_geom_header(b'GEOM1', op2_file, op2_ascii, size=size)
    itable = -3

    if nnode:
        _check_max_id(grid.node_id, 'GRID nid', size)

        nfields = 8 # nid, cp, x, y, z, cd, ps, seid
        nvalues = nfields * nnode + 3 # 3 comes from the keys
        cards_written['GRID'] = nnode

        key = (4501, 45, 1)
        nbytes = write_block(op2_file, op2_ascii, nvalues, key, size=size)

        data = columnstack_astype([
            grid.node_id, grid.cp, grid.xyz,
            grid.cd, grid.ps, grid.seid], dtype=idtype)
        assert data.shape == (nnode, nfields), data.shape

        op2_file.write(data.astype(out_dtype).tobytes())
        op2_ascii.write(f'  GRID: nnodes={nnode}\n')
        itable = _close_subtable(op2_file, op2_ascii, nbytes, itable, size)

    if ncoords:
        itable = _write_coords(op2_file, op2_ascii, coord, icoords, itable,
                               cards_written, out_dtype, size)

    if nextras:
        itable = write_geom1_extras(op2_file, op2_ascii, model, itable,
                                    cards_written, size=size)

    close_geom_table(op2_file, op2_ascii, itable, size=size)
    obj.log.debug(str(cards_written))


def _write_coords(op2_file: BinaryIO, op2_ascii: TextIO,
                  coord, icoords: np.ndarray, itable: int,
                  cards_written: dict[str, int],
                  out_dtype: np.dtype, size: int) -> int:
    """
    Writes the CORD1x/CORD2x records (one subtable per card type)

    CORD1x: cid, rcs (1=R, 2=C, 3=S), 1, g1, g2, g3
    CORD2x: cid, rcs (1=R, 2=C, 3=S), 2, rid, e1(3), e2(3), e3(3)
    """
    idtype = out_dtype.name
    coord_id = coord.coord_id[icoords]
    icoord = coord.icoord[icoords]
    coord_type = coord.coord_type[icoords]
    _check_max_id(coord_id, 'CORDx cid', size)

    for (icoordi, coord_typei), key in sorted(COORD_KEY_MAP.items(),
                                              key=lambda item: item[1]):
        i = np.where((icoord == icoordi) & (coord_type == coord_typei))[0]
        ncards = len(i)
        if ncards == 0:
            continue
        card_name = f'CORD{icoordi}{coord_typei}'
        cards_written[card_name] = ncards
        ii = icoords[i]
        isort = np.argsort(coord.coord_id[ii])
        ii = ii[isort]

        cid = coord.coord_id[ii]
        rcs = np.full(ncards, COORD_RCS_MAP[coord_typei], dtype=idtype)
        flag = np.full(ncards, icoordi, dtype=idtype)
        if icoordi == 1:
            nodes = coord.nodes[ii, :]
            _check_max_id(nodes, f'{card_name} nid', size)
            nvalues = 6 * ncards + 3
            data = columnstack_astype([cid, rcs, flag, nodes], dtype=idtype)
        else:
            nvalues = 13 * ncards + 3
            data = columnstack_astype(
                [cid, rcs, flag, coord.ref_coord_id[ii],
                 coord.e1[ii, :], coord.e2[ii, :], coord.e3[ii, :]],
                dtype=idtype)

        nbytes = write_block(op2_file, op2_ascii, nvalues, key, size=size)
        op2_file.write(data.astype(out_dtype).tobytes())
        op2_ascii.write(f'  {card_name}: ncoords={ncards}\n')
        itable = _close_subtable(op2_file, op2_ascii, nbytes, itable, size)
    return itable


def _close_subtable(op2_file: BinaryIO, op2_ascii: TextIO,
                    nbytes: int, itable: int, size: int) -> int:
    """writes the end of a record and the next subtable marker"""
    op2_file.write(pack('i', nbytes))
    itable -= 1
    op2_file.write(pack_markers([itable, 1, 0], size))
    op2_ascii.write(f'{[4, itable, 4, 4, 1, 4, 4, 0, 4]}\n')
    return itable


def _check_max_id(ids: np.ndarray, name: str, size: int) -> None:
    """32-bit OP2s can't hold ids > 2^31-1"""
    if size == 4 and ids.size and ids.max() > MAX_INT32:
        raise SixtyFourBitError(
            f'64-bit OP2 writing is not supported (use size=8); max {name}={ids.max()}')


def columnstack_astype(myarrays: list[np.ndarray],
                       dtype: str='int32') -> np.ndarray:
    """
    Column stacks 1D/2D arrays into one 2D array of a single dtype.

    Arrays of the same kind (int/int or float/float) are cast; arrays of
    the other kind are bit-cast (``view``) at the target itemsize, so
    ``[node_id, cp, xyz(float32), cd, ps, seid]`` becomes the int32 image
    of the ``'ii 3f 3i'`` GRID record.

    Parameters
    ----------
    myarrays : list[np.ndarray]
        (nrow,) or (nrow, ncol) arrays
    dtype : str; default='int32'
        int32, int64, float32, float64

    Returns
    -------
    data : (nrow, sum(ncol)) np.ndarray
        the stacked array

    Notes
    -----
    Float arrays are cast to the float of the target itemsize before the
    bit-cast (e.g., float64 xyz -> float32 for an int32 target), which
    loses precision.
    """
    nrow = len(myarrays[0])
    ncols = []
    for myarray in myarrays:
        assert len(myarray) == nrow, (len(myarray), nrow)
        if myarray.ndim == 1:
            ncol = 1
        else:
            assert myarray.ndim == 2, myarray.shape
            ncol = myarray.shape[1]
        ncols.append(ncol)
    ncol_total = sum(ncols)
    assert ncol_total > 0, ncol_total

    data = np.zeros((nrow, ncol_total), dtype=dtype)
    dtype_name = data.dtype.name
    assert dtype_name in ['int32', 'int64', 'float32', 'float64'], dtype_name
    nbits = data.dtype.itemsize * 8
    kind = data.dtype.kind

    i = 0
    for ncol, myarray in zip(ncols, myarrays):
        myarray = np.asarray(myarray).reshape(nrow, ncol)
        if myarray.dtype.kind != kind:
            # bit-cast the other kind (e.g., float32 xyz into int32 slots)
            other = f'float{nbits}' if kind == 'i' else f'int{nbits}'
            myarray = np.ascontiguousarray(myarray.astype(other)).view(dtype_name)
        data[:, i:i+ncol] = myarray
        i += ncol
    return data
