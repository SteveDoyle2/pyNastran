from __future__ import annotations
from collections import defaultdict
from struct import pack, Struct
from typing import TYPE_CHECKING, BinaryIO, TextIO

import numpy as np

from pyNastran.bdf import MAX_INT
from pyNastran.op2.errors import SixtyFourBitError
from pyNastran.op2.writer.geom1_writer import (
    write_block, write_geom_header, close_geom_table)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2v.op2_geom import OP2Geom


def write_geomv(skips: set[str],
                op2_file: BinaryIO, op2_ascii: TextIO, obj: OP2Geom,
                endian: bytes=b'<',
                nastran_format: str='nx') -> None:
    """
    Writes the geometry tables for a vectorized model.

    Notes
    -----
    Only GEOM1 (GRID) is currently supported.
    TODO: GEOM2, GEOM3, GEOM4, EPT, MPT, EDT, EDOM
    """
    write_geom1v(op2_file, op2_ascii, obj, endian=endian,
                 nastran_format=nastran_format)


def write_geom1v(op2_file: BinaryIO, op2_ascii: TextIO, obj: OP2Geom,
                 endian: bytes=b'<',
                 nastran_format: str='nx') -> None:
    """
    Writes the GEOM1 table (GRID) for a vectorized model.

    Parameters
    ----------
    op2_file : BinaryIO
        the binary OP2 file
    op2_ascii : TextIO
        the debug ascii file
    obj : OP2Geom
        a vectorized model with a ``grid`` attribute
    endian : bytes; default=b'<'
        the byte order of the GRID records
    nastran_format : str; default='nx'
        unused

    Notes
    -----
    The GRID record is ``'ii 3f 3i'`` (nid, cp, x, y, z, cd, ps, seid).
    It's written as one int32 block with xyz bit-cast from float32,
    so the whole table is a single ``tobytes()`` call.

    The table headers/markers come from the non-vectorized writer,
    which packs in native byte order.

    TODO: coordinate systems (CORD1x/CORD2x) aren't written; the coord
          branch below still uses the non-vectorized ``obj.coords`` dict API.
    """
    if not hasattr(obj, 'grid'):
        return

    grid = obj.grid
    nnode = len(grid)
    ncoords = 0  # TODO: len(obj.coord)
    ngeom1 = nnode or ncoords
    if not ngeom1:
        return
    cards_written = {}
    write_geom_header(b'GEOM1', op2_file, op2_ascii)
    itable = -3

    if nnode:
        max_nid = grid.node_id.max()
        if max_nid > MAX_INT:  #  is the max 2147483647?  2^31-1
            raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max GRID nid={max_nid}')

        nfields = 8 # nid, cp, x, y, z, cd, ps, seid
        nvalues = nfields * nnode + 3 # 3 comes from the keys
        cards_written['GRID'] = nnode

        key = (4501, 45, 1)
        nbytes = write_block(op2_file, op2_ascii, nvalues, key)

        data = columnstack_astype([
            grid.node_id, grid.cp, grid.xyz.astype('float32'),
            grid.cd, grid.ps, grid.seid], dtype='int32')
        assert data.shape == (nnode, nfields), data.shape

        endian_str = endian.decode('latin1')
        op2_file.write(data.astype(np.dtype('int32').newbyteorder(endian_str)).tobytes())
        op2_ascii.write(f'  GRID: nnodes={nnode}\n')
        op2_file.write(pack('i', nbytes))
        itable -= 1
        data = [
            4, itable, 4,
            4, 1, 4,
            4, 0, 4]
        op2_file.write(pack('9i', *data))
        op2_ascii.write(str(data) + '\n')
        #-------------------------------------

    if ncoords:  # pragma: no cover
        out = defaultdict(list)
        for cid, coord in obj.coords.items():
            if coord.type == 'GMCORD':
                obj.log.warning(f'skipping {coord.type}')
                continue
            out[coord.type].append(cid)

        coord_type_key_map = {
            'CORD1C' : (1701, 17, 6),
            'CORD1R' : (1801, 18, 5),
            'CORD1S' : (1901, 19, 7),
            'CORD2C' : (2001, 20, 9),
            'CORD2R' : (2101, 21, 8),
            'CORD2S' : (2201, 22, 10),
            'CORD3G' : (14301, 143, 651),
        }
        for coord_type, cids in sorted(out.items()):
            max_cid = max(cids)
            if max_cid > 99999999:  #  is the max 2147483647?  2^31-1
                raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max {coord_type}={max_cid}')

            key = coord_type_key_map[coord_type]
            ncards = len(cids)
            cards_written[coord_type] = ncards
            if '2' in coord_type:
                coord_int = 2
            elif '1' in coord_type:
                coord_int = 1
            else:  # pragma: no cover
                raise NotImplementedError(coord_type)

            if coord_type[-1] == 'R':
                coord_rcs_int = 1
            elif coord_type[-1] == 'C':
                coord_rcs_int = 2
            elif coord_type[-1] == 'S':
                coord_rcs_int = 3
            else:  # pragma: no cover
                raise NotImplementedError(coord_type)

            if coord_type in ['CORD2R', 'CORD2C', 'CORD2S']:
                nvalues = 13 * ncards + 3
                spack = Struct(b'4i 9f')
                nbytes = write_block(op2_file, op2_ascii, nvalues, key)

                for cid in sorted(cids):
                    coord = obj.coords[cid]
                    data = ([cid, coord_rcs_int, coord_int, coord.Rid(), ] +
                            list(coord.e1) + list(coord.e2) + list(coord.e3))
                    op2_file.write(spack.pack(*data))
                    op2_ascii.write(f' cid={cid} data={data[1:]}')
            elif coord_type in ['CORD1R', 'CORD1C', 'CORD1S']:
                nvalues = 6 * ncards + 3
                spack = Struct(b'6i')
                nbytes = write_block(op2_file, op2_ascii, nvalues, key)
                nids = []
                for cid in cids:
                    coord = obj.coords[cid]
                    nids.extend([coord.G1(), coord.G2(), coord.G3()])
                max_nid = max(nids)
                if max_nid > 99999999:
                    raise SixtyFourBitError(f'64-bit OP2 writing is not supported; {coord_type}: max nid={max_nid}')
                del nids

                for cid in sorted(cids):
                    coord = obj.coords[cid]
                    data = [cid, coord_rcs_int, coord_int, coord.G1(), coord.G2(), coord.G3()]
                    op2_file.write(spack.pack(*data))
                    op2_ascii.write(f' cid={cid} data={data[1:]}')
            else:
                raise NotImplementedError(coord_type)
            op2_file.write(pack('i', nbytes))
            itable -= 1
            data = [
                4, itable, 4,
                4, 1, 4,
                4, 0, 4]
            op2_file.write(pack('9i', *data))
            op2_ascii.write(str(data) + '\n')

    #-------------------------------------
    close_geom_table(op2_file, op2_ascii, itable)
    obj.log.debug(str(cards_written))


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
        myarray = myarray.reshape(nrow, ncol)
        if myarray.dtype.kind != kind:
            # bit-cast the other kind (e.g., float32 xyz into int32 slots)
            other = f'float{nbits}' if kind == 'i' else f'int{nbits}'
            myarray = myarray.astype(other).view(dtype_name)
        data[:, i:i+ncol] = myarray
        i += ncol
    return data
