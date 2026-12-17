from __future__ import annotations
from collections import defaultdict
from struct import pack
from typing import TYPE_CHECKING
from pyNastran.op2.errors import SixtyFourBitError
from pyNastran.op2.op2_interface.write_utils import pack_markers, struct_size
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.op2 import OP2

#: the largest id a 32-bit OP2 can hold (larger than the 8-character BDF limit)
MAX_INT32 = 2**31 - 1

def write_geom1(op2_file, op2_ascii, obj: OP2, endian: bytes=b'<',
                nastran_format: str='nx', size: int=4) -> None:
    """writes the GEOM1 table (GRID, CORDx); size=8 writes a 64-bit table"""
    #if not hasattr(obj, 'nodes'):
        #return
    if not hasattr(obj, 'nodes'):
        return
    nnodes = len(obj.nodes)
    ncoords = len(obj.coords)
    ngeom1 = nnodes or ncoords
    if not ngeom1:
        return
    cards_written = {}
    write_geom_header(b'GEOM1', op2_file, op2_ascii, size=size)
    itable = -3

    if nnodes:
        max_nid = max(obj.nodes)
        if size == 4 and max_nid > MAX_INT32:  #  is the max 2147483647?  2^31-1
            raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max GRID nid={max_nid}')

        #nvalues = nnodes * 8
        #nbytes = nvalues * 4
        #assert nnodes == 72, nnodes
        nfields = 8 # nid, cp, x, y, z, cd, ps, seid
        nvalues = nfields * nnodes + 3 # 3 comes from the keys
        cards_written['GRID'] = nnodes
        #assert nbytes == 2316, nbytes
        #op2_file.write(pack('6i', *[4, 0, 4, 4, 1, 4]))

        key = (4501, 45, 1)
        nbytes = write_block(op2_file, op2_ascii, nvalues, key, size=size)

        spack = struct_size(b'<ii 3f 3i', size)
        for unused_nid, node in sorted(obj.nodes.items()):
            xyz = node.xyz
            ps = node.ps
            if ps == '':
                psi = 0
            else:
                psi = int(ps)

            seid = node.seid
            if seid == '':
                seidi = 0
            else:
                seidi = int(seid)
            data = [node.nid, node.Cp(), xyz[0], xyz[1], xyz[2], node.Cd(), psi, seidi]
            op2_file.write(spack.pack(*data))
            op2_ascii.write('  nid=%s cp=%s xyz=(%s, %s, %s) cd=%s ps=%s seid=%s\n' % tuple(data))
        op2_file.write(pack('i', nbytes))
        itable -= 1
        data = [
            4, itable, 4,
            4, 1, 4,
            4, 0, 4]
        op2_file.write(pack_markers([itable, 1, 0], size))
        op2_ascii.write(str(data) + '\n')
        #-------------------------------------

    if ncoords:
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
            if size == 4 and max_cid > MAX_INT32:  #  is the max 2147483647?  2^31-1
                raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max {coord_type}={max_cid}')

            key = coord_type_key_map[coord_type]
            ncards = len(cids)
            cards_written[coord_type] = ncards
            if coord_type == 'CORD3G':
                coord_int = coord_rcs_int = 0  # unused
            elif '2' in coord_type:
                coord_int = 2
            elif '1' in coord_type:
                coord_int = 1
            else:  # pragma: no cover
                raise NotImplementedError(coord_type)

            if coord_type == 'CORD3G':
                pass
            elif coord_type[-1] == 'R':
                coord_rcs_int = 1
            elif coord_type[-1] == 'C':
                coord_rcs_int = 2
            elif coord_type[-1] == 'S':
                coord_rcs_int = 3
            else:  # pragma: no cover
                raise NotImplementedError(coord_type)

            if coord_type in ['CORD2R', 'CORD2C', 'CORD2S']:
                nvalues = 13 * ncards + 3
                spack = struct_size(b'<4i 9f', size)
                nbytes = write_block(op2_file, op2_ascii, nvalues, key, size=size)

                for cid in sorted(cids):
                    coord = obj.coords[cid]
                    data = ([cid, coord_rcs_int, coord_int, coord.Rid(), ] +
                            list(coord.e1) + list(coord.e2) + list(coord.e3))
                    op2_file.write(spack.pack(*data))
                    op2_ascii.write(' cid=%s data=%s' % (cid, str(data[1:])))
            elif coord_type in ['CORD1R', 'CORD1C', 'CORD1S']:
                nvalues = 6 * ncards + 3
                spack = struct_size(b'<6i', size)
                nbytes = write_block(op2_file, op2_ascii, nvalues, key, size=size)
                nids = []
                for cid in cids:
                    coord = obj.coords[cid]
                    nids.extend([coord.G1(), coord.G2(), coord.G3()])
                max_nid = max(nids)
                if size == 4 and max_nid > MAX_INT32:
                    raise SixtyFourBitError(f'64-bit OP2 writing is not supported; {coord_type}: max nid={max_nid}')
                del nids

                for cid in sorted(cids):
                    coord = obj.coords[cid]
                    data = [cid, coord_rcs_int, coord_int, coord.G1(), coord.G2(), coord.G3()]
                    op2_file.write(spack.pack(*data))
                    op2_ascii.write(' cid=%s data=%s' % (cid, str(data[1:])))
            elif coord_type == 'CORD3G':
                # cid, method(2), form(2), thetaid(3), cid_ref
                nvalues = 9 * ncards + 3
                spack = struct_size(b'<i 8s 8s 4i', size)
                nbytes = write_block(op2_file, op2_ascii, nvalues, key, size=size)
                for cid in sorted(cids):
                    coord = obj.coords[cid]
                    method = f'{coord.method_es}{coord.method_int}'
                    data = [cid, b'%-8s' % method.encode('ascii'),
                            b'%-8s' % coord.form.encode('ascii')] + list(coord.thetas) + [coord.rid]
                    op2_file.write(spack.pack(*data))
                    op2_ascii.write(' cid=%s data=%s' % (cid, str(data[1:])))
            else:
                raise NotImplementedError(coord_type)
            op2_file.write(pack('i', nbytes))
            itable -= 1
            data = [
                4, itable, 4,
                4, 1, 4,
                4, 0, 4]
            op2_file.write(pack_markers([itable, 1, 0], size))
            op2_ascii.write(str(data) + '\n')

    #_write_markers(op2_file, op2_ascii, [2, 4])
    #-------------------------------------
    close_geom_table(op2_file, op2_ascii, itable, size=size)
    obj.log.debug(str(cards_written))

def write_block(op2_file, op2_ascii, nvalues: int, key: tuple[int, int, int],
                size: int=4) -> int:
    """
    Writes the start of a geometry record: [nvalues] marker, the record
    length and the 3-word card key

    Returns
    -------
    nbytes : int
        the record length (written again at the end of the record)

    """
    nbytes = nvalues * size
    op2_file.write(pack_markers([nvalues], size))
    op2_file.write(pack('i', nbytes)) #values, nbtyes))
    op2_file.write(struct_size(b'<3i', size).pack(*key))
    op2_ascii.write(str(key) + '\n')
    return nbytes

def init_table(table_name: bytes) -> list[int]:
    data = [
        4, 2, 4,
        #4, 2,4,
        8, b'%8s' % table_name, 8,
        4, -1, 4,
        #4, 1, 4,
        #4, 0, 4,
    ]
    return data

def write_geom_header(table_name: bytes, op2_file, op2_ascii, endian: bytes=b'<',
                      size: int=4) -> None:
    """writes the table name, header record and subtable records of a geometry table"""
    op2_ascii.write('----------\n')
    data = init_table(table_name)
    data2 = [
        4, 7, 4,
        28, 1, 2, 3, 4, 5, 6, 7, 28,
    ]
    data3 = [
        4, -2, 4,
        4, 1, 4,
        4, 0, 4]
    data4 = [
        #4, 0, 4,
        4, 2, 4,
        8, 1, 2, 8,
    ]
    if size == 4:
        op2_file.write(pack('4i 8s i 3i', *data))
        #struct_3i = Struct(endian + b'3i')
        op2_file.write(pack('3i 9i', *data2))
        op2_file.write(pack('9i', *data3))
        op2_file.write(pack('3i 4i', *data4))
    else:
        assert size == 8, size
        op2_file.write(b''.join([
            pack_markers([2], size),
            _pack_record8(b'8s', [b'%8s' % table_name]),
            pack_markers([-1, 7], size),
            _pack_record8(b'7i', [1, 2, 3, 4, 5, 6, 7]),
            pack_markers([-2, 1, 0, 2], size),
            _pack_record8(b'2i', [1, 2]),
        ]))
    op2_ascii.write(str(data) + '\n')
    op2_ascii.write(str(data2) + '\n')
    op2_ascii.write(str(data3) + '\n')
    op2_ascii.write(str(data4) + '\n')
    #data = [8, 1, 2, 8]
    #op2_file.write(pack('4i', *data))
    #-------------------------------------

    data = [
        4, -3, 4,
        4, 1, 4,
        4, 0, 4]
    op2_file.write(pack_markers([-3, 1, 0], size))
    op2_ascii.write(str(data) + '\n')


def _pack_record8(fmt: bytes, values: list) -> bytes:
    """packs a 64-bit Fortran record: [nbytes, values, nbytes]"""
    data = struct_size(b'<' + fmt, 8).pack(*values)
    nbytes = pack('<i', len(data))
    return nbytes + data + nbytes


def close_geom_table(op2_file, op2_ascii, itable: int, size: int=4) -> None:
    """writes the end of a geometry table"""
    data = [
        4, 3, 4,
        12, 1, 2, 3, 12]
    if size == 4:
        op2_file.write(pack('3i 5i', *data))
    else:
        op2_file.write(pack_markers([3], size) + _pack_record8(b'3i', [1, 2, 3]))
    op2_ascii.write(str(data) + '\n')
    itable -= 1
    #-------------------------------------

    data = [
        4, itable, 4,
        4, 1, 4,
        4, 0, 4]
    op2_file.write(pack_markers([itable, 1, 0], size))
    op2_ascii.write(str(data) + '\n')

    data = [
        4, 0, 4,
        #4, 2, 4
    ]
    op2_file.write(pack_markers([0], size))
    op2_ascii.write(str(data) + '\n')
    itable -= 1

def fill_defaultdict(typed_dict, direct_dict=None):  # pragma: no cover
    if not isinstance(typed_dict, tuple):
        typed_dict = (typed_dict, )

    out = defaultdict(list)
    for dicti in typed_dict:
        for idi, obj in dicti.items():
            out[obj.type].append(idi)
    if direct_dict:
        if not isinstance(direct_dict, tuple):
            direct_dict = (direct_dict, )
        for dicti in direct_dict:
            values = list(dicti.keys())
            value0 = values[0]
            obj0 = dicti[value0]
            out[obj0.type] = values
    return out
