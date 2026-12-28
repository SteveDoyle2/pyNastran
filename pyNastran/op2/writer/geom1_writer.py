from __future__ import annotations
from collections import defaultdict
from struct import pack
from typing import Callable, TYPE_CHECKING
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
    nextras = sum(len(cards) for _card_type, cards, _writer in get_geom1_extras(obj))
    ngeom1 = nnodes or ncoords or nextras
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

    itable = write_geom1_extras(op2_file, op2_ascii, obj, itable,
                                cards_written, size=size)

    #_write_markers(op2_file, op2_ascii, [2, 4])
    #-------------------------------------
    close_geom_table(op2_file, op2_ascii, itable, size=size)
    obj.log.debug(str(cards_written))

def get_geom1_extras(obj) -> list[tuple[str, dict, Callable]]:
    """
    Gets the GEOM1 cards other than GRID/CORDx as
    (card_type, cards, writer) tuples
    """
    extras = [
        ('POINT', getattr(obj, 'points', {}), _write_point),
        ('SEBULK', getattr(obj, 'sebulk', {}), _write_sebulk),
        ('SEELT', getattr(obj, 'seelt', {}), _write_seelt),
        ('SEMPLN', getattr(obj, 'sempln', {}), _write_sempln),
        ('SESET', getattr(obj, 'se_sets', {}), _write_seset),
    ]
    return extras


def write_geom1_extras(op2_file, op2_ascii, obj, itable: int,
                       cards_written: dict[str, int], size: int=4) -> int:
    """
    Writes the GEOM1 cards other than GRID/CORDx
    (POINT, SEBULK, SEELT, SEMPLN, SESET) into an open GEOM1 table

    Parameters
    ----------
    obj : BDF-like
        a non-vectorized model (uses the ``points``,
        ``sebulk``, ``seelt``, ``sempln``, ``se_sets`` dicts if present)
    itable : int
        the current subtable counter
    cards_written : dict[str, int]
        the card counts; updated in place
    size : int; default=4
        4 : 32-bit table, 8 : 64-bit table

    Returns
    -------
    itable : int
        the updated subtable counter
    """
    for card_type, cards, writer in get_geom1_extras(obj):
        if not cards:
            continue
        cards_written[card_type] = len(cards)
        nbytes = writer(op2_file, op2_ascii, cards, size)
        op2_file.write(pack('i', nbytes))
        itable -= 1
        op2_file.write(pack_markers([itable, 1, 0], size))
        op2_ascii.write(f'{[4, itable, 4, 4, 1, 4, 4, 0, 4]}\n')
    return itable


def _write_point(op2_file, op2_ascii, points: dict, size: int) -> int:
    """writes the POINT (6001, 60, 377): NID, CP, X1, X2, X3"""
    nvalues = 5 * len(points) + 3
    nbytes = write_block(op2_file, op2_ascii, nvalues, (6001, 60, 377), size=size)
    spack = struct_size(b'<2i 3f', size)
    for nid, point in sorted(points.items()):
        cp = 0 if point.cp is None else point.cp
        data = [nid, cp] + list(point.xyz)
        op2_file.write(spack.pack(*data))
        op2_ascii.write(f'  POINT data={data}\n')
    return nbytes


def _write_sebulk(op2_file, op2_ascii, sebulks: dict, size: int) -> int:
    """
    writes the SEBULK (1427, 14, 465)

    SEID, TYPE, RSEID, METHOD, TOL (RS), LOC, MEDIA, UNIT

    Notes
    -----
    MEDIA isn't stored on the SEBULK (written as 0).
    The NX DMAP guide (GEOM1 remarks) lists 1=PRIMARY, 2=COLLECTOR,
    3=IDENTICAL, 4=REPEATED, 5=EXTERNAL, 6=MIRROR.  There is no separate
    code for EXTOP2/EXTOP4, so all external types are written as 5
    (which the reader returns as EXTOP2).
    """
    type_map = {
        'PRIMARY': 1, 'COLLCTR': 2, 'REPEAT': 4,
        'EXTERNAL': 5, 'EXTOP2': 5, 'EXTOP4': 5, 'EXTSAM': 5,
        'MIRROR': 6, 'FRFOP2': 7,
    }
    loc_map = {'YES': 1, 'NO': 2}
    method_map = {'AUTO': 1, 'MANUAL': 2}
    nvalues = 8 * len(sebulks) + 3
    nbytes = write_block(op2_file, op2_ascii, nvalues, (1427, 14, 465), size=size)
    spack = struct_size(b'<4i f 3i', size)
    for seid, sebulk in sorted(sebulks.items()):
        unitno = 0 if sebulk.unitno is None else sebulk.unitno
        data = [seid, type_map[sebulk.superelement_type], sebulk.rseid,
                method_map[sebulk.method], sebulk.tol, loc_map[sebulk.loc], 0, unitno]
        op2_file.write(spack.pack(*data))
        op2_ascii.write(f'  SEBULK data={data}\n')
    return nbytes


def _write_sempln(op2_file, op2_ascii, semplns: dict, size: int) -> int:
    """
    writes the SEMPLN (927, 9, 458): SEID, MIRRTYPE=1 (PLANE), G1, G2, G3, UNDEF(2)

    TODO: MIRRTYPE=2 (NORMAL) isn't supported by the reader or the SEMPLN card
    """
    nvalues = 7 * len(semplns) + 3
    nbytes = write_block(op2_file, op2_ascii, nvalues, (927, 9, 458), size=size)
    spack = struct_size(b'<7i', size)
    for seid, sempln in sorted(semplns.items()):
        data = [seid, 1] + list(sempln.nodes) + [0, 0]
        op2_file.write(spack.pack(*data))
        op2_ascii.write(f'  SEMPLN data={data}\n')
    return nbytes


def _write_seelt(op2_file, op2_ascii, seelts: dict, size: int) -> int:
    """writes the SEELT (7902, 79, 302): SEID, EID1, EID2, ..., -1"""
    nvalues = sum(len(seelt.eids) + 2 for seelt in seelts.values()) + 3
    nbytes = write_block(op2_file, op2_ascii, nvalues, (7902, 79, 302), size=size)
    for seid, seelt in sorted(seelts.items()):
        data = [seid] + list(seelt.eids) + [-1]
        op2_file.write(struct_size(b'<%di' % len(data), size).pack(*data))
        op2_ascii.write(f'  SEELT data={data}\n')
    return nbytes


def _write_seset(op2_file, op2_ascii, se_sets: dict, size: int) -> int:
    """
    writes the SESET (5601, 56, 296): SEID, G1, G2, ..., -1

    Notes
    -----
    The ids are written explicitly (no -THRU ranges).
    """
    nvalues = sum(len(seset.ids) + 2 for seset in se_sets.values()) + 3
    nbytes = write_block(op2_file, op2_ascii, nvalues, (5601, 56, 296), size=size)
    for seid, seset in sorted(se_sets.items()):
        data = [seid] + sorted(seset.ids) + [-1]
        op2_file.write(struct_size(b'<%di' % len(data), size).pack(*data))
        op2_ascii.write(f'  SESET data={data}\n')
    return nbytes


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
