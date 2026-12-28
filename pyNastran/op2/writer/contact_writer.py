"""writes the OP2 CONTACT table (surface contact / acoustic region cards)"""
from __future__ import annotations
from struct import pack
from typing import BinaryIO, TYPE_CHECKING

from pyNastran.op2.op2_interface.write_utils import pack_markers, struct_size
from .geom1_writer import write_geom_header, close_geom_table
from .geom4_writer import write_header, write_header_nvalues
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.op2_geom import OP2Geom


def write_contact(op2_file: BinaryIO, op2_ascii, model: BDF | OP2Geom,
                  endian: bytes=b'<', nastran_format: str='nx',
                  size: int=4) -> None:
    """
    Writes the CONTACT table
    """
    if not hasattr(model, 'bsurfs'):  # OP2
        return
    out: dict[str, list] = {}
    if model.bsurf:
        out['BSURF'] = sorted(model.bsurf)
    if model.bsurfs:
        out['BSURFS'] = sorted(model.bsurfs)
    if model.blseg:
        out['BLSEG'] = sorted(model.blseg)
    if model.bgadds:
        out['BGADD'] = sorted(model.bgadds)
    if model.bgsets:
        out['BGSET'] = sorted(model.bgsets)
    if model.bctsets:
        out['BCTSET'] = sorted(model.bctsets)
    if model.bcrparas:
        out['BCRPARA'] = sorted(model.bcrparas)
    if model.amlreg:
        out['AMLREG'] = sorted(model.amlreg)
    if model.iplanes:
        out['IPLANE'] = sorted(model.iplanes)
    if len(out) == 0:
        return

    write_geom_header(b'CONTACT', op2_file, op2_ascii, endian=endian, size=size)
    itable = -3
    for name, ids in out.items():
        func = CONTACT_MAP[name]
        nbytes = func(model, name, ids, op2_file, op2_ascii, endian, size=size)
        op2_file.write(pack('i', nbytes))
        itable -= 1
        op2_file.write(pack_markers([itable, 1, 0], size))
        op2_ascii.write(f'{[4, itable, 4, 4, 1, 4, 4, 0, 4]}\n')
    close_geom_table(op2_file, op2_ascii, itable, size=size)


def write_bsurfs(model: BDF | OP2Geom, name: str, bsurfs_ids: list[int],
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 size: int=4) -> int:
    """
    BSURFS(7110,71,588)

    1 ID  I BSURFS identification number
    2 EID I Element identification number
    3 G1  I Grid 1
    4 G2  I Grid 2
    5 G3  I Grid 3
    Words 2 through 5 repeat until -1
    """
    key = (7110, 71, 588)
    all_data = []
    for bsurfs_id in bsurfs_ids:
        bsurfs = model.bsurfs[bsurfs_id]
        data = [int(bsurfs.id)]
        for eid, g1, g2, g3 in zip(bsurfs.eids, bsurfs.g1s, bsurfs.g2s, bsurfs.g3s):
            data += [int(eid), int(g1), int(g2), int(g3)]
        data.append(-1)
        op2_ascii.write(f'  BSURFS data={data}\n')
        all_data.extend(data)
    nbytes = write_header_nvalues(name, len(all_data), key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + b'%ii' % len(all_data), size).pack(*all_data))
    return nbytes


def write_amlreg(model: BDF | OP2Geom, name: str, rids: list[int],
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 size: int=4) -> int:
    """
    AMLREG(811,8,628)

    1 RID          I AML region ID
    2 SID          I BSURFS ID for surface definition
    3 DESC(12) CHAR4 Description - 48 character maximum
    15 NLAY        I Number of layers
    16 RADTYPE     I Radiation surface type: 0=NONE, 1=AML, 2=PHYB
    17 INFID1-3    I Infinite plane IDs
    20 UNDEF(3) None
    """
    key = (811, 8, 628)
    radtype_map = {'NONE': 0, 'AML': 1, 'PHYB': 2}
    structi = struct_size(endian + b'2i 48s 5i 3i', size)
    nbytes = write_header(name, 22, len(rids), key, op2_file, op2_ascii, size=size)
    for rid in rids:
        amlreg = model.amlreg[rid]
        desc = b'%-48s' % amlreg.name.encode('latin1')
        assert len(desc) == 48, desc
        infid = list(amlreg.infid) + [0] * (3 - len(amlreg.infid))
        data = [amlreg.rid, amlreg.sid, desc, amlreg.nlayers,
                radtype_map[amlreg.radsurf], *infid, 0, 0, 0]
        op2_ascii.write(f'  AMLREG data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes


def write_iplane(model: BDF | OP2Geom, name: str, iplane_ids: list[int],
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 size: int=4) -> int:
    """
    IPLANE(911,9,629) - NX acoustic infinite plane
    15 words: [iplane_id, plane_type, sid, cid, csp, undef(10)]
    """
    key = (911, 9, 629)
    structi = struct_size(endian + b'15i', size)
    nbytes = write_header(name, 15, len(iplane_ids), key, op2_file, op2_ascii, size=size)
    for iplane_id in iplane_ids:
        iplane = model.iplanes[iplane_id]
        csp = 0 if iplane.csp is None else iplane.csp
        data = [iplane.iplane_id, iplane.plane_type, iplane.sid, iplane.cid, csp,
                0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
        op2_ascii.write(f'  IPLANE data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes


def write_bsurf(model: BDF | OP2Geom, name: str, bsurf_ids: list[int],
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                size: int=4) -> int:
    """
    BSURF(724,7,441) - NX contact/glue surface element set
    [sid, eid1, eid2, ..., -1]
    """
    key = (724, 7, 441)
    all_data = []
    for bsurf_id in bsurf_ids:
        bsurf = model.bsurf[bsurf_id]
        data = [int(bsurf.sid)] + [int(eid) for eid in bsurf.eids] + [-1]
        op2_ascii.write(f'  BSURF data={data}\n')
        all_data.extend(data)
    nbytes = write_header_nvalues(name, len(all_data), key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + b'%ii' % len(all_data), size).pack(*all_data))
    return nbytes


def write_blseg(model: BDF | OP2Geom, name: str, line_ids: list[int],
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                size: int=4) -> int:
    """
    BLSEG(224,2,436) - NX 2D contact line segment
    [line_id, g1, g2, ..., -1]
    """
    key = (224, 2, 436)
    all_data = []
    for line_id in line_ids:
        blseg = model.blseg[line_id]
        data = [int(blseg.line_id)] + [int(nid) for nid in blseg.node_ids] + [-1]
        op2_ascii.write(f'  BLSEG data={data}\n')
        all_data.extend(data)
    nbytes = write_header_nvalues(name, len(all_data), key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + b'%ii' % len(all_data), size).pack(*all_data))
    return nbytes


def write_bgadd(model: BDF | OP2Geom, name: str, glue_ids: list[int],
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                size: int=4) -> int:
    """
    BGADD(8810,88,603) - NX glue set combination
    [glue_id, s1, s2, ..., -1]
    """
    key = (8810, 88, 603)
    all_data = []
    for glue_id in glue_ids:
        bgadd = model.bgadds[glue_id]
        data = [int(bgadd.glue_id)] + [int(sid) for sid in bgadd.contact_sets] + [-1]
        op2_ascii.write(f'  BGADD data={data}\n')
        all_data.extend(data)
    nbytes = write_header_nvalues(name, len(all_data), key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + b'%ii' % len(all_data), size).pack(*all_data))
    return nbytes


def write_bgset(model: BDF | OP2Geom, name: str, glue_ids: list[int],
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                size: int=4) -> int:
    """
    BGSET(1224,12,446) - NX glue pairs
    [glue_id, s1, t1, sdist1, undef, ext1, ..., -1]
    """
    key = (1224, 12, 446)
    fmt_parts = []
    values = []
    for glue_id in glue_ids:
        bgset = model.bgsets[glue_id]
        fmt_parts.append(b'i')
        values.append(int(bgset.glue_id))
        for sid, tid, sdist, ext in zip(bgset.sids, bgset.tids, bgset.sdists, bgset.exts):
            fmt_parts.append(b'2ifif')
            values.extend([
                int(sid), int(tid),
                0.0 if sdist is None else float(sdist),
                0,
                0.0 if ext is None else float(ext),
            ])
        fmt_parts.append(b'i')
        values.append(-1)
        op2_ascii.write(f'  BGSET glue_id={bgset.glue_id}\n')
    nbytes = write_header_nvalues(name, len(values), key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + b''.join(fmt_parts), size).pack(*values))
    return nbytes


def write_bctset(model: BDF | OP2Geom, name: str, csids: list[int],
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 size: int=4) -> int:
    """
    BCTSET(7410,74,591) - NX contact pairs
    [csid, s1, t1, fric1, min_d1, max_d1, ..., -1]
    """
    key = (7410, 74, 591)
    fmt_parts = []
    values = []
    for csid in csids:
        bctset = model.bctsets[csid]
        fmt_parts.append(b'i')
        values.append(int(bctset.csid))
        for sid, tid, fric, min_d, max_d in zip(
                bctset.sids, bctset.tids, bctset.frictions,
                bctset.min_distances, bctset.max_distances):
            fmt_parts.append(b'2i3f')
            values.extend([
                int(sid), int(tid),
                0.0 if fric is None else float(fric),
                0.0 if min_d is None else float(min_d),
                0.0 if max_d is None else float(max_d),
            ])
        fmt_parts.append(b'i')
        values.append(-1)
        op2_ascii.write(f'  BCTSET csid={bctset.csid}\n')
    nbytes = write_header_nvalues(name, len(values), key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + b''.join(fmt_parts), size).pack(*values))
    return nbytes


def write_bcrpara(model: BDF | OP2Geom, name: str, crids: list[int],
                  op2_file: BinaryIO, op2_ascii, endian: bytes,
                  size: int=4) -> int:
    """
    BCRPARA(7710,77,594) - NX contact region parameters
    5 words per entry: [crid, surf_int, offset, type_int, grid_point]
    """
    key = (7710, 77, 594)
    surf_map = {'TOP': 1, 'BOT': 2}
    type_map = {'FLEX': 1, 'RIGID': 2}
    structi = struct_size(endian + b'2i f 2i', size)
    nbytes = write_header(name, 5, len(crids), key, op2_file, op2_ascii, size=size)
    for crid in crids:
        bcrpara = model.bcrparas[crid]
        surf_int = surf_map.get(bcrpara.surf, 1)
        offset = 0.0 if bcrpara.offset is None else float(bcrpara.offset)
        type_int = type_map.get(bcrpara.Type, 1)
        data = [int(bcrpara.crid), surf_int, offset, type_int, int(bcrpara.grid_point)]
        op2_ascii.write(f'  BCRPARA data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes


CONTACT_MAP = {
    'BSURF': write_bsurf,
    'BSURFS': write_bsurfs,
    'BLSEG': write_blseg,
    'BGADD': write_bgadd,
    'BGSET': write_bgset,
    'BCTSET': write_bctset,
    'BCRPARA': write_bcrpara,
    'AMLREG': write_amlreg,
    'IPLANE': write_iplane,
}
