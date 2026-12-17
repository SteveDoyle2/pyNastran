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

    Only BSURFS and AMLREG are supported.
    """
    if not hasattr(model, 'bsurfs'):  # OP2
        return
    out: dict[str, list] = {}
    if model.bsurfs:
        out['BSURFS'] = sorted(model.bsurfs)
    if model.amlreg:
        out['AMLREG'] = sorted(model.amlreg)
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


CONTACT_MAP = {
    'BSURFS': write_bsurfs,
    'AMLREG': write_amlreg,
}
