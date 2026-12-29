from __future__ import annotations
from struct import pack
from collections import defaultdict
from typing import Any, TYPE_CHECKING

from pyNastran.bdf import MAX_INT, MAX_32_BIT_INT
from pyNastran.bdf.cards.collpase_card import collapse_thru_packs
from pyNastran.op2.errors import SixtyFourBitError
from pyNastran.op2.op2_interface.write_utils import pack_markers, struct_size
from pyNastran.op2.op2_interface.write_utils import pack_markers, struct_size
from .geom1_writer import MAX_INT32, write_geom_header, close_geom_table
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF, USET, RBE1, RBE2, RBE3, RBAR
    from pyNastran.op2.op2_geom import OP2Geom
    from cpylog import SimpleLogger


def write_geom4(op2_file, op2_ascii, obj,
                op2_flags: dict[str, dict[str, bool]],
                endian: bytes=b'<',
                nastran_format: str='nx',
                size: int=4) -> None:
    if not hasattr(obj, 'rigid_elements'):
        return
    loads_by_type = _build_loads_by_type(obj)
    log = obj.log

    # return if no supported cards are found
    skip_cards = {
        # spcs
        'GMSPC',

        # rigid elements
        'RSSCON',

        # sets
        #'CSET1',
        'USET1',
    }
    # not defined in DMAP
    not_defined_cards = {'RBAR1'}
    supported_cards = {
        'USET',
        'SUPORT', 'SUPORT1', # suport

        # sets
        'ASET', 'BSET', 'CSET', 'QSET', 'OMIT',
        'ASET1', 'BSET1', 'CSET1', 'QSET1', 'OMIT1',
        'SEBSET', 'SECSET', 'SEQSET',
        'SEBSET1', 'SECSET1', 'SEQSET1',

        # rigid
        'RBE1', 'RBE2', 'RBE3', 'RBAR', 'RROD',
        # constraints
        'MPC', 'SPC', 'SPC1', 'SPCADD', 'MPCADD',
        'SPCD', 'SPCOFF1',
    }

    is_constraints = False
    for card_type in sorted(loads_by_type.keys()):
        if card_type in skip_cards:
            obj.log.warning('skipping GEOM4-%s' % card_type)
            continue
        if card_type in not_defined_cards:
            continue
        if card_type in supported_cards:
            is_constraints = True
            continue
            #break
        obj.log.warning('skipping GEOM4-%s' % card_type)
    #else:
        #return

    if not is_constraints:
        return
    cards_written = {}
    write_geom_header(b'GEOM4', op2_file, op2_ascii, size=size)
    itable = -3
    for card_type, cards in sorted(loads_by_type.items()):
        #if card_type in ['SPCD']: # not a GEOM3 load
            #continue
        if card_type in skip_cards or card_type in not_defined_cards:
            continue

        try:
            nbytes = write_card(
                op2_file, op2_ascii, card_type, cards,
                op2_flags, endian,
                log=log, nastran_format=nastran_format, size=size)
            cards_written[card_type] = len(cards)
        except Exception:  # pragma: no cover
            obj.log.error('failed GEOM4-%s' % card_type)
            raise
        op2_file.write(pack('i', nbytes))

        itable -= 1
        data = [
            4, itable, 4,
            4, 1, 4,
            4, 0, 4]
        op2_file.write(pack_markers([itable, 1, 0], size))
        op2_ascii.write(str(data) + '\n')

    #-------------------------------------
    #print('itable', itable)
    close_geom_table(op2_file, op2_ascii, itable, size=size)
    obj.log.debug(str(cards_written))
    #-------------------------------------


def _build_loads_by_type(model: BDF | OP2Geom) -> dict[str, Any]:
    loads_by_type = defaultdict(list)  # type: dict[str, Any]
    for unused_id, rigid_element in model.rigid_elements.items():
        loads_by_type[rigid_element.type].append(rigid_element)
    for aset in model.asets:
        assert not isinstance(aset, int), model.asets
        # ASET
        loads_by_type[aset.type].append(aset)
    for bset in model.bsets:
        assert not isinstance(bset, int), model.bsets
        loads_by_type[bset.type].append(bset)
    for cset in model.csets:
        assert not isinstance(cset, int), model.csets
        loads_by_type[cset.type].append(cset)
    for qset in model.qsets:
        assert not isinstance(qset, int), model.qsets
        loads_by_type[qset.type].append(qset)
    for unused_name, usets in model.usets.items():
        for uset in usets:
            loads_by_type[uset.type].append(uset)
    for omit in model.omits:
        assert not isinstance(omit, int), model.omits
        loads_by_type[omit.type].append(omit)

    #--------------------------------------------------------
    for bset in model.se_bsets:
        assert not isinstance(bset, int), model.se_bsets
        loads_by_type[bset.type].append(bset)
    for cset in model.se_csets:
        assert not isinstance(cset, int), model.se_csets
        loads_by_type[cset.type].append(cset)
    for qset in model.se_qsets:
        assert not isinstance(qset, int), model.se_qsets
        loads_by_type[qset.type].append(qset)
    for unused_name, usets in model.se_usets.items():
        for uset in usets:
            loads_by_type[uset.type].append(uset)
    #--------------------------------------------------------
    for suport in model.suport:
        loads_by_type[suport.type].append(suport)
    for unused_idi, suport in model.suport1.items():
        loads_by_type[suport.type].append(suport)

    for unused_id, spcs in model.spcs.items():
        for spc in spcs:
            loads_by_type[spc.type].append(spc)
    for unused_key, spcoffs in model.spcoffs.items():
        for spcoff in spcoffs:
            if spcoff.type == 'SPCOFF1':  # TODO: SPCOFF
                loads_by_type[spcoff.type].append(spcoff)
    for unused_id, mpcs in model.mpcs.items():
        for mpc in mpcs:
            loads_by_type[mpc.type].append(mpc)

    for unused_id, spcadds in model.spcadds.items():
        for spcadd in spcadds:
            loads_by_type[spcadd.type].append(spcadd)
    for unused_id, mpcadds in model.mpcadds.items():
        for mpcadd in mpcadds:
            loads_by_type[mpcadd.type].append(mpcadd)
    # SPCD is stored in model.loads, but lives in GEOM4
    for unused_id, loads in model.loads.items():
        for load in loads:
            if load.type == 'SPCD':
                loads_by_type[load.type].append(load)
    #for unused_load_id, load in model.tempds.items():
        #loads_by_type[load.type].append(load)
    return loads_by_type

def write_card(op2_file, op2_ascii, card_type: str, cards,
               op2_flags: dict[str, dict[str, bool]],
               endian: bytes,
               log: SimpleLogger,
               nastran_format: str='nx', size: int=4) -> int:
    ncards = len(cards)
    #log.debug(f'GEOM4: writing {card_type}')

    if card_type in GEOM4_MAP:
        func = GEOM4_MAP[card_type]
        flags = op2_flags.get(card_type, {})
        nbytes = func(card_type, cards, ncards,
                      op2_file, op2_ascii, endian, log,
                      nastran_format=nastran_format, size=size, **flags)

    #elif card_type == 'TEMPD':
        #key = (5641, 65, 98)
        #nfields = 6
        #spack = Struct(endian + b'if')
        #nbytes = write_header(card_type, nfields, ncards, key, op2_file, op2_ascii)
        #for load in cards:
            #print(load.get_stats())
            ##sid, T = data
            #data = [load.sid, load.temperature]
            #op2_ascii.write('  TEMPD data=%s\n' % str(data))
            #op2_file.write(spack.pack(*data))
    else:  # pragma: no cover
        card0 = cards[0]
        raise NotImplementedError(card0)
    return nbytes

def write_header_nvalues(name: str, nvalues: int, key: tuple[int, int, int], op2_file, op2_ascii,
                         size: int=4) -> int:
    """
    a more precise version of write_header for when card lengths can vary

    Parameters
    ----------
    nvalues : int
        the number of words in the card data (excluding the 3-word key)
    size : int; default=4
        the word size in bytes (4=32-bit, 8=64-bit)

    Returns
    -------
    nbytes : int
        the record length (written again at the end of the record)

    """
    nvalues += 3 # +3 comes from the keys
    nbytes = nvalues * size
    op2_file.write(pack_markers([nvalues], size))
    op2_file.write(pack('i', nbytes)) #values, nbtyes))

    op2_file.write(struct_size(b'<3i', size).pack(*key))
    op2_ascii.write('%s %s\n' % (name, str(key)))
    return nbytes

def write_header(name: str, nfields: int, ncards: int, key: tuple[int, int, int],
                 op2_file, op2_ascii, size: int=4) -> int:
    """writes the op2 card header given the number of cards and the fields (words) per card"""
    nvalues = nfields * ncards
    nbytes = write_header_nvalues(name, nvalues, key, op2_file, op2_ascii, size=size)
    return nbytes

def write_spc(card_type: str, cards, ncards: int, op2_file, op2_ascii,
              endian: bytes, log: SimpleLogger,
              nastran_format: str='nx', size: int=4) -> int:
    """writes an SPC"""
    key = (5501, 55, 16)
    #nastran_format = 'msc'
    max_spc_id = max([spc.conid for spc in cards])
    max_nid = max([max(spc.node_ids) for spc in cards])
    if size == 4 and max_spc_id > MAX_32_BIT_INT:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max spc_id={max_spc_id}')
    if size == 4 and max_nid > MAX_32_BIT_INT:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max SPC nid={max_nid}')

    data: list[int | float] = []
    if nastran_format == 'msc':
        # MSC
        # SPC(5501,55,16) - Record 44
        #
        # 1 SID   I    Set identification number
        # 2 ID    I    Grid or scalar point identification number
        # 3 C     I    Component numbers
        # 4 UNDEF none Not used
        # 5 D     RX   Enforced displacement
        for spc in cards:
            node_ids = spc.node_ids
            for nid, comp, enforcedi in zip(node_ids, spc.components, spc.enforced):
                datai = [spc.conid, nid, int(comp), 0, enforcedi]
                op2_ascii.write('  SPC data=%s\n' % str(datai))
                data += datai
        nfields = len(data)
        nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
        fmt = endian + b'4if' * (nfields // 5)
        op2_file.write(struct_size(fmt, size).pack(*data))

    elif nastran_format == 'nx':
        # NX
        # SPC(5501,55,16) - Record 44
        #
        # 1 SID I  Set identification number
        # 2 ID  I  Grid or scalar point identification number
        # 3 C   I  Component numbers
        # 4 D   RS Enforced displacement
        for spc in cards:
            node_ids = spc.node_ids
            #assert len(node_ids) == 1, spc.get_stats()
            for nid, comp, enforcedi in zip(node_ids, spc.components, spc.enforced):
                datai = [spc.conid, nid, int(comp), enforcedi]
                op2_ascii.write('  SPC data=%s\n' % str(datai))
                data += datai
        nfields = len(data)
        nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
        fmt = endian + b'3if' * (nfields // 4)
        op2_file.write(struct_size(fmt, size).pack(*data))
    else:  # pragma: no cover
        raise RuntimeError(f'nastran_format={nastran_format} not msc, nx')
    return nbytes

def write_spcd(card_type: str, cards: list, ncards: int, op2_file, op2_ascii,
               endian: bytes, log: SimpleLogger,
               nastran_format: str='nx', size: int=4) -> int:
    """
    writes an SPCD (5110,51,256)

    NX:  SID, ID, C, D(RS)          - 4 words
    MSC: SID, ID, C, UNDEF, D(RX)   - 5 words

    One record per (node, component, enforced) triplet.
    """
    key = (5110, 51, 256)
    is_msc = nastran_format == 'msc'
    data: list[int | float] = []
    for spcd in cards:
        for nid, comp, enforcedi in zip(spcd.node_ids, spcd.components, spcd.enforced):
            datai = [spcd.sid, nid, int(comp)] + ([0] if is_msc else []) + [enforcedi]
            op2_ascii.write(f'  SPCD data={datai}\n')
            data += datai
    nfields = len(data)
    nwords = 5 if is_msc else 4
    fmt = (b'4if' if is_msc else b'3if') * (nfields // nwords)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + fmt, size).pack(*data))
    return nbytes

def write_uset(card_type: str, cards: list[USET],
               ncards: int, op2_file, op2_ascii,
               endian: bytes, log, nastran_format: str='nx', size: int=4) -> int:
    """writes a USET"""
    key = (2010, 20, 193)
    max_uset_id = max([uset.sid for uset in cards])
    max_nid = max([max(uset.node_ids) for uset in cards])
    if size == 4 and max_uset_id > MAX_32_BIT_INT:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max max_uset_id={max_uset_id}')
    if size == 4 and max_nid > MAX_32_BIT_INT:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max USET nid={max_nid}')

    data: list[int | float] = []
    # USET(2010,20,193)
    #
    # 1 SID   I    Set identification number
    # 2 ID    I    Grid or scalar point identification number
    # 3 C     I    Component numbers
    for uset in cards:
        # (sid, id, component) = out
        sid = uset.sid
        node_ids = uset.node_ids
        for nid, component in zip(node_ids, uset.components):
            datai = [sid, nid, int(component)]
            op2_ascii.write('  USET data=%s\n' % str(datai))
            data += datai
    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    fmt = endian + b'3i' * (nfields // 3)
    op2_file.write(struct_size(fmt, size).pack(*data))
    return nbytes

def write_rbe1(card_type: str, cards: list[RBE1],
               unused_ncards: int, op2_file, op2_ascii,
               endian: bytes, log: SimpleLogger, nastran_format: str='nx', size: int=4) -> int:
    """
    RBE1(6801,68,294) - Record 23

    MSC/NX
    Word Name Type Description
    1 EID I Element identification number
    2 GN  I Grid point identification number for independent degrees-of-freedom
    3 CN  I Component numbers of independent degrees-of-freedom
    Words 2 through 3 repeat until (-2,-2) occurs

    4 GM  I Grid point identification number for dependent degrees-of-freedom
    5 CM  I Component numbers of dependent degreesof-freedom
    Words 4 through 5 repeat until (-1,-1) occurs

    6 ALPHA RS Thermal expansion coefficient
    7 UNDEF none Not used

    """
    # TODO: neither reader or writer considers alpha; no current examples
    key = (6801, 68, 294)
    fields = []  # type: list[int]
    max_eid = max([rbe1.eid for rbe1 in cards])
    if size == 4 and max_eid > MAX_INT:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max RBE1 eid={max_eid}')
    fmt = endian
    for rbe1 in cards:
        fieldsi = [rbe1.eid]
        max_nid = max(max(rbe1.Gni), max(rbe1.Gmi))
        if size == 4 and max_nid > MAX_INT:
            raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max RBE1 nid={max_nid}')

        ngn = len(rbe1.Gni)
        ngm = len(rbe1.Gmi)
        #fmt += b'i %if 2i %if 2i fi' % (ngn * 2, ngm * 2)
        fmt += b'i %ii 2i %ii 2i' % (ngn * 2, ngm * 2)
        for gn, cn in zip(rbe1.Gni, rbe1.Cni):
            fieldsi += [gn, int(cn)]
        fieldsi += [-2, -2]
        for gm, cm in zip(rbe1.Gmi, rbe1.Cmi):
            fieldsi += [gm, int(cm)]
        #fieldsi += [-1, -1, rbe1.alpha, 0]
        fieldsi += [-1, -1]
        fields += fieldsi
    nfields = len(fields)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*fields))
    del fields, fmt
    return nbytes

def write_rbe2(card_type: str, cards: list[RBE2],
               unused_ncards: int, op2_file, op2_ascii,
               endian: bytes, log: SimpleLogger, nastran_format: str='nx', size: int=4) -> int:
    """
    RBE2(6901,69,295) - Record 24

    Word Name Type Description
    1 EID I Element identification number
    2  GN I Grid point identification number for independent degrees-of-freedom
    3  CM I Component numbers of dependent degrees of-freedom
    4  GM I Grid point identification number for dependent degrees-of-freedom
    Word 4 repeats until End of Record
    5 ALPHA RS Thermal expansion coefficient

    """
    is_alpha = False
    is_tref = False
    for rbe2 in cards:
        if rbe2.tref != 0.:
            is_tref = True
            break
        if rbe2.alpha != 0.:
            is_alpha = True

    key = (6901, 69, 295)
    fields: list[int | float] = []
    fmt = endian
    if is_tref:
        for rbe2 in cards:
            ngm = len(rbe2.Gmi)
            # [eid, gn, cm, gm..., -1, alpha, tref]; see read_rbe2s_from_idata_fdata
            fmt += b'3i %ii iff' % ngm
            fields += [rbe2.eid, rbe2.gn, int(rbe2.cm)] + rbe2.Gmi + [-1, rbe2.alpha, rbe2.tref]
    elif is_alpha:
        for rbe2 in cards:
            ngm = len(rbe2.Gmi)
            fmt += b'3i %ii if' % ngm
            fields += [rbe2.eid, rbe2.gn, int(rbe2.cm)] + rbe2.Gmi + [-1, rbe2.alpha]
    else:
        for rbe2 in cards:
            ngm = len(rbe2.Gmi)
            fmt += b'3i %ii i' % ngm
            fields += [rbe2.eid, rbe2.gn, int(rbe2.cm)] + rbe2.Gmi + [-1]

    nfields = len(fields)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*fields))
    return nbytes

def write_rbe3(card_type: str, cards: list[RBE3],
               unused_ncards: int, op2_file, op2_ascii,
               endian: bytes, log: SimpleLogger,
               nastran_format: str='nx', size: int=4) -> int:
    """
    1 EID   I Element identification number
    2 REFG  I Reference grid point identification number
    3 REFC  I Component numbers at the reference grid point

    4 WT1  RS Weighting factor for components of motion at G
    5 C     I Component numbers
    6 G     I Grid point identification number
    Word 6 repeats until -1 occurs
    Words 4 through 6 repeat until -2 occurs

    7 GM    I Grid point identification number for dependent degrees-of-freedom
    8 CM    I Component numbers of dependent degrees-of-freedom

    Words 7 through 8 repeat until -3 occurs

    """
    # TODO: alpha is not supported in the writer
    # TODO: tref is not supported in the writer
    key = (7101, 71, 187)
    fields: list[int | float] = []
    fmt = endian
    for rbe3 in cards:
        fieldsi = [rbe3.eid, rbe3.refgrid, int(rbe3.refc)]
        fmti = b'3i'
        for weight, cg, group in rbe3.wt_cg_groups:
            fieldsi += [weight, int(cg)] + group + [-1]
            ngroup = len(group)
            fmti += b'fi %ii i' % ngroup
        fmti += b'i'
        fieldsi.append(-2)
        ngmi = len(rbe3.Gmi)
        if ngmi:
            ncmi = len(rbe3.Cmi)
            assert ncmi == ngmi, rbe3.get_stats()
            fmti += b'2i' * ncmi
            # (GM, CM) pairs; see _get_rbe3_um
            for cmi, gmi in zip(rbe3.Cmi, rbe3.Gmi):
                fieldsi += [gmi, int(cmi)]
            #op2.log.warning('UM is not implemented')
        fmti += b'i'
        fieldsi += [-3]
        fmt += fmti
        fields += fieldsi
    nfields = len(fields)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*fields))
    del fields, fmt
    return nbytes

def write_rrod(card_type: str, cards: list[RBAR],
               ncards: int, op2_file, op2_ascii,
               endian: bytes, log: SimpleLogger,
               nastran_format: str='nx',
               #include_tref: bool=False,
               size: int=4) -> int:
    """writes an RROD"""
    # MSC
    key = (6501, 65, 291)
    fields: list[int | float] = []
    if nastran_format == 'msc':
        fmt = endian + b'5if' * ncards
        for elem in cards:
            ga, gb = elem.nodes
            #cna = int(elem.cna) if elem.cna != '' else 0
            #cnb = int(elem.cnb) if elem.cnb != '' else 0
            cma = int(elem.cma) if elem.cma not in ('', None) else 0
            cmb = int(elem.cmb) if elem.cmb not in ('', None) else 0
            alpha = 0.0 if elem.alpha is None else 0.0
            fields += [
                # eid, ga, gb, cma, cmb
                elem.eid, ga, gb,
                #cna, cnb,
                cma, cmb,
                alpha]
            assert None not in fields, fields

    elif nastran_format == 'nx':
        fmt = endian + b'5i' * ncards
        for elem in cards:
            ga, gb = elem.nodes
            #cna = int(elem.cna)
            cma = int(elem.cma) if elem.cma not in ('', None) else 0
            #cnb = int(elem.cnb) if elem.cnb != '' else 0
            cmb = int(elem.cmb) if elem.cmb not in ('', None) else 0
            fields += [
                elem.eid, ga, gb,
                #cna, cnb,
                cma, cmb]
            assert None not in fields, fields
    else:  # pragma: no cover
        raise NotImplementedError(nastran_format)
    nfields = len(fields)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*fields))
    del fields, fmt
    return nbytes

def write_rbar(card_type: str, cards: list[RBAR],
               ncards: int, op2_file, op2_ascii,
               endian: bytes, log: SimpleLogger,
               nastran_format: str='nx',
               include_tref: bool=False, size: int=4) -> int:
    """writes an RBAR"""
    # MSC
    key = (6601, 66, 292)
    fields: list[int | float] = []
    if nastran_format == 'msc':
        if include_tref:
            fmt = endian + b'7iff' * ncards
        else:
            fmt = endian + b'7if' * ncards
        for rbar in cards:
            cna = int(rbar.cna) if rbar.cna != '' else 0
            cma = int(rbar.cma) if rbar.cma != '' else 0
            cnb = int(rbar.cnb) if rbar.cnb != '' else 0
            cmb = int(rbar.cmb) if rbar.cmb != '' else 0
            fields += [
                rbar.eid, rbar.ga, rbar.gb,
                cna, cnb,
                cma, cmb,
                rbar.alpha]
            if include_tref:
                tref = 0.0 if rbar.tref is None else rbar.tref
                fields.append(tref)
            assert None not in fields, fields

    elif nastran_format == 'nx':
        fmt = endian + b'7i' * ncards
        for rbar in cards:
            cna = int(rbar.cna)
            cma = int(rbar.cma) if rbar.cma != '' else 0
            cnb = int(rbar.cnb) if rbar.cnb != '' else 0
            cmb = int(rbar.cmb)
            fields += [
                rbar.eid, rbar.ga, rbar.gb,
                cna, cnb, cma, cmb]
            assert None not in fields, fields
    else:  # pragma: no cover
        raise NotImplementedError(nastran_format)
    nfields = len(fields)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*fields))
    del fields, fmt
    return nbytes

def write_spcoff1(card_type: str, cards, unused_ncards: int,
                  op2_file, op2_ascii,
                  endian: bytes,
                  log: SimpleLogger, nastran_format: str='nx', size: int=4) -> int:
    """
    SPCOFF1(6210, 62, 344): C, THRUFLAG=0, ID1, ID2, ..., -1 per card

    Notes
    -----
    The ids are written explicitly (THRUFLAG=0).
    """
    key = (6210, 62, 344)
    fields: list[int] = []
    for spcoff in cards:
        nodes = list(spcoff.nodes)
        if size == 4 and max(nodes) > MAX_INT32:
            raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max SPCOFF1 nid={max(nodes)}')
        fields += [int(spcoff.components), 0] + nodes + [-1]
    nfields = len(fields)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + b'%ii' % nfields, size).pack(*fields))
    op2_ascii.write(f'  SPCOFF1 data={fields}\n')
    return nbytes


def write_spc1(card_type: str, cards, unused_ncards: int,
               op2_file, op2_ascii,
               endian: bytes,
               log: SimpleLogger, nastran_format: str='nx', size: int=4) -> int:
    key = (5481, 58, 12)
    #sid, components = out[:2]
    #thru_flag = out[2]
    #if thru_flag == 0:  # repeat 4 to end
        #nids = out[3:].tolist()
        #thru_check = False
    #elif thru_flag == 1:
        #n1 = out[3]
        #n2 = out[4]
        #nids = list(range(n1, n2+1))
        #thru_check = True
    #else:
        #raise NotImplementedError('SPC1; thru_flag=%s' % thru_flag)

    max_spc_id = max([spc.conid for spc in cards])
    nids = []
    try:
        nids = [max(spc.node_ids) for spc in cards]
    except ValueError:
        for spc in cards:
            try:
                max(spc.node_ids)
            except ValueError:
                print(spc)
                raise
    max_nid = max(nids)

    if size == 4 and max_spc_id > 99999999:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max spc_id={max_spc_id}')
    if size == 4 and max_nid > 99999999:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max SPC nid={max_nid}')

    # one entry per card, so the card count round trips:
    #   a single THRU range: [conid, components, 1, n1, n2, -1]
    #   otherwise:           [conid, components, 0, nid1, nid2, ..., -1]
    fields: list[int] = []
    for spc in cards:
        conid = spc.conid
        components = int(spc.components) if spc.components else 0
        nodes = list(spc.node_ids)
        singles, doubles = collapse_thru_packs(nodes)
        if len(singles) == 0 and len(doubles) == 1:
            double = doubles[0]
            fields += [conid, components, 1, double[0], double[2], -1]
        else:
            fields += [conid, components, 0] + nodes + [-1]
    nfields = len(fields)

    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(endian + b'%ii' % nfields, size).pack(*fields))
    return nbytes

def write_xset(card_type: str, cards, unused_ncards: int, op2_file, op2_ascii,
               endian: bytes,
               log: SimpleLogger,
               nastran_format: str='nx', size: int=4) -> int:
    """
    Word Name Type Description
    1 ID I Grid or scalar point identification number
    2  C I Component numbers

    """
    if card_type == 'ASET':
        key = (5561, 76, 215)
    elif card_type == 'BSET':
        key = (110, 1, 311)
    elif card_type == 'CSET':
        key = (310, 3, 313)
    elif card_type == 'QSET':
        key = (510, 5, 315)
    elif card_type == 'OMIT':
        key = (5001, 50, 15)
    else:  # pragma: no cover
        raise NotImplementedError(card_type)

    data = []  # type: list[int]
    fmt = endian
    for set_obj in cards:
        nnodes = len(set_obj.components)
        fmt += b'%ii' % (nnodes * 2)
        for nid, comp in zip(set_obj.node_ids, set_obj.components):
            data += [nid, int(comp)]
    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*data))
    del data, fmt
    return nbytes

def write_xset1(card_type: str, cards, unused_ncards: int, op2_file, op2_ascii,
                endian: bytes,
                log: SimpleLogger,
                nastran_format: str='nx', size: int=4) -> int:
    """
    Word Name Type Description
    1 C        I Component numbers
    2 THRUFLAG I Thru range flag
    THRUFLAG=0 No
      3 ID I Grid or scalar point identification number
      Word 3 repeats until End of Record (-1)
    THRUFLAG=1 Yes
      3 ID1 I First grid or scalar point identification number
      4 ID2 I Second grid or scalar point identification number
    End THRUFLAG

    """
    if card_type == 'ASET1':
        key = (5571, 77, 216)
    elif card_type == 'BSET1':
        key = (210, 2, 312)
    elif card_type == 'CSET1':
        key = (410, 4, 314)
    elif card_type == 'QSET1':
        key = (610, 6, 316)
    elif card_type == 'OMIT1':
        key = (4951, 63, 92)
    else:  # pragma: no cover
        raise NotImplementedError(card_type)

    data = []  # type: list[int]
    fmt = endian
    for set_obj in cards:
        nodes = list(set_obj.node_ids)  # copy; -1 is appended below
        singles, doubles = collapse_thru_packs(nodes)
        nsingles = len(singles)
        ndoubles = len(doubles)
        if nsingles == 0 and ndoubles == 1:
            min_node, unused_thru, max_node = doubles[0]
            data += [int(set_obj.components), 1, min_node, max_node]
            fmt += b'4i'
        else:
            nodes.append(-1)
            data += [int(set_obj.components), 0, ] + nodes
            nnodes = len(nodes)
            fmt += b'%ii' % (nnodes + 2)

    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)

    op2_file.write(struct_size(fmt, size).pack(*data))
    del data, fmt
    return nbytes

def write_sexset1(card_type: str, cards, unused_ncards: int, op2_file, op2_ascii,
                  endian: bytes,
                  log: SimpleLogger,
                  nastran_format: str='nx', size: int=4) -> int:
    """
    Word Name Type Description
    SEID
    1 C        I Component numbers
    2 THRUFLAG I Thru range flag
    THRUFLAG=0 No
      3 ID I Grid or scalar point identification number
      Word 3 repeats until End of Record (-1)
    THRUFLAG=1 Yes
      3 ID1 I First grid or scalar point identification number
      4 ID2 I Second grid or scalar point identification number
    End THRUFLAG

    """
    if card_type == 'SEBSET1':
        key = (810,   8, 318)
    elif card_type == 'SECSET1':
        key = (1010, 10, 320)
    elif card_type == 'SEQSET1':
        key = (1210, 12, 322)
    else:  # pragma: no cover
        raise NotImplementedError(card_type)

    data: list[int] = []
    fmt = endian
    for set_obj in cards:
        seid = set_obj.seid
        nodes = list(set_obj.node_ids)  # copy; -1 is appended below
        singles, doubles = collapse_thru_packs(nodes)
        nsingles = len(singles)
        ndoubles = len(doubles)
        if nsingles == 0 and ndoubles == 1:
            min_node, unused_thru, max_node = doubles[0]
            data += [seid, int(set_obj.components), 1, min_node, max_node]
            fmt += b'5i'
        else:
            nodes.append(-1)
            data += [seid, int(set_obj.components), 0, ] + nodes
            nnodes = len(nodes)
            fmt += b'%ii' % (nnodes + 3)

    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)

    op2_file.write(struct_size(fmt, size).pack(*data))
    del data, fmt
    return nbytes

def write_sexset(card_type: str, cards, unused_ncards: int, op2_file, op2_ascii,
                 endian: bytes,
                 log: SimpleLogger,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    Word Name Type Description
    SEID
    1 C        I Component numbers
    2 THRUFLAG I Thru range flag
    THRUFLAG=0 No
      3 ID I Grid or scalar point identification number
      Word 3 repeats until End of Record (-1)
    THRUFLAG=1 Yes
      3 ID1 I First grid or scalar point identification number
      4 ID2 I Second grid or scalar point identification number
    End THRUFLAG

    """
    if card_type == 'SEBSET':
        key = (710, 7, 317)
    elif card_type == 'SECSET':
        key = (910, 9, 319)
    elif card_type == 'SEQSET':
        key = (1110, 11, 321)
    else:  # pragma: no cover
        raise NotImplementedError(card_type)

    data: list[int] = []
    fmt = endian
    for set_obj in cards:
        seid = set_obj.seid
        nodes = set_obj.node_ids
        comps = set_obj.components
        for nid, comp in zip(nodes, comps):
            fmt += b'3i'
            data += [seid, nid, int(comp)]

    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)

    op2_file.write(struct_size(fmt, size).pack(*data))
    del data, fmt
    return nbytes

def write_mpc(card_type: str, cards, unused_ncards: int, op2_file, op2_ascii,
              endian: bytes,
              log: SimpleLogger,
              nastran_format: str='nx', size: int=4) -> int:
    key = (4901, 49, 17)
    data = []
    fmt = endian
    for mpc in cards:
        datai = [mpc.conid, ]
        # (G, C, A) per term; see read_mpc
        fmt += b'i' + b'iif' * len(mpc.coefficients) + b'3i'
        for nid, coeff, comp in zip(mpc.node_ids, mpc.coefficients, mpc.components):
            datai += [nid, int(comp), coeff]
        datai += [-1, -1, -1]
        op2_ascii.write('  MPC data=%s\n' % str(datai))
        data += datai

    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*data))
    return nbytes

def write_suport(card_type: str, cards, unused_ncards: int, op2_file, op2_ascii,
                 endian: bytes,
                 log: SimpleLogger,
                 nastran_format: str='nx', size: int=4) -> int:
    key = (5601, 56, 14)
    data = []
    fmt = endian
    for suport in cards:
        datai = []
        nnodes = len(suport.Cs)
        for nid, ci in zip(suport.node_ids, suport.Cs):
            assert isinstance(nid, int), suport.get_stats()
            assert isinstance(ci, str), suport.get_stats()
            datai.extend([nid, int(ci)])
        fmt += b'%ii' % (nnodes * 2)
        data.extend(datai)
        op2_ascii.write('  SUPORT data=%s\n' % str(datai))
    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*data))
    return nbytes

def write_suport1(card_type: str, cards, unused_ncards: int, op2_file, op2_ascii,
                  endian: bytes,
                  log: SimpleLogger,
                  nastran_format: str='nx', size: int=4) -> int:
    key = (10100, 101, 472)
    data = []
    fmt = endian
    for suport1 in cards:
        suport1i = [suport1.conid]
        nnodes = len(suport1.Cs)
        for nid, ci in zip(suport1.node_ids, suport1.Cs):
            assert isinstance(nid, int), suport1.get_stats()
            # ints from the OP2 reader; strings from the BDF/add_suport1
            assert isinstance(ci, (int, str)), suport1.get_stats()
            suport1i.extend([nid, int(ci)])
        # each card ends with (-1, -1); see read_suport1
        suport1i.extend([-1, -1])
        op2_ascii.write('  SUPORT1 data=%s\n' % str(suport1i))
        fmt += b'%ii' % (2 * nnodes + 3)
        data.extend(suport1i)
    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    op2_file.write(struct_size(fmt, size).pack(*data))
    return nbytes

def write_spcadd(card_type: str, cards, unused_ncards: int, op2_file, op2_ascii,
                 endian: bytes,
                 log: SimpleLogger,
                 nastran_format: str='nx', size: int=4) -> int:
    if card_type == 'SPCADD':
        key = (5491, 59, 13)
    elif card_type == 'MPCADD':
        key = (4891, 60, 83)
    elif card_type == 'NSMADD':
        key = (3401, 34, 993)
    else:  # pragma: no cover
        raise NotImplementedError(card_type)
    #SPCADD(5491,59,13)
    #MPCADD(4891,60,83)
    #[2  1 10 -1]
    #[3  1 -1]
    max_nid = max([max(spcadd.ids) for spcadd in cards])
    if size == 4 and max_nid > MAX_INT:
        raise SixtyFourBitError(f'64-bit OP2 writing is not supported; max {card_type} node_id={max_nid}')

    data = []
    for spcadd in cards:
        datai = [spcadd.conid] + spcadd.ids + [-1]
        op2_ascii.write('  %s data=%s\n' % (card_type, str(datai)))
        data += datai
    #print(data)
    nfields = len(data)
    nbytes = write_header_nvalues(card_type, nfields, key, op2_file, op2_ascii, size=size)
    spack = struct_size(endian + b'%ii' % nfields, size)
    op2_file.write(spack.pack(*data))
    return nbytes

GEOM4_MAP = {
    'ASET': write_xset,
    'BSET': write_xset,
    'CSET': write_xset,
    'QSET': write_xset,
    'OMIT': write_xset,

    'ASET1': write_xset1,
    'BSET1': write_xset1,
    'CSET1': write_xset1,
    'QSET1': write_xset1,
    'OMIT1': write_xset1,
    'SEBSET1': write_sexset1,
    'SECSET1': write_sexset1,
    'SEQSET1': write_sexset1,
    'SEBSET': write_sexset,
    'SECSET': write_sexset,
    'SEQSET': write_sexset,
    'SUPORT': write_suport,
    'SUPORT1': write_suport1,
    'MPC': write_mpc,
    'RBE1': write_rbe1,
    'RBE2': write_rbe2,
    'RBE3': write_rbe3,
    'RBAR': write_rbar,
    'RROD': write_rrod,
    'SPC': write_spc,
    'SPC1': write_spc1,
    'SPCOFF1': write_spcoff1,
    'SPCD': write_spcd,
    'SPCADD': write_spcadd,
    'MPCADD': write_spcadd,
    'USET': write_uset,
}
