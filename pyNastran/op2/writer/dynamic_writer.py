"""writes the MPT/MPTS table"""
from __future__ import annotations
from collections import defaultdict
from struct import pack, Struct
from typing import BinaryIO, TYPE_CHECKING

from pyNastran.op2.tables.geom.edom import (
    DSCREEN_RTYPE_TO_INT, DRESP_FLAG_TO_RESP_MSC, DRESP_FLAG_TO_RESP_NX)
from pyNastran.op2.op2_interface.write_utils import pack_markers, pack_size, struct_size
from .geom1_writer import write_geom_header, close_geom_table, write_block
from pyNastran.utils.numpy_utils import integer_types

# dynamic loads a DLOAD can reference
DLOAD_ENTRY_TYPES = ['TLOAD1', 'TLOAD2', 'RLOAD1', 'RLOAD2', 'ACSRCE']
RLOAD_TYPE_TO_INT = {'LOAD': 0, 'DISP': 1, 'VELO': 2, 'ACCE': 3}

if TYPE_CHECKING:  # pragma: no cover
    #from pyNastran.bdf.cards.optimization import DVPREL2, DVMREL2, DTABLE
    #from pyNastran.bdf.cards.aero.static_loads import AEROS # , AESTAT, CSSCHD, DIVERG, TRIM, TRIM2
    #from pyNastran.bdf.cards.aero.dynamic_loads import AERO, MKAERO1, FLUTTER # , FLFACT, MKAERO2
    from pyNastran.op2.op2_geom import OP2Geom, BDF

#DRESP_MSC_TO_FLAG = {value: key for key, value in DRESP_FLAG_TO_RESP_MSC.items()}
#DRESP_NX_TO_FLAG = {value: key for key, value in DRESP_FLAG_TO_RESP_NX.items()}

def write_dynamic(op2_file: BinaryIO,
                  op2_ascii, model: BDF | OP2Geom,
                  endian: bytes=b'<',
                  nastran_format: str='nx',
                  size: int=4) -> None:
    """writes the DYNAMIC table"""
    if not hasattr(model, 'delays'):  # OP2
        return
    #card_types = [
        #'DESVAR', 'DCONSTR',
        #'DVMREL2', 'DVPREL2',
        #'DTABLE', 'DSCREEN',
    #]
    card_types = list(DYNAMIC_MAP.keys())
    #print(card_types)

    cards_to_skip = [
        #'DVCREL2',  # disabled b/c no reader
        # 'DOPTPRM',
        # 'DCONADD',
        #
        # 'DLINK',
    ]
    out = defaultdict(list)

    # for rtype, dscreen in sorted(model.dscreen.items()):
    #     out[dscreen.type].append(dscreen)
    # for desvar_id, desvar in sorted(model.desvars.items()):
    #     out[desvar.type].append(desvar_id)
    # for oid, dresp in sorted(model.dresps.items()):
    #     out[dresp.type].append(oid)
    # for oid, dconadd in sorted(model.dconadds.items()):
    #     out[dconadd.type].append(oid)
    # for oid, dconstrs in sorted(model.dconstrs.items()):
    #     for dconstr in dconstrs:
    #         out[dconstr.type].append(dconstr)
    #
    # for dvprel_id, dvprel in sorted(model.dvprels.items()):
    #     out[dvprel.type].append(dvprel_id)
    # for dvmrel_id, dvmrel in sorted(model.dvmrels.items()):
    #     out[dvmrel.type].append(dvmrel_id)
    # for dvcrel_id, dvcrel in sorted(model.dvcrels.items()):
    #     out[dvcrel.type].append(dvcrel_id)
    for delay_id, delay in sorted(model.delays.items()):
        out[delay.type].append(delay_id)
    for dphase_id, dphase in sorted(model.dphases.items()):
        out[dphase.type].append(dphase_id)
    for method_id, method in sorted(model.methods.items()):
        out[method.type].append(method_id)
    # EIGC, EIGP
    for cmethod_id, cmethod in sorted(model.cMethods.items()):
        out[cmethod.type].append(cmethod_id)
    for unused_freq_id, freqs in sorted(model.frequencies.items()):
        for freq in freqs:
            out[freq.type].append(freq)
    # RLOAD1, RANDPS, TLOAD1, ...
    for unused_sid, dloads in sorted(model.dload_entries.items()):
        for dload in dloads:
            out[dload.type].append(dload)
    for unused_sid, dloads in sorted(model.dloads.items()):
        for dload in dloads:
            out[dload.type].append(dload)
    for unused_sid, darea in sorted(model.dareas.items()):
        out[darea.type].append(darea)
    if model.epoints:
        out['EPOINT'] = sorted(model.epoints)
    for unused_sid, tic in sorted(model.tics.items()):
        out[tic.type].append(tic)
    # TSTEP, TSTEP1
    for unused_sid, tstep in sorted(model.tsteps.items()):
        out[tstep.type].append(tstep)
    for unused_sid, tfs in sorted(model.transfer_functions.items()):
        for tf in tfs:
            out[tf.type].append(tf)
    # RCROSS, RCROSSC
    for unused_sid, rcrosses in sorted(model.rcrosses.items()):
        for rcross in rcrosses:
            out[rcross.type].append(rcross)
    for unused_sid, acplnw in sorted(model.acplnw.items()):
        out[acplnw.type].append(acplnw)
    for unused_sid, loads in sorted(model.acoustic_loads.items()):
        for load in loads:
            out[load.type].append(load)
    # for dvgrid_id, dvgrid in sorted(model.dvgrids.items()):
    #     out['DVGRID'].append(dvgrid_id)
    # if model.doptprm:
    #     out[model.doptprm.type].append(model.doptprm)
    # if model.dtable:
    #     out[model.dtable.type].append(model.dtable)

    if 'TLOAD1' in out:
        # the NX record has no constant F(t) slot
        tload1s = []
        for tload1 in out['TLOAD1']:
            if isinstance(tload1.tid, integer_types):
                tload1s.append(tload1)
                continue
            model.log.warning(f'TLOAD1 sid={tload1.sid}: constant F={tload1.tid} is not '
                              'supported by the NX OP2 record; skipping')
        out['TLOAD1'] = tload1s
        if not tload1s:
            del out['TLOAD1']

    if nastran_format != 'nx':
        # only the NX layouts are written (TLOAD1, RLOAD2, RANDPS have MSC branches)
        for card_type in ['RLOAD1', 'TLOAD2', 'ACSRCE']:
            if card_type in out:
                del out[card_type]
                model.log.warning(f'removing {card_type} in OP2 writer for nastran_format={nastran_format!r}')
    for card_type in list(out):
        if card_type not in card_types:
            del out[card_type]
            model.log.warning(f'removing {card_type} in OP2 writer')

    if 'DLOAD' in out:
        # a DLOAD that references a dropped load (e.g., TLOAD1 for
        # nastran_format='msc') would fail cross-referencing when read back
        written_sids = {dload.sid for card_type in DLOAD_ENTRY_TYPES if card_type in out
                        for dload in out[card_type]}
        dloads = []
        for dload in out['DLOAD']:
            missing = sorted(set(dload.load_ids) - written_sids)
            if missing:
                model.log.warning(f'removing DLOAD={dload.sid} in OP2 writer; '
                                  f'load_ids={missing} are not written')
                continue
            dloads.append(dload)
        out['DLOAD'] = dloads
        if not dloads:
            del out['DLOAD']
    # other
    if len(out) == 0:
        return

    write_geom_header(b'DYNAMIC', op2_file, op2_ascii, endian=endian, size=size)
    itable = -3

    for name, ids in sorted(out.items()):
        model.log.debug('DYNAMIC %s %s' % (name, ids))
        #print('EDOM %s %s' % (name, ids))
        ncards = len(ids)
        assert ncards > 0, ncards
        if name in cards_to_skip:
            model.log.warning('skipping DYNAMIC-%s' % name)
            continue

        #if nmaterials == 0:
            #continue
        try:
            func = DYNAMIC_MAP[name]
        except KeyError:  # pragma: no cover
            raise NotImplementedError(name)

        nbytes = func(model, name, ids, ncards, op2_file, op2_ascii, endian,
                      nastran_format=nastran_format, size=size)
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
    #-------------------------------------


def write_delay(model: BDF | OP2Geom, name: str,
                delay_ids: list[int], ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    DELAY(37,18,183) - Record 3

    1 SID I  Set identification number
    2 P   I  Grid, scalar, or extra point identification number
    3 C   I  Component number
    4 T   RS Time delay

    """
    key = (37, 18, 183)
    structi = struct_size(endian + b'3if', size)

    ncards = 0
    for delay_id in delay_ids:
        delay = model.delays[delay_id]
        ncards += len(delay.nodes)
    nvalues = 4 * ncards
    nbytes = write_block(op2_file, op2_ascii, nvalues + 3, key, size=size)

    for delay_id in delay_ids:
        delay = model.delays[delay_id]
        #sid, nodes, components, delays = out
        sid = delay.sid
        for nid, comp, delay in zip(delay.nodes, delay.components, delay.delays):
            data = [sid, nid, comp, delay]
            assert None not in data, data
            op2_ascii.write(f'  DELAY data={data}\n')
            op2_file.write(structi.pack(*data))
    return nbytes

def write_dphase(model: BDF | OP2Geom, name: str,
                dphase_ids: list[int], ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    DPHASE(77,19,184) - Record 5

    1 SID I Load set identification number
    2 P   I Grid, scalar, or extra point identification number
    3 C   I Component number
    4 TH  RS Phase lead

    """
    key = (77, 19, 184)
    structi = struct_size(endian + b'3if', size)

    ncards = 0
    for dphase_id in dphase_ids:
        dphase = model.dphases[dphase_id]
        ncards += len(dphase.nodes)
    nvalues = 4 * ncards
    nbytes = write_block(op2_file, op2_ascii, nvalues + 3, key, size=size)

    for dphase_id in dphase_ids:
        dphase = model.dphases[dphase_id]
        sid = dphase.sid
        for nid, comp, phase_lead in zip(dphase.nodes, dphase.components, dphase.phase_leads):
            data = [sid, nid, comp, phase_lead]
            assert None not in data, data
            op2_ascii.write(f'  DPHASE data={data}\n')
            op2_file.write(structi.pack(*data))
    return nbytes

def write_eigrl(model: BDF | OP2Geom, name: str,
                eigrl_ids: list[int], ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    EIGRL(308,8,348) - Record 11

    1 SID     I Set identification number
    2 V1     RS Lower bound of frequency range of interest
    3 V2     RS Upper bound of frequency range of interest
    4 ND      I Number of desired eigenvectors
    5 MSGLVL  I Diagnostic level
    6 MAXSET  I Number of vectors in block or set
    7 SHFSCL RS Estimate of first flexible mode
    8 FLAG1   I V1 specification flag (0 = specified, -1 = blank)
    9 FLAG2   I V2 specification flag (1 = specified, -1 = blank)
    10 NORM(2) CHAR4 Method for normalizing eigenvectors
    12 ALPH  RS Constant for quadratic frequency segment distribution
    13-27         NX 2412 pads each entry with 15 blank words (no NUMS/Fi)

    Notes
    -----
    The ALPH/NUMS/Fi options aren't written (a warning is logged).
    """
    key = (308, 8, 348)
    structi = struct_size(endian + b'i 2f 3i f 2i 8s f 60s', size)
    nvalues = 27 * ncards
    nbytes = write_block(op2_file, op2_ascii, nvalues + 3, key, size=size)
    for eigrl_id in eigrl_ids:
        eigrl = model.methods[eigrl_id]
        if eigrl.options:
            model.log.warning(f'EIGRL {eigrl_id}: options={eigrl.options} are not written to the OP2')
        flag1 = -1 if eigrl.v1 is None else 0
        flag2 = -1 if eigrl.v2 is None else 1
        norm = (eigrl.norm or 'MASS').encode('latin1')
        data = [eigrl.sid,
                0.0 if eigrl.v1 is None else eigrl.v1,
                0.0 if eigrl.v2 is None else eigrl.v2,
                eigrl.nd or 0, eigrl.msglvl or 0, eigrl.maxset or 0,
                eigrl.shfscl or 0.0, flag1, flag2, b'%-8s' % norm, 0.0, b' ' * 60]
        op2_ascii.write(f'  EIGRL data={data[:-1]}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_freq1(model: BDF | OP2Geom, name: str,
                freqs: list, ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    FREQ1(1007,10,125) - Record 14

    1 SID I  Set identification number
    2 F1  RS First frequency
    3 DF  RS Frequency increment
    4 NDF I  Number of frequency increments
    """
    key = (1007, 10, 125)
    structi = struct_size(endian + b'iffi', size)
    nbytes = write_block(op2_file, op2_ascii, 4 * ncards + 3, key, size=size)
    for freq in freqs:
        data = [freq.sid, freq.f1, freq.df, freq.ndf]
        op2_ascii.write(f'  FREQ1 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def _int_or_float(value: int | float | None) -> tuple[int, float]:
    """(id, value) pair for the 'if VALUEI = 0, constant VALUER' fields"""
    if value is None:
        return 0, 0.0
    if isinstance(value, float):
        return 0, value
    return int(value), 0.0


def write_rload1(model: BDF | OP2Geom, name: str,
                 rload1s: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    RLOAD1(5107,51,131) - Record 26

    NX
    1 SID      I Load set identification number
    2 DAREA    I DAREA Bulk Data entry identification number
    3 DELAYI   I DELAY Bulk Data entry identification number
    4 DPHASEI  I DPHASE Bulk Data entry identification number
    5 TCI      I TABLEDi Bulk Data entry identification number for C(f)
    6 TDI      I TABLEDi Bulk Data entry identification number for D(f)
    7 TYPE     I Nature of the dynamic excitation
    8 DELAYR  RS If DELAYI = 0, constant value for delay
    9 DPHASER RS If DPHASEI = 0, constant value for phase
    10 TCR    RS If TCI = 0, constant value for C(f)
    11 TDR    RS If TDI = 0, constant value for D(f)
    """
    key = (5107, 51, 131)
    structi = struct_size(endian + b'7i 4f', size)
    nbytes = write_block(op2_file, op2_ascii, 11 * ncards + 3, key, size=size)
    for rload1 in rload1s:
        delayi, delayr = _int_or_float(rload1.delay)
        dphasei, dphaser = _int_or_float(rload1.dphase)
        tci, tcr = _int_or_float(rload1.tc)
        tdi, tdr = _int_or_float(rload1.td)
        load_type = RLOAD_TYPE_TO_INT.get(rload1.Type, rload1.Type)
        data = [rload1.sid, rload1.excite_id, delayi, dphasei, tci, tdi, load_type,
                delayr, dphaser, tcr, tdr]
        op2_ascii.write(f'  RLOAD1 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_randps(model: BDF | OP2Geom, name: str,
                 randpss: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    RANDPS(2107,21,195)

    NX
    1 SID   I Set identification number
    2 J     I Subcase identification number of the excited set
    3 K     I Subcase identification number of the applied load set
    4 X    RS X component
    5 Y    RS Y component
    6 TIDI  I Identification number of a TABRNDi entry that defines G(f)
    7 TIDR RS If TIDI = 0, constant value for G(f)
    """
    key = (2107, 21, 195)
    if nastran_format == 'msc':
        # MSC: SID, J, K, X, Y, TID (6 words; no constant G(f) slot)
        structi = struct_size(endian + b'3i 2f i', size)
        nbytes = write_block(op2_file, op2_ascii, 6 * ncards + 3, key, size=size)
        for randps in randpss:
            if not isinstance(randps.tid, integer_types):  # pragma: no cover
                raise NotImplementedError(f'RANDPS sid={randps.sid}: constant G(f)={randps.tid} '
                                          'is not supported by the MSC OP2 record')
            data = [randps.sid, randps.j, randps.k, randps.x, randps.y, randps.tid]
            op2_ascii.write(f'  RANDPS data={data}\n')
            op2_file.write(structi.pack(*data))
        return nbytes

    structi = struct_size(endian + b'3i 2f if', size)
    nbytes = write_block(op2_file, op2_ascii, 7 * ncards + 3, key, size=size)
    for randps in randpss:
        tidi, tidr = _int_or_float(randps.tid)
        data = [randps.sid, randps.j, randps.k, randps.x, randps.y, tidi, tidr]
        op2_ascii.write(f'  RANDPS data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def _dload_type_to_int(card_type: str, load_type: int | str) -> int:
    """converts the TYPE field of an RLOADi/TLOADi to the OP2 integer flag"""
    if isinstance(load_type, int):
        return load_type
    try:
        return RLOAD_TYPE_TO_INT[load_type]
    except KeyError:  # pragma: no cover
        raise NotImplementedError(f'{card_type}: Type={load_type!r}')

def _write_int_float_block(name: str, key: tuple[int, int, int],
                           values: list[int | float | bytes], fmt: bytes,
                           op2_file: BinaryIO, op2_ascii, endian: bytes, size: int=4) -> int:
    """writes a variable length record whose packing format is already built"""
    nvalues = Struct(endian + fmt).size // 4  # 32-bit words
    nbytes = write_block(op2_file, op2_ascii, nvalues + 3, key, size=size)
    op2_file.write(struct_size(endian + fmt, size).pack(*values))
    return nbytes

def write_acpnvel(model: BDF | OP2Geom, name: str,
                  acpnvels: list, ncards: int,
                  op2_file: BinaryIO, op2_ascii, endian: bytes,
                  nastran_format: str='nx', size: int=4) -> int:
    """
    ACPNVEL(5507,55,650) - NX acoustic normal velocity load
    11 words: [sid, form_int, scale, real_f, real_tid, imag_f, imag_tid, bsurfs_id, 0, 0, 0]
    """
    key = (5507, 55, 650)
    structi = struct_size(endian + b'2i 2f i f i 4i', size)
    nbytes = write_block(op2_file, op2_ascii, 11 * ncards + 3, key, size=size)
    for acpnvel in acpnvels:
        form = 0 if acpnvel.form == 'REAL' else 1
        real_tid, real_f = _int_or_float(acpnvel.real)
        imag_tid, imag_f = _int_or_float(acpnvel.imag)
        data = [acpnvel.sid, form, acpnvel.scale, real_f, real_tid, imag_f, imag_tid,
                acpnvel.bsurfs_id, 0, 0, 0]
        op2_ascii.write(f'  ACPNVEL data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes


def write_acpole1(model: BDF | OP2Geom, name: str,
                  acpole1s: list, ncards: int,
                  op2_file: BinaryIO, op2_ascii, endian: bytes,
                  nastran_format: str='nx', size: int=4) -> int:
    """
    ACPOLE1(5607,56,651) - NX acoustic monopole source
    15 words: [sid, stype_int, form_int, scale, real_f, real_tid, imag_f, imag_tid, cid, x, y, z, 0, 0, 0]
    """
    key = (5607, 56, 651)
    stype_map = {'AMP': 1, 'POWER': 2, 'VVEL': 3, 'VACC': 4}
    structi = struct_size(endian + b'3i 2f i f 2i 3f 3i', size)
    nbytes = write_block(op2_file, op2_ascii, 15 * ncards + 3, key, size=size)
    for acpole1 in acpole1s:
        stype = stype_map[acpole1.source_type]
        form = 0 if acpole1.form == 'REAL' else 1
        real_tid, real_f = _int_or_float(acpole1.real)
        imag_tid, imag_f = _int_or_float(acpole1.imag)
        data = [acpole1.sid, stype, form, acpole1.scale,
                real_f, real_tid, imag_f, imag_tid,
                acpole1.cid, *acpole1.xyz, 0, 0, 0]
        op2_ascii.write(f'  ACPOLE1 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes


def write_acpole2(model: BDF | OP2Geom, name: str,
                  acpole2s: list, ncards: int,
                  op2_file: BinaryIO, op2_ascii, endian: bytes,
                  nastran_format: str='nx', size: int=4) -> int:
    """
    ACPOLE2(5707,58,652) - NX acoustic dipole source
    25 words: [sid, form_int, cid1, x, y, z, cid2,
               sx, rx_f, rx_t, ix_f, ix_t,
               sy, ry_f, ry_t, iy_f, iy_t,
               sz, rz_f, rz_t, iz_f, iz_t, 0, 0, 0]
    """
    key = (5707, 58, 652)
    structi = struct_size(endian + b'3i 3f i 2f i f i 2f i f i 2f i f i 3i', size)
    nbytes = write_block(op2_file, op2_ascii, 25 * ncards + 3, key, size=size)
    for acpole2 in acpole2s:
        form = 0 if acpole2.form == 'REAL' else 1
        rx_t, rx_f = _int_or_float(acpole2.real[0])
        ix_t, ix_f = _int_or_float(acpole2.imag[0])
        ry_t, ry_f = _int_or_float(acpole2.real[1])
        iy_t, iy_f = _int_or_float(acpole2.imag[1])
        rz_t, rz_f = _int_or_float(acpole2.real[2])
        iz_t, iz_f = _int_or_float(acpole2.imag[2])
        data = [acpole2.sid, form, acpole2.cid1, *acpole2.xyz, acpole2.cid2,
                acpole2.scale[0], rx_f, rx_t, ix_f, ix_t,
                acpole2.scale[1], ry_f, ry_t, iy_f, iy_t,
                acpole2.scale[2], rz_f, rz_t, iz_f, iz_t,
                0, 0, 0]
        op2_ascii.write(f'  ACPOLE2 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes


def write_acplnw(model: BDF | OP2Geom, name: str,
                 acplnws: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    ACPLNW(5807,59,653)

    1 SID      I Load set identification number
    2 FORM     I Complex format: 0 for real/imaginary, 1 for magnitude/phase
    3 A1      RS Scale factor 1
    4 TRTM    RS Real part or magnitude of plane wave
    5 TIDTRTM  I TABLEDi id for the real part or magnitude
    6 TITP    RS Imaginary part or phase (in degrees) of plane wave
    7 TIDTITP  I TABLEDi id for the imaginary part or phase
    8 CID1     I Coordinate system for the location of the source
    9-11 X/Y/Z RS Location of the plane wave source
    12 CID2    I Coordinate system for the direction of the plane wave
    13-15 N    RS Direction cosines of the plane wave
    16 UNDEF(3) None
    """
    key = (5807, 59, 653)
    structi = struct_size(endian + b'2i 2f if 2i 3f i 3f 3i', size)
    nbytes = write_block(op2_file, op2_ascii, 18 * ncards + 3, key, size=size)
    for acplnw in acplnws:
        form = 0 if acplnw.form == 'REAL' else 1
        tid_real, real = _int_or_float(acplnw.real)
        tid_imag, imag = _int_or_float(acplnw.imag)
        data = [acplnw.sid, form, acplnw.scale, real, tid_real, imag, tid_imag,
                acplnw.cid1, *acplnw.xyz, acplnw.cid2, *acplnw.nxyz, 0, 0, 0]
        op2_ascii.write(f'  ACPLNW data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_acsrce(model: BDF | OP2Geom, name: str,
                 acsrces: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    ACSRCE(5307,53,379)

    NX
    1 SID      I Load set identification number
    2 DAREA    I DAREA Bulk Data entry identification number
    3 DPHASEI  I DPHASE Bulk Data entry identification number
    4 DELAYI   I DELAY Bulk Data entry identification number
    5 TCI      I TABLEDi id for the power, P(f)
    6 RHO     RS Density of the fluid
    7 B       RS Bulk modulus of the fluid
    8 DELAYR  RS If DELAYI  = 0, constant value for delay
    9 DPHASER RS If DPHASEI = 0, constant value for phase
    10 TCR    RS If TCI     = 0, constant value for the power
    """
    key = (5307, 53, 379)
    structi = struct_size(endian + b'5i 5f', size)
    nbytes = write_block(op2_file, op2_ascii, 10 * ncards + 3, key, size=size)
    for acsrce in acsrces:
        delayi, delayr = _int_or_float(acsrce.delay)
        dphasei, dphaser = _int_or_float(acsrce.dphase)
        tci, tcr = _int_or_float(acsrce.power)
        data = [acsrce.sid, acsrce.excite_id, dphasei, delayi, tci,
                acsrce.rho, acsrce.b, delayr, dphaser, tcr]
        op2_ascii.write(f'  ACSRCE data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_darea(model: BDF | OP2Geom, name: str,
                dareas: list, ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    DAREA(27,17,182) - Record 2

    1 SID I  Load set identification number
    2 P   I  Grid, scalar, or extra point identification number
    3 C   I  Component number
    4 A   RS Scale factor
    """
    key = (27, 17, 182)
    structi = struct_size(endian + b'3if', size)
    nentries = sum(len(darea.nodes) for darea in dareas)
    nbytes = write_block(op2_file, op2_ascii, 4 * nentries + 3, key, size=size)
    for darea in dareas:
        for nid, comp, scale in zip(darea.nodes, darea.components, darea.scales):
            data = [darea.sid, nid, int(comp), scale]
            op2_ascii.write(f'  DAREA data={data}\n')
            op2_file.write(structi.pack(*data))
    return nbytes

def write_dload(model: BDF | OP2Geom, name: str,
                dloads: list, ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    DLOAD(57,5,123) - Record 4

    1 SID  I Load set identification number
    2 S   RS Overall scale factor
    3 SI  RS Scale factor i
    4 LI   I Load set identification number i
    Words 3 through 4 repeat until (-1,-1) occurs
    """
    key = (57, 5, 123)
    fmt = b''
    values = []
    for dload in dloads:
        nloads = len(dload.load_ids)
        fmt += b'if' + b'fi' * nloads + b'2i'
        values.extend([dload.sid, dload.scale])
        for scale, load_id in zip(dload.scale_factors, dload.load_ids):
            values.extend([scale, load_id])
        values.extend([-1, -1])
        op2_ascii.write(f'  DLOAD sid={dload.sid} scale={dload.scale} '
                        f'scale_factors={dload.scale_factors} load_ids={dload.load_ids}\n')
    return _write_int_float_block(name, key, values, fmt, op2_file, op2_ascii, endian,
                                  size=size)

def write_eigb(model: BDF | OP2Geom, name: str,
               eigb_ids: list[int], ncards: int,
               op2_file: BinaryIO, op2_ascii, endian: bytes,
               nastran_format: str='nx', size: int=4) -> int:
    """
    EIGB(107,1,86) - Record 7

    1 SID           I Set identification number
    2 METHOD(2) CHAR4 Method of eigenvalue extraction
    4 L1           RS Lower bound of eigenvalue range of interest
    5 L2           RS Upper bound of eigenvalue range of interest
    6 NEP           I Estimate of number of roots in positive range
    7 NDP           I Desired number of positive roots
    8 NDN           I Desired number of negative roots
    9 UNDEF None
    10 NORM(2)  CHAR4 Method for normalizing eigenvectors
    12 G            I Grid or scalar point identification number
    13 C            I Component number
    14 UNDEF(5) None
    """
    key = (107, 1, 86)
    structi = struct_size(endian + b'i 8s 2f 4i 8s 7i', size)
    nbytes = write_block(op2_file, op2_ascii, 18 * ncards + 3, key, size=size)
    for eigb_id in eigb_ids:
        eigb = model.methods[eigb_id]
        data = [eigb.sid, b'%-8s' % eigb.method.encode('latin1'),
                eigb.L1, eigb.L2, eigb.nep or 0, eigb.ndp or 0, eigb.ndn or 0, 0,
                b'%-8s' % (eigb.norm or 'MAX').encode('latin1'),
                eigb.G or 0, int(eigb.C or 0), 0, 0, 0, 0, 0]
        op2_ascii.write(f'  EIGB data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_eigc(model: BDF | OP2Geom, name: str,
               eigc_ids: list[int], ncards: int,
               op2_file: BinaryIO, op2_ascii, endian: bytes,
               nastran_format: str='nx', size: int=4) -> int:
    """
    EIGC(207,2,87) - Record 8

    1 SID           I Load set identification number
    2 METHOD(2) CHAR4 Method of eigenvalue extraction
    4 NORM(2)   CHAR4 Method for normalizing eigenvectors
    6 G             I Grid or scalar point identification number
    7 C             I Component number
    8 E            RS Convergence criterion
    9 ND1           I Number of desired eigenvectors
    10 CONTFLG      I Continuation flag
    CONTFLG=0 With continuation
      11 AAJ RS Location of A on real axis
      12 WAJ RS Location of A on imaginary axis
      13 ABJ RS Location of B on real axis
      14 WBJ RS Location of B on imaginary axis
      15 LJ  RS Width of search region
      16 NEJ  I Number of estimated roots
      17 NDJ  I Number of desired eigenvectors
      Words 11 through 17 repeat until (-1,-1,-1,-1,-1,-1,-1) occurs
    CONTFLG=-1 Without continuation

    Notes
    -----
    The CLAN block-size form of the continuation (MBLKSZ, IBLKSZ, KSTEPS, NJI)
    has no slots in this record, so those rows aren't written (a warning is
    logged).
    """
    key = (207, 2, 87)
    fmt = b''
    values = []
    for eigc_id in eigc_ids:
        eigc = model.cMethods[eigc_id]
        rows = list(zip(eigc.alphaAjs, eigc.omegaAjs, eigc.alphaBjs, eigc.omegaBjs,
                        eigc.LJs, eigc.NEJs, eigc.NDJs))
        if len(eigc.alphaAjs) != len(rows):
            model.log.warning(f'EIGC {eigc_id}: method={eigc.method!r} block-size '
                              'continuation rows are not written to the OP2')
            rows = []
        contflg = 0 if rows else -1
        fmt += b'i 8s 8s 2i f 2i'
        values.extend([
            eigc.sid,
            b'%-8s' % eigc.method.encode('latin1'),
            b'%-8s' % (eigc.norm or 'MAX').encode('latin1'),
            eigc.G or 0, int(eigc.C or 0),
            0.0 if eigc.epsilon is None else eigc.epsilon,
            eigc.neigenvalues or 0, contflg])
        for (aaj, waj, abj, wbj, lj, nej, ndj) in rows:
            fmt += b'5f 2i'
            values.extend([aaj, waj, abj, wbj, lj, nej, ndj])
        if rows:
            fmt += b'7i'
            values.extend([-1] * 7)
        op2_ascii.write(f'  EIGC sid={eigc.sid} method={eigc.method} nrows={len(rows)}\n')
    return _write_int_float_block(name, key, values, fmt, op2_file, op2_ascii, endian,
                                  size=size)

def write_eigp(model: BDF | OP2Geom, name: str,
               eigp_ids: list[int], ncards: int,
               op2_file: BinaryIO, op2_ascii, endian: bytes,
               nastran_format: str='nx', size: int=4) -> int:
    """
    EIGP(257,4,158) - Record 9

    1 SID    I Load set identification number
    2 ALPHA RS Location of pole on real axis
    3 OMEGA RS Location of pole on imaginary axis
    4 M      I Multiplicity of complex root at pole

    Notes
    -----
    Each pole is one entry, so an EIGP with 2 poles is written as 2 entries.
    """
    key = (257, 4, 158)
    structi = struct_size(endian + b'i2fi', size)
    poles = []
    for eigp_id in eigp_ids:
        eigp = model.cMethods[eigp_id]
        poles.append([eigp.sid, eigp.alpha1, eigp.omega1, eigp.m1])
        if eigp.alpha2 is not None:
            poles.append([eigp.sid, eigp.alpha2, eigp.omega2, eigp.m2])
    nbytes = write_block(op2_file, op2_ascii, 4 * len(poles) + 3, key, size=size)
    for data in poles:
        op2_ascii.write(f'  EIGP data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_eigr(model: BDF | OP2Geom, name: str,
               eigr_ids: list[int], ncards: int,
               op2_file: BinaryIO, op2_ascii, endian: bytes,
               nastran_format: str='nx', size: int=4) -> int:
    """
    EIGR(307,3,85) - Record 10

    1 SID I Set identification number
    2 METHOD(2) CHAR4 Method of eigenvalue extraction
    4 F1 RS Lower bound of frequency range of interest
    5 F2 RS Upper bound of frequency range of interest
    6 NE  I Number of estimated roots
    7 ND  I Number of desired roots
    8 UNDEF(2) None
    10 NORM(2) CHAR4 Method for normalizing eigenvectors
    12 G  I Grid or scalar point identification number
    13 C  I Component number
    14 UNDEF(5) None

    Notes
    -----
    CRIT has no slot in the record, so it isn't written.
    """
    key = (307, 3, 85)
    structi = struct_size(endian + b'i 8s 2f 4i 8s 7i', size)
    nbytes = write_block(op2_file, op2_ascii, 18 * ncards + 3, key, size=size)
    for eigr_id in eigr_ids:
        eigr = model.methods[eigr_id]
        data = [eigr.sid, b'%-8s' % eigr.method.encode('latin1'),
                eigr.f1 or 0.0, eigr.f2 or 0.0, eigr.ne or 0, eigr.nd or 0, 0, 0,
                b'%-8s' % (eigr.norm or 'MASS').encode('latin1'),
                eigr.G or 0, int(eigr.C or 0), 0, 0, 0, 0, 0]
        op2_ascii.write(f'  EIGR data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_epoint(model: BDF | OP2Geom, name: str,
                 epoint_ids: list[int], ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """EPOINT(707,7,124) - Record 12; one extra point id per word"""
    key = (707, 7, 124)
    nbytes = write_block(op2_file, op2_ascii, ncards + 3, key, size=size)
    op2_ascii.write(f'  EPOINT ids={epoint_ids}\n')
    op2_file.write(pack_size(endian + b'%ii' % ncards, size, *epoint_ids))
    return nbytes

def write_freq(model: BDF | OP2Geom, name: str,
               freqs: list, ncards: int,
               op2_file: BinaryIO, op2_ascii, endian: bytes,
               nastran_format: str='nx', size: int=4) -> int:
    """
    FREQ(1307,13,126) - Record 13

    1 SID I  Set identification number
    2 F   RS Frequency
    Word 2 repeats until -1 occurs
    """
    key = (1307, 13, 126)
    fmt = b''
    values = []
    for freq in freqs:
        nfreqs = len(freq.freqs)
        fmt += b'i %if i' % nfreqs
        values.extend([freq.sid, *freq.freqs.tolist(), -1])
        op2_ascii.write(f'  FREQ sid={freq.sid} freqs={freq.freqs.tolist()}\n')
    return _write_int_float_block(name, key, values, fmt, op2_file, op2_ascii, endian,
                                  size=size)

def write_freq2(model: BDF | OP2Geom, name: str,
                freqs: list, ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    FREQ2(1107,11,166) - Record 15

    1 SID  I Set identification number
    2 F1  RS First frequency
    3 F2  RS Last frequency
    4 NF   I Number of logarithmic intervals
    """
    key = (1107, 11, 166)
    structi = struct_size(endian + b'iffi', size)
    nbytes = write_block(op2_file, op2_ascii, 4 * ncards + 3, key, size=size)
    for freq in freqs:
        data = [freq.sid, freq.f1, freq.f2, freq.nf]
        op2_ascii.write(f'  FREQ2 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

FREQ3_TYPE_MAP = {'LINEAR': b'LINE', 'LOG': b'LOG '}

def write_freq3(model: BDF | OP2Geom, name: str,
                freqs: list, ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    FREQ3(1407,14,39) - Record 16

    1 SID      I Set identification number
    2 F1      RS Lower bound of modal frequency range
    3 F2      RS Upper bound of modal frequency range
    4 TYPE CHAR4 Type of interpolation: LINE or LOG
    5 NEF      I Number of frequencies
    6 BIAS    RS Clustering bias parameter
    """
    key = (1407, 14, 39)
    structi = struct_size(endian + b'i 2f 4s if', size)
    nbytes = write_block(op2_file, op2_ascii, 6 * ncards + 3, key, size=size)
    for freq in freqs:
        data = [freq.sid, freq.f1, freq.f2, FREQ3_TYPE_MAP[freq.freq_type],
                freq.nef, freq.cluster]
        op2_ascii.write(f'  FREQ3 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_freq4(model: BDF | OP2Geom, name: str,
                freqs: list, ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    FREQ4(1507,15,40) - Record 17

    1 SID   I Set identification number
    2 F1   RS Lower bound of modal frequency range
    3 F2   RS Upper bound of modal frequency range
    4 FSPD RS Frequency spread
    5 NFM   I Number of evenly spaced frequencies per spread
    """
    key = (1507, 15, 40)
    structi = struct_size(endian + b'i 3f i', size)
    nbytes = write_block(op2_file, op2_ascii, 5 * ncards + 3, key, size=size)
    for freq in freqs:
        data = [freq.sid, freq.f1, freq.f2, freq.fspread, freq.nfm]
        op2_ascii.write(f'  FREQ4 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_freq5(model: BDF | OP2Geom, name: str,
                freqs: list, ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    FREQ5(1607,16,41) - Record 18

    1 SID  I Load set identification number
    2 F1  RS Lower bound of modal frequency range
    3 F2  RS Upper bound of modal frequency range
    4 FRI RS Fractions of natural frequencies
    Word 4 repeats until -1 occurs
    """
    key = (1607, 16, 41)
    fmt = b''
    values = []
    for freq in freqs:
        nfractions = len(freq.fractions)
        fmt += b'i 2f %if i' % nfractions
        values.extend([freq.sid, freq.f1, freq.f2, *freq.fractions, -1])
        op2_ascii.write(f'  FREQ5 sid={freq.sid} f1={freq.f1} f2={freq.f2} '
                        f'fractions={list(freq.fractions)}\n')
    return _write_int_float_block(name, key, values, fmt, op2_file, op2_ascii, endian,
                                  size=size)

def write_randt1(model: BDF | OP2Geom, name: str,
                 randt1s: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    RANDT1(2207,22,196)

    1 SID  I  Set identification number
    2 N    I  Number of time lag intervals
    3 TO   RS Starting time lag
    4 TMAX RS Maximum time lag
    """
    key = (2207, 22, 196)
    structi = struct_size(endian + b'2i 2f', size)
    nbytes = write_block(op2_file, op2_ascii, 4 * ncards + 3, key, size=size)
    for randt1 in randt1s:
        data = [randt1.sid, randt1.n, randt1.t0, randt1.tmax]
        op2_ascii.write(f'  RANDT1 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_rcross(model: BDF | OP2Geom, name: str,
                 rcrosses: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    RCROSS(3201,24,54)

    1 SID       I Case control RCROSS id
    2 RTYPE1 CHAR4 Response type 1 (DISP, VELO, ACCE, OLOA, SPCF, MPCF,
                   STRE, STRA, FORC, PRES)
    3 ID1       I Element, grid, or scalar point id 1
    4 COMP1     I Component/item code 1
    5 RTYPE2 CHAR4 Response type 2
    6 ID2       I Element, grid, or scalar point id 2
    7 COMP2     I Component/item code 2
    8 CURID     I Curve id

    Notes
    -----
    A blank RTYPE1/RTYPE2 takes the other one, so it's written filled in
    (the reader doesn't accept a blank type).
    """
    key = (3201, 24, 54)
    structi = struct_size(endian + b'i 4s 2i 4s 2i i', size)
    nbytes = write_block(op2_file, op2_ascii, 8 * ncards + 3, key, size=size)
    for rcross in rcrosses:
        rtype1 = rcross.rtype1 or rcross.rtype2
        rtype2 = rcross.rtype2 or rcross.rtype1
        data = [rcross.sid, b'%-4s' % rtype1[:4].encode('latin1'), rcross.id1, rcross.comp1,
                b'%-4s' % rtype2[:4].encode('latin1'), rcross.id2, rcross.comp2,
                rcross.curid or 0]
        op2_ascii.write(f'  RCROSS data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_rload2(model: BDF | OP2Geom, name: str,
                 rload2s: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    RLOAD2(5207,52,132) - Record 27

    NX
    1 SID     I  Load set identification number
    2 DAREA   I  DAREA Bulk Data entry identification number
    3 DELAYI  I  DELAY Bulk Data entry identification number
    4 DPHASEI I  DPHASE Bulk Data entry identification number
    5 TBI     I  TABLEDi Bulk Data entry identification number for B(f)
    6 TPI     I  TABLEDi Bulk Data entry identification number for Phi(f)
    7 TYPE    I  Nature of the dynamic excitation
    8 DELAYR  RS If DELAYI = 0, constant value for delay
    9 DPHASER RS If DPHASEI = 0, constant value for phase
    10 TBR    RS If TBI = 0, constant value for B(f)
    11 TPR    RS If TPI = 0, constant value for PHI(f)
    """
    key = (5207, 52, 132)
    if nastran_format == 'msc':
        # MSC: SID, DAREA, DPHASE, DELAY, TB, TP, TYPE, T, PH (9 words)
        structi = struct_size(endian + b'7i 2f', size)
        nbytes = write_block(op2_file, op2_ascii, 9 * ncards + 3, key, size=size)
        for rload2 in rload2s:
            delayi, delayr = _int_or_float(rload2.delay)
            dphasei, dphaser = _int_or_float(rload2.dphase)
            tbi = rload2.tb if isinstance(rload2.tb, integer_types) else 0
            tpi = rload2.tp if isinstance(rload2.tp, integer_types) else 0
            load_type = _dload_type_to_int('RLOAD2', rload2.Type)
            data = [rload2.sid, rload2.excite_id, dphasei, delayi, tbi, tpi, load_type,
                    delayr, dphaser]
            op2_ascii.write(f'  RLOAD2 data={data}\n')
            op2_file.write(structi.pack(*data))
        return nbytes

    structi = struct_size(endian + b'7i 4f', size)
    nbytes = write_block(op2_file, op2_ascii, 11 * ncards + 3, key, size=size)
    for rload2 in rload2s:
        delayi, delayr = _int_or_float(rload2.delay)
        dphasei, dphaser = _int_or_float(rload2.dphase)
        tbi, tbr = _int_or_float(rload2.tb)
        tpi, tpr = _int_or_float(rload2.tp)
        load_type = _dload_type_to_int('RLOAD2', rload2.Type)
        data = [rload2.sid, rload2.excite_id, delayi, dphasei, tbi, tpi, load_type,
                delayr, dphaser, tbr, tpr]
        op2_ascii.write(f'  RLOAD2 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_tf(model: BDF | OP2Geom, name: str,
             tfs: list, ncards: int,
             op2_file: BinaryIO, op2_ascii, endian: bytes,
             nastran_format: str='nx', size: int=4) -> int:
    """
    TF(6207,62,136) - Record 32

    1 SID  I Set identification number
    2 GD   I Grid, scalar, or extra point id of the dependent DOF
    3 CD   I Component number of the dependent DOF
    4 B0  RS Transfer function coefficients
    5 B1  RS
    6 B2  RS
    7 G    I Grid, scalar, or extra point id of an independent DOF
    8 C    I Component number of an independent DOF
    9 A0  RS Transfer function coefficients
    10 A1 RS
    11 A2 RS
    Words 7 through 11 repeat until (-1,-1,-1,-1,-1) occurs
    """
    key = (6207, 62, 136)
    fmt = b''
    values = []
    for tf in tfs:
        fmt += b'3i 3f'
        values.extend([tf.sid, tf.nid0, int(tf.c), tf.b0, tf.b1, tf.b2])
        for nid, comp, (a0, a1, a2) in zip(tf.nids, tf.components, tf.a):
            fmt += b'2i 3f'
            values.extend([nid, int(comp), a0, a1, a2])
        fmt += b'5i'
        values.extend([-1] * 5)
        op2_ascii.write(f'  TF sid={tf.sid} nid0={tf.nid0} nrows={len(tf.nids)}\n')
    return _write_int_float_block(name, key, values, fmt, op2_file, op2_ascii, endian,
                                  size=size)

def write_tic(model: BDF | OP2Geom, name: str,
              tics: list, ncards: int,
              op2_file: BinaryIO, op2_ascii, endian: bytes,
              nastran_format: str='nx', size: int=4) -> int:
    """
    TIC(6607,66,137) - Record 33

    1 SID I Load set identification number
    2 G   I Grid, scalar, or extra point identification number
    3 C   I Component number for point GD
    4 U0 RS Initial displacement
    5 V0 RS Initial velocity
    """
    key = (6607, 66, 137)
    structi = struct_size(endian + b'3i 2f', size)
    nentries = sum(len(tic.nodes) for tic in tics)
    nbytes = write_block(op2_file, op2_ascii, 5 * nentries + 3, key, size=size)
    for tic in tics:
        for nid, comp, u0, v0 in zip(tic.nodes, tic.components, tic.u0, tic.v0):
            data = [tic.sid, nid, int(comp), u0, v0]
            op2_ascii.write(f'  TIC data={data}\n')
            op2_file.write(structi.pack(*data))
    return nbytes

def write_tload1(model: BDF | OP2Geom, name: str,
                 tload1s: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    TLOAD1(7107,71,138) - Record 37

    NX
    1 SID     I Load set identification number
    2 DAREA   I DAREA Bulk Data entry identification number
    3 DELAYI  I DELAY Bulk Data entry identification number
    4 TYPE    I Nature of the dynamic excitation
    5 TID     I Identification number of TABLEDi entry that gives F(t)
    6 DELAYR RS If DELAYI = 0, constant value for delay
    7 US0    RS Initial displacement factor for enforced motion
    8 VS0    RS Initial velocity factor for enforced motion

    Notes
    -----
    The NX 2412 QRG lists 6 words, but NX 2412 writes 8 (32/64-bit
    OP2s in models/op2fmt64); a blank US0/VS0 is written as -1.0e10.
    The record has no slot for a constant F, so a TLOAD1 with a real TID
    (constant F) is skipped in write_dynamic (a warning is logged).
    MSC uses the same 8 word layout, but writes a blank US0/VS0 as 0.0.
    """
    key = (7107, 71, 138)
    structi = struct_size(endian + b'5i 3f', size)
    nbytes = write_block(op2_file, op2_ascii, 8 * ncards + 3, key, size=size)
    for tload1 in tload1s:
        delayi, delayr = _int_or_float(tload1.delay)
        load_type = _dload_type_to_int('TLOAD1', tload1.Type)
        # NX writes a blank US0/VS0 as -1.0e10; MSC writes 0.0
        blank = 0.0 if nastran_format == 'msc' else -1.0e10
        us0 = blank if tload1.us0 is None else tload1.us0
        vs0 = blank if tload1.vs0 is None else tload1.vs0
        data = [tload1.sid, tload1.excite_id, delayi, load_type, tload1.tid, delayr,
                us0, vs0]
        op2_ascii.write(f'  TLOAD1 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_tload2(model: BDF | OP2Geom, name: str,
                 tload2s: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx', size: int=4) -> int:
    """
    TLOAD2(7207,72,139) - Record 38

    NX
    1 SID      I Load set identification number
    2 DAREA    I DAREA Bulk Data entry identification number
    3 DELAYI   I DELAY Bulk Data entry identification number
    4 TYPE     I Nature of the dynamic excitation
    5 T1      RS Time constant 1
    6 T2      RS Time constant 2
    7 F       RS Frequency
    8 P       RS Phase angle
    9 C       RS Exponential coefficient
    10 B      RS Growth coefficient
    11 DELAYR RS If DELAYI = 0, constant value for delay

    Notes
    -----
    US0/VS0 have no slot in the NX record, so nonzero values are dropped
    (a warning is logged).
    """
    key = (7207, 72, 139)
    structi = struct_size(endian + b'4i 7f', size)
    nbytes = write_block(op2_file, op2_ascii, 11 * ncards + 3, key, size=size)
    for tload2 in tload2s:
        if tload2.us0 or tload2.vs0:
            model.log.warning(f'TLOAD2 sid={tload2.sid}: us0={tload2.us0} vs0={tload2.vs0} '
                              'are not written to the OP2')
        delayi, delayr = _int_or_float(tload2.delay)
        load_type = _dload_type_to_int('TLOAD2', tload2.Type)
        t2 = tload2.T2 if tload2.T2 is not None else tload2.T1
        data = [tload2.sid, tload2.excite_id, delayi, load_type,
                tload2.T1, t2, tload2.frequency, tload2.phase, tload2.c, tload2.b,
                delayr]
        op2_ascii.write(f'  TLOAD2 data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

def write_tstep(model: BDF | OP2Geom, name: str,
                tsteps: list, ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx', size: int=4) -> int:
    """
    TSTEP(8307,83,142) - Record 39

    1 SID  I Set identification number
    2 N    I Number of time steps of value DTi
    3 DT  RS Time increment
    4 NO   I Skip factor for output
    Words 2 through 4 repeat until (-1,-1,-1) occurs
    """
    key = (8307, 83, 142)
    fmt = b''
    values = []
    for tstep in tsteps:
        fmt += b'i'
        values.append(tstep.sid)
        for ntimes, dt, no in zip(tstep.N, tstep.DT, tstep.NO):
            fmt += b'ifi'
            values.extend([ntimes, dt, no])
        fmt += b'3i'
        values.extend([-1, -1, -1])
        op2_ascii.write(f'  TSTEP sid={tstep.sid} N={tstep.N} DT={tstep.DT} NO={tstep.NO}\n')
    return _write_int_float_block(name, key, values, fmt, op2_file, op2_ascii, endian,
                                  size=size)

DYNAMIC_MAP = {
    'ACPLNW': write_acplnw,
    'ACPNVEL': write_acpnvel,
    'ACPOLE1': write_acpole1,
    'ACPOLE2': write_acpole2,
    'ACSRCE': write_acsrce,
    'DAREA': write_darea,
    'DELAY': write_delay,
    'DLOAD': write_dload,
    'DPHASE': write_dphase,
    'EIGB': write_eigb,
    'EIGC': write_eigc,
    'EIGP': write_eigp,
    'EIGR': write_eigr,
    'EIGRL': write_eigrl,
    'EPOINT': write_epoint,
    'FREQ': write_freq,
    'FREQ1': write_freq1,
    'FREQ2': write_freq2,
    'FREQ3': write_freq3,
    'FREQ4': write_freq4,
    'FREQ5': write_freq5,
    'RANDPS': write_randps,
    'RANDT1': write_randt1,
    'RCROSS': write_rcross,
    'RLOAD1': write_rload1,
    'RLOAD2': write_rload2,
    'TF': write_tf,
    'TIC': write_tic,
    'TLOAD1': write_tload1,
    'TLOAD2': write_tload2,
    'TSTEP': write_tstep,
}
