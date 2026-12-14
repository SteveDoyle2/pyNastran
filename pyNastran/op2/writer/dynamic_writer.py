"""writes the MPT/MPTS table"""
from __future__ import annotations
from collections import defaultdict
from struct import pack, Struct
from typing import BinaryIO, TYPE_CHECKING

from pyNastran.op2.tables.geom.edom import (
    DSCREEN_RTYPE_TO_INT, DRESP_FLAG_TO_RESP_MSC, DRESP_FLAG_TO_RESP_NX)
from .geom1_writer import write_geom_header, close_geom_table
from .geom4_writer import write_header_nvalues # write_header,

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
                  nastran_format: str='nx') -> None:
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
    for unused_freq_id, freqs in sorted(model.frequencies.items()):
        for freq in freqs:
            out[freq.type].append(freq)
    # RLOAD1, RANDPS, TLOAD1, ...
    for unused_sid, dloads in sorted(model.dload_entries.items()):
        for dload in dloads:
            out[dload.type].append(dload)
    # for dvgrid_id, dvgrid in sorted(model.dvgrids.items()):
    #     out['DVGRID'].append(dvgrid_id)
    # if model.doptprm:
    #     out[model.doptprm.type].append(model.doptprm)
    # if model.dtable:
    #     out[model.dtable.type].append(model.dtable)

    if nastran_format != 'nx':
        # only the NX layouts are written
        for card_type in ['RLOAD1', 'RANDPS']:
            if card_type in out:
                del out[card_type]
                model.log.warning(f'removing {card_type} in OP2 writer for nastran_format={nastran_format!r}')
    for card_type in list(out):
        if card_type not in card_types:
            del out[card_type]
            model.log.warning(f'removing {card_type} in OP2 writer')
    # other
    if len(out) == 0:
        return

    write_geom_header(b'DYNAMIC', op2_file, op2_ascii, endian=endian)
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
                      nastran_format=nastran_format)
        op2_file.write(pack('i', nbytes))
        itable -= 1
        data = [
            4, itable, 4,
            4, 1, 4,
            4, 0, 4]
        op2_file.write(pack('9i', *data))
        op2_ascii.write(str(data) + '\n')

    #-------------------------------------
    #print('itable', itable)
    close_geom_table(op2_file, op2_ascii, itable)
    #-------------------------------------


def write_delay(model: BDF | OP2Geom, name: str,
                delay_ids: list[int], ncards: int,
                op2_file: BinaryIO, op2_ascii, endian: bytes,
                nastran_format: str='nx') -> int:
    """
    DELAY(37,18,183) - Record 3

    1 SID I  Set identification number
    2 P   I  Grid, scalar, or extra point identification number
    3 C   I  Component number
    4 T   RS Time delay

    """
    key = (37, 18, 183)
    structi = Struct(endian + b'3if')

    ncards = 0
    for delay_id in delay_ids:
        delay = model.delays[delay_id]
        ncards += len(delay.nodes)
    nvalues = 4 * ncards
    nbytes = write_header_nvalues(name, nvalues, key, op2_file, op2_ascii)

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
                nastran_format: str='nx') -> int:
    """
    DPHASE(77,19,184) - Record 5

    1 SID I Load set identification number
    2 P   I Grid, scalar, or extra point identification number
    3 C   I Component number
    4 TH  RS Phase lead

    """
    key = (77, 19, 184)
    structi = Struct(endian + b'3if')

    ncards = 0
    for dphase_id in dphase_ids:
        dphase = model.dphases[dphase_id]
        ncards += len(dphase.nodes)
    nvalues = 4 * ncards
    nbytes = write_header_nvalues(name, nvalues, key, op2_file, op2_ascii)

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
                nastran_format: str='nx') -> int:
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
    structi = Struct(endian + b'i 2f 3i f 2i 8s f 60s')
    nvalues = 27 * ncards
    nbytes = write_header_nvalues(name, nvalues, key, op2_file, op2_ascii)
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
                nastran_format: str='nx') -> int:
    """
    FREQ1(1007,10,125) - Record 14

    1 SID I  Set identification number
    2 F1  RS First frequency
    3 DF  RS Frequency increment
    4 NDF I  Number of frequency increments
    """
    key = (1007, 10, 125)
    structi = Struct(endian + b'iffi')
    nbytes = write_header_nvalues(name, 4 * ncards, key, op2_file, op2_ascii)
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

RLOAD_TYPE_TO_INT = {'LOAD': 0, 'DISP': 1, 'VELO': 2, 'ACCE': 3}

def write_rload1(model: BDF | OP2Geom, name: str,
                 rload1s: list, ncards: int,
                 op2_file: BinaryIO, op2_ascii, endian: bytes,
                 nastran_format: str='nx') -> int:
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
    structi = Struct(endian + b'7i 4f')
    nbytes = write_header_nvalues(name, 11 * ncards, key, op2_file, op2_ascii)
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
                 nastran_format: str='nx') -> int:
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
    structi = Struct(endian + b'3i 2f if')
    nbytes = write_header_nvalues(name, 7 * ncards, key, op2_file, op2_ascii)
    for randps in randpss:
        tidi, tidr = _int_or_float(randps.tid)
        data = [randps.sid, randps.j, randps.k, randps.x, randps.y, tidi, tidr]
        op2_ascii.write(f'  RANDPS data={data}\n')
        op2_file.write(structi.pack(*data))
    return nbytes

DYNAMIC_MAP = {
    'DELAY': write_delay,
    'DPHASE': write_dphase,
    'EIGRL': write_eigrl,
    'FREQ1': write_freq1,
    'RLOAD1': write_rload1,
    'RANDPS': write_randps,
}
