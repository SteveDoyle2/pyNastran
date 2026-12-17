"""
Reads the NX Nastran acoustic result tables (SOL 108/111):

 ==========  ==========  =============================================  ====================================
 table       table_code  case control                                   result
 ==========  ==========  =============================================  ====================================
 OACVELO1/2  53          ACVELOCITY                                     acoustic.velocity
 OACINT1/2   54          ACINTENSITY                                    acoustic.intensity
 OACPWR2     55          ACPOWER(GROUP=/AMLREG=)                        acoustic.power
 OACPWRI2    56          INPOWER                                        acoustic.incident_power
 OACPWRT2    57          TRPOWER                                        acoustic.transmitted_power
 OACTRLS2    58          TRLOSS                                         acoustic.transmission_loss
 OAPPSD2     655         ACPOWER + RANDOM                               acoustic.power_psd
 OERP        69          ERP                                            acoustic.erp
 OERPEL1/2   70          ERP(ELEMOUT=YES)                               acoustic.erp_element
 OUGPC1/2    49          PANCON + SETMC                                 acoustic.panel_contributions
 OUGGC1/2    50          GRDCON + SETMC                                 acoustic.grid_contributions
 OUGRC1/2    51          reciprocal PANCON (ATV)                        acoustic.reciprocal_panel_contributions
 OUGMC1      44          MODCON + SETMC; structural modes (MCODE=1/2)   modal_contribution.displacements
                         fluid modes (MCODE=11/12)                      acoustic.fluid_modal_contributions
 OACCQ       -           FEMAO coupling quality                         acoustic.coupling_quality
 OEFMXORD    -           FEMAO element max frequency/order              acoustic.femao_max_frequency
 OACPERF     -           FEMAO time/memory per frequency                acoustic.femao_performance
 ==========  ==========  =============================================  ====================================

The layouts are from the Simcenter Nastran DMAP Programmer's Guide (Data
Block Descriptions) and were checked against NX 2412 OP2/f06 files
(models/nx/acoustic/acoustic_capsule_*).

Notes
-----
 - NX writes SORT1 *and* SORT2 versions of OACVELO/OACINT/OUGGC/OUGPC for
   the same subcase; both are stored (the result key differs by
   sort_method).  Every object is stored in SORT1 orientation.
 - OUGPC/OUGGC/OUGMC put the frequency in IDENT word 6 (word 5 is the
   response dof code = 10*grid + component; component 0 = pressure).
 - OUGPC/OUGGC SORT1 records are sorted by contribution size, so the
   panel/grid order changes with frequency; the objects re-align them.
 - OUGRC (reciprocal panel contributions) and OUGMC with panel data
   (NUMPAN > 0) need acoustic transfer vectors and are not verified.

"""
from __future__ import annotations
from typing import TYPE_CHECKING

import numpy as np

from pyNastran.op2.op2_interface.utils import reshape_bytes_block
from pyNastran.op2.tables.acoustic.acoustic_objects import (
    AcousticResultArray, ContributionArray,
    AcousticCouplingQuality, FemaoMaxFrequency, FemaoPerformance)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.op2 import OP2

# table_code: result_name
RESULT_MAP = {
    53: 'acoustic.velocity',
    54: 'acoustic.intensity',
    55: 'acoustic.power',
    56: 'acoustic.incident_power',
    57: 'acoustic.transmitted_power',
    58: 'acoustic.transmission_loss',
    655: 'acoustic.power_psd',
    69: 'acoustic.erp',
    70: 'acoustic.erp_element',
}
CONTRIBUTION_MAP = {
    49: 'acoustic.panel_contributions',
    50: 'acoustic.grid_contributions',
    51: 'acoustic.reciprocal_panel_contributions',
    44: 'modal_contribution.displacements',
}


def _panel_name(name: bytes) -> bytes:
    """NX writes '0       ' for the TOTAL row"""
    name = name.strip()
    return b'TOTAL' if name in (b'0', b'') else name


def _panel_name_from_words(words: np.ndarray, size: int) -> bytes:
    """
    Gets a CHAR4 x 2 panel name from 2 words of an int array.

    Notes
    -----
    In a 64-bit OP2 (PARAM,OP2FMT,64) each CHAR4 sits in the first 4 bytes
    of an 8-byte word ('PAN     EL1     ').
    """
    name = words.tobytes()
    if size == 8:
        name = reshape_bytes_block(name, is_interlaced_block=True)
    return _panel_name(name)


def _float_dtypes(size: int) -> tuple[str, str]:
    """real and complex dtypes of the file precision"""
    return ('float32', 'complex64') if size == 4 else ('float64', 'complex128')


class OAC:
    """reads the acoustic tables (see the module docstring)"""
    def __init__(self, op2: OP2):
        self.op2 = op2
        self.ident_ints = np.zeros(0, dtype='int32')
        self.ident_floats = np.zeros(0, dtype='float32')

    # ------------------------------------------------------------------
    # table 3 (IDENT)
    def _read_oac_3(self, data: bytes, ndata: int) -> None:
        """
        Reads the IDENT record of the frequency response tables.

        Words 1-4 are ACODE/TCODE/(table specific)/SUBCASE; word 5 is the
        frequency (SORT1) or the id (SORT2) except for OUGPC/OUGGC/OUGMC
        (see _read_contribution_4); word 9/10 are the format code/NUMWDE.
        """
        op2 = self.op2
        op2.to_nx(f' because table_name={op2.table_name} was found')
        op2.nonlinear_factor = np.nan
        op2.is_table_1 = True
        op2.is_table_2 = False
        op2.parse_approach_code(data)
        op2.words = [
            'approach_code', 'table_code', 'int3', 'isubcase',
            'freq/id', '???', '???', '???',
            'format_code', 'num_wide', '???', '???',
            '???', '???', '???', '???',
            '???', '???', '???', '???',
            '???', '???', '???', '???',
            '???', 'Title', 'subtitle', 'label']
        nwords = 50 * op2.factor
        self.ident_ints = np.frombuffer(data[:4 * nwords], dtype=op2.idtype8).copy()
        self.ident_floats = np.frombuffer(data[:4 * nwords], dtype=op2.fdtype8).copy()

        op2.format_code = op2.add_data_parameter(data, 'format_code', b'i', 9, False)
        op2.num_wide = op2.add_data_parameter(data, 'num_wide', b'i', 10, False)
        op2.data_code['nonlinear_factor'] = np.nan
        op2.data_names = op2.apply_data_code_value('data_names', ['freq'])
        op2.data_code['name'] = 'freq'
        op2._read_title(data)
        op2._write_debug_bits()

    def _read_diagnostic_3(self, data: bytes, ndata: int) -> None:
        """OACCQ/OEFMXORD/OACPERF IDENT (only OACCQ's DATCOD is used)"""
        op2 = self.op2
        op2.to_nx(f' because table_name={op2.table_name} was found')
        nwords = 50 * op2.factor
        self.ident_ints = np.frombuffer(data[:4 * nwords], dtype=op2.idtype8).copy()

    # ------------------------------------------------------------------
    # table 4 (DATA)
    def _get_object(self, result_name: str, obj_class):
        """gets/creates the object for this subcase/sort (read_mode=2 only)"""
        op2 = self.op2
        slot = op2.get_result(result_name)
        code = op2._get_code()
        if code not in slot:
            # same as OP2Common.create_transient_object
            op2.data_code['table_name'] = op2.table_name.decode(op2.encoding)
            op2.data_code['result_name'] = result_name
            op2.data_code['_count'] = op2._count
            data_code = dict(op2.data_code)
            slot[code] = obj_class(data_code, op2.sort_method == 1, op2.isubcase, None)
        op2.result_names.add(result_name)
        return slot[code]

    def _read_oac_4(self, data: bytes, ndata: int) -> int:
        """
        Reads the DATA record of the RESULT_MAP tables.

        =========  ==============================  =============================
        table      SORT1 entry                     SORT2 entry
        =========  ==============================  =============================
        OACVELO    gid, re(3), im(3)               freq, re(3), im(3)
        OACINT     gid, re(3), im(3)               freq, re(3), im(3)
        OACPWR*    sid, value (+ im)               freq, value (+ im)
        OACTRLS    isid, tl                        freq, tl
        OAPPSD     sid, re, im                     freq, re, im
        OERP       name(2), erp, frac, area, dens  freq, erp, frac, density
        OERPEL     eid, erp, density               freq, erp, density
        =========  ==============================  =============================
        """
        op2 = self.op2
        if op2.read_mode == 1:
            return ndata
        result_name = RESULT_MAP[op2.table_code]
        if op2._results.is_not_saved(result_name):
            return ndata

        size = op2.size
        nwide = op2.num_wide
        nrows = ndata // (size * nwide)
        assert ndata == nrows * nwide * size, f'ndata={ndata} num_wide={nwide}\n{op2.code_information()}'
        ints = np.frombuffer(data, dtype=op2.idtype8).reshape(nrows, nwide)
        floats = np.frombuffer(data, dtype=op2.fdtype8).reshape(nrows, nwide)
        is_sort1 = op2.sort_method == 1
        word5_int = int(self.ident_ints[4])
        word5_float = float(self.ident_floats[4])
        fdtype, cdtype = _float_dtypes(size)

        if op2.table_code == 69:  # OERP
            if is_sort1:
                assert size in (4, 8), size
                ids = np.array([_panel_name_from_words(ints[i, :2], size) for i in range(nrows)],
                               dtype='|S8')
                values = floats[:, 2:6].astype(fdtype)
            else:
                name = _panel_name_from_words(self.ident_ints[4:6], size)
                area = self.ident_floats[22]
                values = np.column_stack([floats[:, 1], floats[:, 2],
                                          np.full(nrows, area), floats[:, 3]]).astype(fdtype)
        elif op2.table_code in (53, 54):  # OACVELO, OACINT
            values = (floats[:, 1:4] + 1j * floats[:, 4:7]).astype(cdtype)
        elif op2.table_code == 70:  # OERPEL: id, erp, density (real)
            values = floats[:, 1:3].astype(fdtype)
        elif nwide == 3:  # complex power (OACPWR/OACPWRI/OACPWRT/OAPPSD)
            values = (floats[:, 1] + 1j * floats[:, 2]).astype(cdtype).reshape(nrows, 1)
        else:  # real; OACTRLS, OERPEL, real power
            values = floats[:, 1:].astype(fdtype)

        obj = self._get_object(result_name, AcousticResultArray)
        if op2.table_code == 70:
            # one subtable per element type (mixed CQUAD4/CTRIA3 panels:
            # acoustic_duct_loads108); finalize() sets element_type(s)
            obj.add_element_type(int(self.ident_ints[2]),
                                 ints[:, 0] if is_sort1 else word5_int)
        elif op2.table_code in (55, 56, 57, 58, 655):
            # RCODE: the RANDPS/RANDOM id (0 for frequency response)
            obj.random_id = int(self.ident_ints[6])

        if is_sort1:
            if op2.table_code != 69:
                ids = ints[:, 0].astype('int32')
            obj.add_sort1(word5_float, ids, values)
        else:
            if op2.table_code != 69:
                name = word5_int
            obj.add_sort2(name, floats[:, 0], values)
        return ndata

    def _read_contribution_4(self, data: bytes, ndata: int) -> int:
        """
        Reads OUGPC/OUGGC/OUGRC/OUGMC1 (complex contributions)

        IDENT: word 3 = contribution code, word 5 = response dof code
        (10*grid + component), word 6 = frequency (SORT1) or the panel
        name (words 6-7)/grid (SORT2), word 11 = NOMC (OUGMC),
        word 12 = NUMPAN (OUGMC)

        =======  ===================================  ======================
        table    SORT1 entry                          SORT2 entry
        =======  ===================================  ======================
        OUGPC    name(2), re, im                      freq, -, re, im
        OUGGC    gid (0=TOTAL), -, re, im             freq, -, re, im
        OUGMC    mode (0=TOTAL), mode freq, re, im    (not supported)
        =======  ===================================  ======================
        """
        op2 = self.op2
        if op2.read_mode == 1:
            return ndata
        result_name = CONTRIBUTION_MAP[op2.table_code]
        if op2.table_code == 44 and self.ident_ints[2] > 10:
            # MCODE=11/12: contributions of the fluid modes (a different mode
            # basis than the structural MCODE=1/2 modes)
            result_name = 'acoustic.fluid_modal_contributions'
        if op2._results.is_not_saved(result_name):
            return ndata
        is_sort1 = op2.sort_method == 1
        if op2.table_code == 44 and (not is_sort1 or self.ident_ints[11] != 0):
            # OUGMC SORT2 or panel data (NUMPAN > 0)
            op2.log.warning(f'skipping {op2.table_name_str} with SORT2 or panel data')
            return ndata

        nwide = 4
        size = op2.size
        nrows = ndata // (size * nwide)
        assert ndata == nrows * nwide * size, f'ndata={ndata}\n{op2.code_information()}'
        ints = np.frombuffer(data, dtype=op2.idtype8).reshape(nrows, nwide)
        floats = np.frombuffer(data, dtype=op2.fdtype8).reshape(nrows, nwide)
        unused_fdtype, cdtype = _float_dtypes(size)
        values = (floats[:, 2] + 1j * floats[:, 3]).astype(cdtype)
        response = (int(self.ident_ints[4]), int(self.ident_ints[2]))

        obj = self._get_object(result_name, ContributionArray)
        if is_sort1:
            freq = float(self.ident_floats[5])
            if op2.table_code in (49, 51):  # panel names
                assert size in (4, 8), size
                ids = np.array([_panel_name_from_words(ints[i, :2], size) for i in range(nrows)],
                               dtype='|S8')
            else:
                ids = ints[:, 0].astype('int32')
                if op2.table_code == 44:
                    for mode, mode_freq in zip(ids.tolist(), floats[:, 1].tolist()):
                        obj._id_freqs[mode] = mode_freq
            obj.add_sort1(response, freq, ids, values)
        else:
            if op2.table_code in (49, 51):
                idi = _panel_name_from_words(self.ident_ints[5:7], size)
            else:
                idi = int(self.ident_ints[5])
            obj.add_sort2(response, idi, floats[:, 0], values)
        return ndata

    def _read_oaccq_4(self, data: bytes, ndata: int) -> int:
        """OACCQ: eid, grid1, grid2, grid3, distance; DATCOD in IDENT word 3"""
        op2 = self.op2
        if op2.read_mode == 1:
            return ndata
        nrows = ndata // (5 * op2.size)
        ints = np.frombuffer(data, dtype=op2.idtype8).reshape(nrows, 5)
        floats = np.frombuffer(data, dtype=op2.fdtype8).reshape(nrows, 5)
        acoustic = op2.op2_results.acoustic
        if acoustic.coupling_quality is None:
            acoustic.coupling_quality = AcousticCouplingQuality()
        fdtype = _float_dtypes(op2.size)[0]
        acoustic.coupling_quality.add(int(self.ident_ints[2]), ints[:, :4].astype('int32'),
                                      floats[:, 4].astype(fdtype))
        return ndata

    def _read_oefmxord_4(self, data: bytes, ndata: int) -> int:
        """
        OEFMXORD: one record per QUALTYPE

        QUALTYPE=1: 1, NELEM, (eid, max_freq)*NELEM, -1
        QUALTYPE=2: 2, NORDER, NFREQ, freq*NFREQ, -1,
                    (order, percent*NFREQ, -1)*NORDER, -1
        QUALTYPE=3: 3, NFREQ, NELEM, (freq, (eid, order)*NELEM, -1)*NFREQ, -1
        """
        op2 = self.op2
        if op2.read_mode == 1:
            return ndata
        ints = np.frombuffer(data, dtype=op2.idtype8)
        floats = np.frombuffer(data, dtype=op2.fdtype8)
        acoustic = op2.op2_results.acoustic
        if acoustic.femao_max_frequency is None:
            acoustic.femao_max_frequency = FemaoMaxFrequency()
        obj = acoustic.femao_max_frequency
        fdtype = _float_dtypes(op2.size)[0]
        qual_type = ints[0]
        if qual_type == 1:
            nelement = ints[1]
            obj.element = ints[2:2+2*nelement:2].astype('int32')
            obj.max_frequency = floats[3:3+2*nelement:2].astype(fdtype)
        elif qual_type == 2:
            norder, nfreq = ints[1], ints[2]
            obj.freqs = floats[3:3+nfreq].astype(fdtype)
            i = 3 + nfreq + 1
            orders = []
            percent = []
            for unused_iorder in range(norder):
                orders.append(ints[i])
                percent.append(floats[i+1:i+1+nfreq])
                i += nfreq + 2
            obj.orders = np.array(orders, dtype='int32')
            obj.order_percent = np.array(percent, dtype=fdtype)
        elif qual_type == 3:
            nfreq, nelement = ints[1], ints[2]
            i = 3
            freqs = []
            element_order = []
            for unused_ifreq in range(nfreq):
                freqs.append(floats[i])
                pairs = ints[i+1:i+1+2*nelement].reshape(nelement, 2)
                element_order.append(pairs)
                i += 2 * nelement + 2
            obj.freqs = np.array(freqs, dtype=fdtype)
            # NX pads NELEM with (0, 0) pairs (FEMAO + AML: NELEM=1226 for
            # 266 elements; acoustic_box_aml_femao108), so drop eid=0
            element_order = [pairs[pairs[:, 0] > 0] for pairs in element_order]
            element = obj.element.tolist()
            known = set(element)
            for pairs in element_order:
                for eid in pairs[:, 0].tolist():
                    if eid not in known:
                        element.append(eid)
                        known.add(eid)
            obj.element = np.array(element, dtype='int32')
            orders = np.zeros((nfreq, len(obj.element)), dtype='int32')
            ielement = {eid: j for j, eid in enumerate(element)}
            for ifreq, pairs in enumerate(element_order):
                jcol = [ielement[eid] for eid in pairs[:, 0].tolist()]
                orders[ifreq, jcol] = pairs[:, 1]
            obj.element_order = orders
        else:  # pragma: no cover
            op2.log.warning(f'OEFMXORD: unknown QUALTYPE={qual_type}')
        return ndata

    def _read_oacperf_4(self, data: bytes, ndata: int) -> int:
        """OACPERF: NFREQ, (freq, time [s], memory [GB])*NFREQ, -1"""
        op2 = self.op2
        if op2.read_mode == 1:
            return ndata
        ints = np.frombuffer(data, dtype=op2.idtype8)
        floats = np.frombuffer(data, dtype=op2.fdtype8)
        nfreq = ints[0]
        ints = ints[1:1+3*nfreq].reshape(nfreq, 3)
        floats = floats[1:1+3*nfreq].reshape(nfreq, 3)
        fdtype = _float_dtypes(op2.size)[0]
        op2.op2_results.acoustic.femao_performance = FemaoPerformance(
            floats[:, 0].astype(fdtype), ints[:, 1].astype('int32'),
            floats[:, 2].astype(fdtype))
        return ndata
