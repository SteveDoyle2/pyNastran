"""
NX acoustic (SOL 103/108/111) results for the Nastran GUI

 - acoustic pressure (acoustic.displacements; PRESSURE) + SPL (dB)
 - acoustic velocity/intensity (ACVELOCITY/ACINTENSITY) at grids/microphones
 - ERP per element (ERP(ELEMOUT=YES)) and per PANEL
 - panel/grid contributions (PANCON/GRDCON) per response
 - random RMS/NO pressure (rms.pressures/no.pressures) + RMS SPL (dB)

Complex results are shown as Real, Imaginary, Magnitude and Phase.

Not plotted (one value per frequency, not on the mesh): acoustic power,
incident/transmitted power, transmission loss, power PSD and fluid
modal contributions.
"""
from __future__ import annotations
from collections import defaultdict
from typing import Any, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.femutils.utils import hypot_norm
from pyNastran.gui.gui_objects.gui_result import GuiResult
from pyNastran.utils.convert import convert_pressure
from pyNastran.op2.result_objects.stress_object import _get_nastran_header
from pyNastran.op2.op2_interface.types import KeyMap, KeysMap, NastranKey
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.bdf.bdf import BDF
    from pyNastran.bdf.bdf_interface.subcase.cards import FLSTCNT
    from pyNastran.op2.op2 import OP2
    from pyNastran.gui.gui_objects.types import FormDict, HeaderDict, Cases

ACOUSTIC_FREQ_TABLES = [
    'velocity', 'intensity', 'erp', 'erp_element',
    'panel_contributions', 'grid_contributions',
]
TOTAL = b'TOTAL'
CONVERTIBLE_PRESSURE_UNITS = {'Pa', 'kPa', 'MPa', 'bar', 'psf', 'psi'}


def _get_flstcnt(bdf_model: BDF) -> Optional[FLSTCNT]:
    """the FLSTCNT case control card (global subcase first)"""
    deck = bdf_model.case_control_deck
    if deck is None:
        return None
    for isubcase in sorted(deck.subcases):
        params = deck.subcases[isubcase].params
        if 'FLSTCNT' in params:
            return params['FLSTCNT']
    return None


def get_acoustic_reference_pressure(bdf_model: Optional[BDF],
                                    reference_pressure_pa: float,
                                    units_pressure_in: str,
                                    log: SimpleLogger) -> tuple[float, bool]:
    """
    Gets the SPL (dB) reference pressure in model units

    Parameters
    ----------
    bdf_model : BDF; default=None
        the deck; FLSTCNT PREFDB, then PARAM,PREFDB win if set
    reference_pressure_pa : float
        the preference (Pa); 2e-5 Pa for air, 1e-6 Pa for water
    units_pressure_in : str
        the model input pressure units ('' or 'unitless' -> Pa assumed)
    log : SimpleLogger
        the logger

    Returns
    -------
    pref : float
        the reference pressure in model units
    is_rms : bool
        ACOUT=RMS (dB uses |p|/sqrt(2); NX's default is PEAK)

    Notes
    -----
    NX: dB = 20*log10(|p| / PREFDB) with PREFDB=1.0 by default (QRG
    FLSTCNT), which is why the deck value is only used when it's set.
    """
    pref = None
    is_rms = False
    if bdf_model is not None:
        flstcnt = _get_flstcnt(bdf_model)
        params = bdf_model.params
        if flstcnt is not None and 'PREFDB' in flstcnt.data:
            pref = flstcnt.data['PREFDB']
        elif 'PREFDB' in params:
            pref = float(params['PREFDB'].values[0])

        if flstcnt is not None and 'ACOUT' in flstcnt.data:
            is_rms = flstcnt.data['ACOUT'] == 'RMS'
        elif 'ACOUT' in params:
            is_rms = str(params['ACOUT'].values[0]).strip().upper() == 'RMS'
    if pref is not None:
        log.debug(f'acoustic reference pressure = {pref:g} (deck PREFDB)')
        return pref, is_rms

    if units_pressure_in in CONVERTIBLE_PRESSURE_UNITS:
        pref = convert_pressure(reference_pressure_pa, 'Pa', units_pressure_in)
    else:
        # unitless/unknown model units: assume the model is in Pa
        pref = reference_pressure_pa
    log.debug(f'acoustic reference pressure = {pref:g} {units_pressure_in} '
             f'(preference = {reference_pressure_pa:g} Pa)')
    return pref, is_rms


def _sort2_key(key: NastranKey) -> NastranKey:
    """the SORT2 version of a key (index 2 is the sort code)"""
    return (key[0], key[1], 2) + tuple(key[3:])


def _get_acoustic_case(table: dict, key: NastranKey) -> Optional[Any]:
    """
    Gets the acoustic table for a SORT1 key

    Notes
    -----
    Acoustic tables are stored in SORT1 orientation whatever the sort, so
    a SORT2 table (e.g., ACVELOCITY(SORT2)) is plotted on the SORT1 key.
    SORT2 keys return None, so a table isn't plotted twice.
    """
    if isinstance(key, (int, np.integer)):
        return table.get(key, None)
    if key[2] != 1:
        return None
    if key in table:
        return table[key]
    return table.get(_sort2_key(key), None)


def get_acoustic_times(model: OP2, key: NastranKey) -> Optional[np.ndarray]:
    """
    Gets the frequencies for a SORT1 key that only has acoustic tables
    (e.g., ERP/PANCON in a SOL 111 run)
    """
    acoustic = model.op2_results.acoustic
    freqs = []
    for name in ACOUSTIC_FREQ_TABLES:
        case = _get_acoustic_case(getattr(acoustic, name), key)
        if case is not None:
            freqs.append(case.freqs)
    if len(freqs) == 0:
        return None
    return np.unique(np.hstack(freqs))


def _get_index(all_ids: np.ndarray, ids: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Maps ids onto all_ids (all_ids need not be sorted)

    Returns
    -------
    iall : (nfound,) int
        the index into all_ids
    ifound : (nfound,) int
        the index into ids
    """
    isort = np.argsort(all_ids)
    all_sorted = all_ids[isort]
    ids = np.asarray(ids)
    i = np.searchsorted(all_sorted, ids)
    i[i == len(all_sorted)] = 0
    is_found = (all_sorted[i] == ids) if len(all_sorted) else np.zeros(len(ids), dtype='bool')
    ifound = np.where(is_found)[0]
    return isort[i[ifound]], ifound


def get_panel_element_ids(bdf_model: Optional[BDF]) -> dict[bytes, np.ndarray]:
    """
    Maps PANEL names to element ids (for the ERP/PANCON panel results)

    Notes
    -----
    SET3 ELEMENT and PROP sets are supported; GRID/POINT sets are skipped.
    """
    panel_eids: dict[bytes, np.ndarray] = {}
    if bdf_model is None or not isinstance(getattr(bdf_model, 'panels', None), dict):
        return panel_eids
    pid_to_eids = None
    for panel in bdf_model.panels.values():
        for name, set_id in zip(panel.names, panel.set_ids):
            set_card = bdf_model.sets.get(set_id, None)
            if set_card is None:
                continue
            desc = getattr(set_card, 'desc', 'ELEMENT')
            ids = list(set_card.ids)
            if desc == 'ELEMENT':
                eids = ids
            elif desc == 'PROP':
                if pid_to_eids is None:
                    pid_to_eids = defaultdict(list)
                    for eid, elem in bdf_model.elements.items():
                        if hasattr(elem, 'Pid'):
                            pid_to_eids[elem.Pid()].append(eid)
                eids = [eid for pid in ids for eid in pid_to_eids.get(pid, [])]
            else:
                bdf_model.log.warning(f'PANEL {name}: SET3 {set_id} desc={desc} is not supported')
                continue
            panel_eids[name.strip().encode('latin1')] = np.array(eids, dtype='int64')
    return panel_eids


def _db(values: np.ndarray, pref: float) -> np.ndarray:
    """20*log10(values/pref); 0 -> NaN"""
    with np.errstate(divide='ignore', invalid='ignore'):
        db = 20. * np.log10(values / pref)
    db[~np.isfinite(db)] = np.nan
    return db


class _AcousticFiller:
    """adds GuiResults for one key"""
    def __init__(self, cases: Cases, model: OP2, key: NastranKey, icase: int,
                 form_dict: FormDict, header_dict: HeaderDict, keys_map: KeysMap,
                 times: np.ndarray,
                 node_ids: np.ndarray, element_ids: np.ndarray,
                 reference_pressure: float, is_rms_db: bool):
        self.cases = cases
        self.model = model
        self.key = key
        self.icase = icase
        self.form_dict = form_dict
        self.header_dict = header_dict
        self.keys_map = keys_map
        self.times = np.asarray(times)
        self.node_ids = node_ids
        self.element_ids = element_ids
        self.nelements = len(element_ids)
        self.reference_pressure = reference_pressure
        self.is_rms_db = is_rms_db

    def get_itimes(self, freqs: np.ndarray) -> list[tuple[int, int]]:
        """[(ifreq, itime), ...] for the freqs that are in self.times"""
        itimes = []
        for ifreq, freq in enumerate(freqs):
            itime = np.where(np.isclose(self.times, freq, rtol=1e-5, atol=1e-8))[0]
            if len(itime):
                itimes.append((ifreq, int(itime[0])))
        return itimes

    def set_header(self, case: Any, itime: int, freq: float) -> str:
        """sets the (key, itime) header if a nodal result hasn't"""
        key_itime = (self.key, itime)
        if key_itime not in self.header_dict:
            self.header_dict[key_itime] = f'freq = {freq:g} Hz'
        if self.key not in self.keys_map:
            self.keys_map[self.key] = KeyMap(
                case.subtitle, case.label,
                getattr(case, 'superelement_adaptivity_index', ''),
                getattr(case, 'pval_step', ''))
        return self.header_dict[key_itime]

    def add(self, formi: list, subcase_id: int, header: str, title: str,
            location: str, scalar: np.ndarray, data_format: str='%g',
            form_name: str='') -> None:
        """adds a fringe-only GuiResult; form_name defaults to title"""
        res = GuiResult(subcase_id, header=f'{title}: {header}', title=title,
                        location=location, scalar=scalar, data_format=data_format)
        self.cases[self.icase] = (res, (subcase_id, title))
        formi.append((form_name if form_name else title, self.icase, []))
        self.icase += 1

    def add_value(self, formi: list, subcase_id: int, header: str, title: str,
                  location: str, ids: np.ndarray, values: np.ndarray,
                  scatter=None) -> None:
        """
        Adds a real value, or a folder with the Real, Imaginary, Magnitude
        and Phase (deg; 0-360 like the NX f06) of a complex value
        """
        if scatter is None:
            scatter = self.scatter
        if not np.iscomplexobj(values):
            self.add(formi, subcase_id, header, title, location,
                     scatter(ids, values, location))
            return
        children = []
        phase = np.degrees(np.angle(values)) % 360.
        for name, valuesi, fmt in [('Real', values.real, '%g'),
                                   ('Imaginary', values.imag, '%g'),
                                   ('Magnitude', np.abs(values), '%g'),
                                   ('Phase', phase, '%.1f')]:
            self.add(children, subcase_id, header, f'{title} {name}', location,
                     scatter(ids, valuesi, location), data_format=fmt, form_name=name)
        formi.append((title, None, children))

    def scatter(self, ids: np.ndarray, values: np.ndarray, location: str) -> np.ndarray:
        """scatters id values onto the node/element arrays (NaN elsewhere)"""
        all_ids = self.node_ids if location == 'node' else self.element_ids
        out = np.full(len(all_ids), np.nan, dtype='float64')
        iall, ifound = _get_index(all_ids, ids)
        out[iall] = values[ifound]
        return out

    def form(self, itime: int) -> list:
        """the 'Acoustic' folder for a time"""
        key_itime = (self.key, itime)
        formi = self.form_dict[key_itime]
        for name, icase, children in formi:
            if name == 'Acoustic' and icase is None:
                return children
        children = []
        formi.append(('Acoustic', None, children))
        return children


def fill_nastran_acoustic(cases: Cases, model: OP2, key: NastranKey, icase: int,
                          form_dict: FormDict, header_dict: HeaderDict,
                          keys_map: KeysMap, times: np.ndarray,
                          node_ids: np.ndarray, element_ids: np.ndarray,
                          panel_eids: dict[bytes, np.ndarray],
                          reference_pressure: float=2.0e-5,
                          is_rms_db: bool=False) -> int:
    """
    Adds the acoustic results for a key into an 'Acoustic' folder

    Parameters
    ----------
    panel_eids : dict[bytes, np.ndarray]
        PANEL name -> element ids (see ``get_panel_element_ids``); built
        once per model, not per key
    reference_pressure : float; default=2e-5
        the SPL reference pressure in model units
        (see ``get_acoustic_reference_pressure``)
    is_rms_db : bool; default=False
        FLSTCNT ACOUT=RMS: SPL uses |p|/sqrt(2) (NX default is PEAK)

    Notes
    -----
    Complex results are a folder of Real, Imaginary, Magnitude and Phase.
    """
    filler = _AcousticFiller(cases, model, key, icase, form_dict, header_dict,
                             keys_map, times, node_ids, element_ids,
                             reference_pressure, is_rms_db)
    _fill_pressure(filler)
    _fill_random_pressure(filler)
    _fill_vector(filler, 'velocity', 'Acoustic Velocity')
    _fill_vector(filler, 'intensity', 'Acoustic Intensity')
    _fill_erp_element(filler)
    _fill_erp_panel(filler, panel_eids)
    _fill_contributions(filler, 'panel_contributions', 'Panel Contribution', panel_eids)
    _fill_contributions(filler, 'grid_contributions', 'Grid Contribution', panel_eids)
    return filler.icase


def _fill_pressure(filler: _AcousticFiller) -> None:
    """acoustic.displacements (PRESSURE): T1 is the pressure"""
    table = filler.model.op2_results.acoustic.displacements
    key = filler.key
    if key not in table:
        return
    case = table[key]
    if not case.is_sort1:
        filler.model.log.warning(f'skipping SORT2 acoustic pressure\n{case}')
        return
    nids = case.node_gridtype[:, 0]
    for itime, dt in enumerate(case._times):
        header = _get_nastran_header(case, dt, itime)
        filler.header_dict[(key, itime)] = header
        filler.keys_map[key] = KeyMap(case.subtitle, case.label,
                                      case.superelement_adaptivity_index,
                                      case.pval_step)
        pressure = case.data[itime, :, 0]
        formi = filler.form(itime)
        filler.add_value(formi, case.isubcase, header, 'Pressure', 'node', nids, pressure)
        if np.iscomplexobj(pressure):
            amplitude = np.abs(pressure)
            if filler.is_rms_db:
                amplitude = amplitude / np.sqrt(2.)
            filler.add(formi, case.isubcase, header, 'SPL (dB)', 'node',
                       filler.scatter(nids, _db(amplitude, filler.reference_pressure), 'node'),
                       data_format='%.1f')


def _fill_random_pressure(filler: _AcousticFiller) -> None:
    """rms.pressures / no.pressures (SOL 111 RANDOM): T1 is the pressure"""
    key = filler.key
    op2_results = filler.model.op2_results
    for table, title in [(op2_results.rms.pressures, 'RMS Pressure'),
                         (op2_results.no.pressures, 'NO Pressure')]:
        if key not in table:
            continue
        case = table[key]
        nids = case.node_gridtype[:, 0]
        itime = 0
        header = filler.header_dict.get((key, itime), 'Random')
        filler.header_dict[(key, itime)] = header
        filler.keys_map[key] = KeyMap(case.subtitle, case.label,
                                      case.superelement_adaptivity_index,
                                      case.pval_step)
        values = case.data[itime, :, 0]
        formi = filler.form(itime)
        filler.add(formi, case.isubcase, header, title, 'node',
                   filler.scatter(nids, values, 'node'))
        if title == 'RMS Pressure':
            filler.add(formi, case.isubcase, header, 'RMS SPL (dB)', 'node',
                       filler.scatter(nids, _db(np.abs(values), filler.reference_pressure), 'node'),
                       data_format='%.1f')


def _fill_vector(filler: _AcousticFiller, table_name: str, title: str) -> None:
    """ACVELOCITY/ACINTENSITY: (vx, vy, vz) at grids/microphones"""
    case = _get_acoustic_case(getattr(filler.model.op2_results.acoustic, table_name), filler.key)
    if case is None:
        return
    for ifreq, itime in filler.get_itimes(case.freqs):
        header = filler.set_header(case, itime, case.freqs[ifreq])
        data = case.data[ifreq, :, :]
        # hypot_norm: no |v|**2, so complex64 doesn't underflow
        magnitude = hypot_norm(data, axis=1)
        children = []
        filler.add(children, case.isubcase, header, f'{title} Magnitude', 'node',
                   filler.scatter(case.ids, magnitude, 'node'), form_name='Magnitude')
        for icomp, comp in enumerate('XYZ'):
            filler.add_value(children, case.isubcase, header, f'{title} {comp}', 'node',
                             case.ids, data[:, icomp])
        filler.form(itime).append((title, None, children))


def _fill_erp_element(filler: _AcousticFiller) -> None:
    """ERP(ELEMOUT=YES): erp, density per element"""
    case = _get_acoustic_case(filler.model.op2_results.acoustic.erp_element, filler.key)
    if case is None:
        return
    for ifreq, itime in filler.get_itimes(case.freqs):
        header = filler.set_header(case, itime, case.freqs[ifreq])
        data = case.data[ifreq, :, :]
        formi = filler.form(itime)
        filler.add_value(formi, case.isubcase, header, 'ERP', 'centroid',
                         case.ids, data[:, 0])
        filler.add_value(formi, case.isubcase, header, 'ERP Density', 'centroid',
                         case.ids, data[:, 1])


def _panel_scatter(filler: _AcousticFiller, panel_eids: dict[bytes, np.ndarray],
                   names: np.ndarray, values: np.ndarray) -> np.ndarray:
    """paints per-panel values onto the panel elements"""
    out = np.full(filler.nelements, np.nan, dtype='float64')
    for name, value in zip(names.tolist(), values):
        if name == TOTAL or name not in panel_eids:
            continue
        iall, unused_ifound = _get_index(filler.element_ids, panel_eids[name])
        out[iall] = value
    return out


def _fill_erp_panel(filler: _AcousticFiller, panel_eids: dict[bytes, np.ndarray]) -> None:
    """ERP: erp, fraction per PANEL (painted on the panel elements)"""
    case = _get_acoustic_case(filler.model.op2_results.acoustic.erp, filler.key)
    if case is None or len(panel_eids) == 0 or case.ids.dtype.kind != 'S':
        return

    def panel_scatter(ids: np.ndarray, values: np.ndarray, unused_location: str) -> np.ndarray:
        return _panel_scatter(filler, panel_eids, ids, values)

    for ifreq, itime in filler.get_itimes(case.freqs):
        header = filler.set_header(case, itime, case.freqs[ifreq])
        data = case.data[ifreq, :, :]
        formi = filler.form(itime)
        filler.add_value(formi, case.isubcase, header, 'Panel ERP', 'centroid',
                         case.ids, data[:, 0], scatter=panel_scatter)
        filler.add_value(formi, case.isubcase, header, 'Panel ERP Fraction', 'centroid',
                         case.ids, data[:, 1], scatter=panel_scatter)


def _fill_contributions(filler: _AcousticFiller, table_name: str, title: str,
                        panel_eids: dict[bytes, np.ndarray]) -> None:
    """
    PANCON (panel names -> panel elements) / GRDCON (grids -> nodes)

    One result per response (SETMC dof/contribution code):
    code +/-1 = absolute, +/-2 = normalized.
    """
    case = _get_acoustic_case(getattr(filler.model.op2_results.acoustic, table_name), filler.key)
    if case is None:
        return
    is_panel = case.ids.dtype.kind == 'S'
    if is_panel and len(panel_eids) == 0:
        return

    def panel_scatter(ids: np.ndarray, values: np.ndarray, unused_location: str) -> np.ndarray:
        return _panel_scatter(filler, panel_eids, ids, values)

    if is_panel:
        ids = case.ids
        location = 'centroid'
        scatter = panel_scatter
        ivalid = slice(None)
    else:
        ivalid = case.ids != 0  # 0 = total
        ids = case.ids[ivalid]
        location = 'node'
        scatter = None

    for ifreq, itime in filler.get_itimes(case.freqs):
        header = filler.set_header(case, itime, case.freqs[ifreq])
        children = []
        for iresponse, (dof_code, contribution_code) in enumerate(case.responses.tolist()):
            values = case.data[iresponse, ifreq, :][ivalid]
            word = 'abs' if abs(contribution_code) == 1 else 'norm'
            filler.add_value(children, case.isubcase, header,
                             f'{title} {dof_code} ({word})', location,
                             ids, values, scatter=scatter)
        filler.form(itime).append((title, None, children))
