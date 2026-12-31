"""
Nastran / NastranV GUI plugin: Tools -> Show Loads...

Shows a static load set (a LOAD combination or a FORCE/MOMENT/PLOAD2/PLOAD4/...
load id) for both ``nastran`` (``pyNastran.bdf.bdf.BDF``) and ``nastranv``
(``pyNastran.bdfv.bdf.BDF``):
 - arrows for FORCE/FORCE1/FORCE2, PLOAD1, GRAV (red) and
   MOMENT/MOMENT1/MOMENT2 (blue)
 - a centroidal 'Pressure' fringe for PLOAD4 and PLOAD2
 - the total force and moment about a chosen reference point (default basic
   origin) from ``sum_forces_moments``

+------------------------------------------+
| Load Set: [LOAD 10 (subcase 1)       v]  |
| Ref Point: [0, 0, 0                   ]  |
| [x] Arrows [x] Pressure Fringe [ ] GRAV  |
| Total:                                   |
|   F = [   0.0,    0.0, -100.0]           |
|   M = [-50.0,    0.0,     0.0]           |
|               [Show] [Clear] [Close]     |
+------------------------------------------+

Registered in ``pyNastran/gui/plugins/__init__.py`` with
``formats = ('nastran', 'nastranv')``.

Notes
-----
- The scale factors of LOAD cards are applied to the arrows/fringe.
- Arrows are drawn in the basic frame at the undeformed node locations.
- TODO: PLOAD (node-based pressure) and SLOAD aren't drawn as arrows/fringe;
  PLOAD1 arrows are supported for ``nastran``.
"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QComboBox, QCheckBox, QPushButton,
    QHBoxLayout, QVBoxLayout)

from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.utils import get_xyz_cid0_dict
from pyNastran.bdf.mesh_utils.loads import (
    sum_forces_moments as sum_forces_moments_bdf,
    get_pload1_nodal_loads,
)
from pyNastran.gui.plugins.module import Module
from pyNastran.gui.headless_draw import draw_load_arrows
from pyNastran.gui.headless_cases import add_fringe_case
from pyNastran.bdfv.bdf_interface.loads_summation import (
    get_reduced_static_load,
    sum_forces_moments as sum_forces_moments_bdfv,
)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.bdfv.bdf import BDF as BDFv

#: the highlight set name of the load arrows
LOADS_HIGHLIGHT_NAME = 'loads_plugin'
FORCE_TYPES = {'FORCE', 'FORCE1', 'FORCE2'}
MOMENT_TYPES = {'MOMENT', 'MOMENT1', 'MOMENT2'}
THERMAL_LOAD_TYPES = {
    'TEMP', 'TEMPD', 'TEMPP1', 'TEMPRB',
    'QBDY1', 'QBDY2', 'QBDY3', 'QHBDY', 'QVECT', 'QVOL',
}


def get_nastran_model(gui: MainWindow) -> Optional[BDF | BDFv]:
    """
    Gets the loaded Nastran model for either ``nastran`` or ``nastranv``.

    Returns
    -------
    model : BDF | BDFv | None
        ``gui.model`` for ``nastran``, ``gui.load_actions.model_objs['main'].model``
        for ``nastranv``, or None if no Nastran model is loaded.
    """
    if getattr(gui, 'format', None) == 'nastran':
        model = getattr(gui, 'model', None)
        if isinstance(model, BDF):
            return model
        return None
    model_objs = getattr(getattr(gui, 'load_actions', None), 'model_objs', {})
    if 'main' in model_objs:
        return model_objs['main'].model
    return None


def _iter_load_cards(reduced_loads: list[tuple[float, Any]]):
    """(scale, card) for every card of a reduced bdfv load"""
    for scale, loads in reduced_loads:
        if not isinstance(loads, list):
            loads = [loads]
        for load in loads:
            if load.n:
                yield scale, load


def _parse_reference_point(text: str) -> np.ndarray:
    """Parses 'x, y, z' (or whitespace-separated) into a (3,) float ndarray."""
    text = text.strip()
    if not text:
        return np.zeros(3, dtype='float64')
    parts = text.replace(',', ' ').split()
    if len(parts) != 3:
        raise ValueError(f'expected 3 coordinates for reference point, got {text!r}')
    return np.array([float(part) for part in parts], dtype='float64')


def get_load_sets(model: BDF | BDFv) -> dict[int, list[int]]:
    """
    Gets the static load set ids and the subcases that reference them.

    Returns
    -------
    load_sets : dict[int, list[int]]
        load id -> the subcases that use it (LOAD=load_id)
    """
    if isinstance(model, BDF):
        load_ids: set[int] = set(int(lid) for lid in model.load_combinations)
        for lid, cards in model.loads.items():
            if any(card.type not in THERMAL_LOAD_TYPES for card in cards):
                load_ids.add(int(lid))
        load_sets: dict[int, list[int]] = {lid: [] for lid in sorted(load_ids)}
    else:
        reduced_loads = get_reduced_static_load(model)
        load_sets = {int(load_id): [] for load_id in sorted(reduced_loads)}

    for subcase_id, subcase in sorted(model.subcases.items()):
        if subcase_id > 0 and 'LOAD' in subcase:
            load_id = int(subcase['LOAD'][0])
            if load_id in load_sets:
                load_sets[load_id].append(subcase_id)
    return load_sets


def _get_load_arrows_bdf(model: BDF, load_id: int) -> list[dict[str, Any]]:
    """Gets load arrows for a non-vectorized BDF."""
    loads, scale_factors, _ = model.get_reduced_loads(
        load_id, skip_scale_factor0=True)
    xyz_dict = get_xyz_cid0_dict(model)
    arrows: list[dict[str, Any]] = []
    centroid: Optional[np.ndarray] = None

    for load, scale in zip(loads, scale_factors):
        ltype = load.type
        if ltype == 'FORCE':
            if load.Cid() != 0:
                vec = scale * load.mag * load.cid_ref.transform_vector_to_global(load.xyz)
            else:
                vec = scale * load.mag * load.xyz
            arrows.append({
                'xyz': xyz_dict[load.node_id],
                'vector': vec,
                'kind': 'force',
                'label': f'{ltype} {load.node_id}',
            })
        elif ltype in ('FORCE1', 'FORCE2'):
            vec = scale * load.mag * load.xyz
            arrows.append({
                'xyz': xyz_dict[load.node_id],
                'vector': vec,
                'kind': 'force',
                'label': f'{ltype} {load.node_id}',
            })
        elif ltype == 'MOMENT':
            if load.Cid() != 0:
                vec = scale * load.mag * load.cid_ref.transform_vector_to_global(load.xyz)
            else:
                vec = scale * load.mag * load.xyz
            arrows.append({
                'xyz': xyz_dict[load.node_id],
                'vector': vec,
                'kind': 'moment',
                'label': f'{ltype} {load.node_id}',
            })
        elif ltype in ('MOMENT1', 'MOMENT2'):
            vec = scale * load.mag * load.xyz
            arrows.append({
                'xyz': xyz_dict[load.node_id],
                'vector': vec,
                'kind': 'moment',
                'label': f'{ltype} {load.node_id}',
            })
        elif ltype == 'PLOAD1':
            out = get_pload1_nodal_loads(model, load, scale, xyz_dict, loadcase_id=load_id)
            if out is None:
                continue
            nids, forces, moments = out
            for nid, force, moment in zip(nids, forces, moments):
                if np.linalg.norm(force) > 0.0:
                    arrows.append({
                        'xyz': xyz_dict[nid],
                        'vector': force,
                        'kind': 'force',
                        'label': f'PLOAD1 {load.eid} ({nid})',
                    })
                if np.linalg.norm(moment) > 0.0:
                    arrows.append({
                        'xyz': xyz_dict[nid],
                        'vector': moment,
                        'kind': 'moment',
                        'label': f'PLOAD1 {load.eid} ({nid})',
                    })
        elif ltype == 'GRAV':
            if centroid is None:
                centroid = (np.mean(list(xyz_dict.values()), axis=0)
                            if xyz_dict else np.zeros(3))
            if load.Cid() != 0:
                vec = scale * load.scale * load.cid_ref.transform_vector_to_global(load.N)
            else:
                vec = scale * load.scale * load.N
            arrows.append({
                'xyz': centroid,
                'vector': vec,
                'kind': 'force',
                'label': f'GRAV {load.sid}',
            })
    return arrows


def get_load_arrows(model: BDF | BDFv, load_id: int) -> list[dict[str, Any]]:
    """
    Gets the FORCE/MOMENT/PLOAD1/GRAV arrows of a load set for ``draw_load_arrows``.

    Returns
    -------
    arrows : list[dict]
        {'xyz', 'vector' (scaled, basic frame), 'kind', 'label'}
    """
    if isinstance(model, BDF):
        return _get_load_arrows_bdf(model, load_id)

    reduced_loads = get_reduced_static_load(model).get(load_id, [])
    grid = model.grid
    xyz_cid0 = grid.xyz_cid0()
    arrows: list[dict[str, Any]] = []
    centroid = xyz_cid0.mean(axis=0) if len(xyz_cid0) else np.zeros(3)
    for scale, load in _iter_load_cards(reduced_loads):
        if load.type in FORCE_TYPES:
            kind, icol = 'force', slice(0, 3)
        elif load.type in MOMENT_TYPES:
            kind, icol = 'moment', slice(3, 6)
        elif load.type == 'GRAV':
            grav_vectors = scale * load.scale[:, np.newaxis] * load.N
            for lid, vec in zip(load.load_id, grav_vectors):
                arrows.append({
                    'xyz': centroid,
                    'vector': vec,
                    'kind': 'force',
                    'label': f'GRAV {lid}',
                })
            continue
        else:
            continue
        vectors = scale * load.sum_forces_moments()[:, icol]
        inid = np.searchsorted(grid.node_id, load.node_id)
        for nid, xyz, vector in zip(load.node_id, xyz_cid0[inid, :], vectors):
            arrows.append({'xyz': xyz, 'vector': vector, 'kind': kind,
                           'label': f'{load.type} {nid}'})
    return arrows


def _add_element_pressures(pressure: np.ndarray, sorted_eids: np.ndarray,
                           isort: np.ndarray, eids: np.ndarray,
                           values: np.ndarray) -> None:
    """Adds per-element pressure values into ``pressure`` in-place."""
    if len(sorted_eids) == 0 or len(eids) == 0:
        return
    i = np.searchsorted(sorted_eids, eids)
    i[i == len(sorted_eids)] = 0
    is_found = (sorted_eids[i] == eids)
    ielement = isort[i[is_found]]
    pressure[ielement] = np.nan_to_num(pressure[ielement])
    np.add.at(pressure, ielement, values[is_found])


def get_pressure_fringe(model: BDF | BDFv, load_id: int,
                        element_ids: np.ndarray) -> np.ndarray:
    """
    Gets the scaled PLOAD4/PLOAD2 mean pressure on each element (summed).

    Returns
    -------
    pressure : (nelements, ) float ndarray
        in ``element_ids`` order; NaN for elements without a pressure load
    """
    element_ids = np.asarray(element_ids)
    pressure = np.full(len(element_ids), np.nan)
    if len(element_ids) == 0:
        return pressure
    isort = np.argsort(element_ids)
    sorted_eids = element_ids[isort]

    if isinstance(model, BDF):
        loads, scale_factors, _ = model.get_reduced_loads(
            load_id, skip_scale_factor0=True)
        for load, scale in zip(loads, scale_factors):
            if load.type == 'PLOAD4':
                eids = np.asarray(load.eids, dtype=element_ids.dtype)
                mean_p = float(np.mean(load.pressures)) * scale
                _add_element_pressures(
                    pressure, sorted_eids, isort, eids,
                    np.full(len(eids), mean_p, dtype='float64'))
            elif load.type == 'PLOAD2':
                eids = np.asarray(load.eids, dtype=element_ids.dtype)
                val = float(load.pressure) * scale
                _add_element_pressures(
                    pressure, sorted_eids, isort, eids,
                    np.full(len(eids), val, dtype='float64'))
        return pressure

    reduced_loads = get_reduced_static_load(model).get(load_id, [])
    for scale, load in _iter_load_cards(reduced_loads):
        if load.type == 'PLOAD4':
            unused_area, unused_centroid, unused_normal, mean_pressure = (
                load.area_centroid_normal_pressure())
            eids = np.asarray(load.element_ids)
            assert len(eids) == len(mean_pressure), (len(eids), len(mean_pressure))
            _add_element_pressures(
                pressure, sorted_eids, isort, eids, scale * mean_pressure)
        elif load.type == 'PLOAD2':
            eids = np.asarray(load.element_ids)
            pressures = np.asarray(load.pressure, dtype='float64')
            if len(pressures) != len(eids):
                nelements = getattr(load, 'nelement', getattr(load, 'nelements', None))
                if nelements is not None:
                    pressures = np.repeat(pressures, nelements)
            _add_element_pressures(pressure, sorted_eids, isort, eids, scale * pressures)
    return pressure


def get_coord_ids(model: BDF | BDFv) -> list[int]:
    """Gets the sorted list of coordinate system ids in the model (always includes 0)."""
    if isinstance(model, BDF):
        cids = {0} | {int(cid) for cid in model.coords}
    else:
        coord = getattr(model, 'coord', None)
        if coord is not None and coord.n > 0:
            cids = {0} | {int(cid) for cid in coord.coord_id}
        else:
            cids = {0}
    return sorted(cids)


def get_coord_origin_beta(model: BDF | BDFv, coord_id: int) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the origin (3,) in basic coordinates and rotation matrix beta (3, 3)
    mapping basic vectors to local rectangular axes (``v_local = beta @ v_basic``).
    """
    if coord_id == 0:
        return np.zeros(3, dtype='float64'), np.eye(3, dtype='float64')
    if isinstance(model, BDF):
        if coord_id not in model.coords:
            raise KeyError(f'coord_id={coord_id} not found in model.coords')
        coord = model.coords[coord_id]
        origin = np.asarray(coord.origin, dtype='float64')
        beta = np.asarray(coord.beta(), dtype='float64')
        return origin, beta
    coord = model.coord
    if coord_id not in coord.coord_id:
        raise KeyError(f'coord_id={coord_id} not found in model.coord')
    sliced = coord.slice_card_by_id([coord_id])
    origin = np.asarray(sliced.origin[0], dtype='float64')
    beta = np.asarray(sliced.T[0], dtype='float64')
    return origin, beta


def get_load_resultant(model: BDF | BDFv, load_id: int,
                       p0: Optional[np.ndarray]=None,
                       include_grav: bool=False,
                       coord_id: int=0) -> np.ndarray:
    """
    Gets the total [Fx, Fy, Fz, Mx, My, Mz] about ``p0`` in coordinate system ``coord_id``.

    Parameters
    ----------
    model : BDF | BDFv
        the Nastran model
    load_id : int
        the static load set id
    p0 : (3, ) float ndarray; default=None -> [0, 0, 0]
        the moment summation reference point in ``coord_id`` coordinates
    include_grav : bool; default=False
        include GRAV loads in the summation
    coord_id : int; default=0
        coordinate system id for ``p0`` and the output resultant (0 = basic)
    """
    p0_local = np.zeros(3, dtype='float64') if p0 is None else np.asarray(p0, dtype='float64')
    origin, beta = get_coord_origin_beta(model, coord_id)
    p0_basic = origin + beta.T @ p0_local if coord_id != 0 else p0_local
    if isinstance(model, BDF):
        forces, moments = sum_forces_moments_bdf(
            model, p0_basic, load_id, include_grav=include_grav)
        resultant = np.hstack([forces, moments])
    else:
        loads_by_load_id, unused_loads_by_subcase_id = sum_forces_moments_bdfv(
            model, p0_basic, include_grav=include_grav)
        resultant = np.asarray(loads_by_load_id[load_id], dtype='float64')
    if coord_id != 0:
        resultant = np.hstack([beta @ resultant[:3], beta @ resultant[3:]])
    return resultant


class LoadsWindow(QDialog):
    """the Show Loads dialog (non-modal)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Show Loads')
        self.load_sets: dict[int, list[int]] = {}
        #: the last shown load id, 'Pressure' case, and total
        self.load_id: Optional[int] = None
        self.icase: Optional[int] = None
        self.resultant: Optional[np.ndarray] = None

        self.load_combo = QComboBox(self)
        self.coord_combo = QComboBox(self)
        self.ref_point_edit = QLineEdit('0, 0, 0', self)
        self.ref_point_edit.setToolTip(
            'Reference point (x, y, z) in the selected coordinate system for moment summation')
        self.arrows_checkbox = QCheckBox('Arrows', self)
        self.arrows_checkbox.setChecked(True)
        self.labels_checkbox = QCheckBox('Labels', self)
        self.labels_checkbox.setChecked(False)
        self.pressure_checkbox = QCheckBox('Pressure Fringe', self)
        self.pressure_checkbox.setChecked(True)
        self.grav_checkbox = QCheckBox('GRAV in Total', self)
        self.total_label = QLabel('', self)
        self.show_button = QPushButton('Show', self)
        self.clear_button = QPushButton('Clear', self)
        self.close_button = QPushButton('Close', self)

        load_row = QHBoxLayout()
        load_row.addWidget(QLabel('Load Set:', self))
        load_row.addWidget(self.load_combo, stretch=1)
        coord_row = QHBoxLayout()
        coord_row.addWidget(QLabel('Coord:', self))
        coord_row.addWidget(self.coord_combo, stretch=1)
        ref_row = QHBoxLayout()
        ref_row.addWidget(QLabel('Ref Point:', self))
        ref_row.addWidget(self.ref_point_edit, stretch=1)
        checks = QHBoxLayout()
        for checkbox in (self.arrows_checkbox, self.labels_checkbox,
                         self.pressure_checkbox, self.grav_checkbox):
            checks.addWidget(checkbox)
        buttons = QHBoxLayout()
        buttons.addStretch()
        for button in (self.show_button, self.clear_button, self.close_button):
            buttons.addWidget(button)
        vbox = QVBoxLayout(self)
        vbox.addLayout(load_row)
        vbox.addLayout(coord_row)
        vbox.addLayout(ref_row)
        vbox.addLayout(checks)
        vbox.addWidget(QLabel('Total:', self))
        vbox.addWidget(self.total_label)
        vbox.addLayout(buttons)

        self.show_button.clicked.connect(self.on_show)
        self.clear_button.clicked.connect(self.on_clear)
        self.close_button.clicked.connect(self.close)

    @property
    def model(self) -> BDF | BDFv:
        model = get_nastran_model(self.gui)
        if model is None:
            raise RuntimeError('no Nastran model is loaded')
        return model

    def update_load_sets(self) -> None:
        """refills the load sets and coordinate systems from the loaded model"""
        self.load_sets = get_load_sets(self.model)
        self.load_combo.clear()
        for load_id, subcase_ids in self.load_sets.items():
            text = f'{load_id}'
            if subcase_ids:
                text += f" (subcase {', '.join(str(subcase_id) for subcase_id in subcase_ids)})"
            self.load_combo.addItem(text, load_id)

        current_cid = self.coord_combo.currentData()
        self.coord_combo.clear()
        for cid in get_coord_ids(self.model):
            label = '0 (Basic)' if cid == 0 else str(cid)
            self.coord_combo.addItem(label, cid)
        if current_cid is not None:
            idx = self.coord_combo.findData(current_cid)
            if idx >= 0:
                self.coord_combo.setCurrentIndex(idx)

    def get_coord_id(self) -> int:
        """the selected coordinate system id (0 -> Basic)"""
        cid = self.coord_combo.currentData()
        return 0 if cid is None else int(cid)

    def set_coord_id(self, coord_id: int) -> None:
        """selects a coordinate system"""
        index = self.coord_combo.findData(coord_id)
        if index < 0:
            raise ValueError(f'coord_id={coord_id} is not a coordinate system in the model')
        self.coord_combo.setCurrentIndex(index)

    def set_load_id(self, load_id: int) -> None:
        """selects a load set"""
        index = self.load_combo.findData(load_id)
        if index < 0:
            raise ValueError(f'load_id={load_id} is not a static load set')
        self.load_combo.setCurrentIndex(index)

    def on_show(self) -> bool:
        """shows the selected load set; returns True if it worked"""
        gui = self.gui
        load_id = self.load_combo.currentData()
        if load_id is None:
            gui.log_error('there are no static load sets')
            return False
        try:
            p0 = _parse_reference_point(self.ref_point_edit.text())
        except ValueError as error:
            gui.log_error(f'Show Loads: invalid reference point: {error}')
            return False

        model = self.model
        coord_id = self.get_coord_id()
        self.on_clear()
        if self.arrows_checkbox.isChecked():
            arrows = get_load_arrows(model, load_id)
            if arrows:
                if not self.labels_checkbox.isChecked():
                    arrows = [{k: v for k, v in arrow.items() if k != 'label'}
                              for arrow in arrows]
                draw_load_arrows(gui, arrows, name=LOADS_HIGHLIGHT_NAME)
        if self.pressure_checkbox.isChecked():
            pressure = get_pressure_fringe(model, load_id, np.asarray(gui.element_ids))
            if np.isfinite(pressure).any():
                self.icase = add_fringe_case(gui, f'Pressure (load {load_id})', pressure,
                                             'centroid', folder='Loads')
                gui.cycle_results(self.icase)
        try:
            self.resultant = get_load_resultant(
                model, load_id, p0=p0, include_grav=self.grav_checkbox.isChecked(),
                coord_id=coord_id)
        except (NotImplementedError, RuntimeError, KeyError) as error:
            self.resultant = None
            self.total_label.setText(f'  cannot sum the loads: {error}')
            gui.log_error(f'load_id={load_id}: cannot sum the loads: {error}')
        else:
            force, moment = self.resultant[:3], self.resultant[3:]
            self.total_label.setText(f'  F = {_vector_str(force)}\n  M = {_vector_str(moment)}')
            gui.log_info(
                f'load_id={load_id} (cid={coord_id}, about {_vector_str(p0)}): '
                f'F={_vector_str(force)} M={_vector_str(moment)}')
        self.load_id = load_id
        return True

    def on_clear(self) -> None:
        """removes the arrows (the fringe stays in the results)"""
        self.gui.mark_actions.clear_highlight(LOADS_HIGHLIGHT_NAME)


def _vector_str(vector: np.ndarray) -> str:
    return '[' + ', '.join(f'{value:.4g}' for value in vector) + ']'


class LoadsPlugin(Module):
    """opens the Show Loads dialog (made on first use)"""
    formats = ('nastran', 'nastranv')
    script_methods = ('show_loads', 'clear_loads')

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[LoadsWindow] = None

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('show_loads', 'Show Loads...', '', None,
             'Show a static load set: FORCE/MOMENT arrows, pressure fringe, and the total',
             self.set_menu),
        ]
        return tools, {}

    def set_menu(self) -> Optional[LoadsWindow]:
        """shows the dialog for the loaded model (None if no model is loaded)"""
        if get_nastran_model(self.gui) is None:
            self.gui.log_error('Show Loads: no model is loaded')
            return None
        if self.window is None:
            self.window = self.add_window(LoadsWindow(self.gui))
        self.window.update_load_sets()
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window

    def show_loads(self, load_id: int, arrows: bool=True, pressure: bool=True,
                   include_grav: bool=False,
                   p0: Optional[list[float]]=None,
                   coord_id: int=0,
                   labels: bool=False) -> dict[str, Any]:
        """Shows a static load set and returns its resultant force and moment."""
        model = get_nastran_model(self.gui)
        if model is None:
            raise RuntimeError('Show Loads: no Nastran model is loaded')
        if self.window is None:
            self.window = self.add_window(LoadsWindow(self.gui))
        self.window.update_load_sets()
        self.window.set_load_id(load_id)
        self.window.set_coord_id(coord_id)
        self.window.arrows_checkbox.setChecked(arrows)
        self.window.labels_checkbox.setChecked(labels)
        self.window.pressure_checkbox.setChecked(pressure)
        self.window.grav_checkbox.setChecked(include_grav)
        if p0 is not None:
            self.window.ref_point_edit.setText(', '.join(str(v) for v in p0))
        else:
            self.window.ref_point_edit.setText('0, 0, 0')
        self.window.on_show()
        return {
            'load_id': load_id,
            'coord_id': coord_id,
            'icase': self.window.icase,
            'resultant': None if self.window.resultant is None else self.window.resultant.tolist(),
        }

    def clear_loads(self) -> None:
        """Clears the drawn load arrows."""
        self.gui.mark_actions.clear_highlight(LOADS_HIGHLIGHT_NAME)


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('show_loads', 'Show Loads...',
             default_input=os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'),
             default_results='',
             default_format='nastranv')
