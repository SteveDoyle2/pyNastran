"""
nastran3 GUI plugin: Tools -> Show Loads...

Shows a static load set (a LOAD combination or a FORCE/PLOAD4/... load id):
 - arrows for FORCE/FORCE1/FORCE2 (red) and MOMENT/MOMENT1/MOMENT2 (blue)
 - a centroidal 'Pressure' fringe for PLOAD4
 - the total force and moment about the basic origin from
   ``bdf_interface.loads_summation.sum_forces_moments``

+------------------------------------------+
| Load Set: [LOAD 10 (subcase 1)       v]  |
| [x] Arrows  [x] PLOAD4 Fringe  [ ] GRAV  |
| Total (about the basic origin)           |
|   F = [   0.0,    0.0, -100.0]           |
|   M = [-50.0,    0.0,     0.0]           |
|               [Show] [Clear] [Close]     |
+------------------------------------------+

Registered in ``pyNastran/gui/plugins/__init__.py`` with formats=('nastran3',).

Notes
-----
- The scale factors of LOAD cards are applied to the arrows/fringe.
- Arrows are drawn in the basic frame at the undeformed node locations.
- TODO: PLOAD/PLOAD1/PLOAD2, SLOAD, and GRAV/ACCEL aren't drawn (GRAV is
  in the total when 'GRAV' is checked).
"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtWidgets import (
    QDialog, QLabel, QComboBox, QCheckBox, QPushButton, QHBoxLayout, QVBoxLayout)

from pyNastran.gui.plugins.module import Module
from pyNastran.gui.headless_draw import draw_load_arrows
from pyNastran.gui.headless_cases import add_fringe_case
from pyNastran.dev.bdf_vectorized3.bdf_interface.loads_summation import (
    get_reduced_static_load, sum_forces_moments)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.dev.bdf_vectorized3.bdf import BDF

#: the highlight set name of the load arrows
LOADS_HIGHLIGHT_NAME = 'loads_plugin'
FORCE_TYPES = {'FORCE', 'FORCE1', 'FORCE2'}
MOMENT_TYPES = {'MOMENT', 'MOMENT1', 'MOMENT2'}


def _iter_load_cards(reduced_loads: list[tuple[float, Any]]):
    """(scale, card) for every card of a reduced load"""
    for scale, loads in reduced_loads:
        if not isinstance(loads, list):
            loads = [loads]
        for load in loads:
            if load.n:
                yield scale, load


def get_load_sets(model: BDF) -> dict[int, list[int]]:
    """
    Gets the static load set ids

    Returns
    -------
    load_sets : dict[int, list[int]]
        load id -> the subcases that use it (LOAD=load_id)
    """
    reduced_loads = get_reduced_static_load(model)
    load_sets: dict[int, list[int]] = {int(load_id): [] for load_id in sorted(reduced_loads)}
    for subcase_id, subcase in sorted(model.subcases.items()):
        if subcase_id > 0 and 'LOAD' in subcase:
            load_id = int(subcase['LOAD'][0])
            if load_id in load_sets:
                load_sets[load_id].append(subcase_id)
    return load_sets


def get_load_arrows(model: BDF, load_id: int) -> list[dict[str, Any]]:
    """
    Gets the FORCE/MOMENT arrows of a load set for ``draw_load_arrows``

    Returns
    -------
    arrows : list[dict]
        {'xyz', 'vector' (scaled, basic frame), 'kind', 'label'}
    """
    reduced_loads = get_reduced_static_load(model).get(load_id, [])
    grid = model.grid
    xyz_cid0 = grid.xyz_cid0()
    arrows = []
    for scale, load in _iter_load_cards(reduced_loads):
        if load.type in FORCE_TYPES:
            kind, icol = 'force', slice(0, 3)
        elif load.type in MOMENT_TYPES:
            kind, icol = 'moment', slice(3, 6)
        else:
            continue
        vectors = scale * load.sum_forces_moments()[:, icol]
        inid = np.searchsorted(grid.node_id, load.node_id)
        for nid, xyz, vector in zip(load.node_id, xyz_cid0[inid, :], vectors):
            arrows.append({'xyz': xyz, 'vector': vector, 'kind': kind,
                           'label': f'{load.type} {nid}'})
    return arrows


def get_pressure_fringe(model: BDF, load_id: int, element_ids: np.ndarray) -> np.ndarray:
    """
    Gets the scaled PLOAD4 mean pressure on each element (summed)

    Returns
    -------
    pressure : (nelements, ) float ndarray
        in ``element_ids`` order; NaN for elements without a PLOAD4
    """
    element_ids = np.asarray(element_ids)
    pressure = np.full(len(element_ids), np.nan)
    reduced_loads = get_reduced_static_load(model).get(load_id, [])
    isort = np.argsort(element_ids)
    sorted_eids = element_ids[isort]
    for scale, load in _iter_load_cards(reduced_loads):
        if load.type != 'PLOAD4' or len(sorted_eids) == 0:
            continue
        unused_area, unused_centroid, unused_normal, mean_pressure = (
            load.area_centroid_normal_pressure())
        eids = np.asarray(load.element_ids)
        assert len(eids) == len(mean_pressure), (len(eids), len(mean_pressure))
        i = np.searchsorted(sorted_eids, eids)
        i[i == len(sorted_eids)] = 0
        is_found = (sorted_eids[i] == eids)
        ielement = isort[i[is_found]]
        pressure[ielement] = np.nan_to_num(pressure[ielement])
        np.add.at(pressure, ielement, scale * mean_pressure[is_found])
    return pressure


def get_load_resultant(model: BDF, load_id: int, include_grav: bool=False) -> np.ndarray:
    """the total [Fx, Fy, Fz, Mx, My, Mz] about the basic origin"""
    loads_by_load_id, unused_loads_by_subcase_id = sum_forces_moments(
        model, np.zeros(3), include_grav=include_grav)
    return loads_by_load_id[load_id]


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
        self.arrows_checkbox = QCheckBox('Arrows', self)
        self.arrows_checkbox.setChecked(True)
        self.pressure_checkbox = QCheckBox('PLOAD4 Fringe', self)
        self.pressure_checkbox.setChecked(True)
        self.grav_checkbox = QCheckBox('GRAV in Total', self)
        self.total_label = QLabel('', self)
        self.show_button = QPushButton('Show', self)
        self.clear_button = QPushButton('Clear', self)
        self.close_button = QPushButton('Close', self)

        load_row = QHBoxLayout()
        load_row.addWidget(QLabel('Load Set:', self))
        load_row.addWidget(self.load_combo, stretch=1)
        checks = QHBoxLayout()
        for checkbox in (self.arrows_checkbox, self.pressure_checkbox, self.grav_checkbox):
            checks.addWidget(checkbox)
        buttons = QHBoxLayout()
        buttons.addStretch()
        for button in (self.show_button, self.clear_button, self.close_button):
            buttons.addWidget(button)
        vbox = QVBoxLayout(self)
        vbox.addLayout(load_row)
        vbox.addLayout(checks)
        vbox.addWidget(QLabel('Total (about the basic origin):', self))
        vbox.addWidget(self.total_label)
        vbox.addLayout(buttons)

        self.show_button.clicked.connect(self.on_show)
        self.clear_button.clicked.connect(self.on_clear)
        self.close_button.clicked.connect(self.close)

    @property
    def model(self) -> BDF:
        return self.gui.load_actions.model_objs['main'].model

    def update_load_sets(self) -> None:
        """refills the load sets from the loaded model"""
        self.load_sets = get_load_sets(self.model)
        self.load_combo.clear()
        for load_id, subcase_ids in self.load_sets.items():
            text = f'{load_id}'
            if subcase_ids:
                text += f" (subcase {', '.join(str(subcase_id) for subcase_id in subcase_ids)})"
            self.load_combo.addItem(text, load_id)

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
        model = self.model
        self.on_clear()
        if self.arrows_checkbox.isChecked():
            arrows = get_load_arrows(model, load_id)
            if arrows:
                draw_load_arrows(gui, arrows, name=LOADS_HIGHLIGHT_NAME)
        if self.pressure_checkbox.isChecked():
            pressure = get_pressure_fringe(model, load_id, np.asarray(gui.element_ids))
            if np.isfinite(pressure).any():
                self.icase = add_fringe_case(gui, f'Pressure (load {load_id})', pressure,
                                             'centroid', folder='Loads')
                gui.cycle_results(self.icase)
        try:
            self.resultant = get_load_resultant(
                model, load_id, include_grav=self.grav_checkbox.isChecked())
        except (NotImplementedError, RuntimeError, KeyError) as error:
            self.resultant = None
            self.total_label.setText(f'  cannot sum the loads: {error}')
            gui.log_error(f'load_id={load_id}: cannot sum the loads: {error}')
        else:
            force, moment = self.resultant[:3], self.resultant[3:]
            self.total_label.setText(f'  F = {_vector_str(force)}\n  M = {_vector_str(moment)}')
            gui.log_info(f'load_id={load_id}: F={_vector_str(force)} M={_vector_str(moment)}')
        self.load_id = load_id
        return True

    def on_clear(self) -> None:
        """removes the arrows (the fringe stays in the results)"""
        self.gui.mark_actions.clear_highlight(LOADS_HIGHLIGHT_NAME)


def _vector_str(vector: np.ndarray) -> str:
    return '[' + ', '.join(f'{value:.4g}' for value in vector) + ']'


class LoadsPlugin(Module):
    """opens the Show Loads dialog (made on first use)"""
    formats = ('nastran3',)

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[LoadsWindow] = None

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('show_loads', 'Show Loads...', '', None,
             'Show a static load set: FORCE/MOMENT arrows, PLOAD4 fringe, and the total',
             self.set_menu),
        ]
        return tools, {}

    def set_menu(self) -> Optional[LoadsWindow]:
        """shows the dialog for the loaded model (None if no model is loaded)"""
        if 'main' not in getattr(self.gui.load_actions, 'model_objs', {}):
            self.gui.log_error('Show Loads: no model is loaded')
            return None
        if self.window is None:
            self.window = self.add_window(LoadsWindow(self.gui))
        self.window.update_load_sets()
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('show_loads', 'Show Loads...',
             default_input=os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'),
             default_results='',
             default_format='nastran3')
