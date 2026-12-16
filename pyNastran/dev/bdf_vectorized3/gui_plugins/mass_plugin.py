"""
nastran3 GUI plugin: Tools -> Mass Properties...

Mass, CG, and inertia (about the CG, basic frame) from
``mesh_utils.mass_properties.mass_properties`` for:
 - the whole model
 - the shown elements (what the Model Browser / Area Pick / groups leave on
   screen)
 - a group

+------------------------------------+
| Elements: [Shown Elements      v]  |
| +--------------------------------+ |
| | Mass |  12.5                   | |
| | Xcg  |   1.2                   | |
| | ...  |                         | |
| | Iyz  |   0.0                   | |
| +--------------------------------+ |
|              [Calculate] [Close]   |
+------------------------------------+

Registered in ``pyNastran/gui/plugins/__init__.py`` with formats=('nastran3',).

Notes
-----
- Masses (CONM2, CMASSi, ...) count when their element id is selected.
  'Shown Elements' only has the drawn cells, so masses that aren't drawn
  (e.g., CONM2s when the masses aren't in the geometry) aren't included;
  'All Elements' has them.
- Nonstructural mass (NSM cards) isn't included.
- The inertia is about the CG of the selected elements.
"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QLabel, QComboBox, QPushButton, QTableWidget, QTableWidgetItem,
    QHBoxLayout, QVBoxLayout, QHeaderView)

from pyNastran.gui.plugins.module import Module
from pyNastran.dev.bdf_vectorized3.mesh_utils.mass_properties import mass_properties
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.dev.bdf_vectorized3.bdf import BDF

ALL_ELEMENTS = 'All Elements'
SHOWN_ELEMENTS = 'Shown Elements'
#: the table rows
NAMES = ['Mass', 'Xcg', 'Ycg', 'Zcg', 'Ixx', 'Iyy', 'Izz', 'Ixy', 'Ixz', 'Iyz', 'Elements']


def get_mass_summary(model: BDF, element_ids: Optional[np.ndarray]=None,
                     ) -> tuple[float, np.ndarray, np.ndarray, int]:
    """
    Gets the total mass properties of a set of elements

    Parameters
    ----------
    element_ids : (n, ) int ndarray; default=None -> all
        the elements

    Returns
    -------
    mass : float
        the total mass
    cg : (3, ) float ndarray
        the center of gravity (NaN if the mass is 0)
    inertia : (6, ) float ndarray
        [Ixx, Iyy, Izz, Ixy, Ixz, Iyz] about the cg (Ixy = sum(m*dx*dy))
    nelements : int
        the number of elements with mass properties
    """
    if element_ids is not None:
        element_ids = np.asarray(element_ids)
        if len(element_ids) == 0:
            return 0.0, np.full(3, np.nan), np.zeros(6), 0
    eids, mass, cg, inertia = mass_properties(model, element_id=element_ids,
                                              inertia_reference='cg')
    is_element = (eids >= 0)
    mass_total = float(mass.sum())
    if mass_total == 0.0:
        cg_total = np.full(3, np.nan)
    else:
        cg_total = (mass[:, np.newaxis] * cg).sum(axis=0) / mass_total
    return mass_total, cg_total, inertia.sum(axis=0), int(is_element.sum())


class MassWindow(QDialog):
    """the Mass Properties dialog (non-modal)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Mass Properties')
        #: the last result (mass, cg, inertia, nelements)
        self.summary: Optional[tuple[float, np.ndarray, np.ndarray, int]] = None

        self.scope_combo = QComboBox(self)
        self.table = QTableWidget(len(NAMES), 2, self)
        self.table.setHorizontalHeaderLabels(['Property', 'Value'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        for irow, name in enumerate(NAMES):
            self.table.setItem(irow, 0, _read_only_item(name))
            self.table.setItem(irow, 1, _read_only_item(''))
        self.calculate_button = QPushButton('Calculate', self)
        self.close_button = QPushButton('Close', self)

        scope_row = QHBoxLayout()
        scope_row.addWidget(QLabel('Elements:', self))
        scope_row.addWidget(self.scope_combo, stretch=1)
        buttons = QHBoxLayout()
        buttons.addStretch()
        buttons.addWidget(self.calculate_button)
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addLayout(scope_row)
        vbox.addWidget(self.table, stretch=1)
        vbox.addLayout(buttons)
        self.resize(320, 420)

        self.calculate_button.clicked.connect(self.on_calculate)
        self.close_button.clicked.connect(self.close)

    @property
    def model(self) -> BDF:
        return self.gui.load_actions.model_objs['main'].model

    def update_scopes(self) -> None:
        """refills the All/Shown/group choices"""
        current = self.scope_combo.currentText()
        self.scope_combo.clear()
        names = [ALL_ELEMENTS, SHOWN_ELEMENTS] + [
            f'Group: {name}' for name in self.gui.groups if name != 'main']
        self.scope_combo.addItems(names)
        if current in names:
            self.scope_combo.setCurrentText(current)

    def get_element_ids(self) -> Optional[np.ndarray]:
        """the selected elements (None -> all)"""
        gui = self.gui
        scope = self.scope_combo.currentText()
        if scope == SHOWN_ELEMENTS:
            icells = gui.visibility_actions.get_shown_cells()
            return np.asarray(gui.element_ids)[icells]
        if scope.startswith('Group: '):
            return np.asarray(gui.groups[scope[len('Group: '):]].element_ids)
        return None

    def on_calculate(self) -> tuple[float, np.ndarray, np.ndarray, int]:
        """calculates and fills the table"""
        gui = self.gui
        mass, cg, inertia, nelements = get_mass_summary(self.model, self.get_element_ids())
        self.summary = (mass, cg, inertia, nelements)
        values = [mass, *cg, *inertia]
        for irow, value in enumerate(values):
            self.table.item(irow, 1).setText(f'{value:.6g}')
        self.table.item(len(NAMES) - 1, 1).setText(str(nelements))
        gui.log_info(f'mass properties ({self.scope_combo.currentText()}): mass={mass:.6g} '
                     f'cg={np.array2string(cg, precision=6)} '
                     f'I(cg)={np.array2string(inertia, precision=6)}')
        return self.summary


def _read_only_item(text: str) -> QTableWidgetItem:
    item = QTableWidgetItem(text)
    item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
    return item


class MassPlugin(Module):
    """opens the Mass Properties dialog (made on first use)"""
    formats = ('nastran3',)

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[MassWindow] = None

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('mass_properties', 'Mass Properties...', '', None,
             'Mass, CG, and inertia of the model, the shown elements, or a group',
             self.set_menu),
        ]
        return tools, {}

    def set_menu(self) -> MassWindow:
        """shows the dialog"""
        if self.window is None:
            self.window = self.add_window(MassWindow(self.gui))
        self.window.update_scopes()
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('mass_properties', 'Mass Properties...',
             default_input=os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'),
             default_results='',
             default_format='nastran3')
