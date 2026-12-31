"""
Nastran / NastranV GUI plugin: Tools -> Mass Properties...

Mass, CG, and inertia (about the CG, basic frame) for both ``nastran``
(``pyNastran.bdf.bdf.BDF``) and ``nastranv`` (``pyNastran.bdfv.bdf.BDF``):
 - the whole model
 - the shown elements (what the Model Browser / Area Pick / groups leave on
   screen)
 - a group
 - optional NSM set, nodal masses on shown/group elements, target mass delta,
   and a sortable Mass/CG breakdown by Property (PID), Material (MID), or
   Element Type (click a row to highlight).

+--------------------------------------------+
| Elements: [All Elements              v]    |
| NSM Set:  [0 (None)                  v]    |
| [ ] Include nodal masses  Target: [      ] |
| [ Summary ] [ Breakdown ]                  |
| +----------------------------------------+ |
| | Mass |  12.5                           | |
| | Xcg  |   1.2                           | |
| | ...  |                                 | |
| | Iyz  |   0.0                           | |
| +----------------------------------------+ |
|                      [Calculate] [Close]   |
+--------------------------------------------+

Registered in ``pyNastran/gui/plugins/__init__.py`` with
``formats = ('nastran', 'nastranv')``.

Notes
-----
- Masses (CONM2, CMASSi, ...) count when their element id is selected.
  'Shown Elements' only has the drawn cells; check 'Include nodal masses'
  to also include point masses attached to the nodes of the shown elements.
  'All Elements' always includes all masses.
- The inertia is about the CG of the selected elements.
"""
from __future__ import annotations
from collections import defaultdict
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QComboBox, QCheckBox, QPushButton,
    QTableWidget, QTableWidgetItem, QTabWidget, QWidget,
    QHBoxLayout, QVBoxLayout, QHeaderView, QAbstractItemView)

from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.mesh_utils.mass_properties import (
    NO_MASS,
    mass_properties as mass_properties_bdf,
    mass_properties_nsm as mass_properties_nsm_bdf,
)
from pyNastran.gui.plugins.module import Module
from pyNastran.bdfv.mesh_utils.mass_properties import (
    mass_properties as mass_properties_bdfv,
)
from pyNastran.bdfv.gui_plugins.loads_plugin import (
    get_nastran_model,
    get_coord_ids,
    get_coord_origin_beta,
)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.bdfv.bdf import BDF as BDFv

ALL_ELEMENTS = 'All Elements'
SHOWN_ELEMENTS = 'Shown Elements'
#: the summary table rows
NAMES = ['Mass', 'Xcg', 'Ycg', 'Zcg', 'Ixx', 'Iyy', 'Izz', 'Ixy', 'Ixz', 'Iyz', 'Elements']
BREAKDOWN_COLUMNS = ['Group', 'Mass', '% Mass', 'Xcg', 'Ycg', 'Zcg', 'Elements']
BREAKDOWN_MODES = ['Property (PID)', 'Material (MID)', 'Element Type']
MASS_HIGHLIGHT_NAME = 'mass_properties_plugin'


class _NumericTableItem(QTableWidgetItem):
    """QTableWidgetItem that sorts by numeric value when available."""
    def __init__(self, text: str, sort_value: Optional[float]=None):
        super().__init__(text)
        self.sort_value = sort_value
        self.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)

    def __lt__(self, other: QTableWidgetItem) -> bool:
        if (isinstance(other, _NumericTableItem)
                and self.sort_value is not None
                and other.sort_value is not None):
            return self.sort_value < other.sort_value
        # Avoid super().__lt__(other): in PySide6/shiboken6, calling
        # QTableWidgetItem.__lt__ through super() dispatches back into this
        # Python override (virtual operator<), overflowing the C stack (SIGSEGV).
        return self.text() < other.text()


def get_nsm_sets(model: BDF | BDFv) -> list[int]:
    """Gets the sorted list of NSM / NSMADD set ids in the model."""
    if isinstance(model, BDF):
        return sorted({int(nsm_id) for nsm_id in model.nsms}
                      | {int(nsm_id) for nsm_id in model.nsmadds})
    nsm_ids: set[int] = set()
    for attr in ('nsm', 'nsm1', 'nsml', 'nsml1', 'nsmadd'):
        card = getattr(model, attr, None)
        if card is not None and card.n > 0:
            nsm_ids.update(int(nid) for nid in np.unique(card.nsm_id))
    return sorted(nsm_ids)


def expand_with_nodal_masses(model: BDF | BDFv,
                             element_ids: np.ndarray) -> np.ndarray:
    """
    Adds point mass element ids (CONM2, CMASSi, ...) attached to any node
    of ``element_ids``.
    """
    element_ids = np.asarray(element_ids, dtype='int64')
    if len(element_ids) == 0:
        return element_ids

    if isinstance(model, BDF):
        node_ids: set[int] = set()
        for eid in element_ids:
            elem = model.elements.get(int(eid))
            if elem is not None:
                for nid in elem.node_ids:
                    if nid is not None:
                        node_ids.add(int(nid))
        if not node_ids:
            return element_ids
        extra_mids: list[int] = []
        for mid, mass_elem in model.masses.items():
            if any(nid in node_ids for nid in mass_elem.node_ids if nid is not None):
                extra_mids.append(int(mid))
        if not extra_mids:
            return element_ids
        return np.unique(np.concatenate([element_ids, np.asarray(extra_mids, dtype='int64')]))

    node_ids_list: list[np.ndarray] = []
    for card in model.element_cards:
        if card.n == 0 or not hasattr(card, 'nodes'):
            continue
        common = np.intersect1d(element_ids, card.element_id)
        if len(common) == 0:
            continue
        sliced = card.slice_card_by_id(common)
        nodes = np.asarray(sliced.nodes).ravel()
        node_ids_list.append(nodes[nodes > 0])
    if not node_ids_list:
        return element_ids
    selected_nids = np.unique(np.concatenate(node_ids_list))

    mass_types = {'CONM1', 'CONM2', 'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4'}
    extra_list: list[np.ndarray] = []
    for card in model.element_cards:
        if card.n == 0 or card.type not in mass_types:
            continue
        if hasattr(card, 'node_id'):
            nids = np.asarray(card.node_id)
            mask = np.isin(nids, selected_nids)
        elif hasattr(card, 'nodes'):
            nids = np.asarray(card.nodes)
            mask = np.isin(nids, selected_nids).any(axis=-1)
        else:
            continue
        if np.any(mask):
            extra_list.append(np.asarray(card.element_id[mask], dtype='int64'))
    if not extra_list:
        return element_ids
    return np.unique(np.concatenate([element_ids, *extra_list]))


def _get_mass_summary_bdf(model: BDF, element_ids: Optional[np.ndarray]=None,
                          nsm_id: int=0,
                          ) -> tuple[float, np.ndarray, np.ndarray, int]:
    """Mass summary for a non-vectorized BDF."""
    if element_ids is None:
        eids_arg = None
        mids_arg = None
        nelements = (
            sum(1 for elem in model.elements.values() if elem.type not in NO_MASS)
            + sum(1 for mass_elem in model.masses.values() if mass_elem.type not in NO_MASS)
        )
    else:
        eids_list = [int(eid) for eid in element_ids if int(eid) in model.elements]
        mids_list = [int(eid) for eid in element_ids if int(eid) in model.masses]
        nelements = (
            sum(1 for eid in eids_list if model.elements[eid].type not in NO_MASS)
            + sum(1 for mid in mids_list if model.masses[mid].type not in NO_MASS)
        )
        if nelements == 0:
            return 0.0, np.full(3, np.nan), np.zeros(6), 0
        eids_arg = eids_list
        mids_arg = mids_list

    if nsm_id != 0:
        mass_total, cg_total, inertia_total = mass_properties_nsm_bdf(
            model, element_ids=eids_arg, mass_ids=mids_arg,
            nsm_id=nsm_id, inertia_reference='cg')
    else:
        mass_total, cg_total, inertia_total = mass_properties_bdf(
            model, element_ids=eids_arg, mass_ids=mids_arg,
            inertia_reference='cg')
    mass_total = float(mass_total)
    cg_arr = np.full(3, np.nan) if mass_total == 0.0 else np.asarray(cg_total, dtype='float64')
    inertia_arr = np.asarray(inertia_total, dtype='float64')
    return mass_total, cg_arr, inertia_arr, int(nelements)


def _transform_inertia_to_local(inertia: np.ndarray, beta: np.ndarray) -> np.ndarray:
    """
    Rotates [Ixx, Iyy, Izz, Ixy, Ixz, Iyz] (with Ixy = +sum(m*dx*dy)) from basic
    into the local frame defined by ``beta`` (``v_local = beta @ v_basic``).
    """
    ixx, iyy, izz, ixy, ixz, iyz = inertia
    tensor = np.array([
        [ixx, -ixy, -ixz],
        [-ixy, iyy, -iyz],
        [-ixz, -iyz, izz],
    ], dtype='float64')
    rot = beta @ tensor @ beta.T
    return np.array([
        rot[0, 0], rot[1, 1], rot[2, 2],
        -rot[0, 1], -rot[0, 2], -rot[1, 2],
    ], dtype='float64')


def get_mass_summary(model: BDF | BDFv, element_ids: Optional[np.ndarray]=None,
                     nsm_id: int=0,
                     include_nodal_masses: bool=False,
                     coord_id: int=0,
                     ) -> tuple[float, np.ndarray, np.ndarray, int]:
    """
    Gets the total mass properties of a set of elements.

    Parameters
    ----------
    model : BDF | BDFv
        the Nastran model
    element_ids : (n, ) int ndarray; default=None -> all
        the elements
    nsm_id : int; default=0
        optional NSM / NSMADD set id (0 -> no NSM)
    include_nodal_masses : bool; default=False
        when ``element_ids`` is given, also include point masses at their nodes
    coord_id : int; default=0
        coordinate system id for CG and inertia output (0 = basic)

    Returns
    -------
    mass : float
        the total mass
    cg : (3, ) float ndarray
        the center of gravity in ``coord_id`` (NaN if the mass is 0)
    inertia : (6, ) float ndarray
        [Ixx, Iyy, Izz, Ixy, Ixz, Iyz] about the cg in ``coord_id`` (Ixy = sum(m*dx*dy))
    nelements : int
        the number of elements with mass properties
    """
    origin, beta = get_coord_origin_beta(model, coord_id)
    if element_ids is not None:
        element_ids = np.asarray(element_ids)
        if len(element_ids) == 0:
            return 0.0, np.full(3, np.nan), np.zeros(6), 0
        if include_nodal_masses:
            element_ids = expand_with_nodal_masses(model, element_ids)

    if isinstance(model, BDF):
        mass_total, cg_total, inertia_total, nelements = _get_mass_summary_bdf(
            model, element_ids=element_ids, nsm_id=nsm_id)
    else:
        eids, mass, cg, inertia = mass_properties_bdfv(
            model, nsm_id=nsm_id, element_id=element_ids, inertia_reference='cg')
        is_element = (eids >= 0)
        mass_total = float(mass.sum())
        if mass_total == 0.0:
            cg_total = np.full(3, np.nan)
        else:
            cg_total = (mass[:, np.newaxis] * cg).sum(axis=0) / mass_total
        inertia_total = inertia.sum(axis=0)
        nelements = int(is_element.sum())

    if coord_id != 0:
        if np.all(np.isfinite(cg_total)):
            cg_total = beta @ (cg_total - origin)
        inertia_total = _transform_inertia_to_local(inertia_total, beta)
    return mass_total, cg_total, inertia_total, nelements


def _element_group_key_bdf(model: BDF, elem: Any, mode: str) -> str:
    """Gets the breakdown group label for a non-vectorized BDF element/mass."""
    if mode == 'Element Type':
        return elem.type
    if mode == 'Property (PID)':
        pid = elem.Pid() if hasattr(elem, 'pid_ref') else None
        if pid is None or pid <= 0:
            return f'{elem.type} (no PID)'
        prop = model.properties.get(pid) or model.properties_mass.get(pid)
        ptype = f' {prop.type}' if prop is not None else ''
        return f'PID {pid}{ptype}'
    # Material (MID)
    if hasattr(elem, 'mid_ref'):
        mid = elem.Mid()
        return f'MID {mid}' if mid else f'{elem.type} (no MID)'
    pid = elem.Pid() if hasattr(elem, 'pid_ref') else None
    prop = model.properties.get(pid) if pid is not None else None
    if prop is not None:
        if hasattr(prop, 'mid_ref'):
            mid = prop.Mid()
            return f'MID {mid}' if mid else f'{prop.type} (no MID)'
        if hasattr(prop, 'mids'):
            mids = sorted({int(m) for m in prop.mids if m})
            if len(mids) == 1:
                return f'MID {mids[0]}'
            if mids:
                return 'MID ' + '/'.join(str(m) for m in mids)
    return f'{elem.type} (no MID)'


def _get_mass_breakdown_bdf(model: BDF, mode: str,
                            element_ids: Optional[np.ndarray]=None,
                            nsm_id: int=0) -> list[dict[str, Any]]:
    """Computes mass/CG breakdown rows for a non-vectorized BDF."""
    groups: dict[str, list[int]] = defaultdict(list)
    if element_ids is None:
        for eid, elem in model.elements.items():
            if elem.type not in NO_MASS:
                groups[_element_group_key_bdf(model, elem, mode)].append(int(eid))
        for mid, mass_elem in model.masses.items():
            if mass_elem.type not in NO_MASS:
                groups[_element_group_key_bdf(model, mass_elem, mode)].append(int(mid))
    else:
        for eid in element_ids:
            eid_int = int(eid)
            elem = model.elements.get(eid_int)
            if elem is None:
                elem = model.masses.get(eid_int)
            if elem is not None and elem.type not in NO_MASS:
                groups[_element_group_key_bdf(model, elem, mode)].append(eid_int)

    rows: list[dict[str, Any]] = []
    for label, eids_list in groups.items():
        eids_arr = np.asarray(eids_list, dtype='int64')
        mass_i, cg_i, unused_inertia, nelems_i = _get_mass_summary_bdf(
            model, element_ids=eids_arr, nsm_id=nsm_id)
        rows.append({
            'label': label,
            'mass': mass_i,
            'cg': cg_i,
            'nelements': nelems_i,
            'element_ids': eids_arr,
        })
    return rows


def _get_mass_breakdown_bdfv(model: BDFv, mode: str,
                             element_ids: Optional[np.ndarray]=None,
                             nsm_id: int=0) -> list[dict[str, Any]]:
    """Computes mass/CG breakdown rows for a vectorized BDFv."""
    eids_all, mass_all, cg_all, unused_inertia = mass_properties_bdfv(
        model, nsm_id=nsm_id, element_id=element_ids, inertia_reference='cg')
    valid = eids_all >= 0
    if not np.any(valid):
        return []
    eids_all = eids_all[valid]
    mass_all = mass_all[valid]
    cg_all = cg_all[valid]

    # Map each element id to its group label from the model cards
    eid_to_label: dict[int, str] = {}
    for card in model.element_cards:
        if card.n == 0 or card.type in NO_MASS:
            continue
        card_eids = card.element_id
        if mode == 'Element Type':
            for eid in card_eids:
                eid_to_label[int(eid)] = card.type
        elif mode == 'Property (PID)':
            if hasattr(card, 'property_id'):
                for eid, pid in zip(card_eids, card.property_id):
                    eid_to_label[int(eid)] = f'PID {int(pid)}' if pid > 0 else f'{card.type} (no PID)'
            else:
                for eid in card_eids:
                    eid_to_label[int(eid)] = f'{card.type} (no PID)'
        else:  # Material (MID)
            if hasattr(card, 'material_id'):
                for eid, mid in zip(card_eids, card.material_id):
                    eid_to_label[int(eid)] = f'MID {int(mid)}' if mid > 0 else f'{card.type} (no MID)'
            elif hasattr(card, 'property_id'):
                pid_to_mid: dict[int, str] = {}
                for pcard in getattr(model, 'property_cards', ()):
                    if pcard.n == 0:
                        continue
                    if hasattr(pcard, 'material_id'):
                        if hasattr(pcard, 'ilayer'):
                            mid_iter = (pcard.material_id[i0:i1] for i0, i1 in pcard.ilayer)
                        else:
                            mid_iter = pcard.material_id
                        for pid, mid in zip(pcard.property_id, mid_iter):
                            mids = sorted({int(m) for m in np.atleast_1d(mid) if m > 0})
                            if len(mids) == 1:
                                pid_to_mid[int(pid)] = f'MID {mids[0]}'
                            elif mids:
                                pid_to_mid[int(pid)] = 'MID ' + '/'.join(str(m) for m in mids)
                            else:
                                pid_to_mid[int(pid)] = f'{pcard.type} (no MID)'
                for eid, pid in zip(card_eids, card.property_id):
                    eid_to_label[int(eid)] = pid_to_mid.get(int(pid), f'{card.type} (no MID)')
            else:
                for eid in card_eids:
                    eid_to_label[int(eid)] = f'{card.type} (no MID)'

    groups: dict[str, list[int]] = defaultdict(list)
    for idx, eid in enumerate(eids_all):
        label = eid_to_label.get(int(eid), 'Other')
        groups[label].append(idx)

    rows: list[dict[str, Any]] = []
    for label, idxs in groups.items():
        idx_arr = np.asarray(idxs, dtype='int64')
        m_sub = mass_all[idx_arr]
        mass_i = float(m_sub.sum())
        if mass_i == 0.0:
            cg_i = np.full(3, np.nan)
        else:
            cg_i = (m_sub[:, np.newaxis] * cg_all[idx_arr]).sum(axis=0) / mass_i
        eids_unique = np.unique(eids_all[idx_arr])
        rows.append({
            'label': label,
            'mass': mass_i,
            'cg': cg_i,
            'nelements': int(len(eids_unique)),
            'element_ids': eids_unique,
        })
    return rows


def get_mass_breakdown(model: BDF | BDFv, mode: str='Property (PID)',
                       element_ids: Optional[np.ndarray]=None,
                       nsm_id: int=0,
                       include_nodal_masses: bool=False,
                       coord_id: int=0,
                       ) -> list[dict[str, Any]]:
    """
    Gets mass and CG broken down by Property (PID), Material (MID), or
    Element Type, sorted by descending mass.

    Returns
    -------
    rows : list[dict]
        each dict has keys 'label', 'mass', 'percent', 'cg', 'nelements', 'element_ids'
    """
    origin, beta = get_coord_origin_beta(model, coord_id)
    if element_ids is not None:
        element_ids = np.asarray(element_ids)
        if len(element_ids) == 0:
            return []
        if include_nodal_masses:
            element_ids = expand_with_nodal_masses(model, element_ids)

    if isinstance(model, BDF):
        rows = _get_mass_breakdown_bdf(model, mode, element_ids=element_ids, nsm_id=nsm_id)
    else:
        rows = _get_mass_breakdown_bdfv(model, mode, element_ids=element_ids, nsm_id=nsm_id)

    total_mass = sum(row['mass'] for row in rows)
    for row in rows:
        row['percent'] = (100.0 * row['mass'] / total_mass) if total_mass != 0.0 else 0.0
        if coord_id != 0 and np.all(np.isfinite(row['cg'])):
            row['cg'] = beta @ (row['cg'] - origin)
    rows.sort(key=lambda row: row['mass'], reverse=True)
    return rows


class MassWindow(QDialog):
    """the Mass Properties dialog (non-modal)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Mass Properties')
        #: the last result (mass, cg, inertia, nelements)
        self.summary: Optional[tuple[float, np.ndarray, np.ndarray, int]] = None
        #: the last breakdown rows
        self.breakdown_rows: list[dict[str, Any]] = []

        self.scope_combo = QComboBox(self)
        self.nsm_combo = QComboBox(self)
        self.coord_combo = QComboBox(self)
        self.nodal_mass_checkbox = QCheckBox('Include nodal masses', self)
        self.target_mass_edit = QLineEdit('', self)
        self.target_mass_edit.setPlaceholderText('optional')
        self.target_label = QLabel('', self)

        # Summary tab
        self.table = QTableWidget(len(NAMES), 2, self)
        self.table.setHorizontalHeaderLabels(['Property', 'Value'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        for irow, name in enumerate(NAMES):
            self.table.setItem(irow, 0, _read_only_item(name))
            self.table.setItem(irow, 1, _read_only_item(''))

        summary_tab = QWidget(self)
        summary_vbox = QVBoxLayout(summary_tab)
        summary_vbox.addWidget(self.table, stretch=1)
        summary_vbox.addWidget(self.target_label)

        # Breakdown tab
        self.breakdown_mode_combo = QComboBox(self)
        self.breakdown_mode_combo.addItems(BREAKDOWN_MODES)
        self.breakdown_table = QTableWidget(0, len(BREAKDOWN_COLUMNS), self)
        self.breakdown_table.setHorizontalHeaderLabels(BREAKDOWN_COLUMNS)
        self.breakdown_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.breakdown_table.verticalHeader().setVisible(False)
        self.breakdown_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.breakdown_table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.breakdown_table.setSortingEnabled(True)

        breakdown_tab = QWidget(self)
        breakdown_vbox = QVBoxLayout(breakdown_tab)
        mode_row = QHBoxLayout()
        mode_row.addWidget(QLabel('Group By:', self))
        mode_row.addWidget(self.breakdown_mode_combo, stretch=1)
        breakdown_vbox.addLayout(mode_row)
        breakdown_vbox.addWidget(self.breakdown_table, stretch=1)

        self.tabs = QTabWidget(self)
        self.tabs.addTab(summary_tab, 'Summary')
        self.tabs.addTab(breakdown_tab, 'Breakdown')

        self.calculate_button = QPushButton('Calculate', self)
        self.clear_button = QPushButton('Clear Highlight', self)
        self.close_button = QPushButton('Close', self)

        scope_row = QHBoxLayout()
        scope_row.addWidget(QLabel('Elements:', self))
        scope_row.addWidget(self.scope_combo, stretch=1)
        nsm_row = QHBoxLayout()
        nsm_row.addWidget(QLabel('NSM Set:', self))
        nsm_row.addWidget(self.nsm_combo, stretch=1)
        coord_row = QHBoxLayout()
        coord_row.addWidget(QLabel('Coord:', self))
        coord_row.addWidget(self.coord_combo, stretch=1)
        options_row = QHBoxLayout()
        options_row.addWidget(self.nodal_mass_checkbox)
        options_row.addWidget(QLabel('Target Mass:', self))
        options_row.addWidget(self.target_mass_edit, stretch=1)
        buttons = QHBoxLayout()
        buttons.addStretch()
        buttons.addWidget(self.calculate_button)
        buttons.addWidget(self.clear_button)
        buttons.addWidget(self.close_button)

        vbox = QVBoxLayout(self)
        vbox.addLayout(scope_row)
        vbox.addLayout(nsm_row)
        vbox.addLayout(coord_row)
        vbox.addLayout(options_row)
        vbox.addWidget(self.tabs, stretch=1)
        vbox.addLayout(buttons)
        self.resize(480, 500)

        self.calculate_button.clicked.connect(self.on_calculate)
        self.clear_button.clicked.connect(self.on_clear_highlight)
        self.close_button.clicked.connect(self.close)
        self.breakdown_mode_combo.currentIndexChanged.connect(self.on_update_breakdown)
        self.breakdown_table.itemSelectionChanged.connect(self.on_breakdown_row_selected)

    @property
    def model(self) -> BDF | BDFv:
        model = get_nastran_model(self.gui)
        if model is None:
            raise RuntimeError('no Nastran model is loaded')
        return model

    def update_scopes(self) -> None:
        """refills the All/Shown/group and NSM choices"""
        current = self.scope_combo.currentText()
        self.scope_combo.clear()
        names = [ALL_ELEMENTS, SHOWN_ELEMENTS] + [
            f'Group: {name}' for name in self.gui.groups if name != 'main']
        self.scope_combo.addItems(names)
        if current in names:
            self.scope_combo.setCurrentText(current)

        current_nsm = self.nsm_combo.currentData()
        self.nsm_combo.clear()
        self.nsm_combo.addItem('0 (None)', 0)
        for nsm_id in get_nsm_sets(self.model):
            self.nsm_combo.addItem(str(nsm_id), nsm_id)
        if current_nsm is not None:
            idx = self.nsm_combo.findData(current_nsm)
            if idx >= 0:
                self.nsm_combo.setCurrentIndex(idx)

        current_cid = self.coord_combo.currentData()
        self.coord_combo.clear()
        for cid in get_coord_ids(self.model):
            label = '0 (Basic)' if cid == 0 else str(cid)
            self.coord_combo.addItem(label, cid)
        if current_cid is not None:
            idx = self.coord_combo.findData(current_cid)
            if idx >= 0:
                self.coord_combo.setCurrentIndex(idx)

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

    def get_nsm_id(self) -> int:
        """the selected NSM set id (0 -> None)"""
        nsm_id = self.nsm_combo.currentData()
        return 0 if nsm_id is None else int(nsm_id)

    def get_coord_id(self) -> int:
        """the selected coordinate system id (0 -> Basic)"""
        cid = self.coord_combo.currentData()
        return 0 if cid is None else int(cid)

    def set_coord_id(self, coord_id: int) -> None:
        """selects a coordinate system"""
        index = self.coord_combo.findData(coord_id)
        if index < 0:
            raise ValueError(f'unknown coord_id={coord_id}')
        self.coord_combo.setCurrentIndex(index)

    def on_calculate(self) -> tuple[float, np.ndarray, np.ndarray, int]:
        """calculates and fills the summary and breakdown tables"""
        gui = self.gui
        element_ids = self.get_element_ids()
        nsm_id = self.get_nsm_id()
        coord_id = self.get_coord_id()
        include_nodal = self.nodal_mass_checkbox.isChecked()
        mass, cg, inertia, nelements = get_mass_summary(
            self.model, element_ids=element_ids, nsm_id=nsm_id,
            include_nodal_masses=include_nodal, coord_id=coord_id)
        self.summary = (mass, cg, inertia, nelements)
        values = [mass, *cg, *inertia]
        for irow, value in enumerate(values):
            self.table.item(irow, 1).setText(f'{value:.6g}')
        self.table.item(len(NAMES) - 1, 1).setText(str(nelements))

        target_text = self.target_mass_edit.text().strip()
        if target_text:
            try:
                target = float(target_text)
                delta = mass - target
                pct = (100.0 * delta / target) if target != 0.0 else np.nan
                self.target_label.setText(
                    f'vs Target ({target:.6g}): delta = {delta:+.6g} ({pct:+.2f}%)')
            except ValueError:
                self.target_label.setText('vs Target: invalid number')
        else:
            self.target_label.setText('')

        self.on_update_breakdown()
        gui.log_info(f'mass properties ({self.scope_combo.currentText()}, cid={coord_id}): '
                     f'mass={mass:.6g} '
                     f'cg={np.array2string(cg, precision=6)} '
                     f'I(cg)={np.array2string(inertia, precision=6)}')
        return self.summary

    def on_update_breakdown(self) -> list[dict[str, Any]]:
        """recomputes and fills the breakdown table"""
        if get_nastran_model(self.gui) is None:
            return []
        mode = self.breakdown_mode_combo.currentText()
        self.breakdown_rows = get_mass_breakdown(
            self.model, mode=mode,
            element_ids=self.get_element_ids(),
            nsm_id=self.get_nsm_id(),
            include_nodal_masses=self.nodal_mass_checkbox.isChecked(),
            coord_id=self.get_coord_id())

        self.breakdown_table.setSortingEnabled(False)
        self.breakdown_table.setRowCount(len(self.breakdown_rows))
        for irow, row in enumerate(self.breakdown_rows):
            label_item = _NumericTableItem(row['label'])
            label_item.setData(Qt.UserRole, row['element_ids'])
            self.breakdown_table.setItem(irow, 0, label_item)
            self.breakdown_table.setItem(
                irow, 1, _NumericTableItem(f"{row['mass']:.6g}", row['mass']))
            self.breakdown_table.setItem(
                irow, 2, _NumericTableItem(f"{row['percent']:.2f}%", row['percent']))
            cg = row['cg']
            for icol, val in enumerate(cg, start=3):
                self.breakdown_table.setItem(
                    irow, icol, _NumericTableItem(f'{val:.6g}', float(val) if np.isfinite(val) else -np.inf))
            self.breakdown_table.setItem(
                irow, 6, _NumericTableItem(str(row['nelements']), float(row['nelements'])))
        self.breakdown_table.setSortingEnabled(True)
        return self.breakdown_rows

    def on_breakdown_row_selected(self) -> None:
        """highlights the elements of the selected breakdown row"""
        items = self.breakdown_table.selectedItems()
        if not items:
            return
        irow = items[0].row()
        label_item = self.breakdown_table.item(irow, 0)
        if label_item is None:
            return
        eids = label_item.data(Qt.UserRole)
        if eids is None or len(eids) == 0:
            return
        self.gui.mark_actions.highlight_elements(
            eids, name=MASS_HIGHLIGHT_NAME)

    def on_clear_highlight(self) -> None:
        """clears the breakdown highlight"""
        self.gui.mark_actions.clear_highlight(MASS_HIGHLIGHT_NAME)


def _read_only_item(text: str) -> QTableWidgetItem:
    item = QTableWidgetItem(text)
    item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
    return item


class MassPlugin(Module):
    """opens the Mass Properties dialog (made on first use)"""
    formats = ('nastran', 'nastranv')
    script_methods = ('mass_properties',)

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

    def set_menu(self) -> Optional[MassWindow]:
        """shows the dialog (None if no Nastran model is loaded)"""
        if get_nastran_model(self.gui) is None:
            self.gui.log_error('Mass Properties: no model is loaded')
            return None
        if self.window is None:
            self.window = self.add_window(MassWindow(self.gui))
        self.window.update_scopes()
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window

    def mass_properties(self, scope: str=ALL_ELEMENTS, nsm_id: int=0,
                        include_nodal_masses: bool=False,
                        breakdown_by: Optional[str]=None,
                        coord_id: int=0) -> dict[str, Any]:
        """Computes mass, CG, inertia, and optional breakdown for the loaded model."""
        model = get_nastran_model(self.gui)
        if model is None:
            raise RuntimeError('Mass Properties: no Nastran model is loaded')
        if self.window is None:
            self.window = self.add_window(MassWindow(self.gui))
        self.window.update_scopes()
        if self.window.scope_combo.findText(scope) < 0:
            raise ValueError(f'unknown scope={scope!r}')
        self.window.scope_combo.setCurrentText(scope)
        idx = self.window.nsm_combo.findData(nsm_id)
        if idx < 0:
            raise ValueError(f'unknown nsm_id={nsm_id}')
        self.window.nsm_combo.setCurrentIndex(idx)
        self.window.set_coord_id(coord_id)
        self.window.nodal_mass_checkbox.setChecked(include_nodal_masses)
        if breakdown_by is not None:
            if breakdown_by not in BREAKDOWN_MODES:
                raise ValueError(f'breakdown_by must be one of {BREAKDOWN_MODES}; got {breakdown_by!r}')
            self.window.breakdown_mode_combo.setCurrentText(breakdown_by)
        mass, cg, inertia, nelements = self.window.on_calculate()
        result: dict[str, Any] = {
            'scope': scope,
            'nsm_id': nsm_id,
            'coord_id': coord_id,
            'mass': mass,
            'cg': cg.tolist(),
            'inertia': inertia.tolist(),
            'nelements': nelements,
        }
        if breakdown_by is not None:
            result['breakdown'] = [
                {
                    'label': row['label'],
                    'mass': row['mass'],
                    'percent': row['percent'],
                    'cg': row['cg'].tolist(),
                    'nelements': row['nelements'],
                }
                for row in self.window.breakdown_rows
            ]
        return result


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('mass_properties', 'Mass Properties...',
             default_input=os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'),
             default_results='',
             default_format='nastranv')
