"""
Bar/beam force diagrams (Tools -> Bar/Beam Force Diagrams...): CBAR/CBEAM
moment, shear, axial, and torque drawn along the shown elements from the OP2.

defines:
 - BeamAxes
 - get_beam_axes(model, element_ids=None)
 - get_diagram_tables(model)
 - get_element_stations(obj, element_id, component, itime=0)
 - diagram_patches(xyz_a, xyz_b, direction, stations, values, scale)
 - BeamDiagramWindow
 - BeamDiagramPlugin

::

    Result: [subcase 1 v]  Time/Mode: [1.0 v]
    Component: [Moment plane 1 (M1) v]  Scale: [auto]  [x] Label Max
    [Show]  [Clear]
    +--------------------------------------------------+
    | Element | Type  | End A  | End B  | Max |value|   |
    |   13    | CBAR  | 120.0  | -80.0  | 120.0         |
    +--------------------------------------------------+
                                               [Close]

Notes
-----
- Plane 1 (M1, V1) is drawn along the element y axis (the v vector side) and
  plane 2 (M2, V2) along z; axial and torque are drawn along y.  A positive
  value is drawn on the +y/+z side (red), a negative one on the -y/-z side
  (blue), i.e., the Nastran sign convention, not the tension side.
- The diagram starts at the offset ends (GA + WA, GB + WB); the axes are
  from ``CBAR/CBEAM.get_axes`` (OFFT aware).
- CBAR forces (OEF type 34) are only known at the ends, so M is linear and
  V/P/T are constant along the bar.  The NX station table (type 100,
  RealCBar100ForceArray) and CBEAM use every output station (the SD/station
  column; CBEAM has 2 to 11).
- The axes come from the deck (``gui.infile_name``; a .op2 geometry file is
  read with ``read_op2_geom``) and the forces from the loaded OP2.  Both are
  re-read only when the file changes.
- Auto scale: the largest |value| of the drawn elements is 10% of the model size.
- TODO: complex (SOL 108/111) force tables aren't supported (real data only).
"""
from __future__ import annotations
import os
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QPushButton, QComboBox, QCheckBox, QTableWidget,
    QTableWidgetItem, QHBoxLayout, QVBoxLayout, QHeaderView, QAbstractItemView)

from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_geom import read_op2_geom
from pyNastran.gui.plugins.module import Module
from pyNastran.gui.headless_draw import draw_patches, draw_labels
from pyNastran.gui.vtk_util import vtk_to_numpy
from pyNastran.gui.menus.load_combination.load_combination import get_results_filename
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.bdf.bdf import BDF
    from pyNastran.gui.main_window import MainWindow

#: name: (CBAR columns at end A/B, station-table column (CBEAM/CBAR100), plane axis)
COMPONENTS: dict[str, tuple[tuple[int, int], int, str]] = {
    'Moment plane 1 (M1)': ((0, 2), 1, 'y'),
    'Moment plane 2 (M2)': ((1, 3), 2, 'z'),
    'Shear plane 1 (V1)': ((4, 4), 3, 'y'),
    'Shear plane 2 (V2)': ((5, 5), 4, 'z'),
    'Axial (P)': ((6, 6), 5, 'y'),
    'Torque (T)': ((7, 7), 6, 'y'),
}
POSITIVE_COLOR = (0.85, 0.2, 0.2)
NEGATIVE_COLOR = (0.2, 0.35, 0.85)
DIAGRAM_HIGHLIGHT_NAME = 'beam_diagram'
#: the auto scale draws the largest value at this fraction of the model size
AUTO_SCALE_FRACTION = 0.1


class BeamAxes:
    """the drawing frame of a CBAR/CBEAM (basic)"""
    def __init__(self, element_id: int, element_type: str, xyz_a: np.ndarray,
                 xyz_b: np.ndarray, yhat: np.ndarray, zhat: np.ndarray):
        self.element_id = element_id
        #: 'CBAR' or 'CBEAM'
        self.element_type = element_type
        #: the end A/B points including the offsets (GA + WA, GB + WB)
        self.xyz_a = xyz_a
        self.xyz_b = xyz_b
        #: the element y/z axes
        self.yhat = yhat
        self.zhat = zhat

    def __repr__(self) -> str:
        return f'BeamAxes(eid={self.element_id}, type={self.element_type})'


def get_beam_axes(model: BDF, log: Optional[SimpleLogger]=None) -> dict[int, BeamAxes]:
    """
    Gets the end points and y/z axes of every CBAR/CBEAM

    Parameters
    ----------
    model : BDF
        a cross-referenced model
    log : SimpleLogger; default=None -> model.log
        warns about elements with bad axes (they're skipped)

    Returns
    -------
    axes : dict[eid, BeamAxes]
    """
    log = model.log if log is None else log
    axes = {}
    for eid, elem in model.elements.items():
        if elem.type not in ('CBAR', 'CBEAM'):
            continue
        try:
            is_failed, (unused_v, unused_ihat, yhat, zhat, wa, wb) = elem.get_axes(model)
        except (ValueError, KeyError, AttributeError, NotImplementedError) as error:
            # a bad/unsupported orientation (e.g., CBEAM BIT) shouldn't stop the rest
            log.warning(f'cannot get the axes of {elem.type} {eid}: {error}')
            continue
        if is_failed or yhat is None:
            log.warning(f'cannot get the axes of {elem.type} {eid}')
            continue
        nid1, nid2 = elem.node_ids
        xyz_a = model.nodes[nid1].get_position() + np.asarray(wa, dtype='float64')
        xyz_b = model.nodes[nid2].get_position() + np.asarray(wb, dtype='float64')
        axes[eid] = BeamAxes(eid, elem.type, xyz_a, xyz_b,
                             np.asarray(yhat, dtype='float64'), np.asarray(zhat, dtype='float64'))
    return axes


def get_diagram_tables(model: OP2) -> dict[Any, dict[str, Any]]:
    """
    Gets the real CBAR/CBEAM force tables

    Returns
    -------
    tables : dict[key, dict[str, obj]]
        key is the OP2 result key (the subcase id); the inner dict has
        'CBAR' and/or 'CBEAM'
    """
    force = model.op2_results.force
    tables: dict[Any, dict[str, Any]] = {}
    for element_type, res_dict in [('CBAR', force.cbar_force), ('CBEAM', force.cbeam_force)]:
        for key, obj in res_dict.items():
            data = getattr(obj, 'data', None)
            if not isinstance(data, np.ndarray) or np.iscomplexobj(data):
                continue
            # combine=True keys can be np.int64, which QComboBox.findData(1) doesn't match
            key = int(key) if isinstance(key, np.integer) else key
            tables.setdefault(key, {})[element_type] = obj
    return tables


def get_element_stations(obj: Any, element_type: str, element_id: int, component: str,
                         itime: int=0) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the force of an element along its length

    Parameters
    ----------
    obj : RealCBarForceArray / RealCBar100ForceArray / RealCBeamForceArray
        the force table
    element_type : str
        'CBAR' or 'CBEAM'
    component : str
        a key of COMPONENTS
    itime : int; default=0
        the time/mode/load step index

    Returns
    -------
    stations : (n, ) float ndarray
        the station (0=end A, 1=end B), sorted
    values : (n, ) float ndarray
        the force at each station

    Raises
    ------
    KeyError : the element isn't in the table
    """
    bar_columns, station_column, unused_plane = COMPONENTS[component]
    headers = list(getattr(obj, 'headers', []))
    if not headers or headers[0] not in ('sd', 'station'):
        # CBAR (34): one row per element with the end A/B moments
        irows = np.flatnonzero(np.asarray(obj.element) == element_id)
        if len(irows) == 0:
            raise KeyError(f'{element_type} {element_id} is not in the force table')
        row = obj.data[itime, irows[0], :]
        return np.array([0., 1.]), np.array([row[bar_columns[0]], row[bar_columns[1]]],
                                            dtype='float64')

    # CBEAM (2) / CBAR (100; NX intermediate stations): a row per station
    nrows = obj.data.shape[1]
    element_node = getattr(obj, 'element_node', None)
    if element_node is not None and len(element_node) == nrows:
        row_element_ids = np.asarray(element_node)[:, 0]
    else:
        row_element_ids = np.asarray(obj.element)
    irows = np.flatnonzero(row_element_ids == element_id)
    if len(irows) == 0:
        raise KeyError(f'{element_type} {element_id} is not in the force table')
    stations = np.asarray(obj.data[itime, irows, 0], dtype='float64')
    values = np.asarray(obj.data[itime, irows, station_column], dtype='float64')
    isort = np.argsort(stations, kind='stable')
    return stations[isort], values[isort]


def diagram_patches(xyz_a: np.ndarray, xyz_b: np.ndarray, direction: np.ndarray,
                    stations: np.ndarray, values: np.ndarray,
                    scale: float) -> list[tuple[np.ndarray, int]]:
    """
    Makes the polygons of a force diagram along an element

    Parameters
    ----------
    xyz_a / xyz_b : (3, ) float ndarray
        the element ends
    direction : (3, ) float ndarray
        the unit vector a positive value is drawn along
    stations : (n, ) float ndarray
        the sorted stations (0=A, 1=B)
    values : (n, ) float ndarray
        the value at each station
    scale : float
        length per unit value

    Returns
    -------
    patches : list[(corners, sign)]
        corners is (3 or 4, 3); sign is +1/-1.  A segment that changes sign
        is split at the zero crossing into two triangles; zero segments are
        skipped.
    """
    xyz_a = np.asarray(xyz_a, dtype='float64')
    dxyz = np.asarray(xyz_b, dtype='float64') - xyz_a
    direction = np.asarray(direction, dtype='float64')

    def base(station: float) -> np.ndarray:
        return xyz_a + station * dxyz

    def tip(station: float, value: float) -> np.ndarray:
        return base(station) + scale * value * direction

    patches = []
    for s0, s1, v0, v1 in zip(stations[:-1], stations[1:], values[:-1], values[1:]):
        if s1 <= s0 or (v0 == 0. and v1 == 0.):
            continue
        if v0 * v1 < 0.:
            szero = s0 + (s1 - s0) * v0 / (v0 - v1)
            patches.append((np.array([base(s0), base(szero), tip(s0, v0)]), int(np.sign(v0))))
            patches.append((np.array([base(szero), base(s1), tip(s1, v1)]), int(np.sign(v1))))
            continue
        sign = int(np.sign(v0 if v0 != 0. else v1))
        if v0 == 0.:
            corners = [base(s0), base(s1), tip(s1, v1)]
        elif v1 == 0.:
            corners = [base(s0), base(s1), tip(s0, v0)]
        else:
            corners = [base(s0), base(s1), tip(s1, v1), tip(s0, v0)]
        patches.append((np.array(corners), sign))
    return patches


def _read_geometry(filename: str, log: SimpleLogger) -> BDF:
    """reads the deck (or an OP2 with geometry) for the CBAR/CBEAM axes"""
    if filename.lower().endswith('.op2'):
        return read_op2_geom(filename, log=log, debug=None, build_dataframe=False)
    return read_bdf(filename, xref=True, log=log, debug=None)


class BeamDiagramWindow(QDialog):
    """the Bar/Beam Force Diagrams dialog (non-modal)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Bar/Beam Force Diagrams')
        #: (path, mtime) of the deck/OP2 that were read
        self._geometry_key: tuple = ()
        self._results_key: tuple = ()
        self.axes: dict[int, BeamAxes] = {}
        self.tables: dict[Any, dict[str, Any]] = {}
        #: (eid, type, end A, end B, max |value|) of the last diagram; largest first
        self.rows: list[tuple[int, str, float, float, float]] = []

        self.file_label = QLabel('', self)
        self.result_combo = QComboBox(self)
        self.time_combo = QComboBox(self)
        self.component_combo = QComboBox(self)
        self.component_combo.addItems(list(COMPONENTS))
        self.scale_edit = QLineEdit('auto', self)
        self.scale_edit.setToolTip("length per unit force/moment; 'auto': the largest "
                                   "value is 10% of the model size")
        self.label_checkbox = QCheckBox('Label Max', self)
        self.label_checkbox.setChecked(True)
        self.show_button = QPushButton('Show', self)
        self.clear_button = QPushButton('Clear', self)
        self.close_button = QPushButton('Close', self)
        self.table = QTableWidget(0, 5, self)
        self.table.setHorizontalHeaderLabels(['Element', 'Type', 'End A', 'End B', 'Max |value|'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)

        row1 = QHBoxLayout()
        row1.addWidget(QLabel('Result:', self))
        row1.addWidget(self.result_combo, stretch=1)
        row1.addWidget(QLabel('Time/Mode:', self))
        row1.addWidget(self.time_combo, stretch=1)
        row2 = QHBoxLayout()
        row2.addWidget(QLabel('Component:', self))
        row2.addWidget(self.component_combo, stretch=1)
        row2.addWidget(QLabel('Scale:', self))
        row2.addWidget(self.scale_edit)
        row2.addWidget(self.label_checkbox)
        row3 = QHBoxLayout()
        row3.addWidget(self.show_button)
        row3.addWidget(self.clear_button)
        row3.addStretch()
        buttons = QHBoxLayout()
        buttons.addStretch()
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addWidget(self.file_label)
        vbox.addLayout(row1)
        vbox.addLayout(row2)
        vbox.addLayout(row3)
        vbox.addWidget(self.table, stretch=1)
        vbox.addLayout(buttons)
        self.resize(560, 480)

        self.result_combo.currentIndexChanged.connect(self.on_result_changed)
        self.show_button.clicked.connect(self.on_show)
        self.clear_button.clicked.connect(self.on_clear)
        self.table.cellDoubleClicked.connect(self.on_row_double_clicked)
        self.close_button.clicked.connect(self.close)

    # ------------------------------------------------------------------
    def update_results(self) -> bool:
        """re-reads the deck/OP2 if they changed; returns False if either is missing"""
        gui = self.gui
        op2_filename = get_results_filename(gui)
        geometry_filename = gui.infile_name
        if op2_filename is None or not os.path.exists(op2_filename):
            gui.log_error('load an OP2 with CBAR/CBEAM forces first')
            return False
        if not isinstance(geometry_filename, str) or not os.path.exists(geometry_filename):
            gui.log_error(f'cannot find the geometry file {geometry_filename!r}')
            return False

        key = (os.path.abspath(geometry_filename), os.path.getmtime(geometry_filename))
        if key != self._geometry_key:
            self.axes = get_beam_axes(_read_geometry(geometry_filename, gui.log), gui.log)
            self._geometry_key = key
        key = (os.path.abspath(op2_filename), os.path.getmtime(op2_filename))
        if key != self._results_key:
            model = OP2(log=gui.log, debug=None)
            model.read_op2(op2_filename, combine=True, build_dataframe=False)
            self.tables = get_diagram_tables(model)
            self._results_key = key
            self.result_combo.blockSignals(True)
            self.result_combo.clear()
            for result_key in self.tables:
                self.result_combo.addItem(f'subcase {result_key}', result_key)
            self.result_combo.blockSignals(False)
            self.on_result_changed()
        self.file_label.setText(f'Results: {op2_filename}')
        if not self.tables:
            gui.log_error(f'there are no real CBAR/CBEAM forces in {op2_filename}')
        return True

    def on_result_changed(self) -> None:
        """fills the time/mode list"""
        self.time_combo.clear()
        result_key = self.result_combo.currentData()
        if result_key is None:
            return
        obj = next(iter(self.tables[result_key].values()))
        times = np.atleast_1d(getattr(obj, '_times', [0.]))
        for itime, time in enumerate(times):
            self.time_combo.addItem(f'{time:g}', itime)

    def set_result(self, result_key: Any, itime: int=0) -> None:
        """selects a result (e.g., subcase 1) and time/mode index"""
        index = self.result_combo.findData(result_key)
        if index < 0:
            raise ValueError(f'result={result_key!r} has no CBAR/CBEAM forces')
        self.result_combo.setCurrentIndex(index)
        self.time_combo.setCurrentIndex(itime)

    # ------------------------------------------------------------------
    def _shown_element_ids(self) -> np.ndarray:
        gui = self.gui
        icells = gui.visibility_actions.get_shown_cells()
        return np.unique(np.asarray(gui.element_ids)[icells])

    def _model_size(self) -> float:
        xyz = vtk_to_numpy(self.gui.grid.GetPoints().GetData())
        if len(xyz) == 0:
            return 1.0
        size = float(np.linalg.norm(xyz.max(axis=0) - xyz.min(axis=0)))
        return size if size > 0. else 1.0

    def on_show(self) -> list[tuple[int, str, float, float, float]]:
        """
        Draws the diagram of the shown CBAR/CBEAMs

        Returns
        -------
        rows : list[(eid, type, end A, end B, max |value|)]
            sorted by max |value| (largest first); [] for an error
        """
        gui = self.gui
        result_key = self.result_combo.currentData()
        if result_key is None:
            gui.log_error('there are no CBAR/CBEAM forces')
            return []
        component = self.component_combo.currentText()
        itime = max(self.time_combo.currentIndex(), 0)
        plane = COMPONENTS[component][2]
        tables = self.tables[result_key]

        diagrams = []
        for eid in self._shown_element_ids().tolist():
            axes = self.axes.get(eid)
            if axes is None or axes.element_type not in tables:
                continue
            try:
                stations, values = get_element_stations(
                    tables[axes.element_type], axes.element_type, eid, component, itime=itime)
            except KeyError:
                # the element isn't in the force output request
                continue
            diagrams.append((axes, stations, values))
        if not diagrams:
            gui.log_error('Bar/Beam Diagrams: no shown CBAR/CBEAM has a force in this result')
            self.on_clear()
            return []

        max_abs = max(float(np.abs(values).max()) for _, _, values in diagrams)
        scale_text = self.scale_edit.text().strip().lower()
        if scale_text in ('', 'auto'):
            scale = AUTO_SCALE_FRACTION * self._model_size() / max_abs if max_abs > 0. else 1.0
        else:
            try:
                scale = float(scale_text)
            except ValueError:
                gui.log_error(f'Bar/Beam Diagrams: scale={scale_text!r} is not a number')
                return []

        patches = []
        labels = []
        rows = []
        for axes, stations, values in diagrams:
            direction = axes.yhat if plane == 'y' else axes.zhat
            for corners, sign in diagram_patches(axes.xyz_a, axes.xyz_b, direction,
                                                 stations, values, scale):
                color = POSITIVE_COLOR if sign > 0 else NEGATIVE_COLOR
                patches.append({'corners': corners, 'color': color, 'opacity': 0.6})
            imax = int(np.argmax(np.abs(values)))
            rows.append((axes.element_id, axes.element_type, float(values[0]),
                         float(values[-1]), float(abs(values[imax]))))
            if self.label_checkbox.isChecked() and values[imax] != 0.:
                xyz = (axes.xyz_a + stations[imax] * (axes.xyz_b - axes.xyz_a) +
                       scale * values[imax] * direction)
                labels.append({'xyz': xyz, 'text': f'{values[imax]:.4g}'})

        gui.mark_actions.clear_highlight(DIAGRAM_HIGHLIGHT_NAME, render=False)
        if patches:
            draw_patches(gui, patches, name=DIAGRAM_HIGHLIGHT_NAME)
        if labels:
            draw_labels(gui, labels, name=DIAGRAM_HIGHLIGHT_NAME)
        gui.vtk_interactor.Render()

        rows.sort(key=lambda row: (-row[4], row[0]))
        self.rows = rows
        self._fill_table(rows)
        gui.log_info(f'Bar/Beam Diagrams: {component} of {len(rows)} elements; '
                     f'max |value|={max_abs:g}; scale={scale:g}')
        return rows

    def _fill_table(self, rows: list[tuple[int, str, float, float, float]]) -> None:
        self.table.setRowCount(len(rows))
        for irow, (eid, element_type, value_a, value_b, max_abs) in enumerate(rows):
            for icol, text in enumerate([str(eid), element_type, f'{value_a:.6g}',
                                         f'{value_b:.6g}', f'{max_abs:.6g}']):
                item = QTableWidgetItem(text)
                item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                self.table.setItem(irow, icol, item)

    def on_clear(self) -> None:
        """removes the diagram"""
        self.gui.mark_actions.clear_highlight(DIAGRAM_HIGHLIGHT_NAME)
        self.rows = []
        self.table.setRowCount(0)

    def on_row_double_clicked(self, irow: int, unused_icol: int) -> None:
        """highlights and centers on the element"""
        if irow < len(self.rows):
            self.gui.visibility_actions.goto_ids(np.array([self.rows[irow][0]]), kind='element')


class BeamDiagramPlugin(Module):
    """opens the Bar/Beam Force Diagrams dialog (made on first use)"""
    formats = ('nastran', 'nastranv')
    script_methods = ('plot_beam_diagram', 'clear_beam_diagram')

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[BeamDiagramWindow] = None

    def plot_beam_diagram(self, component: str='Moment plane 1 (M1)',
                          subcase_id: Optional[int]=None,
                          scale: str | float='auto',
                          show_labels: bool=True) -> dict[str, Any]:
        """Draws CBAR/CBEAM force diagrams and returns the peak-value table."""
        if self.window is None:
            self.window = self.add_window(BeamDiagramWindow(self.gui))
        if not self.window.update_results():
            raise RuntimeError('no CBAR/CBEAM force results loaded')
        if subcase_id is not None:
            for idx in range(self.window.result_combo.count()):
                key = self.window.result_combo.itemData(idx)
                if key == int(subcase_id) or (isinstance(key, tuple) and key[0] == int(subcase_id)):
                    self.window.result_combo.setCurrentIndex(idx)
                    break
        cidx = self.window.component_combo.findText(component)
        if cidx < 0:
            avail = [self.window.component_combo.itemText(i)
                     for i in range(self.window.component_combo.count())]
            raise ValueError(f'component={component!r} not in {avail}')
        self.window.component_combo.setCurrentIndex(cidx)
        self.window.scale_edit.setText(str(scale))
        self.window.label_checkbox.setChecked(bool(show_labels))
        rows = self.window.on_show()
        return {
            'component': component,
            'nelements': len(rows),
            'rows': [
                {'element_id': int(r[0]), 'element_type': str(r[1]),
                 'value_a': float(r[2]), 'value_b': float(r[3]), 'max_abs': float(r[4])}
                for r in rows
            ],
        }

    def clear_beam_diagram(self) -> dict[str, Any]:
        """Clears the drawn CBAR/CBEAM force diagram overlay."""
        if self.window is not None:
            self.window.on_clear()
        return {'cleared': True}

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('beam_diagrams', 'Bar/Beam Force Diagrams...', '', None,
             'CBAR/CBEAM moment/shear/axial/torque diagrams along the shown elements',
             self.set_menu),
        ]
        return tools, {}

    def set_menu(self) -> Optional[BeamDiagramWindow]:
        """shows the dialog for the loaded deck/OP2"""
        if self.window is None:
            self.window = self.add_window(BeamDiagramWindow(self.gui))
        if not self.window.update_results():
            return None
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('beam_diagrams', 'Bar/Beam Force Diagrams...',
             default_input=os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'),
             default_results=os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2'),
             default_format='nastran')
