"""
defines:
 - CfdRegionsWindow

+--------------------------------------------+
| CFD Regions                                |
+--------------------------------------------+
|  Region   Show                             |
|    1      [x]                              |
|    2      [ ]                              |
| [Show All] [Hide All]                      |
|                                            |
| Summation Point (in)  X___ Y___ Z___       |
| Pressure  [Cp v]   q ___ [psf v]           |
|   (Cp: q; Cart3D p: Pref; dimensional p: Scale)
| Rotate About  [x v]  Angle ___ (deg)       |
| [Sum Shown Loads]       [Hide Point]       |
| Force (lbf)       Fx___ Fy___ Fz___        |
| Moment (in-lbf)   Mx___ My___ Mz___        |
| Force' (lbf)      Fx'__ Fy'__ Fz'__        |  rotated frame
| Moment' (in-lbf)  Mx'__ My'__ Mz'__        |

Forces/moments are in the global frame and the GUI (model) units.
The primed loads are in the global frame rotated about x, y, or z,
which is drawn as x', y', z' at the summation point.
|                                   [Close]  |
+--------------------------------------------+
"""
from __future__ import annotations
from typing import Any, TYPE_CHECKING
import numpy as np

from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QLabel, QPushButton, QGridLayout, QHBoxLayout, QVBoxLayout,
    QTableWidget, QTableWidgetItem, QComboBox, QLineEdit, QGroupBox,
    QAbstractItemView, QHeaderView)

from pyNastran.utils.locale import func_str
from pyNastran.gui.utils.qt.pydialog import PyDialog, QFloatEdit
from pyNastran.gui.utils.qt.checks.qlineedit import check_float
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

ICOL_REGION = 0
ICOL_SHOW = 1
# q units: '' -> a unitless scale factor; else, q is a pressure
SCALE_UNITS = ('psf', 'psi', 'Pa', 'kPa', 'MPa', 'bar', '')
# what a summable result is:
#  - cp: a pressure coefficient; scale = q (a pressure)
#  - nondimensional: p/pref (e.g., Cart3D p/(rho*a^2)); scale = pref (a pressure)
#  - pressure: dimensional, already in the GUI units; scale is unitless
PRESSURE_KINDS = ('cp', 'nondimensional', 'pressure')
SCALE_LABELS = {'cp': 'q:', 'nondimensional': 'Pref:', 'pressure': 'Scale:'}


class CfdRegionsWindow(PyDialog):
    """
    Non-modal menu to show/hide CFD regions (live) and to sum the
    forces/moments of the shown regions about a point

    Once loads have been summed, showing/hiding a region re-sums them.
    """
    def __init__(self, data: dict[str, Any], win_parent: MainWindow=None):
        PyDialog.__init__(self, data, win_parent)
        self.setWindowTitle('CFD Regions')
        # True while we fill the table, so itemChanged doesn't re-render
        self._is_updating = False
        # True after the first Sum, so Show/Hide updates the loads
        self._has_sum = False
        # {pressure_name: kind}; kind in PRESSURE_KINDS
        self._pressure_kinds: dict[str, str] = {}
        self.create_widgets()
        self.create_layout()
        self.set_connections()
        self.update_model(data)
        self.set_font_size(data['font_size'])

    def create_widgets(self) -> None:
        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(['Region', 'Show'])
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)

        self.show_all_button = QPushButton('Show All')
        self.hide_all_button = QPushButton('Hide All')

        self.xyz_label = QLabel('Summation Point:')
        self.x_edit = QFloatEdit('0.0')
        self.y_edit = QFloatEdit('0.0')
        self.z_edit = QFloatEdit('0.0')

        self.pressure_label = QLabel('Pressure:')
        self.pressure_pulldown = QComboBox()
        self.scale_label = QLabel('q:')
        self.scale_edit = QFloatEdit('1.0')
        self.scale_edit.setToolTip(
            'Dynamic pressure that turns a coefficient (Cp) into a pressure; '
            'converted to the model force/length^2 units (-1 flips the normals)')
        self.scale_units_pulldown = QComboBox()
        self.scale_units_pulldown.addItems([_scale_units_text(units)
                                            for units in SCALE_UNITS])
        self.scale_units_pulldown.setToolTip(
            'q units; unitless uses the value as a plain scale factor '
            '(e.g., for a dimensional pressure result)')

        self.rotation_label = QLabel('Rotate About:')
        self.rotation_axis_pulldown = QComboBox()
        self.rotation_axis_pulldown.addItems(['x', 'y', 'z'])
        self.rotation_angle_label = QLabel('Angle (deg):')
        self.rotation_angle_edit = QFloatEdit('0.0')
        self.rotation_angle_edit.setToolTip(
            "Right-hand rotation of the load frame about the global axis; "
            "the primed loads are in the rotated x', y', z' frame")

        self.sum_button = QPushButton('Sum Shown Loads')
        self.sum_button.setToolTip('Sums the loads of the shown regions; '
                                   'updates when regions are shown/hidden')
        self.hide_point_button = QPushButton('Hide Point')

        self.force_label = QLabel('Force (global):')
        self.moment_label = QLabel('Moment (global):')
        self.force_rotated_label = QLabel("Force':")
        self.moment_rotated_label = QLabel("Moment':")
        self.force_edits = [_read_only_edit() for _ in range(3)]
        self.moment_edits = [_read_only_edit() for _ in range(3)]
        self.force_rotated_edits = [_read_only_edit() for _ in range(3)]
        self.moment_rotated_edits = [_read_only_edit() for _ in range(3)]

        self.close_button = QPushButton('Close')

    def create_layout(self) -> None:
        show_hbox = QHBoxLayout()
        show_hbox.addWidget(self.show_all_button)
        show_hbox.addWidget(self.hide_all_button)

        regions_vbox = QVBoxLayout()
        regions_vbox.addWidget(self.table)
        regions_vbox.addLayout(show_hbox)
        regions_group = QGroupBox('Regions')
        regions_group.setLayout(regions_vbox)

        grid = QGridLayout()
        irow = 0
        grid.addWidget(self.xyz_label, irow, 0)
        grid.addWidget(self.x_edit, irow, 1)
        grid.addWidget(self.y_edit, irow, 2)
        grid.addWidget(self.z_edit, irow, 3)
        irow += 1

        grid.addWidget(self.pressure_label, irow, 0)
        grid.addWidget(self.pressure_pulldown, irow, 1)
        grid.addWidget(self.scale_label, irow, 2)
        grid.addWidget(self.scale_edit, irow, 3)
        grid.addWidget(self.scale_units_pulldown, irow, 4)
        irow += 1

        grid.addWidget(self.rotation_label, irow, 0)
        grid.addWidget(self.rotation_axis_pulldown, irow, 1)
        grid.addWidget(self.rotation_angle_label, irow, 2)
        grid.addWidget(self.rotation_angle_edit, irow, 3)
        irow += 1

        grid.addWidget(self.sum_button, irow, 0, 1, 2)
        grid.addWidget(self.hide_point_button, irow, 2, 1, 2)
        irow += 1

        grid.addWidget(QLabel(''), irow, 0)
        grid.addWidget(QLabel('X'), irow, 1)
        grid.addWidget(QLabel('Y'), irow, 2)
        grid.addWidget(QLabel('Z'), irow, 3)
        irow += 1
        grid.addWidget(self.force_label, irow, 0)
        for i, edit in enumerate(self.force_edits):
            grid.addWidget(edit, irow, i + 1)
        irow += 1
        grid.addWidget(self.moment_label, irow, 0)
        for i, edit in enumerate(self.moment_edits):
            grid.addWidget(edit, irow, i + 1)
        irow += 1
        grid.addWidget(self.force_rotated_label, irow, 0)
        for i, edit in enumerate(self.force_rotated_edits):
            grid.addWidget(edit, irow, i + 1)
        irow += 1
        grid.addWidget(self.moment_rotated_label, irow, 0)
        for i, edit in enumerate(self.moment_rotated_edits):
            grid.addWidget(edit, irow, i + 1)

        loads_group = QGroupBox('Loads')
        loads_group.setLayout(grid)

        close_hbox = QHBoxLayout()
        close_hbox.addStretch()
        close_hbox.addWidget(self.close_button)

        vbox = QVBoxLayout()
        vbox.addWidget(regions_group)
        vbox.addWidget(loads_group)
        vbox.addLayout(close_hbox)
        self.setLayout(vbox)

    def set_connections(self) -> None:
        self.table.itemChanged.connect(self.on_item_changed)
        self.show_all_button.clicked.connect(lambda: self._set_column(ICOL_SHOW, True))
        self.hide_all_button.clicked.connect(lambda: self._set_column(ICOL_SHOW, False))
        self.sum_button.clicked.connect(self.on_sum_loads)
        self.hide_point_button.clicked.connect(self.on_hide_point)
        self.pressure_pulldown.currentTextChanged.connect(self.on_pressure_name)
        self.scale_units_pulldown.currentTextChanged.connect(self.on_scale_units)
        # re-rotate the last sum; no re-summing
        self.rotation_axis_pulldown.currentTextChanged.connect(self.on_rotate)
        self.rotation_angle_edit.editingFinished.connect(self.on_rotate)
        self.close_button.clicked.connect(self.close)

    #---------------------------------------------------------------------------
    def update_model(self, data: dict[str, Any]) -> None:
        """fills the menu (e.g., a new model was loaded)"""
        self._is_updating = True
        region_ids = data['region_ids']
        visible_regions = set(np.asarray(data['visible_regions']).tolist())
        self.table.setRowCount(len(region_ids))
        for irow, region_id in enumerate(region_ids):
            region_id = int(region_id)
            item = QTableWidgetItem(str(region_id))
            item.setData(Qt.UserRole, region_id)
            self.table.setItem(irow, ICOL_REGION, item)
            self.table.setItem(irow, ICOL_SHOW,
                               _checkable_item(region_id in visible_regions))

        self._pressure_kinds = dict(data['pressure_kinds'])
        self.pressure_pulldown.clear()
        self.pressure_pulldown.addItems(data['pressure_names'])
        self.sum_button.setEnabled(len(data['pressure_names']) > 0)

        xyz_sum = data['xyz_sum']
        self.x_edit.setText(func_str(xyz_sum[0]))
        self.y_edit.setText(func_str(xyz_sum[1]))
        self.z_edit.setText(func_str(xyz_sum[2]))
        units_length = data['units_length']
        units_force = data['units_force']
        self.xyz_label.setText(f'Summation Point ({units_length}):')
        self.force_label.setText(f'Force ({units_force}):')
        self.moment_label.setText(f'Moment ({units_length}-{units_force}):')
        self.force_rotated_label.setText(f"Force' ({units_force}):")
        self.moment_rotated_label.setText(f"Moment' ({units_length}-{units_force}):")
        # optional, so a bare data dict (e.g., a test) still works
        self.rotation_axis_pulldown.setCurrentText(data.get('rotation_axis', 'x'))
        self.rotation_angle_edit.setText(func_str(data.get('rotation_angle', 0.0)))
        self.on_pressure_name(self.pressure_pulldown.currentText())
        self._clear_loads()
        self._is_updating = False

    def get_pressure_kind(self, pressure_name: str='') -> str:
        """the kind (PRESSURE_KINDS) of a result; '' -> the selected one"""
        if pressure_name == '':
            pressure_name = self.pressure_pulldown.currentText()
        if pressure_name in self._pressure_kinds:
            return self._pressure_kinds[pressure_name]
        return get_default_pressure_kind(pressure_name)

    def on_pressure_name(self, pressure_name: str) -> None:
        """
        A nondimensional result (Cp, Cart3D p) needs q/pref in pressure
        units; a dimensional pressure uses a unitless scale.
        """
        is_dimensional = self.get_pressure_kind(pressure_name) == 'pressure'
        units = self.get_scale_units()
        if not is_dimensional and units == '':
            self.scale_units_pulldown.setCurrentText(_scale_units_text('psf'))
        elif is_dimensional and units != '':
            self.scale_units_pulldown.setCurrentText(_scale_units_text(''))
        self.on_scale_units(self.scale_units_pulldown.currentText())

    def on_scale_units(self, text: str) -> None:
        """'q'/'Pref' for a pressure, 'Scale' for a unitless factor"""
        if self.get_scale_units() == '':
            label = 'Scale:'
        else:
            label = SCALE_LABELS[self.get_pressure_kind()]
            if label == 'Scale:':  # a dimensional result scaled by a pressure
                label = 'q:'
        self.scale_label.setText(label)

    def get_scale_units(self) -> str:
        """the q units ('' -> unitless)"""
        text = self.scale_units_pulldown.currentText()
        return '' if text == _scale_units_text('') else text

    def _clear_loads(self) -> None:
        self._has_sum = False
        for edit in self._load_edits():
            edit.setText('')

    def _load_edits(self) -> list[QLineEdit]:
        """the global and rotated force/moment boxes"""
        return (self.force_edits + self.moment_edits +
                self.force_rotated_edits + self.moment_rotated_edits)

    def _set_rotated_loads(self, force_rotated: np.ndarray,
                           moment_rotated: np.ndarray) -> None:
        for edit, value in zip(self.force_rotated_edits + self.moment_rotated_edits,
                               np.hstack([force_rotated, moment_rotated])):
            edit.setText(f'{value:.6g}')

    def on_rotate(self) -> bool:
        """transforms the last summed loads into the rotated frame"""
        if self._is_updating:
            return False
        angle, is_passed = check_float(self.rotation_angle_edit)
        if not is_passed or not self._has_sum or self.win_parent is None:
            return False
        axis = self.rotation_axis_pulldown.currentText()
        force_rotated, moment_rotated = self.win_parent.cfd_regions_obj.rotate_loads(
            axis, angle)
        self._set_rotated_loads(force_rotated, moment_rotated)
        return True

    def get_checked_regions(self, icol: int=ICOL_SHOW) -> list[int]:
        """gets the checked (shown) regions"""
        region_ids = []
        for irow in range(self.table.rowCount()):
            if self.table.item(irow, icol).checkState() == Qt.Checked:
                region_ids.append(self.table.item(irow, ICOL_REGION).data(Qt.UserRole))
        return region_ids

    def _set_column(self, icol: int, is_checked: bool) -> None:
        """checks/unchecks every row in a column with a single render"""
        self._is_updating = True
        state = Qt.Checked if is_checked else Qt.Unchecked
        for irow in range(self.table.rowCount()):
            self.table.item(irow, icol).setCheckState(state)
        self._is_updating = False
        if icol == ICOL_SHOW:
            self.apply_visible_regions()

    def on_item_changed(self, item: QTableWidgetItem) -> None:
        if self._is_updating or item.column() != ICOL_SHOW:
            return
        self.apply_visible_regions()

    def apply_visible_regions(self) -> None:
        if self.win_parent is None:
            return
        region_ids = self.get_checked_regions(ICOL_SHOW)
        self.win_parent.cfd_regions_obj.set_visible_regions(region_ids)
        if self._has_sum:
            # keep the loads in sync with what's shown
            if len(region_ids):
                self.on_sum_loads()
            else:
                self._clear_loads()

    def on_hide_point(self) -> None:
        if self.win_parent is None:
            return
        self.win_parent.cfd_regions_obj.hide_summation_point()
        self.win_parent.Render()

    def on_validate(self) -> bool:
        x, flag_x = check_float(self.x_edit)
        y, flag_y = check_float(self.y_edit)
        z, flag_z = check_float(self.z_edit)
        scale, flag_scale = check_float(self.scale_edit)
        angle, flag_angle = check_float(self.rotation_angle_edit)
        if not all([flag_x, flag_y, flag_z, flag_scale, flag_angle]):
            return False
        self.out_data['rotation_axis'] = self.rotation_axis_pulldown.currentText()
        self.out_data['rotation_angle'] = angle
        self.out_data['xyz_sum'] = np.array([x, y, z])
        self.out_data['scale'] = scale
        self.out_data['scale_units'] = self.get_scale_units()
        self.out_data['pressure_name'] = self.pressure_pulldown.currentText()
        self.out_data['sum_regions'] = self.get_checked_regions(ICOL_SHOW)
        return True

    def on_sum_loads(self) -> bool:
        passed = self.on_validate()
        if not passed or self.win_parent is None:
            return passed
        sum_regions = self.out_data['sum_regions']
        if len(sum_regions) == 0:
            self.win_parent.log.error('No regions are shown, so there is nothing to sum.')
            return False
        cfd_regions_obj = self.win_parent.cfd_regions_obj
        force, moment = cfd_regions_obj.sum_loads(
            self.out_data['xyz_sum'],
            pressure_name=self.out_data['pressure_name'],
            scale=self.out_data['scale'],
            scale_units=self.out_data['scale_units'],
            region_ids=sum_regions,
            rotation_axis=self.out_data['rotation_axis'],
            rotation_angle=self.out_data['rotation_angle'])
        for edit, value in zip(self.force_edits + self.moment_edits,
                               np.hstack([force, moment])):
            edit.setText(f'{value:.6g}')
        self._set_rotated_loads(cfd_regions_obj.force_rotated,
                                cfd_regions_obj.moment_rotated)
        self._has_sum = True
        return passed

    def on_cancel(self) -> None:
        """Escape closes the window (the view changes are kept)"""
        self.close()

    def closeEvent(self, event) -> None:
        self.out_data['close'] = True
        if self.win_parent is not None:
            self.win_parent.cfd_regions_obj.on_window_closed()
        event.accept()


def _scale_units_text(units: str) -> str:
    """'' -> 'unitless' for the pulldown"""
    return 'unitless' if units == '' else units


def get_default_pressure_kind(pressure_name: str) -> str:
    """
    Guesses the kind from the name when the loader doesn't say:
    'cp' for Cp/Pressure Coefficient; else 'pressure'
    """
    name = pressure_name.lower()
    is_coefficient = name.startswith('cp') or 'coef' in name
    return 'cp' if is_coefficient else 'pressure'


def _checkable_item(is_checked: bool) -> QTableWidgetItem:
    item = QTableWidgetItem('')
    item.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled)
    item.setCheckState(Qt.Checked if is_checked else Qt.Unchecked)
    return item


def _read_only_edit() -> QLineEdit:
    edit = QLineEdit('')
    edit.setReadOnly(True)
    return edit
