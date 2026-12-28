"""
defines:
 - ClippingWindow

+---------------------------------------------------------------+
| Clipping                                                      |
+---------------------------------------------------------------+
| Mode  [Cut (slice through elements)  v]     [x] Show Outlines |
|                                                               |
|  On  | Plane (keep side)                                      |
|  [x] | x>100                                                  |
|  [x] | 0,0,0,0,0.7071,0.7071                                  |
| [Add X] [Add Y] [Add Z] [From View]                           |
| [Flip]  [Remove] [Clear]                                      |
|                                                               |
| Selected Plane                                                |
|   Offset     |------o-----------|  ______                     |
|   Azimuth    |---------o--------|  ______ deg                 |
|   Elevation  |---------o--------|  ______ deg                 |
|   Rotate About [Nearest Model Center v] [x,y,z]               |
|   Pivot: (1, 2, 3)                                            |
|                                                               |
| [x] Box (keep inside)                                         |
|   X  min ___ |--o-------|  |-------o--| ___ max               |
|   Y  min ___ |o---------|  |---------o| ___ max               |
|   Z  min ___ |o---------|  |---------o| ___ max               |
|   Rotate X   |---------o--------|  ______ deg                 |
|   Rotate Y   |---------o--------|  ______ deg                 |
|   Rotate Z   |---------o--------|  ______ deg                 |
|   Rotate About [Box Center v] [x,y,z]                         |
|   Center: (1, 2, 3)                                           |
|   [Reset Box] [Unrotate]                                      |
|                                                      [Close]  |
+---------------------------------------------------------------+

Planes
------
A plane is 'x>100' (keep x >= 100), 'z<0' (keep z <= 0), or
'ox,oy,oz,nx,ny,nz' (keep the side the normal points to).  The model is
cut as you type/slide.  Several planes keep the intersection of their kept
sides.

The selected plane's sliders:
 - Offset moves it (along +x/+y/+z for an axis plane; along the normal
   otherwise)
 - Azimuth/Elevation set the normal's direction (absolute angles):
   azimuth is in the xy plane from +x toward +y; elevation is up from the
   xy plane toward +z.  'x>' is (0, 0); 'y>' is (90, 0); 'z>' is (any, 90).
 - The plane turns about the Pivot (Rotate About):
     - Nearest Model Center (default): the point on the plane nearest the
       model center, so the plane spins in place
     - Model Center: the middle of the model bounds (the plane orbits it)
     - Custom: an x,y,z point
   The pivot is fixed while you turn the plane; moving the offset resets it.

Box
---
The box keeps the inside of a box; it starts at the model bounds, so drag
the min/max sliders in.  Rotate X/Y/Z are absolute angles about the global
X, then Y, then Z axes through the Rotate About point: the Box Center
(default; the middle of the box, so it turns in place), the Model Center
(the box orbits it), or a Custom x,y,z.  The min/max of a rotated
box are along the box's own axes (X', Y', Z'); rotating doesn't change the
values, but the slider handles move because each slider spans the model's
extent along its (new) axis.

More than 6 planes (e.g., a box + a plane) are cut on the CPU (OpenGL
only clips with 6), which is slower, so the sliders apply on release.

Show Outlines draws the planes (where they cross the model bounds) and the
box in orange; they still clip when hidden.
"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from qtpy import QtCore
from qtpy.QtGui import QColor
from qtpy.QtWidgets import (
    QLabel, QPushButton, QGridLayout, QHBoxLayout, QVBoxLayout, QApplication,
    QComboBox, QTableWidget, QTableWidgetItem, QAbstractItemView, QHeaderView,
    QSlider, QGroupBox, QLineEdit, QCheckBox)

from pyNastran.gui.utils.qt.pydialog import PyDialog
from pyNastran.gui.utils.qt.checks.qlineedit import QLINEEDIT_GOOD, QLINEEDIT_ERROR
from pyNastran.gui.menus.clipping.clip_utils import (
    MAX_GPU_PLANES, parse_clip, clip_to_str, euler_matrix, matrix_to_euler, rotation_between,
    normal_to_angles, angles_to_normal)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

ICOL_ON = 0
ICOL_PLANE = 1
MODE_TEXTS = {
    'cut': 'Cut (slice through elements)',
    'elements': 'Whole elements (by centroid)',
}
SLIDER_MAX = 1000
# angle sliders are in tenths of a degree
ANGLE_SCALE = 10
# what the selected plane turns about (the first is the default)
PLANE_PIVOTS = ('Nearest Model Center', 'Model Center', 'Custom')
# what the box turns about (the first is the default)
BOX_PIVOTS = ('Box Center', 'Model Center', 'Custom')
GOOD_COLOR = QColor('white')
ERROR_COLOR = QColor('#ff9999')


class AngleSlider:
    """
    A slider + float edit for an angle in degrees

    The slider has 0.1 degree steps; the edit takes any value in the range.
    """
    def __init__(self, label: str, min_angle: float, max_angle: float, tooltip: str):
        self.label = QLabel(label)
        self.slider = QSlider(QtCore.Qt.Horizontal)
        self.slider.setRange(int(min_angle * ANGLE_SCALE), int(max_angle * ANGLE_SCALE))
        self.slider.setToolTip(tooltip)
        self.edit = QLineEdit('0')
        self.edit.setMaximumWidth(70)
        self.edit.setToolTip(f'{tooltip} ({min_angle:g} to {max_angle:g} deg)')
        self.unit_label = QLabel('deg')
        self.min_angle = min_angle
        self.max_angle = max_angle

    def add_to_grid(self, grid: QGridLayout, irow: int) -> None:
        grid.addWidget(self.label, irow, 0)
        grid.addWidget(self.slider, irow, 1)
        grid.addWidget(self.edit, irow, 2)
        grid.addWidget(self.unit_label, irow, 3)

    def set_value(self, angle: float) -> None:
        """sets the slider/edit without signals"""
        self.slider.blockSignals(True)
        self.slider.setValue(int(round(angle * ANGLE_SCALE)))
        self.slider.blockSignals(False)
        self.edit.setText(f'{angle:.6g}')
        self.edit.setStyleSheet(QLINEEDIT_GOOD)

    def slider_value(self) -> float:
        return self.slider.value() / ANGLE_SCALE

    def read_edit(self) -> Optional[float]:
        """the edit value (None if invalid; it's colored)"""
        try:
            angle = float(self.edit.text())
        except ValueError:
            angle = np.nan
        if not (self.min_angle <= angle <= self.max_angle):
            self.edit.setStyleSheet(QLINEEDIT_ERROR)
            return None
        self.edit.setStyleSheet(QLINEEDIT_GOOD)
        return angle

    def setEnabled(self, is_enabled: bool) -> None:
        for widget in (self.label, self.slider, self.edit, self.unit_label):
            widget.setEnabled(is_enabled)


class ClippingWindow(PyDialog):
    """
    Non-modal menu for section (clipping) planes and a clip box.

    The planes are applied as you edit them; Close keeps them.
    """
    def __init__(self, data: dict[str, Any], win_parent: Optional[MainWindow]=None):
        """creates ClippingWindow"""
        PyDialog.__init__(self, data, win_parent)
        self.set_font_size(data['font_size'])
        self.setWindowTitle('Clipping')
        # skip applying while the menu is filled
        self._is_updating = False
        # the offset slider maps [0, SLIDER_MAX] to these distances along _direction
        self._dmin = 0.
        self._dmax = 1.
        self._direction = np.array([1., 0., 0.])
        # the selected plane turns about this point
        self._plane_pivot = np.zeros(3)
        # the selected plane before it's turned: (origin, normal)
        self._plane_base = (np.zeros(3), np.array([1., 0., 0.]))
        # the box sliders map [0, SLIDER_MAX] to the model bounds (box frame)
        self._model_bounds_data = np.array(data.get('model_bounds', [0., 1., 0., 1., 0., 1.]),
                                           dtype='float64')
        # the box frame: columns are the box axes; a point p is at (p - origin) @ axes
        self._box_axes = np.array(data.get('box_axes', np.eye(3)), dtype='float64')
        self._box_origin = np.array(data.get('box_origin', np.zeros(3)), dtype='float64')

        self.create_widgets()
        self.create_layout()
        self.set_connections()
        self.update_model(data)

    #---------------------------------------------------------------------------
    # setup
    def create_widgets(self) -> None:
        self.mode_label = QLabel('Mode:')
        self.mode_pulldown = QComboBox()
        self.mode_pulldown.addItems(list(MODE_TEXTS.values()))
        self.mode_pulldown.setToolTip(
            'Cut: slice through the elements (the picture is cut)\n'
            'Whole elements: show the main model elements with a centroid on the kept sides')
        self.outline_checkbox = QCheckBox('Show Outlines')
        self.outline_checkbox.setChecked(True)
        self.outline_checkbox.setToolTip(
            'draws the planes and the box in orange (they still clip when hidden)')

        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(['On', 'Plane (keep side)'])
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.verticalHeader().setVisible(False)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(ICOL_ON, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(ICOL_PLANE, QHeaderView.Stretch)
        self.table.setToolTip(
            "'x>100' keeps x >= 100; 'z<0' keeps z <= 0\n"
            "'ox,oy,oz,nx,ny,nz' keeps the side the normal points to\n"
            'Several planes keep the intersection of their kept sides')

        self.add_x_button = QPushButton('Add X')
        self.add_y_button = QPushButton('Add Y')
        self.add_z_button = QPushButton('Add Z')
        self.add_view_button = QPushButton('From View')
        self.add_view_button.setToolTip(
            'a plane through the focal point; cuts away the part in front of it')
        self.flip_button = QPushButton('Flip')
        self.flip_button.setToolTip('keep the other side of the selected planes')
        self.remove_button = QPushButton('Remove')
        self.clear_button = QPushButton('Clear')

        # selected plane
        self.plane_group = QGroupBox('Selected Plane')
        self.offset_label = QLabel('Offset:')
        self.offset_slider = QSlider(QtCore.Qt.Horizontal)
        self.offset_slider.setRange(0, SLIDER_MAX)
        self.offset_slider.setToolTip(
            'moves the plane (along +x/+y/+z for an axis plane; else along the normal)')
        self.offset_edit = QLineEdit('')
        self.offset_edit.setMaximumWidth(70)
        self.offset_edit.setToolTip('the plane position along the offset direction')
        self.azimuth = AngleSlider(
            'Azimuth:', -180., 180., 'normal angle in the xy plane from +x toward +y')
        self.elevation = AngleSlider(
            'Elevation:', -90., 90., 'normal angle up from the xy plane toward +z')
        self.pivot_about_label = QLabel('Rotate About:')
        self.pivot_pulldown = QComboBox()
        self.pivot_pulldown.addItems(list(PLANE_PIVOTS))
        self.pivot_pulldown.setToolTip(
            'Nearest Model Center: the point on the plane nearest the model center\n'
            'Model Center: the middle of the model bounds (the plane orbits it)\n'
            'Custom: x,y,z')
        self.pivot_edit = QLineEdit('0,0,0')
        self.pivot_edit.setToolTip('the custom pivot: x,y,z')
        self.pivot_edit.setEnabled(False)
        self.pivot_label = QLabel('Pivot:')
        self.pivot_label.setToolTip('the plane turns about this point')

        # box
        self.box_group = QGroupBox('Box (keep inside)')
        self.box_group.setCheckable(True)
        self.box_group.setChecked(False)
        self.box_group.setToolTip('keeps the inside of a box')
        # [iaxis][0=min, 1=max]
        self.box_labels = [QLabel(f'{axis}:') for axis in 'XYZ']
        self.box_edits = [[QLineEdit(), QLineEdit()] for unused_axis in 'XYZ']
        self.box_sliders = [[QSlider(QtCore.Qt.Horizontal), QSlider(QtCore.Qt.Horizontal)]
                            for unused_axis in 'XYZ']
        for axis, sliders, edits in zip('xyz', self.box_sliders, self.box_edits):
            for slider, side in zip(sliders, ('min', 'max')):
                slider.setRange(0, SLIDER_MAX)
                slider.setToolTip(f'{axis} {side} of the box (left = low {axis})')
            for edit in edits:
                edit.setMaximumWidth(90)
        self.box_angles = [
            AngleSlider(f'Rotate {axis}:', -180., 180.,
                        f'box angle about the global {axis} axis through the box center '
                        '(applied X, then Y, then Z)')
            for axis in 'XYZ']
        self.box_pivot_label = QLabel('Rotate About:')
        self.box_pivot_pulldown = QComboBox()
        self.box_pivot_pulldown.addItems(list(BOX_PIVOTS))
        self.box_pivot_pulldown.setToolTip(
            'Box Center: the box turns in place\n'
            'Model Center: the box orbits the middle of the model bounds\n'
            'Custom: x,y,z')
        self.box_pivot_edit = QLineEdit('0,0,0')
        self.box_pivot_edit.setToolTip('the custom rotation center: x,y,z')
        self.box_pivot_edit.setEnabled(False)
        self.box_center_label = QLabel('Center:')
        self.box_center_label.setToolTip('the middle of the box')
        self.box_reset_button = QPushButton('Reset Box')
        self.box_reset_button.setToolTip('the box = the model bounds (keeps the angles)')
        self.box_unrotate_button = QPushButton('Unrotate')
        self.box_unrotate_button.setToolTip('the angles = 0 (keeps the box center and size)')

        self.close_button = QPushButton('Close')

    def create_layout(self) -> None:
        mode_box = QHBoxLayout()
        mode_box.addWidget(self.mode_label)
        mode_box.addWidget(self.mode_pulldown)
        mode_box.addStretch()
        mode_box.addWidget(self.outline_checkbox)

        add_box = QHBoxLayout()
        for button in (self.add_x_button, self.add_y_button, self.add_z_button,
                       self.add_view_button):
            add_box.addWidget(button)

        edit_box = QHBoxLayout()
        for button in (self.flip_button, self.remove_button, self.clear_button):
            edit_box.addWidget(button)
        edit_box.addStretch()

        plane_grid = QGridLayout()
        plane_grid.addWidget(self.offset_label, 0, 0)
        plane_grid.addWidget(self.offset_slider, 0, 1)
        plane_grid.addWidget(self.offset_edit, 0, 2)
        self.azimuth.add_to_grid(plane_grid, 1)
        self.elevation.add_to_grid(plane_grid, 2)
        pivot_box = QHBoxLayout()
        pivot_box.addWidget(self.pivot_pulldown)
        pivot_box.addWidget(self.pivot_edit)
        plane_grid.addWidget(self.pivot_about_label, 3, 0)
        plane_grid.addLayout(pivot_box, 3, 1, 1, 3)
        plane_grid.addWidget(self.pivot_label, 4, 0, 1, 4)
        self.plane_group.setLayout(plane_grid)

        box_grid = QGridLayout()
        for iaxis in range(3):
            min_edit, max_edit = self.box_edits[iaxis]
            min_slider, max_slider = self.box_sliders[iaxis]
            box_grid.addWidget(self.box_labels[iaxis], iaxis, 0)
            box_grid.addWidget(min_edit, iaxis, 1)
            box_grid.addWidget(min_slider, iaxis, 2)
            box_grid.addWidget(max_slider, iaxis, 3)
            box_grid.addWidget(max_edit, iaxis, 4)
        angle_grid = QGridLayout()
        for iaxis, angle in enumerate(self.box_angles):
            angle.add_to_grid(angle_grid, iaxis)
        box_pivot_box = QHBoxLayout()
        box_pivot_box.addWidget(self.box_pivot_pulldown)
        box_pivot_box.addWidget(self.box_pivot_edit)
        angle_grid.addWidget(self.box_pivot_label, 3, 0)
        angle_grid.addLayout(box_pivot_box, 3, 1, 1, 3)
        angle_grid.addWidget(self.box_center_label, 4, 0, 1, 4)
        reset_box = QHBoxLayout()
        reset_box.addWidget(self.box_reset_button)
        reset_box.addWidget(self.box_unrotate_button)
        reset_box.addStretch()
        box_vbox = QVBoxLayout()
        box_vbox.addLayout(box_grid)
        box_vbox.addLayout(angle_grid)
        box_vbox.addLayout(reset_box)
        self.box_group.setLayout(box_vbox)

        close_box = QHBoxLayout()
        close_box.addStretch()
        close_box.addWidget(self.close_button)

        vbox = QVBoxLayout()
        vbox.addLayout(mode_box)
        vbox.addWidget(self.table)
        vbox.addLayout(add_box)
        vbox.addLayout(edit_box)
        vbox.addWidget(self.plane_group)
        vbox.addWidget(self.box_group)
        vbox.addLayout(close_box)
        self.setLayout(vbox)
        self.resize(600, 720)

    def set_connections(self) -> None:
        """creates the actions for the menu"""
        self.mode_pulldown.currentIndexChanged.connect(self.on_apply)
        self.outline_checkbox.toggled.connect(self.on_outlines)
        self.table.itemChanged.connect(self.on_item_changed)
        self.table.itemSelectionChanged.connect(self.update_plane_widgets)
        self.add_x_button.clicked.connect(lambda: self.on_add_axis(0))
        self.add_y_button.clicked.connect(lambda: self.on_add_axis(1))
        self.add_z_button.clicked.connect(lambda: self.on_add_axis(2))
        self.add_view_button.clicked.connect(self.on_add_view)
        self.flip_button.clicked.connect(self.on_flip)
        self.remove_button.clicked.connect(self.on_remove)
        self.clear_button.clicked.connect(self.on_clear)

        self.offset_slider.valueChanged.connect(self.on_offset_slider)
        self.offset_slider.sliderReleased.connect(self.on_slider_released)
        self.offset_edit.editingFinished.connect(self.on_offset_edit)
        for angle in (self.azimuth, self.elevation):
            angle.slider.valueChanged.connect(
                lambda unused_value, a=angle: self.on_plane_angle(a, from_slider=True))
            angle.slider.sliderReleased.connect(self.on_slider_released)
            angle.edit.editingFinished.connect(
                lambda a=angle: self.on_plane_angle(a, from_slider=False))

        self.pivot_pulldown.currentIndexChanged.connect(self.on_pivot_changed)
        self.pivot_edit.editingFinished.connect(self.on_pivot_changed)
        self.box_pivot_pulldown.currentIndexChanged.connect(
            lambda index: self.box_pivot_edit.setEnabled(BOX_PIVOTS[index] == 'Custom'))
        self.box_group.toggled.connect(lambda unused_is_on: self.on_apply())
        self.box_reset_button.clicked.connect(self.on_reset_box)
        self.box_unrotate_button.clicked.connect(self.on_unrotate_box)
        for iaxis in range(3):
            for iside in range(2):
                slider = self.box_sliders[iaxis][iside]
                edit = self.box_edits[iaxis][iside]
                slider.valueChanged.connect(
                    lambda value, i=iaxis, j=iside: self.on_box_slider_moved(i, j, value))
                slider.sliderReleased.connect(self.on_slider_released)
                edit.editingFinished.connect(
                    lambda i=iaxis, j=iside: self.on_box_edit(i, j))
            angle = self.box_angles[iaxis]
            angle.slider.valueChanged.connect(
                lambda unused_value, a=angle: self.on_box_angle(a, from_slider=True))
            angle.slider.sliderReleased.connect(self.on_slider_released)
            angle.edit.editingFinished.connect(
                lambda a=angle: self.on_box_angle(a, from_slider=False))
        self.close_button.clicked.connect(self.on_close)

    def update_model(self, data: dict[str, Any]) -> None:
        """fills the menu from the ClippingObject"""
        self._is_updating = True
        mode_index = list(MODE_TEXTS).index(data['mode'])
        self.mode_pulldown.setCurrentIndex(mode_index)
        self.outline_checkbox.setChecked(data.get('show_outlines', True))
        self.table.setRowCount(0)
        for clip, is_on in zip(data['clips'], data['enabled']):
            self._append_row(clip, is_on)
        if 'model_bounds' in data:
            self._model_bounds_data = np.array(data['model_bounds'], dtype='float64')
        self._box_axes = np.array(data.get('box_axes', np.eye(3)), dtype='float64')
        self._box_origin = np.array(data.get('box_origin', np.zeros(3)), dtype='float64')
        for angle_slider, angle in zip(self.box_angles, matrix_to_euler(self._box_axes)):
            angle_slider.set_value(angle)
        self._update_box_labels()
        box = data.get('box')
        self.box_group.setChecked(box is not None)
        self.set_box(self._model_bounds_data if box is None else box)
        self._is_updating = False
        if self.table.rowCount():
            self.table.selectRow(0)
        self.update_plane_widgets()

    #---------------------------------------------------------------------------
    # table
    def _append_row(self, clip: str, is_on: bool=True) -> int:
        irow = self.table.rowCount()
        self.table.insertRow(irow)
        on_item = QTableWidgetItem()
        on_item.setFlags(QtCore.Qt.ItemIsUserCheckable | QtCore.Qt.ItemIsEnabled |
                         QtCore.Qt.ItemIsSelectable)
        on_item.setCheckState(QtCore.Qt.Checked if is_on else QtCore.Qt.Unchecked)
        self.table.setItem(irow, ICOL_ON, on_item)
        self.table.setItem(irow, ICOL_PLANE, QTableWidgetItem(clip))
        return irow

    def get_mode(self) -> str:
        return list(MODE_TEXTS)[self.mode_pulldown.currentIndex()]

    def get_rows(self) -> tuple[list[str], list[bool], bool]:
        """
        Reads the table

        Returns
        -------
        clips : list[str]
            the valid planes
        enabled : list[bool]
            the on/off flags of the valid planes
        is_valid : bool
            False if a plane is invalid (it's colored)
        """
        clips = []
        enabled = []
        is_valid = True
        self._is_updating = True
        for irow in range(self.table.rowCount()):
            item = self.table.item(irow, ICOL_PLANE)
            clip = item.text().strip()
            try:
                parse_clip(clip)
            except ValueError as error:
                item.setBackground(ERROR_COLOR)
                item.setToolTip(str(error))
                is_valid = False
                continue
            item.setBackground(GOOD_COLOR)
            item.setToolTip('')
            clips.append(clip)
            is_on = self.table.item(irow, ICOL_ON).checkState() == QtCore.Qt.Checked
            enabled.append(is_on)
        self._is_updating = False
        return clips, enabled, is_valid

    def selected_rows(self) -> list[int]:
        rows = sorted({index.row() for index in self.table.selectedIndexes()})
        return rows

    def _plane_text(self, irow: int) -> str:
        return self.table.item(irow, ICOL_PLANE).text().strip()

    def _set_plane_text(self, irow: int, clip: str) -> None:
        self._is_updating = True
        self.table.item(irow, ICOL_PLANE).setText(clip)
        self._is_updating = False

    def on_item_changed(self, item: QTableWidgetItem) -> None:
        if self._is_updating:
            return
        self.on_apply()
        if item.column() == ICOL_PLANE:
            self.update_plane_widgets()

    #---------------------------------------------------------------------------
    # buttons
    def _model_bounds(self) -> np.ndarray:
        """the global model bounds"""
        if self.win_parent is None:
            return self._model_bounds_data
        return self.win_parent.clipping_obj.get_model_bounds()

    def _add_rows(self, clips: list[str]) -> None:
        self._is_updating = True
        irows = [self._append_row(clip) for clip in clips]
        self._is_updating = False
        self.table.selectRow(irows[0])
        self.on_apply()
        self.update_plane_widgets()

    def on_add_axis(self, iaxis: int) -> None:
        """adds an axis plane through the center of the model (keeps +axis)"""
        bounds = self._model_bounds()
        center = (bounds[2*iaxis] + bounds[2*iaxis+1]) / 2
        self._add_rows([f"{'xyz'[iaxis]}>{center:.6g}"])

    def on_add_view(self) -> None:
        """adds a plane through the focal point that faces away from the camera"""
        if self.win_parent is None:
            origin, normal = np.zeros(3), np.array([0., 0., -1.])
        else:
            origin, normal = self.win_parent.clipping_obj.get_view_plane()
        self._add_rows([clip_to_str(origin, normal)])

    def on_flip(self) -> None:
        """keeps the other side of the selected planes"""
        for irow in self.selected_rows():
            try:
                origin, normal = parse_clip(self._plane_text(irow))
            except ValueError:
                continue
            self._set_plane_text(irow, clip_to_str(origin, -normal))
        self.on_apply()
        self.update_plane_widgets()

    def on_remove(self) -> None:
        for irow in reversed(self.selected_rows()):
            self.table.removeRow(irow)
        self.on_apply()
        self.update_plane_widgets()

    def on_clear(self) -> None:
        self.table.setRowCount(0)
        self.on_apply()
        self.update_plane_widgets()

    def on_outlines(self, is_visible: bool) -> None:
        """shows/hides the plane and box outlines"""
        self.out_data['show_outlines'] = is_visible
        if self._is_updating or self.win_parent is None:
            return
        self.win_parent.clipping_obj.set_outline_visibility(is_visible)

    #---------------------------------------------------------------------------
    # selected plane
    def _selected_plane(self) -> Optional[tuple[int, np.ndarray, np.ndarray]]:
        rows = self.selected_rows()
        if len(rows) != 1:
            return None
        irow = rows[0]
        try:
            origin, normal = parse_clip(self._plane_text(irow))
        except ValueError:
            return None
        return irow, origin, normal

    def _model_center(self) -> np.ndarray:
        bounds = self._model_bounds()
        return (bounds[0::2] + bounds[1::2]) / 2

    def _set_pivot(self, origin: np.ndarray, normal: np.ndarray) -> None:
        """
        Sets the point the selected plane turns about (see PLANE_PIVOTS)

        The plane (origin, normal) is also saved as the base of the turn,
        so the angles are absolute: the plane is the base plane turned
        about the pivot by the smallest rotation from the base normal to
        the azimuth/elevation normal.
        """
        self._plane_base = (np.array(origin, dtype='float64'), np.array(normal, dtype='float64'))
        pivot_name = PLANE_PIVOTS[self.pivot_pulldown.currentIndex()]
        center = self._model_center()
        pivot = None
        if pivot_name == 'Custom':
            pivot = _read_xyz(self.pivot_edit)
        elif pivot_name == 'Model Center':
            pivot = center
        if pivot is None:
            # Nearest Model Center (or a bad custom pivot)
            pivot = center - ((center - origin) @ normal) * normal
        self._plane_pivot = np.array(pivot, dtype='float64')
        self._plane_pivot[np.abs(self._plane_pivot) < 1e-12] = 0.
        # the base origin is the point on the plane nearest the pivot, so a
        # pivot on the plane is the turned plane's origin (readable text)
        base_origin = self._plane_pivot - ((self._plane_pivot - origin) @ normal) * normal
        self._plane_base = (base_origin, self._plane_base[1])
        x, y, z = self._plane_pivot
        self.pivot_label.setText(f'Pivot: ({x:.6g}, {y:.6g}, {z:.6g})')

    def on_pivot_changed(self, unused_index: Optional[int]=None) -> None:
        """a new plane pivot type/custom point"""
        is_custom = PLANE_PIVOTS[self.pivot_pulldown.currentIndex()] == 'Custom'
        self.pivot_edit.setEnabled(is_custom)
        self.update_plane_widgets()

    def update_plane_widgets(self, update_pivot: bool=True,
                             update_angles: bool=True) -> None:
        """fills the selected plane's offset/angles/pivot"""
        selected = self._selected_plane()
        self.plane_group.setEnabled(selected is not None)
        if selected is None:
            self.offset_edit.setText('')
            self.pivot_label.setText('Pivot:')
            return
        irow, origin, normal = selected
        self._direction = _slider_direction(normal)
        xmin, xmax, ymin, ymax, zmin, zmax = self._model_bounds()
        corners = np.array([[x, y, z] for x in (xmin, xmax)
                            for y in (ymin, ymax) for z in (zmin, zmax)])
        distances = corners @ self._direction
        self._dmin = float(distances.min())
        self._dmax = float(distances.max())
        distance = float(origin @ self._direction)
        self.offset_slider.blockSignals(True)
        self.offset_slider.setValue(self._distance_to_slider(distance))
        self.offset_slider.blockSignals(False)
        self.offset_edit.setText(f'{distance:.6g}')
        self.offset_edit.setStyleSheet(QLINEEDIT_GOOD)
        if update_angles:
            azimuth, elevation = normal_to_angles(normal)
            self.azimuth.set_value(azimuth)
            self.elevation.set_value(elevation)
        if update_pivot:
            self._set_pivot(origin, normal)

    def _distance_to_slider(self, distance: float) -> int:
        span = self._dmax - self._dmin
        if span <= 0.:
            return 0
        fraction = (distance - self._dmin) / span
        return int(round(np.clip(fraction, 0., 1.) * SLIDER_MAX))

    def _move_plane(self, distance: float, is_dragging: bool) -> None:
        """moves the selected plane to a distance along the offset direction"""
        selected = self._selected_plane()
        if selected is None:
            return
        irow, origin, normal = selected
        direction = self._direction
        origin = origin + (distance - origin @ direction) * direction
        self._set_plane_text(irow, clip_to_str(origin, normal))
        self._set_pivot(origin, normal)
        self._apply_drag(is_dragging)

    def on_offset_slider(self, value: int) -> None:
        """moves the selected plane"""
        distance = self._dmin + value / SLIDER_MAX * (self._dmax - self._dmin)
        self.offset_edit.setText(f'{distance:.6g}')
        self.offset_edit.setStyleSheet(QLINEEDIT_GOOD)
        self._move_plane(distance, self.offset_slider.isSliderDown())

    def on_offset_edit(self) -> None:
        """a typed offset moves the selected plane"""
        try:
            distance = float(self.offset_edit.text())
        except ValueError:
            self.offset_edit.setStyleSheet(QLINEEDIT_ERROR)
            return
        self.offset_edit.setStyleSheet(QLINEEDIT_GOOD)
        self.offset_slider.blockSignals(True)
        self.offset_slider.setValue(self._distance_to_slider(distance))
        self.offset_slider.blockSignals(False)
        self._move_plane(distance, is_dragging=False)

    def on_plane_angle(self, angle: AngleSlider, from_slider: bool) -> None:
        """turns the selected plane about the pivot to the azimuth/elevation"""
        if from_slider:
            angle.set_value(angle.slider_value())
        elif angle.read_edit() is None:
            return
        else:
            angle.set_value(angle.read_edit())
        selected = self._selected_plane()
        if selected is None:
            return
        irow = selected[0]
        azimuth = self.azimuth.read_edit()
        elevation = self.elevation.read_edit()
        if azimuth is None or elevation is None:
            return
        normal = angles_to_normal(azimuth, elevation)
        base_origin, base_normal = self._plane_base
        rotation = rotation_between(base_normal, normal)
        pivot = self._plane_pivot
        origin = pivot + rotation @ (base_origin - pivot)
        origin[np.abs(origin) < 1e-12] = 0.
        self._set_plane_text(irow, clip_to_str(origin, normal))
        # keep the pivot and the angles (the azimuth of +/-z is undefined)
        self.update_plane_widgets(update_pivot=False, update_angles=False)
        self._apply_drag(from_slider and angle.slider.isSliderDown())

    def _apply_drag(self, is_dragging: bool) -> None:
        """
        applies while a slider is dragged in 'cut' mode (on the GPU); whole
        elements and the CPU cut (more than 6 planes) are slow to redo, so
        they wait for the release
        """
        is_fast = self.get_mode() == 'cut' and self._nplanes() <= MAX_GPU_PLANES
        if is_fast or not is_dragging:
            self.on_apply(show_log=not is_dragging)

    def _nplanes(self) -> int:
        """the number of planes that are on (a box is 6)"""
        unused_clips, enabled, unused_is_valid = self.get_rows()
        nbox = 6 if self.box_group.isChecked() else 0
        return sum(enabled) + nbox

    def on_slider_released(self) -> None:
        self.on_apply()

    #---------------------------------------------------------------------------
    # box
    def _box_value_to_slider(self, iaxis: int, value: float) -> int:
        low, high = self._model_bounds_data[2*iaxis:2*iaxis+2]
        if high <= low:
            return 0
        fraction = (value - low) / (high - low)
        return int(round(np.clip(fraction, 0., 1.) * SLIDER_MAX))

    def _box_slider_to_value(self, iaxis: int, value: int) -> float:
        low, high = self._model_bounds_data[2*iaxis:2*iaxis+2]
        return float(low + value / SLIDER_MAX * (high - low))

    def set_box(self, box: list[float] | np.ndarray) -> None:
        """fills the box edits/sliders (doesn't apply)"""
        # the slider range must hold the box (a rotated box can stick out)
        box = np.asarray(box, dtype='float64')
        bounds = self._model_bounds_data
        bounds[0::2] = np.minimum(bounds[0::2], box[0::2])
        bounds[1::2] = np.maximum(bounds[1::2], box[1::2])
        for iaxis in range(3):
            for iside in range(2):
                value = float(box[2*iaxis+iside])
                edit = self.box_edits[iaxis][iside]
                edit.setText(f'{value:.6g}')
                edit.setStyleSheet(QLINEEDIT_GOOD)
                slider = self.box_sliders[iaxis][iside]
                slider.blockSignals(True)
                slider.setValue(self._box_value_to_slider(iaxis, value))
                slider.blockSignals(False)
        self._update_box_center(box)

    def _update_box_center(self, box: np.ndarray) -> None:
        center_local = (box[0::2] + box[1::2]) / 2
        center = self._box_origin + self._box_axes @ center_local
        center[np.abs(center) < 1e-12] = 0.
        x, y, z = center
        self.box_center_label.setText(f'Center: ({x:.6g}, {y:.6g}, {z:.6g})')

    def get_box(self) -> Optional[list[float]]:
        """the box (None if it's off or invalid; invalid edits are colored)"""
        if not self.box_group.isChecked():
            return None
        return self._read_box_edits()

    def _read_box_edits(self) -> Optional[list[float]]:
        """the box values (None if invalid; invalid edits are colored)"""
        box = []
        is_valid = True
        for iaxis in range(3):
            for iside in range(2):
                edit = self.box_edits[iaxis][iside]
                try:
                    value = float(edit.text())
                except ValueError:
                    edit.setStyleSheet(QLINEEDIT_ERROR)
                    is_valid = False
                    continue
                edit.setStyleSheet(QLINEEDIT_GOOD)
                box.append(value)
        return box if is_valid else None

    def on_box_slider_moved(self, iaxis: int, iside: int, value: int) -> None:
        """moves a box face; min/max can't cross"""
        min_slider, max_slider = self.box_sliders[iaxis]
        other = max_slider if iside == 0 else min_slider
        if (iside == 0 and value > other.value()) or (iside == 1 and value < other.value()):
            other.blockSignals(True)
            other.setValue(value)
            other.blockSignals(False)
            self.box_edits[iaxis][1 - iside].setText(
                f'{self._box_slider_to_value(iaxis, value):.6g}')
        self.box_edits[iaxis][iside].setText(f'{self._box_slider_to_value(iaxis, value):.6g}')
        box = self._read_box_edits()
        if box is not None:
            self._update_box_center(np.array(box))
        if not self.box_group.isChecked():
            return
        self._apply_drag(self.box_sliders[iaxis][iside].isSliderDown())

    def on_box_edit(self, iaxis: int, iside: int) -> None:
        """a typed box value moves its slider"""
        edit = self.box_edits[iaxis][iside]
        try:
            value = float(edit.text())
        except ValueError:
            edit.setStyleSheet(QLINEEDIT_ERROR)
            return
        edit.setStyleSheet(QLINEEDIT_GOOD)
        slider = self.box_sliders[iaxis][iside]
        slider.blockSignals(True)
        slider.setValue(self._box_value_to_slider(iaxis, value))
        slider.blockSignals(False)
        box = self._read_box_edits()
        if box is not None:
            self._update_box_center(np.array(box))
        if self.box_group.isChecked():
            self.on_apply()

    def _box_model_bounds(self) -> np.ndarray:
        """the model bounds in the box frame"""
        if self.win_parent is None:
            return self._model_bounds_data.copy()
        return self.win_parent.clipping_obj.get_model_bounds(self._box_axes, self._box_origin)

    def _update_box_labels(self) -> None:
        """X/Y/Z for a global box; X'/Y'/Z' for a rotated one"""
        is_rotated = not np.allclose(self._box_axes, np.eye(3))
        for label, axis in zip(self.box_labels, 'XYZ'):
            label.setText(f"{axis}':" if is_rotated else f'{axis}:')

    def on_reset_box(self) -> None:
        """the box = the model bounds (in the box frame)"""
        self._model_bounds_data = np.asarray(self._box_model_bounds(), dtype='float64')
        self.set_box(self._model_bounds_data)
        if self.box_group.isChecked():
            self.on_apply()

    def _box_pivot(self, center: np.ndarray) -> np.ndarray:
        """the point the box turns about (see BOX_PIVOTS); center is the box center"""
        pivot_name = BOX_PIVOTS[self.box_pivot_pulldown.currentIndex()]
        if pivot_name == 'Model Center':
            bounds = self._model_bounds()
            return (bounds[0::2] + bounds[1::2]) / 2
        if pivot_name == 'Custom':
            pivot = _read_xyz(self.box_pivot_edit)
            if pivot is not None:
                return pivot
        return center

    def _set_box_rotation(self, angles: np.ndarray, is_dragging: bool) -> None:
        """
        Turns the box to the (rx, ry, rz) angles about the Rotate About point

        The min/max values don't change: the box frame origin is moved so
        the box center has the same box-frame coordinates.  At 0 degrees,
        the box frame is the global frame (min/max = global coordinates).
        The angles are absolute, so turning about a point other than the
        box center and back to the old angles puts the box back.
        """
        box = self._read_box_edits()
        if box is None:
            box = self._model_bounds_data.copy()
        box = np.asarray(box, dtype='float64')
        center_local = (box[0::2] + box[1::2]) / 2
        half = (box[1::2] - box[0::2]) / 2
        center = self._box_origin + self._box_axes @ center_local
        pivot = self._box_pivot(center)
        axes_old = self._box_axes
        self._box_axes = euler_matrix(angles)
        # turn the center about the pivot from the old to the new angles
        center = pivot + self._box_axes @ (axes_old.T @ (center - pivot))
        center[np.abs(center) < 1e-12] = 0.
        if np.array_equal(self._box_axes, np.eye(3)):
            self._box_origin = np.zeros(3)
            center_local = center
        else:
            # (center - origin) @ axes = center_local
            self._box_origin = center - self._box_axes @ center_local
        self._update_box_labels()
        # the slider range is the model's extent along the new box axes, so
        # the slider handles move, but the values stay
        self._model_bounds_data = np.asarray(self._box_model_bounds(), dtype='float64')
        self.set_box(np.column_stack([center_local - half, center_local + half]).ravel())
        if self.box_group.isChecked():
            self._apply_drag(is_dragging)

    def on_box_angle(self, angle: AngleSlider, from_slider: bool) -> None:
        """a box angle slider/edit changed"""
        if from_slider:
            angle.set_value(angle.slider_value())
        elif angle.read_edit() is None:
            return
        else:
            angle.set_value(angle.read_edit())
        angles = [box_angle.read_edit() for box_angle in self.box_angles]
        if any(value is None for value in angles):
            return
        self._set_box_rotation(np.array(angles),
                               from_slider and angle.slider.isSliderDown())

    def on_unrotate_box(self) -> None:
        """the angles = 0 (keeps the box center and size)"""
        for angle in self.box_angles:
            angle.set_value(0.)
        self._set_box_rotation(np.zeros(3), is_dragging=False)

    #---------------------------------------------------------------------------
    # apply/close
    def on_apply(self, show_log: bool=True) -> bool:
        """applies the valid planes"""
        if self._is_updating:
            return False
        clips, enabled, is_valid = self.get_rows()
        mode = self.get_mode()
        box = self.get_box()
        self.out_data['clips'] = clips
        self.out_data['enabled'] = enabled
        self.out_data['mode'] = mode
        self.out_data['box'] = box
        self.out_data['box_axes'] = self._box_axes.tolist()
        self.out_data['box_origin'] = self._box_origin.tolist()
        if self.win_parent is not None:
            self.win_parent.clipping_obj.set_clip_planes(
                clips, mode=mode, enabled=enabled, box=box,
                box_axes=self._box_axes, box_origin=self._box_origin,
                show_log=show_log)
        return is_valid

    def on_close(self) -> None:
        self.close()

    def on_cancel(self) -> None:
        """Escape closes the window (the clipping is kept)"""
        self.close()

    def closeEvent(self, event) -> None:
        self.out_data['close'] = True
        if self.win_parent is not None:
            self.win_parent.clipping_obj.on_window_closed()
        event.accept()


def _read_xyz(edit: QLineEdit) -> Optional[np.ndarray]:
    """reads 'x,y,z' (None if invalid; the edit is colored)"""
    try:
        xyz = np.array(edit.text().split(','), dtype='float64')
    except ValueError:
        xyz = np.zeros(0)
    if xyz.shape != (3, ) or not np.all(np.isfinite(xyz)):
        edit.setStyleSheet(QLINEEDIT_ERROR)
        return None
    edit.setStyleSheet(QLINEEDIT_GOOD)
    return xyz


def _slider_direction(normal: np.ndarray) -> np.ndarray:
    """
    The direction the offset slider moves a plane

    Axis planes move along +x/+y/+z, so 'x<...' and 'x>...' rows both
    move toward +x when the slider moves right; other planes move along
    their normal.
    """
    inonzero = np.flatnonzero(normal)
    if len(inonzero) == 1:
        return np.abs(normal)
    return normal


def main():  # pragma: no cover
    # kills the program when you hit Cntl+C from the command line
    # doesn't save the current state as presumably there's been an error
    import signal
    signal.signal(signal.SIGINT, signal.SIG_DFL)

    import sys
    app = QApplication(sys.argv)
    data = {
        'font_size': 10,
        'clips': ['x>0.5', '0,0,0,0,1,1'],
        'enabled': [True, False],
        'mode': 'cut',
        'box': [0.2, 0.8, 0., 1., 0., 1.],
        'model_bounds': [0., 1., 0., 1., 0., 1.],
    }
    main_window = ClippingWindow(data)
    main_window.show()
    app.exec_()


if __name__ == '__main__':   # pragma: no cover
    main()
