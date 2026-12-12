"""
defines:
 - ClippingWindow

+-------------------------------------------------------+
| Clipping                                              |
+-------------------------------------------------------+
| Mode  [Cut (slice through elements)      v]           |
|                                                       |
|  On  | Plane (keep side)                              |
|  [x] | x>100                                          |
|  [x] | 0,0,0,0,0.7071,0.7071                          |
|                                                       |
| [Add X] [Add Y] [Add Z] [From View] [Box]             |
| [Flip]  [Remove] [Clear]                              |
|                                                       |
| Offset  |------o-----------|  123.4                   |
|                                                       |
|                                              [Close]  |
+-------------------------------------------------------+

A plane is 'x>100' (keep x >= 100), 'z<0' (keep z <= 0), or
'ox,oy,oz,nx,ny,nz' (keep the side the normal points to).  The model is
cut as you type/slide.  Several planes keep the intersection of their kept
sides (Box adds 6 inward-facing planes at the model bounds).
"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from qtpy import QtCore
from qtpy.QtGui import QColor
from qtpy.QtWidgets import (
    QLabel, QPushButton, QGridLayout, QHBoxLayout, QVBoxLayout, QApplication,
    QComboBox, QTableWidget, QTableWidgetItem, QAbstractItemView, QHeaderView,
    QSlider)

from pyNastran.gui.utils.qt.pydialog import PyDialog
from pyNastran.gui.menus.clipping.clip_utils import parse_clip, clip_to_str, box_clips
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

ICOL_ON = 0
ICOL_PLANE = 1
MODE_TEXTS = {
    'cut': 'Cut (slice through elements)',
    'elements': 'Whole elements (by centroid)',
}
SLIDER_MAX = 1000
GOOD_COLOR = QColor('white')
ERROR_COLOR = QColor('#ff9999')


class ClippingWindow(PyDialog):
    """
    Non-modal menu for section (clipping) planes.

    The planes are applied as you edit them; Close keeps them.
    """
    def __init__(self, data: dict[str, Any], win_parent: Optional[MainWindow]=None):
        """creates ClippingWindow"""
        PyDialog.__init__(self, data, win_parent)
        self.set_font_size(data['font_size'])
        self.setWindowTitle('Clipping')
        # skip applying while the table is filled
        self._is_updating = False
        # the slider maps [0, SLIDER_MAX] to these distances along the normal
        self._dmin = 0.
        self._dmax = 1.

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
        self.add_box_button = QPushButton('Box')
        self.add_box_button.setToolTip('6 planes at the model bounds (keeps the inside)')

        self.flip_button = QPushButton('Flip')
        self.flip_button.setToolTip('keep the other side of the selected planes')
        self.remove_button = QPushButton('Remove')
        self.clear_button = QPushButton('Clear')

        self.offset_label = QLabel('Offset:')
        self.offset_slider = QSlider(QtCore.Qt.Horizontal)
        self.offset_slider.setRange(0, SLIDER_MAX)
        self.offset_slider.setToolTip('moves the selected plane along its normal')
        self.offset_value = QLabel('')
        self.offset_value.setMinimumWidth(80)

        self.close_button = QPushButton('Close')

    def create_layout(self) -> None:
        mode_box = QHBoxLayout()
        mode_box.addWidget(self.mode_label)
        mode_box.addWidget(self.mode_pulldown)
        mode_box.addStretch()

        add_box = QHBoxLayout()
        for button in (self.add_x_button, self.add_y_button, self.add_z_button,
                       self.add_view_button, self.add_box_button):
            add_box.addWidget(button)

        edit_box = QHBoxLayout()
        for button in (self.flip_button, self.remove_button, self.clear_button):
            edit_box.addWidget(button)
        edit_box.addStretch()

        offset_grid = QGridLayout()
        offset_grid.addWidget(self.offset_label, 0, 0)
        offset_grid.addWidget(self.offset_slider, 0, 1)
        offset_grid.addWidget(self.offset_value, 0, 2)

        close_box = QHBoxLayout()
        close_box.addStretch()
        close_box.addWidget(self.close_button)

        vbox = QVBoxLayout()
        vbox.addLayout(mode_box)
        vbox.addWidget(self.table)
        vbox.addLayout(add_box)
        vbox.addLayout(edit_box)
        vbox.addLayout(offset_grid)
        vbox.addLayout(close_box)
        self.setLayout(vbox)
        self.resize(500, 400)

    def set_connections(self) -> None:
        """creates the actions for the menu"""
        self.mode_pulldown.currentIndexChanged.connect(self.on_apply)
        self.table.itemChanged.connect(self.on_item_changed)
        self.table.itemSelectionChanged.connect(self.update_slider)
        self.add_x_button.clicked.connect(lambda: self.on_add_axis(0))
        self.add_y_button.clicked.connect(lambda: self.on_add_axis(1))
        self.add_z_button.clicked.connect(lambda: self.on_add_axis(2))
        self.add_view_button.clicked.connect(self.on_add_view)
        self.add_box_button.clicked.connect(self.on_add_box)
        self.flip_button.clicked.connect(self.on_flip)
        self.remove_button.clicked.connect(self.on_remove)
        self.clear_button.clicked.connect(self.on_clear)
        self.offset_slider.valueChanged.connect(self.on_slider_moved)
        self.offset_slider.sliderReleased.connect(self.on_slider_released)
        self.close_button.clicked.connect(self.on_close)

    def update_model(self, data: dict[str, Any]) -> None:
        """fills the menu from the ClippingObject"""
        self._is_updating = True
        mode_index = list(MODE_TEXTS).index(data['mode'])
        self.mode_pulldown.setCurrentIndex(mode_index)
        self.table.setRowCount(0)
        for clip, is_on in zip(data['clips'], data['enabled']):
            self._append_row(clip, is_on)
        self._is_updating = False
        if self.table.rowCount():
            self.table.selectRow(0)
        self.update_slider()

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
            self.update_slider()

    #---------------------------------------------------------------------------
    # buttons
    def _model_bounds(self) -> np.ndarray:
        if self.win_parent is None:
            return np.array([0., 1., 0., 1., 0., 1.])
        return self.win_parent.clipping_obj.get_model_bounds()

    def _add_rows(self, clips: list[str]) -> None:
        self._is_updating = True
        irows = [self._append_row(clip) for clip in clips]
        self._is_updating = False
        self.table.selectRow(irows[0])
        self.on_apply()
        self.update_slider()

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

    def on_add_box(self) -> None:
        """adds 6 planes at the model bounds"""
        self._add_rows(box_clips(self._model_bounds()))

    def on_flip(self) -> None:
        """keeps the other side of the selected planes"""
        for irow in self.selected_rows():
            try:
                origin, normal = parse_clip(self._plane_text(irow))
            except ValueError:
                continue
            self._set_plane_text(irow, clip_to_str(origin, -normal))
        self.on_apply()
        self.update_slider()

    def on_remove(self) -> None:
        for irow in reversed(self.selected_rows()):
            self.table.removeRow(irow)
        self.on_apply()
        self.update_slider()

    def on_clear(self) -> None:
        self.table.setRowCount(0)
        self.on_apply()
        self.update_slider()

    #---------------------------------------------------------------------------
    # slider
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

    def update_slider(self) -> None:
        """sets the slider range to the model extent along the selected plane's normal"""
        selected = self._selected_plane()
        self.offset_slider.setEnabled(selected is not None)
        if selected is None:
            self.offset_value.setText('')
            return
        irow, origin, normal = selected
        xmin, xmax, ymin, ymax, zmin, zmax = self._model_bounds()
        corners = np.array([[x, y, z] for x in (xmin, xmax)
                            for y in (ymin, ymax) for z in (zmin, zmax)])
        distances = corners @ normal
        self._dmin = float(distances.min())
        self._dmax = float(distances.max())
        distance = float(origin @ normal)
        self.offset_slider.blockSignals(True)
        self.offset_slider.setValue(self._distance_to_slider(distance))
        self.offset_slider.blockSignals(False)
        self.offset_value.setText(f'{distance:.6g}')

    def _distance_to_slider(self, distance: float) -> int:
        span = self._dmax - self._dmin
        if span <= 0.:
            return 0
        fraction = (distance - self._dmin) / span
        return int(round(np.clip(fraction, 0., 1.) * SLIDER_MAX))

    def on_slider_moved(self, value: int) -> None:
        """moves the selected plane along its normal"""
        selected = self._selected_plane()
        if selected is None:
            return
        irow, origin, normal = selected
        distance = self._dmin + value / SLIDER_MAX * (self._dmax - self._dmin)
        origin = origin + (distance - origin @ normal) * normal
        self._set_plane_text(irow, clip_to_str(origin, normal))
        self.offset_value.setText(f'{distance:.6g}')

        # whole elements are slow to re-mask, so wait for the release;
        # the keyboard/clicks on the groove don't drag
        is_dragging = self.offset_slider.isSliderDown()
        if self.get_mode() == 'cut' or not is_dragging:
            self.on_apply(show_log=not is_dragging)

    def on_slider_released(self) -> None:
        self.on_apply()

    #---------------------------------------------------------------------------
    # apply/close
    def on_apply(self, show_log: bool=True) -> bool:
        """applies the valid planes"""
        if self._is_updating:
            return False
        clips, enabled, is_valid = self.get_rows()
        mode = self.get_mode()
        self.out_data['clips'] = clips
        self.out_data['enabled'] = enabled
        self.out_data['mode'] = mode
        if self.win_parent is not None:
            self.win_parent.clipping_obj.set_clip_planes(
                clips, mode=mode, enabled=enabled, show_log=show_log)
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
    }
    main_window = ClippingWindow(data)
    main_window.show()
    app.exec_()


if __name__ == '__main__':   # pragma: no cover
    main()
