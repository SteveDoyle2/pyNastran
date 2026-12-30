"""
Interactive Qt dialog for the ANSYS Mechanical-style Path Probe tool.

Features:
 - Start / End specified as Node ID or XYZ
 - Mode: 3D Geodesic (Surface), 2D Plane Cut, 3D Surface Projection
 - Projection Direction: Camera View, Global X/Y/Z, or Manual XYZ
 - Sample Points spinbox
 - Embedded Matplotlib Value-vs-Distance chart with hover-to-3D-marker sync
 - Export CSV and Save Plot PNG
"""
from __future__ import annotations
from typing import Any, Callable, Optional, Sequence, TYPE_CHECKING

import numpy as np
from qtpy import QtCore
from qtpy.QtWidgets import (
    QComboBox, QFileDialog, QGridLayout, QHBoxLayout, QLabel, QLineEdit,
    QMessageBox, QPushButton, QSizePolicy, QSpinBox, QVBoxLayout, QWidget,
)
from matplotlib.figure import Figure

from pyNastran.gui.qt_files.qt_matplotlib_interface import matplotlib_backend
from pyNastran.gui.utils.qt.pydialog import PyDialog
from pyNastran.gui.utils.path_probe import (
    plot_path_probe, probe_path, write_path_probe_csv,
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

FigureCanvas = matplotlib_backend.FigureCanvasQTAgg


_MODE_ITEMS = (
    ('3D Geodesic (Surface)', '3d_geodesic'),
    ('2D Plane Cut', '2d'),
    ('3D Surface Projection', '3d_project'),
)

_PROJ_ITEMS = (
    ('Camera View', None),
    ('Global X', (1.0, 0.0, 0.0)),
    ('Global Y', (0.0, 1.0, 0.0)),
    ('Global Z', (0.0, 0.0, 1.0)),
    ('Manual', 'manual'),
)


def _parse_xyz_text(text: str, label: str) -> list[float]:
    """Parses a comma- or whitespace-separated 3-float string."""
    parts = [p.strip() for p in text.replace(',', ' ').split() if p.strip()]
    if len(parts) != 3:
        raise ValueError(f'{label} must have 3 numeric values (x, y, z); got {text!r}')
    vals = [float(p) for p in parts]
    if not all(np.isfinite(vals)):
        raise ValueError(f'{label} values must be finite; got {text!r}')
    return vals


class PathProbeWindow(PyDialog):
    """Interactive Path Probe dialog with live 2D Matplotlib chart and 3D hover sync."""

    def __init__(
        self,
        data: dict[str, Any],
        win_parent: Optional[MainWindow] = None,
        probe_callback: Optional[Callable[..., dict[str, Any]]] = None,
        clear_callback: Optional[Callable[[], None]] = None,
        hover_callback: Optional[Callable[[Optional[Sequence[float]]], None]] = None,
    ):
        qt_parent = win_parent if isinstance(win_parent, QWidget) else None
        super().__init__(data, qt_parent)
        self.gui = win_parent
        self._probe_callback = probe_callback
        self._clear_callback = clear_callback
        self._hover_callback = hover_callback

        self.last_result: Optional[dict[str, Any]] = None
        self._hover_vline = None
        self._hover_point = None

        self.setWindowTitle('Path Probe')
        self._create_widgets()
        self._create_layout()
        self._set_connections()

        font_size = data.get('font_size', 10)
        self.set_font_size(font_size)
        self.resize(680, 560)

    def _create_widgets(self) -> None:
        self.start_type_combo = QComboBox()
        self.start_type_combo.addItems(['Node ID', 'XYZ'])
        self.start_edit = QLineEdit()
        self.start_edit.setPlaceholderText('e.g. 1')

        self.end_type_combo = QComboBox()
        self.end_type_combo.addItems(['Node ID', 'XYZ'])
        self.end_edit = QLineEdit()
        self.end_edit.setPlaceholderText('e.g. 10')

        self.mode_combo = QComboBox()
        for label, _ in _MODE_ITEMS:
            self.mode_combo.addItem(label)

        self.proj_combo = QComboBox()
        for label, _ in _PROJ_ITEMS:
            self.proj_combo.addItem(label)

        self.proj_manual_edit = QLineEdit('0.0, 0.0, 1.0')
        self.proj_manual_edit.setPlaceholderText('dx, dy, dz')
        self.proj_manual_edit.setEnabled(False)

        self.npoints_spin = QSpinBox()
        self.npoints_spin.setRange(2, 2000)
        self.npoints_spin.setValue(50)

        self.probe_button = QPushButton('Probe / Preview')
        self.clear_button = QPushButton('Clear 3D Path')
        self.export_csv_button = QPushButton('Export CSV...')
        self.save_png_button = QPushButton('Save Plot PNG...')
        self.close_button = QPushButton('Close')

        self.export_csv_button.setEnabled(False)
        self.save_png_button.setEnabled(False)

        self.status_label = QLabel('Enter Start and End points, then click Probe / Preview.')

        # Embedded Matplotlib FigureCanvas
        self.figure = Figure(figsize=(5.8, 3.3), dpi=100)
        self.ax = self.figure.add_subplot(111)
        self.ax.set_xlabel('Distance along path')
        self.ax.set_ylabel('Value')
        self.ax.grid(True, linestyle='--', alpha=0.4)

        self.canvas = FigureCanvas(self.figure)
        self.canvas.setFocusPolicy(QtCore.Qt.StrongFocus)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.canvas.setMinimumHeight(220)

    def _create_layout(self) -> None:
        grid = QGridLayout()

        grid.addWidget(QLabel('Start:'), 0, 0)
        grid.addWidget(self.start_type_combo, 0, 1)
        grid.addWidget(self.start_edit, 0, 2)

        grid.addWidget(QLabel('End:'), 1, 0)
        grid.addWidget(self.end_type_combo, 1, 1)
        grid.addWidget(self.end_edit, 1, 2)

        grid.addWidget(QLabel('Mode:'), 2, 0)
        grid.addWidget(self.mode_combo, 2, 1, 1, 2)

        grid.addWidget(QLabel('Projection Dir:'), 3, 0)
        grid.addWidget(self.proj_combo, 3, 1)
        grid.addWidget(self.proj_manual_edit, 3, 2)

        grid.addWidget(QLabel('Sample Points:'), 4, 0)
        grid.addWidget(self.npoints_spin, 4, 1)

        btn_row = QHBoxLayout()
        btn_row.addWidget(self.probe_button)
        btn_row.addWidget(self.clear_button)
        btn_row.addWidget(self.export_csv_button)
        btn_row.addWidget(self.save_png_button)
        btn_row.addStretch()
        btn_row.addWidget(self.close_button)

        vbox = QVBoxLayout()
        vbox.addLayout(grid)
        vbox.addLayout(btn_row)
        vbox.addWidget(self.status_label)
        vbox.addWidget(self.canvas)
        self.setLayout(vbox)

    def _set_connections(self) -> None:
        self.start_type_combo.currentIndexChanged.connect(self._on_endpoint_type_changed)
        self.end_type_combo.currentIndexChanged.connect(self._on_endpoint_type_changed)
        self.proj_combo.currentIndexChanged.connect(self._on_proj_changed)

        self.probe_button.clicked.connect(self.on_probe)
        self.clear_button.clicked.connect(self.on_clear)
        self.export_csv_button.clicked.connect(self.on_export_csv)
        self.save_png_button.clicked.connect(self.on_save_png)
        self.close_button.clicked.connect(self.on_close)

        self.canvas.mpl_connect('motion_notify_event', self._on_plot_hover)
        self.canvas.mpl_connect('button_press_event', self._on_plot_hover)

    def _on_endpoint_type_changed(self) -> None:
        self.start_edit.setPlaceholderText(
            'e.g. 1' if self.start_type_combo.currentText() == 'Node ID' else 'x, y, z',
        )
        self.end_edit.setPlaceholderText(
            'e.g. 10' if self.end_type_combo.currentText() == 'Node ID' else 'x, y, z',
        )

    def _on_proj_changed(self) -> None:
        _, val = _PROJ_ITEMS[self.proj_combo.currentIndex()]
        self.proj_manual_edit.setEnabled(val == 'manual')

    def _read_inputs(self) -> dict[str, Any]:
        start_is_node = self.start_type_combo.currentText() == 'Node ID'
        end_is_node = self.end_type_combo.currentText() == 'Node ID'

        start_text = self.start_edit.text().strip()
        end_text = self.end_edit.text().strip()
        if not start_text or not end_text:
            raise ValueError('Both Start and End must be specified.')

        start = int(start_text) if start_is_node else _parse_xyz_text(start_text, 'Start XYZ')
        end = int(end_text) if end_is_node else _parse_xyz_text(end_text, 'End XYZ')

        _, mode = _MODE_ITEMS[self.mode_combo.currentIndex()]
        _, proj_spec = _PROJ_ITEMS[self.proj_combo.currentIndex()]
        if proj_spec == 'manual':
            projection_dir = _parse_xyz_text(self.proj_manual_edit.text().strip(), 'Projection Dir')
        else:
            projection_dir = proj_spec

        return {
            'start': start,
            'end': end,
            'start_is_node': start_is_node,
            'end_is_node': end_is_node,
            'mode': mode,
            'projection_dir': projection_dir,
            'npoints': int(self.npoints_spin.value()),
        }

    def on_probe(self) -> Optional[dict[str, Any]]:
        """Runs the path probe, draws the 3D path, and updates the embedded 2D plot."""
        try:
            params = self._read_inputs()
            if self._probe_callback is not None:
                result = self._probe_callback(**params)
            elif self.gui is not None:
                result = probe_path(self.gui, **params)
            else:
                raise RuntimeError('No GUI or probe callback is attached.')
        except Exception as exc:
            self.status_label.setText(f'Error: {exc}')
            if self.isVisible():
                QMessageBox.warning(self, 'Path Probe Error', str(exc))
            return None

        self.last_result = result
        self._update_plot(result)
        self.export_csv_button.setEnabled(True)
        self.save_png_button.setEnabled(True)

        summary = f"Length: {result['total_length']:.4g} | Points: {result['npoints']}"
        if result['min'] is not None and result['max'] is not None:
            summary += f" | Min: {result['min']:.4g} | Max: {result['max']:.4g}"
        self.status_label.setText(summary)
        return result

    def _update_plot(self, result: dict[str, Any]) -> None:
        self._hover_vline = None
        self._hover_point = None
        plot_path_probe(result, ax=self.ax, show_min_max=True)
        self.figure.tight_layout()
        self.canvas.draw_idle()

    def sync_hover_distance(self, s_query: float) -> Optional[list[float]]:
        """
        Synchronizes the 2D cursor and 3D highlight marker to arc-length s_query.

        Returns the interpolated [x, y, z] position, or None if no result is loaded.
        """
        result = self.last_result
        if result is None or not result.get('distances'):
            return None

        dists = np.asarray(result['distances'], dtype='float64')
        xyz_arr = np.asarray(result['xyz'], dtype='float64')
        s = float(np.clip(s_query, dists[0], dists[-1]))

        pt = [float(np.interp(s, dists, xyz_arr[:, axis])) for axis in range(3)]

        # Update 2D vertical cursor line
        if self._hover_vline is None:
            self._hover_vline = self.ax.axvline(s, color='#ff7f0e', linestyle=':', linewidth=1.2)
        else:
            self._hover_vline.set_xdata([s, s])

        raw_vals = result.get('values', [])
        vals = np.array([np.nan if v is None else float(v) for v in raw_vals], dtype='float64')
        if np.any(np.isfinite(vals)):
            valid = np.isfinite(vals)
            v_interp = float(np.interp(s, dists[valid], vals[valid]))
            if self._hover_point is None:
                (self._hover_point,) = self.ax.plot(
                    [s], [v_interp], 'o', color='#ff7f0e', markersize=7, zorder=6,
                )
            else:
                self._hover_point.set_data([s], [v_interp])

        self.canvas.draw_idle()

        if self._hover_callback is not None:
            self._hover_callback(pt)
        return pt

    def _on_plot_hover(self, event) -> None:
        if self.last_result is None or event.inaxes is not self.ax or event.xdata is None:
            return
        self.sync_hover_distance(float(event.xdata))

    def on_clear(self) -> None:
        """Clears the 3D path and hover marker from the model."""
        if self._clear_callback is not None:
            self._clear_callback()
        self.status_label.setText('3D path cleared.')

    def export_csv(self, filename: str) -> None:
        """Exports the current probe result to a CSV file."""
        if self.last_result is None:
            raise ValueError('No path probe result to export.')
        write_path_probe_csv(self.last_result, filename)

    def on_export_csv(self) -> None:
        if self.last_result is None:
            return
        filename, _ = QFileDialog.getSaveFileName(
            self, 'Export Path Probe CSV', 'path_probe.csv', 'CSV Files (*.csv);;All Files (*)',
        )
        if filename:
            self.export_csv(filename)
            self.status_label.setText(f'Exported CSV: {filename}')

    def save_png(self, filename: str) -> None:
        """Saves the current probe plot to a PNG file."""
        if self.last_result is None:
            raise ValueError('No path probe result to save.')
        plot_path_probe(self.last_result, filename=filename)

    def on_save_png(self) -> None:
        if self.last_result is None:
            return
        filename, _ = QFileDialog.getSaveFileName(
            self, 'Save Path Probe Plot PNG', 'path_probe.png', 'PNG Files (*.png);;All Files (*)',
        )
        if filename:
            self.save_png(filename)
            self.status_label.setText(f'Saved plot PNG: {filename}')

    def on_close(self) -> None:
        self.out_data['close'] = True
        self.close()
