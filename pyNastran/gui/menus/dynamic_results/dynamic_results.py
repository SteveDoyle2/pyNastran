"""
Nastran / NastranV GUI plugin: Tools -> Plot Frequency/Transient...

Interactive matplotlib plot of transient (SOL 109/112) and frequency-response
(SOL 108/111) results for displacements, velocities, accelerations, forces,
stresses, strains, and element strain energy (ESE) in both ``nastran`` and
``nastranv``.

Clicking anywhere on the plot jumps the 3D VTK viewport directly to the
nearest time or frequency result (``gui.cycle_results(icase)``) and moves
the vertical cursor line to that step.

Registered in ``pyNastran/gui/plugins/__init__.py`` with
``formats = ('nastran', 'nastranv')``.

Notes
-----
- ``matplotlib`` is imported lazily inside ``DynamicResultsWindow`` so the
  GUI works when matplotlib is not installed.
- Clicking while the matplotlib toolbar's Zoom or Pan tool is active does
  not jump the 3D result.
"""
from __future__ import annotations
import csv
import re
from dataclasses import dataclass
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QComboBox, QCheckBox, QPushButton,
    QFileDialog, QHBoxLayout, QVBoxLayout, QSizePolicy)

from pyNastran.gui.plugins.module import Module
from pyNastran.gui.headless_cases import add_fringe_case
from pyNastran.gui.headless_draw import highlight_ids
from pyNastran.gui.qt_files.visibility_actions import parse_id_string
from pyNastran.gui.vtk_util import vtk_to_numpy
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

#: highlight name used for plotted nodes/elements
DYNAMIC_HIGHLIGHT_NAME = 'dynamic_results_plugin'

_FREQ_RE = re.compile(
    r'freq\s*=\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?)',
    re.IGNORECASE,
)
_TIME_RE = re.compile(
    r'(?:time|dt)\s*=\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?)',
    re.IGNORECASE,
)

COMPLEX_DISPLAY_MODES = [
    'Magnitude',
    'Mag + Phase',
    'Real',
    'Imaginary',
    'Real + Imag',
]

X_SCALE_MODES = ['Linear', 'Log']
Y_SCALE_MODES = ['Linear', 'Log', 'Symlog', 'dB']
LINE_STYLES = [
    ('Solid (-)', '-'),
    ('Dashed (--)', '--'),
    ('Dotted (:)', ':'),
    ('Dash-dot (-.)', '-.'),
    ('None', 'None'),
]
MARKER_STYLES = [
    ('Circle (o)', 'o'),
    ('Point (.)', '.'),
    ('Square (s)', 's'),
    ('Triangle (^)', '^'),
    ('None', ''),
]
GRID_MODES = ['Major + Minor', 'Major', 'Off']
COLOR_MODES = ['Active Fringe', 'X', 'Y', 'Z', 'Cycle']
SHOWN_ELEMENTS = 'Shown Elements'
ALL_ELEMENTS = 'All Elements'


@dataclass
class DynamicSeries:
    """A time- or frequency-indexed series of GUI result cases."""
    label: str
    domain: str  # 'freq' or 'time'
    x_label: str
    x_values: np.ndarray
    icases: np.ndarray
    step_keys: list[tuple[int, Any]]
    obj: Any
    location: str  # 'node' or 'centroid'
    is_complex: bool
    is_vector: bool
    components: list[str]
    y_label: str


def _parse_domain_x(text: str) -> tuple[Optional[str], Optional[float]]:
    """
    Parses a GUI result header string for a frequency or time value.

    Returns
    -------
    domain : 'freq' | 'time' | None
    value : float | None
    """
    if not text:
        return None, None
    match = _FREQ_RE.search(text)
    if match is not None:
        return 'freq', float(match.group(1).replace('D', 'E').replace('d', 'e'))
    match = _TIME_RE.search(text)
    if match is not None:
        return 'time', float(match.group(1).replace('D', 'E').replace('d', 'e'))
    return None, None


def _get_step_domain_and_x(obj: Any, i: int, title: Any) -> tuple[Optional[str], Optional[float]]:
    """Extracts ('freq' | 'time', x_value) for one (obj, i, title) entry."""
    # Table results: title is (itime, iresult, header_str)
    if isinstance(title, tuple) and len(title) >= 3 and isinstance(title[2], str):
        itime = int(title[0])
        domain, val = _parse_domain_x(title[2])
        if domain is not None:
            case = getattr(obj, 'case', None)
            if case is not None:
                if domain == 'freq' and hasattr(case, 'freqs') and itime < len(case.freqs):
                    return 'freq', float(case.freqs[itime])
                if domain == 'time':
                    for attr in ('dts', 'times'):
                        arr = getattr(case, attr, None)
                        if arr is not None and itime < len(arr):
                            return 'time', float(arr[itime])
            return domain, val
        return None, None

    # Vector nodal results (DisplacementResults2, ForceResults2, ...): i is itime
    headers = getattr(obj, 'headers', None)
    if headers is not None and isinstance(i, (int, np.integer)) and 0 <= int(i) < len(headers):
        itime = int(i)
        domain, val = _parse_domain_x(str(headers[itime]))
        if domain is not None:
            case = getattr(obj, 'case', None)
            if case is not None:
                if domain == 'freq' and hasattr(case, 'freqs') and itime < len(case.freqs):
                    return 'freq', float(case.freqs[itime])
                if domain == 'time':
                    for attr in ('dts', 'times'):
                        arr = getattr(case, attr, None)
                        if arr is not None and itime < len(arr):
                            return 'time', float(arr[itime])
            return domain, val
    return None, None


def is_dynamic_case(gui: MainWindow, icase: Optional[int]) -> bool:
    """Returns True if ``icase`` is a transient (time) or frequency result."""
    if icase is None or icase not in getattr(gui, 'result_cases', {}):
        return False
    obj, (i, title) = gui.result_cases[icase]
    domain, x_val = _get_step_domain_and_x(obj, i, title)
    return domain is not None and x_val is not None


def get_active_dynamic_icase(gui: MainWindow) -> Optional[int]:
    """
    Gets the active dynamic result case, preferring the plotted deformed shape
    (``gui.icase_disp``) over ``gui.icase`` and ``gui.icase_fringe``.
    """
    for attr in ('icase_disp', 'icase', 'icase_fringe'):
        icase = getattr(gui, attr, None)
        if is_dynamic_case(gui, icase):
            return int(icase)
    return None


def _cell_indices_to_node_ids(gui: MainWindow, icells: np.ndarray) -> np.ndarray:
    """Collects unique node IDs belonging to the given VTK cell indices."""
    grid = getattr(gui, 'grid', None)
    if grid is None or len(icells) == 0:
        return np.array([], dtype='int64')
    node_ids = np.asarray(gui.node_ids)
    pt_ids: set[int] = set()
    for icell in icells:
        cell = grid.GetCell(int(icell))
        for k in range(cell.GetNumberOfPoints()):
            pt_ids.add(int(cell.GetPointId(k)))
    if not pt_ids:
        return np.array([], dtype='int64')
    idx = np.array(sorted(pt_ids), dtype='int64')
    idx = idx[(idx >= 0) & (idx < len(node_ids))]
    return node_ids[idx]


def get_scope_entity_ids(gui: MainWindow, scope: str, location: str) -> np.ndarray:
    """
    Gets the node or element IDs for ``scope`` ('Shown Elements', 'All Elements',
    or 'Group: <name>'), respecting element visibility and groups.
    """
    element_ids = np.asarray(gui.element_ids)
    node_ids = np.asarray(gui.node_ids)
    if scope == ALL_ELEMENTS:
        return node_ids if location == 'node' else element_ids
    if scope == SHOWN_ELEMENTS:
        icells = np.asarray(gui.visibility_actions.get_shown_cells(), dtype='int64')
        if location == 'node':
            return _cell_indices_to_node_ids(gui, icells)
        return element_ids[icells]
    if scope.startswith('Group: '):
        group_name = scope[len('Group: '):]
        group = gui.groups.get(group_name)
        if group is None:
            return np.array([], dtype='int64')
        g_eids = np.asarray(group.element_ids, dtype='int64')
        if location == 'centroid':
            return g_eids
        g_nids = np.asarray(getattr(group, 'node_ids', []), dtype='int64')
        if len(g_nids) > 0:
            return g_nids
        isort = np.argsort(element_ids)
        sorted_eids = element_ids[isort]
        pos = np.searchsorted(sorted_eids, g_eids)
        valid = (pos < len(sorted_eids)) & (sorted_eids[np.minimum(pos, len(sorted_eids) - 1)] == g_eids)
        icells = isort[pos[valid]]
        return _cell_indices_to_node_ids(gui, icells)
    return node_ids if location == 'node' else element_ids


def get_entity_color_values(gui: MainWindow, series: DynamicSeries,
                            entity_ids: np.ndarray, color_mode: str,
                            ) -> Optional[tuple[dict[int, float], str, str, float, float]]:
    """
    Gets per-entity scalar values for coloring plotted lines by the active
    3D fringe or by X/Y/Z coordinate.

    Returns
    -------
    out : (values_by_id, label, cmap_name, vmin, vmax) | None
        None when ``color_mode == 'Cycle'`` or no fringe values are available
    """
    if color_mode == 'Cycle' or len(entity_ids) == 0:
        return None

    cmap_default = getattr(getattr(gui, 'settings', None), 'colormap', '') or 'viridis'
    node_ids = np.asarray(gui.node_ids)
    element_ids = np.asarray(gui.element_ids)
    grid = getattr(gui, 'grid', None)

    if color_mode in ('X', 'Y', 'Z'):
        axis_idx = {'X': 0, 'Y': 1, 'Z': 2}[color_mode]
        if grid is None or grid.GetPoints() is None:
            return None
        xyz = vtk_to_numpy(grid.GetPoints().GetData())
        if series.location == 'node':
            gui_ids = node_ids
            all_vals = xyz[:, axis_idx]
        else:
            gui_ids = element_ids
            all_vals = np.full(len(element_ids), np.nan, dtype='float64')
            for icell in range(len(element_ids)):
                cell = grid.GetCell(icell)
                npts = cell.GetNumberOfPoints()
                if npts > 0:
                    pts = [cell.GetPointId(k) for k in range(npts)]
                    all_vals[icell] = float(np.mean(xyz[pts, axis_idx]))
        label = f'{color_mode} Location'
        cmap_name = cmap_default
    else:
        # Active Fringe
        icase_f = getattr(gui, 'icase_fringe', None)
        if icase_f is None or icase_f not in gui.result_cases:
            icase_f = getattr(gui, 'icase', None)
        if icase_f is None or icase_f not in gui.result_cases:
            return None
        fobj, (fi, ftitle) = gui.result_cases[icase_f]
        raw = fobj.get_fringe_result(fi, ftitle)
        if raw is None:
            return None
        raw = np.asarray(raw)
        if np.iscomplexobj(raw):
            raw = np.abs(raw)
        raw = raw.astype('float64', copy=False)
        floc = fobj.get_location(fi, ftitle) if hasattr(fobj, 'get_location') else 'centroid'
        floc = 'node' if floc == 'node' else 'centroid'
        label = (fobj.get_legend_title(fi, ftitle)
                 if hasattr(fobj, 'get_legend_title') else str(ftitle))
        cmap_name = cmap_default
        if hasattr(fobj, 'get_nlabels_labelsize_ncolors_colormap'):
            unused_n, unused_ls, unused_nc, cm = fobj.get_nlabels_labelsize_ncolors_colormap(fi, ftitle)
            if cm:
                cmap_name = cm

        if floc == series.location:
            gui_ids = node_ids if series.location == 'node' else element_ids
            all_vals = raw
        elif floc == 'node' and series.location == 'centroid' and grid is not None:
            gui_ids = element_ids
            all_vals = np.full(len(element_ids), np.nan, dtype='float64')
            for icell in range(len(element_ids)):
                cell = grid.GetCell(icell)
                npts = cell.GetNumberOfPoints()
                if npts > 0:
                    pts = [cell.GetPointId(k) for k in range(npts)]
                    all_vals[icell] = float(np.nanmean(raw[pts]))
        elif floc == 'centroid' and series.location == 'node' and grid is not None:
            gui_ids = node_ids
            sums = np.zeros(len(node_ids), dtype='float64')
            counts = np.zeros(len(node_ids), dtype='int64')
            for icell in range(min(len(element_ids), len(raw))):
                val = raw[icell]
                if not np.isfinite(val):
                    continue
                cell = grid.GetCell(icell)
                for k in range(cell.GetNumberOfPoints()):
                    pid = cell.GetPointId(k)
                    if 0 <= pid < len(node_ids):
                        sums[pid] += val
                        counts[pid] += 1
            all_vals = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)
        else:
            return None

    isort = np.argsort(gui_ids)
    sorted_ids = gui_ids[isort]
    values_by_id: dict[int, float] = {}
    for eid in entity_ids:
        pos = int(np.searchsorted(sorted_ids, eid))
        if pos < len(sorted_ids) and sorted_ids[pos] == eid:
            val = float(all_vals[isort[pos]])
            if np.isfinite(val):
                values_by_id[int(eid)] = val
    if not values_by_id:
        return None
    vals_arr = np.array(list(values_by_id.values()), dtype='float64')
    vmin = float(np.nanmin(vals_arr))
    vmax = float(np.nanmax(vals_arr))
    if vmin == vmax:
        vmax = vmin + 1.0
    return values_by_id, label, cmap_name, vmin, vmax


def _get_vector_components(title: Any) -> list[str]:
    """Gets component labels for a 3-component vector result."""
    tstr = str(title)
    if 'R_XYZ' in tstr or 'Moment' in tstr or 'M_XYZ' in tstr:
        return ['Magnitude', 'Rx', 'Ry', 'Rz']
    if 'Force' in tstr or 'F_XYZ' in tstr or 'Load' in tstr:
        return ['Magnitude', 'Fx', 'Fy', 'Fz']
    return ['Magnitude', 'Tx', 'Ty', 'Tz']


def collect_dynamic_series(gui: MainWindow) -> list[DynamicSeries]:
    """
    Collects all transient (time) and frequency-response series currently
    loaded in ``gui.result_cases``.

    Covers displacements, velocities, accelerations, SPC/MPC/applied/element
    forces, stresses, strains, and element strain energy (ESE) for both
    ``nastran`` and ``nastranv``.

    Returns
    -------
    series_list : list[DynamicSeries]
        each series has >= 2 time or frequency steps, sorted by x_value
    """
    grouped: dict[tuple[int, Any], list[tuple[float, str, int, int, Any, Any]]] = {}
    for icase, (obj, (i, title)) in gui.result_cases.items():
        domain, x_val = _get_step_domain_and_x(obj, i, title)
        if domain is None or x_val is None:
            continue
        if isinstance(title, tuple) and len(title) >= 3:
            series_key: tuple[int, Any] = (id(obj), title[1])
        else:
            series_key = (id(obj), str(title))
        grouped.setdefault(series_key, []).append(
            (x_val, domain, int(icase), i, title, obj))

    series_list: list[DynamicSeries] = []
    for entries in grouped.values():
        if len(entries) < 2:
            continue
        entries.sort(key=lambda item: (item[0], item[2]))
        domain = entries[0][1]
        obj = entries[0][5]
        first_i, first_title = entries[0][3], entries[0][4]

        x_values = np.array([item[0] for item in entries], dtype='float64')
        icases = np.array([item[2] for item in entries], dtype='int64')
        step_keys = [(item[3], item[4]) for item in entries]

        loc = obj.get_location(first_i, first_title) if hasattr(obj, 'get_location') else 'centroid'
        location = 'node' if loc == 'node' else 'centroid'
        is_vector = hasattr(obj, 'get_vector_data_dense')
        is_complex = bool(getattr(obj, 'is_complex', False))

        # Check complex dtype on first step if obj.is_complex wasn't set
        if not is_complex:
            sample = (obj.get_vector_data_dense(first_i, first_title)[0]
                      if is_vector else obj.get_fringe_result(first_i, first_title))
            if sample is not None and np.iscomplexobj(sample):
                is_complex = True

        subcase_id = getattr(obj, 'subcase_id', 0)
        uname = getattr(obj, 'uname', '') or ''
        leg = (obj.get_legend_title(first_i, first_title)
               if hasattr(obj, 'get_legend_title') else str(first_title))
        if is_vector:
            base_name = str(first_title)
            components = _get_vector_components(first_title)
        else:
            base_name = f'{uname}: {leg}' if uname and uname not in leg else leg
            components = [leg]

        domain_tag = 'freq' if domain == 'freq' else 'time'
        x_label = 'Frequency (Hz)' if domain == 'freq' else 'Time (s)'
        label = f'Subcase {subcase_id}: {base_name} ({domain_tag}, {len(icases)} pts)'

        series_list.append(DynamicSeries(
            label=label,
            domain=domain,
            x_label=x_label,
            x_values=x_values,
            icases=icases,
            step_keys=step_keys,
            obj=obj,
            location=location,
            is_complex=is_complex,
            is_vector=is_vector,
            components=components,
            y_label=leg,
        ))
    return series_list


def _get_step_array(series: DynamicSeries, istep: int, component: str) -> np.ndarray:
    """Gets the 1D (nnodes,) or (nelements,) array for one step and component."""
    i, title = series.step_keys[istep]
    if series.is_vector:
        dxyz = series.obj.get_vector_data_dense(i, title)[0]
        if component == 'Magnitude':
            if np.iscomplexobj(dxyz):
                return np.linalg.norm(np.abs(dxyz), axis=1)
            return np.linalg.norm(dxyz, axis=1)
        icomp = series.components.index(component) - 1
        return dxyz[:, icomp]
    return np.asarray(series.obj.get_fringe_result(i, title))


def extract_series_curve(series: DynamicSeries, entity_ids: np.ndarray,
                         gui_ids: np.ndarray,
                         component: str='Magnitude',
                         ) -> dict[int, np.ndarray]:
    """
    Extracts y(x) curves for the requested node or element ids.

    Parameters
    ----------
    series : DynamicSeries
        the time/frequency series
    entity_ids : (k, ) int ndarray
        the requested node ids (if ``series.location == 'node'``) or element ids
    gui_ids : (n, ) int ndarray
        ``gui.node_ids`` or ``gui.element_ids``
    component : str; default='Magnitude'
        component name from ``series.components``

    Returns
    -------
    curves : dict[int, np.ndarray]
        entity_id -> (nsteps, ) float or complex ndarray
    """
    gui_ids = np.asarray(gui_ids)
    entity_ids = np.asarray(entity_ids, dtype='int64')
    if len(gui_ids) == 0 or len(entity_ids) == 0:
        return {}

    isort = np.argsort(gui_ids)
    sorted_ids = gui_ids[isort]
    pos = np.searchsorted(sorted_ids, entity_ids)
    valid_eids: list[int] = []
    valid_indices: list[int] = []
    for eid, idx in zip(entity_ids, pos):
        if idx < len(sorted_ids) and sorted_ids[idx] == eid:
            valid_eids.append(int(eid))
            valid_indices.append(int(isort[idx]))
    if not valid_eids:
        return {}

    idx_arr = np.asarray(valid_indices, dtype='int64')
    nsteps = len(series.icases)
    sample = _get_step_array(series, 0, component)
    dtype = np.complex128 if np.iscomplexobj(sample) else np.float64
    values = np.full((nsteps, len(valid_eids)), np.nan, dtype=dtype)
    values[0, :] = sample[idx_arr]
    for istep in range(1, nsteps):
        arr = _get_step_array(series, istep, component)
        values[istep, :] = arr[idx_arr]
    return {eid: values[:, j] for j, eid in enumerate(valid_eids)}


def find_peak_entity_id(series: DynamicSeries, gui_ids: np.ndarray,
                        component: str='Magnitude') -> Optional[int]:
    """Finds the node or element id with the largest |value| across all steps."""
    gui_ids = np.asarray(gui_ids)
    if len(gui_ids) == 0:
        return None
    max_abs = np.full(len(gui_ids), -1.0, dtype='float64')
    for istep in range(len(series.icases)):
        arr = _get_step_array(series, istep, component)
        mag = np.abs(arr)
        finite = np.isfinite(mag)
        max_abs[finite] = np.maximum(max_abs[finite], mag[finite])
    ibest = int(np.argmax(max_abs))
    if max_abs[ibest] < 0.0:
        return int(gui_ids[0])
    return int(gui_ids[ibest])


def compute_envelope_fringe(series: DynamicSeries,
                            component: str='Magnitude') -> np.ndarray:
    """Computes the max-abs envelope fringe across all steps of ``series``."""
    arr0 = _get_step_array(series, 0, component)
    env = np.abs(arr0).astype('float64', copy=True)
    for istep in range(1, len(series.icases)):
        mag = np.abs(_get_step_array(series, istep, component))
        env = np.fmax(env, mag)
    return env


class DynamicResultsWindow(QDialog):
    """
    Non-modal matplotlib plot window for transient and frequency results.

    Clicking on the plot jumps the 3D VTK viewport to the nearest time/frequency
    step via ``gui.cycle_results(icase)``.
    """
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        # Lazy matplotlib import so pyNastran works without matplotlib installed
        from matplotlib.figure import Figure
        try:
            from matplotlib.backends.backend_qtagg import (
                FigureCanvasQTAgg, NavigationToolbar2QT)
        except ImportError:  # pragma: no cover
            from matplotlib.backends.backend_qt5agg import (
                FigureCanvasQTAgg, NavigationToolbar2QT)

        self.gui = gui
        self.setWindowTitle('Plot Frequency / Transient Results')
        self.series_list: list[DynamicSeries] = []
        self.current_series: Optional[DynamicSeries] = None
        self.current_curves: dict[int, np.ndarray] = {}
        self.cursor_lines: list[Any] = []
        self.selected_step: Optional[int] = None

        self.series_combo = QComboBox(self)
        self.component_combo = QComboBox(self)
        self.scope_combo = QComboBox(self)
        self.color_combo = QComboBox(self)
        self.color_combo.addItems(COLOR_MODES)
        self.ids_edit = QLineEdit('', self)
        self.ids_edit.setPlaceholderText('blank = all in scope/group, or e.g. 1, 5 or 1:5')
        self.peak_id_button = QPushButton('Peak ID', self)
        self.complex_combo = QComboBox(self)
        self.complex_combo.addItems(COMPLEX_DISPLAY_MODES)

        # X / Y axis limits (blank -> auto) and style controls
        self.xmin_edit = QLineEdit('', self)
        self.xmin_edit.setPlaceholderText('auto')
        self.xmax_edit = QLineEdit('', self)
        self.xmax_edit.setPlaceholderText('auto')
        self.ymin_edit = QLineEdit('', self)
        self.ymin_edit.setPlaceholderText('auto')
        self.ymax_edit = QLineEdit('', self)
        self.ymax_edit.setPlaceholderText('auto')
        self.xscale_combo = QComboBox(self)
        self.xscale_combo.addItems(X_SCALE_MODES)
        self.yscale_combo = QComboBox(self)
        self.yscale_combo.addItems(Y_SCALE_MODES)
        self.linestyle_combo = QComboBox(self)
        for label, style in LINE_STYLES:
            self.linestyle_combo.addItem(label, style)
        self.marker_combo = QComboBox(self)
        for label, marker in MARKER_STYLES:
            self.marker_combo.addItem(label, marker)
        self.grid_combo = QComboBox(self)
        self.grid_combo.addItems(GRID_MODES)

        self.figure = Figure(figsize=(6.5, 4.2), dpi=100)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.status_label = QLabel('Click on the plot to jump to the nearest result step.', self)

        self.plot_button = QPushButton('Plot', self)
        self.jump_peak_button = QPushButton('Jump to Peak', self)
        self.envelope_button = QPushButton('Envelope Fringe', self)
        self.export_csv_button = QPushButton('Export CSV...', self)
        self.close_button = QPushButton('Close', self)

        series_row = QHBoxLayout()
        series_row.addWidget(QLabel('Result:', self))
        series_row.addWidget(self.series_combo, stretch=1)
        series_row.addWidget(QLabel('Component:', self))
        series_row.addWidget(self.component_combo)

        scope_row = QHBoxLayout()
        scope_row.addWidget(QLabel('Scope:', self))
        scope_row.addWidget(self.scope_combo, stretch=1)
        scope_row.addWidget(QLabel('Color By:', self))
        scope_row.addWidget(self.color_combo)
        scope_row.addWidget(QLabel('Complex:', self))
        scope_row.addWidget(self.complex_combo)

        ids_row = QHBoxLayout()
        self.ids_label = QLabel('Node IDs:', self)
        ids_row.addWidget(self.ids_label)
        ids_row.addWidget(self.ids_edit, stretch=1)
        ids_row.addWidget(self.peak_id_button)

        axes_limits_row = QHBoxLayout()
        axes_limits_row.addWidget(QLabel('X min:', self))
        axes_limits_row.addWidget(self.xmin_edit)
        axes_limits_row.addWidget(QLabel('X max:', self))
        axes_limits_row.addWidget(self.xmax_edit)
        axes_limits_row.addWidget(QLabel('Y min:', self))
        axes_limits_row.addWidget(self.ymin_edit)
        axes_limits_row.addWidget(QLabel('Y max:', self))
        axes_limits_row.addWidget(self.ymax_edit)

        axes_style_row = QHBoxLayout()
        axes_style_row.addWidget(QLabel('X Scale:', self))
        axes_style_row.addWidget(self.xscale_combo)
        axes_style_row.addWidget(QLabel('Y Scale:', self))
        axes_style_row.addWidget(self.yscale_combo)
        axes_style_row.addWidget(QLabel('Line:', self))
        axes_style_row.addWidget(self.linestyle_combo)
        axes_style_row.addWidget(QLabel('Marker:', self))
        axes_style_row.addWidget(self.marker_combo)
        axes_style_row.addWidget(QLabel('Grid:', self))
        axes_style_row.addWidget(self.grid_combo)

        buttons = QHBoxLayout()
        buttons.addWidget(self.plot_button)
        buttons.addWidget(self.jump_peak_button)
        buttons.addWidget(self.envelope_button)
        buttons.addWidget(self.export_csv_button)
        buttons.addStretch()
        buttons.addWidget(self.close_button)

        vbox = QVBoxLayout(self)
        vbox.addLayout(series_row)
        vbox.addLayout(scope_row)
        vbox.addLayout(ids_row)
        vbox.addLayout(axes_limits_row)
        vbox.addLayout(axes_style_row)
        vbox.addWidget(self.toolbar)
        vbox.addWidget(self.canvas, stretch=1)
        vbox.addWidget(self.status_label)
        vbox.addLayout(buttons)
        self.resize(820, 640)

        self.series_combo.currentIndexChanged.connect(self._on_series_changed)
        self.peak_id_button.clicked.connect(self.on_pick_peak_id)
        self.plot_button.clicked.connect(self.on_plot)
        self.jump_peak_button.clicked.connect(self.on_jump_to_peak)
        self.envelope_button.clicked.connect(self.on_envelope_fringe)
        self.export_csv_button.clicked.connect(self.on_export_csv)
        self.close_button.clicked.connect(self.close)
        for edit in (self.xmin_edit, self.xmax_edit, self.ymin_edit, self.ymax_edit):
            edit.returnPressed.connect(self.on_plot)
        for combo in (self.scope_combo, self.color_combo, self.xscale_combo,
                      self.yscale_combo, self.linestyle_combo,
                      self.marker_combo, self.grid_combo):
            combo.currentIndexChanged.connect(self._on_style_changed)
        self.canvas.mpl_connect('button_press_event', self._on_canvas_click)

    def _get_gui_ids(self, series: DynamicSeries) -> np.ndarray:
        if series.location == 'node':
            return np.asarray(self.gui.node_ids)
        return np.asarray(self.gui.element_ids)

    def update_scopes(self) -> None:
        """Refreshes the Shown/All/Group choices."""
        current = self.scope_combo.currentText()
        self.scope_combo.blockSignals(True)
        self.scope_combo.clear()
        names = [SHOWN_ELEMENTS, ALL_ELEMENTS] + [
            f'Group: {name}' for name in self.gui.groups if name != 'main']
        self.scope_combo.addItems(names)
        if current in names:
            self.scope_combo.setCurrentText(current)
        self.scope_combo.blockSignals(False)

    def update_series(self) -> None:
        """Refreshes the available transient/frequency series and scopes."""
        self.update_scopes()
        self.series_list = collect_dynamic_series(self.gui)
        self.series_combo.blockSignals(True)
        self.series_combo.clear()
        active_index = 0
        active_icase = get_active_dynamic_icase(self.gui)
        for idx, series in enumerate(self.series_list):
            self.series_combo.addItem(series.label, idx)
            if active_icase is not None and active_icase in series.icases:
                active_index = idx
        self.series_combo.blockSignals(False)
        if self.series_list:
            self.series_combo.setCurrentIndex(active_index)
            self._on_series_changed(active_index)
        else:
            self.current_series = None
            self.component_combo.clear()
            self.status_label.setText('No transient or frequency results loaded.')

    def _on_series_changed(self, index: int) -> None:
        if index < 0 or index >= len(self.series_list):
            self.current_series = None
            return
        series = self.series_list[index]
        self.current_series = series
        self.component_combo.clear()
        self.component_combo.addItems(series.components)
        self.ids_label.setText('Node IDs:' if series.location == 'node' else 'Element IDs:')
        self.complex_combo.setEnabled(series.is_complex)

    def on_pick_peak_id(self) -> Optional[int]:
        """Fills the ID box with the node/element having the maximum |value|."""
        if self.current_series is None:
            return None
        comp = self.component_combo.currentText() or self.current_series.components[0]
        peak_id = find_peak_entity_id(
            self.current_series, self._get_gui_ids(self.current_series), component=comp)
        if peak_id is not None:
            self.ids_edit.setText(str(peak_id))
            self.on_plot()
        return peak_id

    def _parse_entity_ids(self) -> np.ndarray:
        text = self.ids_edit.text().strip()
        if not text:
            return np.array([], dtype='int64')
        return np.asarray(parse_id_string(text), dtype='int64')

    def _on_style_changed(self) -> None:
        """Replots when an axis scale/line/marker/grid style changes."""
        if self.current_series is not None and self.current_curves:
            self.on_plot()

    def clear_plot(self) -> None:
        """Clears the plot when the active GUI result is no longer dynamic."""
        self.current_series = None
        self.current_curves = {}
        self.cursor_lines = []
        self.selected_step = None
        self.figure.clear()
        self.canvas.draw_idle()
        self.status_label.setText('No transient or frequency result is currently active.')

    def select_series_for_icase(self, icase: int) -> bool:
        """Selects and plots the dynamic series containing ``icase``."""
        if not self.series_list or not any(icase in s.icases for s in self.series_list):
            self.update_series()
        for idx, series in enumerate(self.series_list):
            if icase in series.icases:
                if self.current_series is not series or not self.current_curves:
                    if self.current_series is not series:
                        self.ids_edit.clear()
                        self.series_combo.setCurrentIndex(idx)
                    self.on_plot()
                else:
                    self.sync_cursor(icase)
                return True
        return False

    def _parse_limit(self, edit: QLineEdit) -> Optional[float]:
        text = edit.text().strip()
        if not text:
            return None
        return float(text)

    def on_plot(self) -> bool:
        """Plots the selected series with fringe/coordinate colors, respecting groups."""
        from matplotlib import colormaps
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import Normalize

        if self.current_series is None:
            self.gui.log_error('Plot Frequency/Transient: no dynamic results loaded')
            return False
        series = self.current_series
        try:
            entity_ids = self._parse_entity_ids()
        except ValueError as error:
            self.gui.log_error(f'Plot Frequency/Transient: invalid IDs: {error}')
            return False
        if len(entity_ids) == 0:
            scope = self.scope_combo.currentText() or SHOWN_ELEMENTS
            entity_ids = get_scope_entity_ids(self.gui, scope, series.location)
        if len(entity_ids) == 0:
            self.gui.log_error('Plot Frequency/Transient: no nodes/elements in the selected scope')
            return False

        component = self.component_combo.currentText() or series.components[0]
        gui_ids = self._get_gui_ids(series)
        curves = extract_series_curve(series, entity_ids, gui_ids, component=component)
        if not curves:
            self.gui.log_error(
                f'Plot Frequency/Transient: none of {entity_ids.tolist()} found in model')
            return False

        self.current_curves = curves
        x = series.x_values
        is_complex = series.is_complex and any(np.iscomplexobj(v) for v in curves.values())
        complex_mode = self.complex_combo.currentText() if is_complex else 'Real'

        # Fringe / coordinate color mapping
        color_mode = self.color_combo.currentText() or 'Active Fringe'
        color_info = get_entity_color_values(
            self.gui, series, np.array(list(curves.keys()), dtype='int64'), color_mode)
        line_colors: dict[int, Any] = {}
        scalar_mappable = None
        cbar_label = ''
        if color_info is not None:
            vals_by_id, cbar_label, cmap_name, vmin, vmax = color_info
            try:
                cmap = colormaps.get_cmap(cmap_name)
            except ValueError:
                cmap = colormaps.get_cmap('viridis')
            norm = Normalize(vmin=vmin, vmax=vmax)
            scalar_mappable = ScalarMappable(norm=norm, cmap=cmap)
            scalar_mappable.set_array([])
            for eid in curves:
                if eid in vals_by_id:
                    line_colors[eid] = cmap(norm(vals_by_id[eid]))

        linestyle = self.linestyle_combo.currentData() or '-'
        marker = self.marker_combo.currentData()
        if marker is None:
            marker = 'o'
        xscale = self.xscale_combo.currentText()
        yscale = self.yscale_combo.currentText()
        grid_mode = self.grid_combo.currentText()
        base_kwargs: dict[str, Any] = {'linestyle': linestyle, 'picker': 5}
        if marker:
            base_kwargs['marker'] = marker
            base_kwargs['markersize'] = 3

        def _transform_y(vals: np.ndarray) -> np.ndarray:
            if yscale == 'dB':
                return 20.0 * np.log10(np.maximum(np.abs(vals), 1e-30))
            return vals

        self.figure.clear()
        self.cursor_lines = []
        axes_list = []
        show_legend = (len(curves) <= 10)

        if is_complex and complex_mode in ('Mag + Phase', 'Real + Imag'):
            ax1 = self.figure.add_subplot(211)
            ax2 = self.figure.add_subplot(212, sharex=ax1)
            axes_list = [ax1, ax2]
            for eid, y in curves.items():
                prefix = 'Node' if series.location == 'node' else 'Elem'
                kw = dict(base_kwargs)
                if eid in line_colors:
                    kw['color'] = line_colors[eid]
                if complex_mode == 'Mag + Phase':
                    l1, = ax1.plot(x, _transform_y(np.abs(y)), label=f'{prefix} {eid}', **kw)
                    l2, = ax2.plot(x, np.angle(y, deg=True), label=f'{prefix} {eid}', **kw)
                else:
                    l1, = ax1.plot(x, _transform_y(np.real(y)), label=f'{prefix} {eid}', **kw)
                    l2, = ax2.plot(x, np.imag(y), label=f'{prefix} {eid}', **kw)
                l1._entity_id = eid
                l2._entity_id = eid
            if complex_mode == 'Mag + Phase':
                ylabel1 = f'|{component}| (dB)' if yscale == 'dB' else f'|{component}|'
                ax1.set_ylabel(ylabel1)
                ax2.set_ylabel('Phase (deg)')
            else:
                ax1.set_ylabel(f'Re({component})')
                ax2.set_ylabel(f'Im({component})')
            ax2.set_xlabel(series.x_label)
            if show_legend:
                ax1.legend(loc='best')
        else:
            ax1 = self.figure.add_subplot(111)
            axes_list = [ax1]
            for eid, y in curves.items():
                prefix = 'Node' if series.location == 'node' else 'Elem'
                kw = dict(base_kwargs)
                if eid in line_colors:
                    kw['color'] = line_colors[eid]
                if is_complex:
                    if complex_mode == 'Magnitude':
                        yplot = np.abs(y)
                    elif complex_mode == 'Imaginary':
                        yplot = np.imag(y)
                    else:
                        yplot = np.real(y)
                else:
                    yplot = np.real(y)
                line_obj, = ax1.plot(x, _transform_y(yplot), label=f'{prefix} {eid}', **kw)
                line_obj._entity_id = eid
            base_lbl = f'|{component}|' if (is_complex and complex_mode == 'Magnitude') else component
            ax1.set_ylabel(f'{base_lbl} (dB)' if yscale == 'dB' else base_lbl)
            ax1.set_xlabel(series.x_label)
            if show_legend:
                ax1.legend(loc='best')

        if scalar_mappable is not None:
            cbar = self.figure.colorbar(scalar_mappable, ax=axes_list)
            cbar.set_label(cbar_label)

        # Apply X/Y scales, grid style, and manual axis limits
        try:
            xmin = self._parse_limit(self.xmin_edit)
            xmax = self._parse_limit(self.xmax_edit)
            ymin = self._parse_limit(self.ymin_edit)
            ymax = self._parse_limit(self.ymax_edit)
        except ValueError as error:
            self.gui.log_error(f'Plot Frequency/Transient: invalid axis limit: {error}')
            xmin = xmax = ymin = ymax = None

        for ax in axes_list:
            if grid_mode == 'Major + Minor':
                ax.minorticks_on()
                ax.grid(True, which='both', linestyle='--', alpha=0.4)
            elif grid_mode == 'Major':
                ax.grid(True, which='major', linestyle='--', alpha=0.4)
            else:
                ax.grid(False)
            if xscale == 'Log' and np.all(x > 0):
                ax.set_xscale('log')
            if ax is axes_list[0]:
                if yscale == 'Log':
                    ax.set_yscale('log')
                elif yscale == 'Symlog':
                    ax.set_yscale('symlog')
                if ymin is not None or ymax is not None:
                    ax.set_ylim(bottom=ymin, top=ymax)
            if xmin is not None or xmax is not None:
                ax.set_xlim(left=xmin, right=xmax)

        axes_list[0].set_title(series.label)

        # Draw vertical cursor at currently active dynamic icase
        active_icase = get_active_dynamic_icase(self.gui)
        cursor_idx = 0
        if active_icase is not None:
            matches = np.where(series.icases == active_icase)[0]
            if len(matches):
                cursor_idx = int(matches[0])
        self.selected_step = cursor_idx
        cursor_x = float(x[cursor_idx])
        for ax in axes_list:
            line = ax.axvline(cursor_x, color='crimson', linestyle='--', linewidth=1.2)
            self.cursor_lines.append(line)

        if scalar_mappable is None:
            self.figure.tight_layout()
        self.canvas.draw_idle()
        self._update_status(cursor_idx)
        return True

    def _update_status(self, istep: int) -> None:
        if self.current_series is None:
            return
        x_val = float(self.current_series.x_values[istep])
        icase = int(self.current_series.icases[istep])
        unit = 'Hz' if self.current_series.domain == 'freq' else 's'
        self.status_label.setText(
            f'Step {istep + 1}/{len(self.current_series.icases)}: '
            f'{self.current_series.domain} = {x_val:.6g} {unit}  (icase={icase})  '
            '— click plot to jump')

    def jump_to_x(self, x_value: float) -> Optional[int]:
        """
        Jumps the 3D VTK viewport to the step nearest ``x_value``.

        Returns
        -------
        icase : int | None
            the GUI result case id that was activated
        """
        if self.current_series is None or len(self.current_series.x_values) == 0:
            return None
        istep = int(np.argmin(np.abs(self.current_series.x_values - x_value)))
        icase = int(self.current_series.icases[istep])
        self.selected_step = istep
        x_snap = float(self.current_series.x_values[istep])
        for line in self.cursor_lines:
            line.set_xdata([x_snap, x_snap])
        self.canvas.draw_idle()
        self.gui.cycle_results(icase)
        self._update_status(istep)
        return icase

    def sync_cursor(self, icase: int) -> None:
        """Moves the vertical cursor if ``icase`` belongs to the plotted series."""
        if self.current_series is None or not self.cursor_lines:
            return
        matches = np.where(self.current_series.icases == icase)[0]
        if len(matches) == 0:
            return
        istep = int(matches[0])
        self.selected_step = istep
        x_snap = float(self.current_series.x_values[istep])
        for line in self.cursor_lines:
            line.set_xdata([x_snap, x_snap])
        self.canvas.draw_idle()
        self._update_status(istep)

    def _on_canvas_click(self, event: Any) -> None:
        """
        Left-click on any line/axis jumps to the nearest frequency/time result
        and highlights the clicked node/element in 3D if a line was hit.
        """
        if event.button != 1 or event.inaxes is None or event.xdata is None:
            return
        # Don't jump while matplotlib zoom or pan mode is active
        if getattr(self.toolbar, 'mode', ''):
            return
        clicked_id: Optional[int] = None
        for line in event.inaxes.get_lines():
            eid = getattr(line, '_entity_id', None)
            if eid is not None:
                contains, unused_info = line.contains(event)
                if contains:
                    clicked_id = int(eid)
                    break
        self.jump_to_x(float(event.xdata))
        if clicked_id is not None and self.current_series is not None:
            if self.current_series.location == 'node':
                highlight_ids(self.gui, node_ids=[clicked_id], name=DYNAMIC_HIGHLIGHT_NAME)
            else:
                highlight_ids(self.gui, element_ids=[clicked_id], name=DYNAMIC_HIGHLIGHT_NAME)
            prefix = 'Node' if self.current_series.location == 'node' else 'Elem'
            self.status_label.setText(f'{self.status_label.text()}  [{prefix} {clicked_id}]')

    def on_jump_to_peak(self) -> Optional[int]:
        """Jumps the 3D VTK viewport to the step with the largest |y| in the plotted curves."""
        if self.current_series is None or not self.current_curves:
            return None
        best_step = 0
        best_val = -1.0
        for y in self.current_curves.values():
            mag = np.abs(y)
            if np.any(np.isfinite(mag)):
                istep = int(np.nanargmax(mag))
                val = float(mag[istep])
                if val > best_val:
                    best_val = val
                    best_step = istep
        return self.jump_to_x(float(self.current_series.x_values[best_step]))

    def on_envelope_fringe(self) -> Optional[int]:
        """Adds a max-abs envelope fringe across all steps of the current series."""
        if self.current_series is None:
            return None
        comp = self.component_combo.currentText() or self.current_series.components[0]
        env = compute_envelope_fringe(self.current_series, component=comp)
        name = f'Max |{comp}| ({self.current_series.y_label})'
        icase = add_fringe_case(
            self.gui, name, env, self.current_series.location, folder='Envelopes')
        self.gui.cycle_results(icase)
        self.gui.log_info(f'Added envelope fringe {name!r} (icase={icase})')
        return icase

    def on_export_csv(self) -> Optional[str]:
        """Exports the currently plotted curves to CSV."""
        if self.current_series is None or not self.current_curves:
            return None
        filename, unused_filter = QFileDialog.getSaveFileName(
            self, 'Export Dynamic Curves', '', 'CSV Files (*.csv)')
        if not filename:
            return None
        export_curves_csv(filename, self.current_series, self.current_curves)
        self.gui.log_info(f'Exported dynamic curves to {filename!r}')
        return filename


def export_curves_csv(filename: str, series: DynamicSeries,
                      curves: dict[int, np.ndarray]) -> None:
    """Writes plotted dynamic curves to a CSV file."""
    eids = list(curves.keys())
    is_complex = any(np.iscomplexobj(curves[eid]) for eid in eids)
    header = [series.x_label]
    for eid in eids:
        if is_complex:
            header.extend([f'{eid}_mag', f'{eid}_phase_deg', f'{eid}_real', f'{eid}_imag'])
        else:
            header.append(str(eid))
    with open(filename, 'w', newline='', encoding='utf-8') as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(header)
        for istep, x_val in enumerate(series.x_values):
            row: list[Any] = [float(x_val)]
            for eid in eids:
                val = curves[eid][istep]
                if is_complex:
                    row.extend([
                        float(np.abs(val)),
                        float(np.angle(val, deg=True)),
                        float(np.real(val)),
                        float(np.imag(val)),
                    ])
                else:
                    row.append(float(np.real(val)))
            writer.writerow(row)


class DynamicResultsPlugin(Module):
    """opens the Plot Frequency/Transient dialog (made on first use)"""
    formats = ('nastran', 'nastranv')
    script_methods = ('plot_curve', 'jump_to_x')

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[DynamicResultsWindow] = None
        self._auto_shown: bool = False

    def post_load_geometry(self) -> None:
        """Resets auto-show state and clears the plot when a new model loads."""
        self._auto_shown = False
        if self.window is not None:
            self.window.clear_plot()

    def on_cycle_results(self, icase: int) -> None:
        """
        Shows the plot window the first time a transient/frequency result is
        selected (preferring the plotted deformed shape ``gui.icase_disp``);
        updates the series/cursor/fringe colors while dynamic; clears the plot
        when no dynamic result is current.
        """
        dyn_icase = get_active_dynamic_icase(self.gui)
        if dyn_icase is not None:
            if not self._auto_shown and getattr(self.gui, 'is_gui', False):
                self._auto_shown = True
                window = self.set_menu()
                if window is not None:
                    window.select_series_for_icase(dyn_icase)
            elif self.window is not None and self.window.isVisible():
                window = self.window
                # If the user changed the active fringe while keeping the same
                # deformed shape, replot so the line colors update to the new fringe.
                if (icase != dyn_icase
                        and window.color_combo.currentText() == 'Active Fringe'
                        and window.current_series is not None):
                    window.on_plot()
                else:
                    window.select_series_for_icase(dyn_icase)
        else:
            self._auto_shown = False
            if self.window is not None:
                self.window.clear_plot()

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('dynamic_results', 'Plot Frequency/Transient...', '', None,
             'Plot transient or frequency results and click to jump to a step in 3D',
             self.set_menu),
        ]
        return tools, {}

    def set_menu(self) -> Optional[DynamicResultsWindow]:
        """shows the dialog (None if matplotlib is not installed)"""
        if self.window is None:
            try:
                self.window = self.add_window(DynamicResultsWindow(self.gui))
            except ImportError as error:
                self.gui.log_error(
                    f'Plot Frequency/Transient requires matplotlib: {error}')
                return None
        self.window.update_series()
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window

    def plot_curve(self, series_index: int=0, entity_ids: Optional[list[int]]=None,
                   component: Optional[str]=None,
                   png_filename: Optional[str]=None) -> dict[str, Any]:
        """
        Plots a transient/frequency curve and returns its x/y data.

        Parameters
        ----------
        series_index : int; default=0
            index into ``collect_dynamic_series(gui)``
        entity_ids : list[int] | None; default=None -> peak entity id
            node or element ids to plot
        component : str | None; default=None -> first component
            vector component name (e.g. 'Magnitude', 'Tz')
        png_filename : str | None; default=None
            optional path to save the figure as a PNG
        """
        window = self.set_menu()
        if window is None:
            raise RuntimeError('Plot Frequency/Transient requires matplotlib')
        if not window.series_list:
            raise RuntimeError('No transient or frequency results are loaded')
        if not (0 <= series_index < len(window.series_list)):
            raise IndexError(f'series_index={series_index} out of range (0..{len(window.series_list) - 1})')
        window.series_combo.setCurrentIndex(series_index)
        if component is not None:
            idx = window.component_combo.findText(component)
            if idx < 0:
                raise ValueError(f'unknown component={component!r}')
            window.component_combo.setCurrentIndex(idx)
        if entity_ids is not None:
            window.ids_edit.setText(', '.join(str(int(eid)) for eid in entity_ids))
        window.on_plot()
        if png_filename:
            window.figure.savefig(png_filename)
        series = window.current_series
        assert series is not None
        return {
            'label': series.label,
            'domain': series.domain,
            'x': series.x_values.tolist(),
            'icases': series.icases.tolist(),
            'curves': {
                int(eid): (np.abs(y).tolist() if np.iscomplexobj(y) else y.tolist())
                for eid, y in window.current_curves.items()
            },
        }

    def jump_to_x(self, x_value: float) -> Optional[int]:
        """Jumps the 3D viewport to the step nearest ``x_value`` in the active plot."""
        if self.window is None:
            self.set_menu()
        if self.window is None:
            return None
        return self.window.jump_to_x(x_value)


if __name__ == '__main__':  # pragma: no cover
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('dynamic_results', 'Plot Frequency/Transient...',
             default_input=os.path.join(MODEL_PATH, 'elements', 'time_elements.bdf'),
             default_results=os.path.join(MODEL_PATH, 'elements', 'time_elements.op2'),
             default_format='nastran')
