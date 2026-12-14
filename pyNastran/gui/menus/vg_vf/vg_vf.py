"""
V-g/V-f flutter plots and flutter mode shapes (nastran and nastran3).

The flutter summary and the flutter eigenvectors (the modal coordinates
of each root) are read from the f06; the real modes (BOPHIG) are read from
the loaded OP2.  A flutter mode shape is the complex combination of the
real modes, ``phi @ q`` (``pyNastran.op2.tools.modal_combine``), which is
loaded into the GUI as another (complex eigenvector) results subcase.

defines:
 - read_flutter_f06(f06_filename, f06_units, out_units, log)
 - get_flutter_eigenvectors(response)
 - get_real_modes(model, subcase_id)
 - make_flutter_modes(model, response, rows, subcase_id)
 - load_flutter_modes_into_gui(gui, model)
 - VgVfWindow
 - VgVfPlugin

+--------------------------------------------------------------+
| F06: [C:/models/wing.f06            ] [Browse...]            |
| Units In: [si v]  Out: [si v]  Subcase: [1 v]  X: [tas v]    |
| +----------------------------------------------------------+ |
| |             V-g (damping) / V-f (frequency) plot         | |
| +----------------------------------------------------------+ |
| +----------------------------------------------------------+ |
| | Mode | Point | Velocity | Freq (Hz) | Damping g | eigr.. | |
| +----------------------------------------------------------+ |
| New Subcase ID: [101]       [Show Flutter Mode] [Close]      |
+--------------------------------------------------------------+

f06/OP2 requirements
--------------------
- FMETHOD (PK/PKNL) flutter with the flutter eigenvectors printed in the
  f06: ``SVECTOR(PRINT) = ALL`` or ``DISP(PRINT) = ALL`` (they're
  printed at the velocities with VEL < 0 on the FLFACT)
- the real modes of the flutter subcase in the OP2 (``PARAM,POST,-1/-2``
  with a ``DISP(PLOT)`` request writes BOPHIG)

Notes
-----
- MSC prints the eigenvectors after each flutter summary with the
  velocity; NX prints them before and without the velocity, so each
  eigenvector is matched to the flutter summary point with the closest
  complex eigenvalue (that's where the mode/velocity/damping come from).
- The f06 eigenvectors have 6 significant digits, so the mode shapes
  match Nastran's complex eigenvectors (BOUGV1) to ~1e-6.
"""
from __future__ import annotations
import os
from typing import Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QComboBox, QPushButton, QSpinBox,
    QTableWidget, QTableWidgetItem, QFileDialog, QAbstractItemView,
    QHBoxLayout, QVBoxLayout, QSplitter, QWidget)

from pyNastran.f06.parse_flutter import make_flutter_response
from pyNastran.op2.op2 import OP2
from pyNastran.op2.tools.modal_combine import run_modal_combination
from pyNastran.gui.plugins.module import Module
from pyNastran.gui.menus.load_combination.load_combination import (
    get_results_filename, _to_tuple_keys)
from pyNastran.gui.headless_cases import get_case_info
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.f06.flutter_response import FlutterResponse
    from pyNastran.op2.tables.oug.oug_eigenvectors import RealEigenvectorArray
    from pyNastran.gui.main_window import MainWindow

UNITS = ['si', 'si_mm', 'english_in', 'english_ft', 'english_kt']
#: plot type -> the FlutterResponse column attribute it needs
PLOT_TYPES = {
    'tas': 'ivelocity',
    'eas': 'ieas',
    'q': 'iq',
    'alt': 'ialt',
    'mach': 'imach',
    'kfreq': 'ikfreq',
    '1/kfreq': 'ikfreq_inv',
}
#: the get_flutter_eigenvectors columns
EIGENVECTOR_HEADERS = ['Mode', 'Point', 'Velocity', 'Freq (Hz)', 'Damping g',
                       'Eig Real', 'Eig Imag']
IVEL, IEIG, IMODE, IPOINT, IVELOCITY, IFREQ, IDAMPING, IEIGR, IEIGI = range(9)


def read_flutter_f06(f06_filename: str, f06_units: str, out_units: str,
                     log: SimpleLogger) -> dict[int, FlutterResponse]:
    """
    Reads the flutter summaries/eigenvectors of an f06

    Returns
    -------
    responses : dict[int, FlutterResponse]
        subcase id -> the flutter response
    """
    responses, unused_data = make_flutter_response(
        f06_filename, f06_units=f06_units, out_units=out_units,
        use_rhoref=False, read_flutter=True, make_alt=True, log=log)
    return responses


def get_flutter_eigenvectors(response: FlutterResponse) -> np.ndarray:
    """
    Gets the flutter eigenvectors and the flutter summary point of each

    Parameters
    ----------
    response : FlutterResponse
        eigenvector : (nvel, neig, nmodes) complex ndarray
        eigr_eigi_velocity : (nvel, neig, 3) float ndarray

    Returns
    -------
    rows : (n, 9) float ndarray
        ivel, ieig : the eigenvector index (``response.eigenvector[ivel, ieig, :]``)
        mode, point : the 1-based mode/point of the closest flutter summary
            eigenvalue (the f06 eigenvalue order isn't the mode order)
        velocity, freq, damping : of that point (out_units)
        eigr, eigi : the eigenvector's eigenvalue (rad/s)
        n=0 if the f06 doesn't have eigenvectors

    Notes
    -----
    The NX eigenvectors don't have the velocity (it's NaN), so the summary
    point with the closest complex eigenvalue is used for both formats.
    """
    eigenvector = response.eigenvector
    eigr_eigi_velocity = response.eigr_eigi_velocity
    if eigenvector is None or eigenvector.ndim != 3 or eigenvector.size == 0:
        return np.zeros((0, 9), dtype='float64')

    # (nmodes, npoints)
    results = response.results
    summary_eig = results[:, :, response.ieigr] + 1j * results[:, :, response.ieigi]
    rows = []
    nvel, neig = eigenvector.shape[:2]
    for ivel in range(nvel):
        for ieig in range(neig):
            eigr, eigi = eigr_eigi_velocity[ivel, ieig, :2]
            distance = np.abs(summary_eig - (eigr + 1j * eigi))
            imode, ipoint = np.unravel_index(np.nanargmin(distance), distance.shape)
            resultsi = results[imode, ipoint, :]
            rows.append([ivel, ieig, response.modes[imode], ipoint + 1,
                         resultsi[response.ivelocity], resultsi[response.ifreq],
                         resultsi[response.idamping], eigr, eigi])
    return np.array(rows, dtype='float64')


def get_real_modes(model: OP2, subcase_id: int) -> RealEigenvectorArray:
    """
    Gets the real modes (analysis_code=2) of a subcase

    The keys are subcase ids or (subcase_id, analysis_code, ...) tuples
    (a flutter subcase has the real and the complex modes).
    """
    for key, obj in model.eigenvectors.items():
        isubcase = key[0] if isinstance(key, tuple) else key
        if (isubcase == subcase_id and obj.analysis_code == 2 and
                not np.iscomplexobj(obj.data)):
            return obj
    raise KeyError(f'the real modes of subcase={subcase_id} are not in the OP2; '
                   'use DISP(PLOT)=ALL and PARAM,POST')


def make_flutter_modes(model: OP2, response: FlutterResponse,
                       rows: np.ndarray, subcase_id: int,
                       model_out: Optional[OP2]=None) -> OP2:
    """
    Makes the flutter mode shapes (phi @ q) of some flutter eigenvectors

    Parameters
    ----------
    model : OP2
        has the real modes of the flutter subcase
    response : FlutterResponse
        the flutter subcase
    rows : (n, 9) float ndarray
        rows from ``get_flutter_eigenvectors`` (one velocity per call)
    subcase_id : int
        the output subcase id
    model_out : OP2; default=None -> new
        the OP2 to add the subcase to

    Returns
    -------
    model_out : OP2
        the complex eigenvectors (BOUGV1); modes 1-n are the rows
    """
    ivels = np.unique(rows[:, IVEL]).astype('int32')
    if len(ivels) != 1:
        raise ValueError(f'the rows must be at one velocity; ivels={ivels.tolist()}')
    ivel = ivels[0]
    ieigs = rows[:, IEIG].astype('int32')

    real_modes = get_real_modes(model, response.subcase)
    nmodes_op2 = real_modes.data.shape[0]
    # (nmodes, neig); each column is a mode
    combination_factors = response.eigenvector[ivel, ieigs, :].T.astype('complex128')
    if combination_factors.shape[0] != nmodes_op2:
        raise ValueError(
            f'the f06 eigenvectors have {combination_factors.shape[0]} modes, but the OP2 '
            f'has {nmodes_op2} for subcase={response.subcase}; are they from the same run?')

    # run_modal_combination uses subcase id keys
    mode = getattr(model, '_nastran_format', None) or 'nx'
    modes_model = OP2(mode=mode, log=model.log)
    modes_model._nastran_format = mode
    modes_model.eigenvectors[response.subcase] = real_modes
    if model_out is None:
        model_out = OP2(mode=mode, log=model.log)
        model_out._nastran_format = mode
    model_out = run_modal_combination(
        modes_model, combination_factors,
        rows[:, IEIGR], rows[:, IEIGI],
        model_out=model_out, subcase0=response.subcase, subcase_out=subcase_id,
        log=model.log)

    velocity = rows[0, IVELOCITY]
    velocity_units = response.out_units['velocity']
    title = f'Flutter Modes; subcase={response.subcase} V={velocity:g} {velocity_units}'
    obj = model_out.eigenvectors[subcase_id]
    obj.label = title
    model_out.isubcase_name_map[subcase_id] = [title, '', obj.analysis_code, title]
    return model_out


def load_flutter_modes_into_gui(gui: MainWindow, model: OP2) -> None:
    """loads the flutter modes (``make_flutter_modes``) as results"""
    if gui.format == 'nastran3':
        gui.load_actions.model_objs['main'].load_op2_results(model)
    else:
        _to_tuple_keys(model)
        gui.load_nastran_results(model)


def find_flutter_mode_case(gui: MainWindow, subcase_id: int, imode: int) -> Optional[int]:
    """
    Finds the translational (T_XYZ) complex eigenvector case of a mode

    Parameters
    ----------
    imode : int
        the 0-based mode index

    Returns
    -------
    icase : int or None
        None if the mode isn't loaded

    Notes
    -----
    The complex eigenvector titles are 'Eigenvectors rXYZ_iXYZ', so the
    result name (e.g., 'Eigenvectors T_XYZ') is checked instead.
    """
    for icase, info in get_case_info(gui).items():
        if not info['is_displacement'] or info['subcase_id'] != subcase_id:
            continue
        unused_obj, (i, name) = gui.result_cases[icase]
        if i == imode and 'T_XYZ' in str(name):
            return icase
    return None


def get_plot_types(response: FlutterResponse) -> list[str]:
    """the x-axis choices the response has the columns for"""
    return [plot_type for plot_type, attr in PLOT_TYPES.items()
            if hasattr(response, attr)]


class NumericItem(QTableWidgetItem):
    """a read-only table cell that sorts by its value"""
    def __init__(self, value: float, text: str):
        super().__init__(text)
        self.value = value
        self.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)

    def __lt__(self, other: QTableWidgetItem) -> bool:
        if isinstance(other, NumericItem):
            return self.value < other.value
        return super().__lt__(other)


class VgVfWindow(QDialog):
    """the V-g/V-f dialog (non-modal)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('V-g / V-f Flutter')
        self.responses: dict = {}
        self.op2_model: Optional[OP2] = None
        self._op2_key: tuple = ()
        self._f06_key: tuple = ()
        #: the get_flutter_eigenvectors rows of the current subcase
        self.rows = np.zeros((0, 9), dtype='float64')
        #: None if matplotlib isn't installed
        self.figure = None
        self.canvas = None
        self.damp_axes = None
        self.freq_axes = None
        self._markers: list = []

        self.f06_edit = QLineEdit(self)
        self.browse_button = QPushButton('Browse...', self)
        self.load_button = QPushButton('Load', self)
        self.in_units_combo = QComboBox(self)
        self.out_units_combo = QComboBox(self)
        for combo in (self.in_units_combo, self.out_units_combo):
            combo.addItems(UNITS)
            combo.setCurrentText('english_in')
        self.subcase_combo = QComboBox(self)
        self.plot_type_combo = QComboBox(self)

        self.table = QTableWidget(0, len(EIGENVECTOR_HEADERS), self)
        self.table.setHorizontalHeaderLabels(EIGENVECTOR_HEADERS)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.ExtendedSelection)

        self.subcase_out_spin = QSpinBox(self)
        self.subcase_out_spin.setRange(1, 99_999_999)
        self.show_button = QPushButton('Show Flutter Mode', self)
        self.show_button.setToolTip('phi @ q of the selected eigenvectors (one velocity) '
                                    'is loaded as a new subcase')
        self.close_button = QPushButton('Close', self)
        self.status_label = QLabel('', self)

        row1 = QHBoxLayout()
        row1.addWidget(QLabel('F06:', self))
        row1.addWidget(self.f06_edit, stretch=1)
        row1.addWidget(self.browse_button)
        row1.addWidget(self.load_button)
        row2 = QHBoxLayout()
        row2.addWidget(QLabel('Units In:', self))
        row2.addWidget(self.in_units_combo)
        row2.addWidget(QLabel('Out:', self))
        row2.addWidget(self.out_units_combo)
        row2.addWidget(QLabel('Subcase:', self))
        row2.addWidget(self.subcase_combo)
        row2.addWidget(QLabel('X-Axis:', self))
        row2.addWidget(self.plot_type_combo)
        row2.addStretch()

        splitter = QSplitter(Qt.Vertical, self)
        plot_widget = self._make_plot_widget(splitter)
        splitter.addWidget(plot_widget)
        splitter.addWidget(self.table)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 1)

        buttons = QHBoxLayout()
        buttons.addWidget(self.status_label, stretch=1)
        buttons.addWidget(QLabel('New Subcase ID:', self))
        buttons.addWidget(self.subcase_out_spin)
        buttons.addWidget(self.show_button)
        buttons.addWidget(self.close_button)

        vbox = QVBoxLayout(self)
        vbox.addLayout(row1)
        vbox.addLayout(row2)
        vbox.addWidget(splitter, stretch=1)
        vbox.addLayout(buttons)
        self.resize(900, 750)

        self.browse_button.clicked.connect(self.on_browse)
        self.load_button.clicked.connect(self.on_load_f06)
        self.subcase_combo.currentIndexChanged.connect(self.on_subcase_changed)
        self.plot_type_combo.currentIndexChanged.connect(self.update_plot)
        self.table.itemSelectionChanged.connect(self.update_markers)
        self.show_button.clicked.connect(self.on_show_flutter_mode)
        self.close_button.clicked.connect(self.close)

    def _make_plot_widget(self, parent: QWidget) -> QWidget:
        """the matplotlib canvas; a label if matplotlib isn't installed"""
        try:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        except ImportError:
            return QLabel('matplotlib is not installed; the V-g/V-f plot is skipped', parent)
        self.figure = Figure(figsize=(8, 6))
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setParent(parent)
        return self.canvas

    # ------------------------------------------------------------------
    # loading
    def update_results(self) -> bool:
        """re-reads the OP2 if it changed; returns False if there's no OP2"""
        gui = self.gui
        op2_filename = get_results_filename(gui)
        if op2_filename is None or not os.path.exists(op2_filename):
            gui.log_error('load an OP2 with the flutter subcase real modes first')
            return False
        key = (os.path.abspath(op2_filename), os.path.getmtime(op2_filename))
        if key != self._op2_key:
            model = OP2(log=gui.log, debug=None)
            model.include_exclude_results(include_results=['eigenvectors'])
            model.read_op2(op2_filename, combine=True, build_dataframe=False)
            self.op2_model = model
            self._op2_key = key
            self._set_subcase_out(model)
            f06_filename = os.path.splitext(op2_filename)[0] + '.f06'
            if not self.f06_edit.text() and os.path.exists(f06_filename):
                self.f06_edit.setText(f06_filename)
        if self.f06_edit.text():
            self.on_load_f06()
        return True

    def _set_subcase_out(self, model: OP2) -> None:
        """the default new subcase id is 1 past the OP2's max"""
        subcase_ids = [int(key[0] if isinstance(key, tuple) else key)
                       for key in model.eigenvectors]
        subcase_ids += [int(key) for key in model.isubcase_name_map]
        self.subcase_out_spin.setValue(max(subcase_ids, default=0) + 1)

    def on_browse(self) -> None:
        f06_filename, unused_filt = QFileDialog.getOpenFileName(
            self, 'Open F06', os.path.dirname(self.f06_edit.text()),
            'F06 (*.f06);;All files (*)')
        if f06_filename:
            self.f06_edit.setText(f06_filename)
            self.on_load_f06()

    def on_load_f06(self) -> bool:
        """reads the f06 (if it or the units changed)"""
        gui = self.gui
        f06_filename = self.f06_edit.text().strip()
        if not os.path.exists(f06_filename):
            gui.log_error(f'f06_filename={f06_filename!r} does not exist')
            return False
        in_units = self.in_units_combo.currentText()
        out_units = self.out_units_combo.currentText()
        key = (os.path.abspath(f06_filename), os.path.getmtime(f06_filename),
               in_units, out_units)
        if key == self._f06_key:
            return True
        self.responses = read_flutter_f06(f06_filename, in_units, out_units, gui.log)
        self._f06_key = key
        if not self.responses:
            gui.log_error(f'no flutter summaries in {f06_filename}')
        self.subcase_combo.blockSignals(True)
        self.subcase_combo.clear()
        for subcase_id in self.responses:
            self.subcase_combo.addItem(str(subcase_id), subcase_id)
        self.subcase_combo.blockSignals(False)
        self.on_subcase_changed()
        return True

    @property
    def response(self) -> Optional[FlutterResponse]:
        return self.responses.get(self.subcase_combo.currentData())

    def on_subcase_changed(self) -> None:
        response = self.response
        plot_type = self.plot_type_combo.currentText() or 'tas'
        self.plot_type_combo.blockSignals(True)
        self.plot_type_combo.clear()
        if response is not None:
            plot_types = get_plot_types(response)
            self.plot_type_combo.addItems(plot_types)
            if plot_type in plot_types:
                self.plot_type_combo.setCurrentText(plot_type)
        self.plot_type_combo.blockSignals(False)
        self.update_table()
        self.update_plot()

    # ------------------------------------------------------------------
    # table/plot
    def update_table(self) -> None:
        response = self.response
        self.rows = (np.zeros((0, 9)) if response is None else
                     get_flutter_eigenvectors(response))
        table = self.table
        table.setSortingEnabled(False)
        table.clearContents()
        table.setRowCount(len(self.rows))
        formats = ['%d', '%d', '%.4g', '%.4g', '%.4g', '%.4g', '%.4g']
        for irow, row in enumerate(self.rows):
            values = row[IMODE:]
            for icol, (fmt, value) in enumerate(zip(formats, values)):
                item = NumericItem(float(value), fmt % value)
                if icol == 0:
                    item.setData(Qt.UserRole, irow)
                table.setItem(irow, icol, item)
        table.setSortingEnabled(True)
        table.resizeColumnsToContents()
        if response is not None and len(self.rows) == 0:
            self.status_label.setText('no flutter eigenvectors in the f06; '
                                      'use SVECTOR(PRINT)=ALL and a negative FLFACT velocity')
        else:
            self.status_label.setText(f'{len(self.rows)} flutter eigenvectors')

    def update_plot(self) -> None:
        """draws the V-g/V-f plot (skipped without matplotlib)"""
        response = self.response
        if self.figure is None:
            return
        self.figure.clear()
        self._markers = []
        if response is None:
            self.canvas.draw_idle()
            return
        gridspec = self.figure.add_gridspec(2, 4)
        self.damp_axes = self.figure.add_subplot(gridspec[0, :3])
        self.freq_axes = self.figure.add_subplot(gridspec[1, :3], sharex=self.damp_axes)
        plot_type = self.plot_type_combo.currentText() or 'tas'
        response.plot_vg_vf(fig=self.figure, damp_axes=self.damp_axes,
                            freq_axes=self.freq_axes, plot_type=plot_type,
                            show=False, close=False, clear=False)
        self.update_markers()

    def selected_rows(self) -> np.ndarray:
        """the get_flutter_eigenvectors rows of the selected table rows"""
        irows = sorted({self.table.item(index.row(), 0).data(Qt.UserRole)
                        for index in self.table.selectionModel().selectedRows()})
        return self.rows[irows, :]

    def update_markers(self) -> None:
        """circles the selected eigenvectors' points on the plot"""
        response = self.response
        if self.figure is None or response is None or self.damp_axes is None:
            return
        for marker in self._markers:
            marker.remove()
        self._markers = []
        rows = self.selected_rows()
        if len(rows):
            ix = getattr(response, PLOT_TYPES[self.plot_type_combo.currentText() or 'tas'])
            imodes = np.searchsorted(response.modes, rows[:, IMODE].astype('int32'))
            ipoints = rows[:, IPOINT].astype('int32') - 1
            x = response.results[imodes, ipoints, ix]
            kwargs = {'marker': 'o', 'markersize': 12, 'markerfacecolor': 'none',
                      'markeredgecolor': 'k', 'linestyle': 'None', 'zorder': 10}
            self._markers.extend(self.damp_axes.plot(x, rows[:, IDAMPING], **kwargs))
            self._markers.extend(self.freq_axes.plot(x, rows[:, IFREQ], **kwargs))
        self.canvas.draw_idle()

    # ------------------------------------------------------------------
    def on_show_flutter_mode(self) -> Optional[int]:
        """
        Loads the selected flutter mode shapes (one subcase per velocity)
        and shows the first one

        Returns
        -------
        icase : int or None
            the shown case
        """
        gui = self.gui
        response = self.response
        rows = self.selected_rows()
        if response is None or len(rows) == 0 or self.op2_model is None:
            gui.log_error('select a flutter eigenvector')
            return None
        subcase_id0 = self.subcase_out_spin.value()
        subcase_id = subcase_id0
        model_out = None
        for ivel in np.unique(rows[:, IVEL]):
            rowsi = rows[rows[:, IVEL] == ivel, :]
            model_out = make_flutter_modes(self.op2_model, response, rowsi, subcase_id,
                                           model_out=model_out)
            subcase_id += 1
        model_out.op2_filename = f'{os.path.basename(self.f06_edit.text())} flutter modes'
        load_flutter_modes_into_gui(gui, model_out)
        self.subcase_out_spin.setValue(subcase_id)
        gui.log_info(f'loaded flutter modes; subcases={subcase_id0}-{subcase_id - 1}')

        icase = find_flutter_mode_case(gui, subcase_id0, 0)
        if icase is not None:
            gui.cycle_results(icase)
        return icase


class VgVfPlugin(Module):
    """opens the V-g/V-f dialog (made on first use)"""
    formats = ('nastran', 'nastran3')

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[VgVfWindow] = None

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('vg_vf', 'V-g / V-f Flutter...', '', None,
             'Plot the f06 flutter response and show flutter mode shapes (OP2 modes @ f06 eigenvectors)',
             self.set_menu),
        ]
        return tools, {}

    def set_menu(self) -> Optional[VgVfWindow]:
        """shows the dialog for the loaded OP2"""
        if self.window is None:
            self.window = self.add_window(VgVfWindow(self.gui))
        if not self.window.update_results():
            return None
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window
