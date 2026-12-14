"""
Linear load case combination of static subcases (nastran and nastran3).

defines:
 - get_results_filename(gui)
 - read_static_subcases(op2_filename, log)
 - combine_into_gui(gui, model, factors, subcase_id, title)
 - LoadCombinationWindow

+------------------------------------------------+
| Results: C:/models/wing.op2                    |
| +--------------------------------------------+ |
| | Use | Subcase | Title            | Factor   | |
| | [x] |    1    | DEFAULT; 1G      |  1.5     | |
| | [x] |    2    | DEFAULT; GUST    |  1.0     | |
| | [ ] |    3    | DEFAULT; THERMAL |  0.0     | |
| +--------------------------------------------+ |
| New Subcase ID: [101]  Title: [1.5*S1 + 1*S2]  |
|                     [Combine] [Close]          |
+------------------------------------------------+

The combination is done on the OP2 tables by
``pyNastran.op2.tools.solution_combination.combine`` (sum of factor*table,
then the stress/strain invariants are recomputed), and the combined subcase
is loaded as another results set.  So von Mises, principal stresses, ... are
those of the combined load, not sums of the subcase values.

Notes
-----
- Only real, static subcases (analysis code 1) are offered.
- The OP2 is re-read (combine=True) the first time; the nastran format's
  results use the 7 part (isubcase, analysis_code, ...) keys, so the
  combined results are re-keyed for it.
"""
from __future__ import annotations
import os
from typing import Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QPushButton, QSpinBox, QTableWidget,
    QTableWidgetItem, QGridLayout, QHBoxLayout, QVBoxLayout, QHeaderView)

from pyNastran.op2.op2 import OP2
from pyNastran.op2.tools.solution_combination import combine
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.gui.main_window import MainWindow

#: tables that aren't results (combine() skips most of these too)
SKIP_TABLES = {'gpdt', 'bgpdt', 'eqexin', 'grid_point_weight', 'psds',
               'monitor1', 'monitor3', 'cstm', 'params', 'eigenvalues'}


def get_results_filename(gui: MainWindow) -> Optional[str]:
    """the loaded OP2 (the last results file, else an OP2 geometry file)"""
    for filename in (gui.out_filename, gui.infile_name):
        if isinstance(filename, str) and filename.lower().endswith('.op2'):
            return filename
    return None


def read_static_subcases(op2_filename: str,
                         log: SimpleLogger) -> tuple[OP2, dict[int, str]]:
    """
    Reads an OP2 and gets its real, static subcases

    Returns
    -------
    model : OP2
        read with combine=True (keys are subcase ids)
    subcases : dict[int, str]
        subcase id -> 'subtitle; label'
    """
    model = OP2(log=log, debug=None)
    model.read_op2(op2_filename, combine=True, build_dataframe=False)
    subcases = {}
    for table_name in model.get_table_types():
        if table_name in SKIP_TABLES or table_name.startswith('responses.'):
            continue
        res_dict = model.get_result(table_name)
        if not isinstance(res_dict, dict):
            continue
        for key, obj in res_dict.items():
            data = getattr(obj, 'data', None)
            if (isinstance(key, str) or not isinstance(data, np.ndarray) or
                    getattr(obj, 'analysis_code', None) != 1 or np.iscomplexobj(data)):
                continue
            subcase_id = int(key)
            if subcase_id not in subcases:
                words = [str(getattr(obj, name, '')).strip() for name in ('subtitle', 'label')]
                subcases[subcase_id] = '; '.join(word for word in words if word)
    return model, dict(sorted(subcases.items()))


def default_title(factors: dict[int, float]) -> str:
    """{1: 1.5, 2: 1.0} -> '1.5*S1 + 1*S2'"""
    return ' + '.join(f'{factor:g}*S{subcase_id}' for subcase_id, factor in factors.items())


def combine_into_gui(gui: MainWindow, model: OP2, factors: dict[int, float],
                     subcase_id: int, title: str='') -> OP2:
    """
    Combines static subcases and loads the combination into the GUI

    Parameters
    ----------
    model : OP2
        from ``read_static_subcases``
    factors : dict[int, float]
        subcase id -> factor; 0.0 factors are dropped
    subcase_id : int
        the combination's subcase id; must not be in the OP2
    title : str; default='' -> '1.5*S1 + 1*S2'
        the combination's subtitle/label

    Returns
    -------
    combined : OP2
        the combined subcase (what was loaded)
    """
    factors = {int(key): float(value) for key, value in factors.items() if value != 0.0}
    if not factors:
        raise ValueError('no subcases with a nonzero factor were selected')
    if subcase_id in model.isubcase_name_map:
        raise ValueError(f'subcase_id={subcase_id} is already in the OP2')
    if not title:
        title = default_title(factors)

    subcases = list(factors)
    mode = getattr(model, '_nastran_format', None) or 'nx'
    combined = combine(model, '', subcases,
                       [(subcase_id, title, np.array(list(factors.values())))],
                       gui.log, mode=mode, revision=None,
                       include_base_cases=False, write_op2=False, stop_on_failure=False)
    combined.op2_filename = f'{os.path.basename(str(model.op2_filename))} {title}'
    for table_name in combined.get_table_types():
        res_dict = combined.get_result(table_name)
        if isinstance(res_dict, dict) and subcase_id in res_dict:
            obj = res_dict[subcase_id]
            obj.label = title
            combined.isubcase_name_map[subcase_id] = [title, '', 1, title]

    if gui.format == 'nastran3':
        gui.load_actions.model_objs['main'].load_op2_results(combined)
    else:
        _to_tuple_keys(combined)
        gui.load_nastran_results(combined)
    gui.log_info(f'loaded combination subcase={subcase_id}: {title}')
    return combined


def _to_tuple_keys(model: OP2) -> None:
    """
    Re-keys the results like ``read_op2(combine=False)``:
    1 -> (1, analysis_code, sort_method, count=0, ogs=0, superelement_adaptivity_index, pval_step)
    """
    for table_name in model.get_table_types():
        res_dict = model.get_result(table_name)
        if not isinstance(res_dict, dict):
            continue
        for key in [key for key in res_dict if not isinstance(key, (tuple, str))]:
            obj = res_dict.pop(key)
            new_key = (int(key), obj.analysis_code, getattr(obj, 'sort_method', 1), 0, 0,
                       getattr(obj, 'superelement_adaptivity_index', ''),
                       getattr(obj, 'pval_step', ''))
            res_dict[new_key] = obj


class LoadCombinationWindow(QDialog):
    """the Load Combination dialog (non-modal)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Load Case Combination')
        self.model: Optional[OP2] = None
        self.subcases: dict[int, str] = {}
        self._key: tuple = ()

        self.file_label = QLabel('', self)
        self.table = QTableWidget(0, 4, self)
        self.table.setHorizontalHeaderLabels(['Use', 'Subcase', 'Title', 'Factor'])
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.subcase_spin = QSpinBox(self)
        self.subcase_spin.setRange(1, 99_999_999)
        self.title_edit = QLineEdit(self)
        self.title_edit.setPlaceholderText('default: 1.5*S1 + 1*S2')
        self.combine_button = QPushButton('Combine', self)
        self.close_button = QPushButton('Close', self)

        grid = QGridLayout()
        grid.addWidget(QLabel('New Subcase ID:', self), 0, 0)
        grid.addWidget(self.subcase_spin, 0, 1)
        grid.addWidget(QLabel('Title:', self), 1, 0)
        grid.addWidget(self.title_edit, 1, 1)
        buttons = QHBoxLayout()
        buttons.addStretch()
        buttons.addWidget(self.combine_button)
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addWidget(self.file_label)
        vbox.addWidget(self.table, stretch=1)
        vbox.addLayout(grid)
        vbox.addLayout(buttons)
        self.resize(520, 380)

        self.combine_button.clicked.connect(self.on_combine)
        self.close_button.clicked.connect(self.close)

    def update_results(self) -> bool:
        """re-reads the OP2 if it changed; returns False if there's no OP2"""
        gui = self.gui
        op2_filename = get_results_filename(gui)
        if op2_filename is None or not os.path.exists(op2_filename):
            gui.log_error('load an OP2 with static subcases first')
            return False
        key = (os.path.abspath(op2_filename), os.path.getmtime(op2_filename))
        if key != self._key:
            self.model, self.subcases = read_static_subcases(op2_filename, gui.log)
            self._key = key
            self._fill_table()
        self.file_label.setText(f'Results: {op2_filename}')
        return True

    def _fill_table(self) -> None:
        self.table.setRowCount(len(self.subcases))
        for irow, (subcase_id, title) in enumerate(self.subcases.items()):
            use = QTableWidgetItem()
            use.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled)
            use.setCheckState(Qt.Unchecked)
            subcase = QTableWidgetItem(str(subcase_id))
            subcase.setFlags(Qt.ItemIsEnabled)
            title_item = QTableWidgetItem(title)
            title_item.setFlags(Qt.ItemIsEnabled)
            self.table.setItem(irow, 0, use)
            self.table.setItem(irow, 1, subcase)
            self.table.setItem(irow, 2, title_item)
            self.table.setItem(irow, 3, QTableWidgetItem('1.0'))
        used = set(self.subcases) | set(self.model.isubcase_name_map)
        self.subcase_spin.setValue(max(used, default=0) + 1)

    def set_factors(self, factors: dict[int, float]) -> None:
        """checks the subcases and sets their factors (others are unchecked)"""
        for irow, subcase_id in enumerate(self.subcases):
            is_used = subcase_id in factors
            self.table.item(irow, 0).setCheckState(Qt.Checked if is_used else Qt.Unchecked)
            if is_used:
                self.table.item(irow, 3).setText(f'{factors[subcase_id]:g}')

    def get_factors(self) -> dict[int, float]:
        """the checked subcases -> factors; ValueError for a bad factor"""
        factors = {}
        for irow, subcase_id in enumerate(self.subcases):
            if self.table.item(irow, 0).checkState() != Qt.Checked:
                continue
            text = self.table.item(irow, 3).text()
            try:
                factors[subcase_id] = float(text)
            except ValueError:
                raise ValueError(f'subcase {subcase_id}: factor={text!r} is not a number')
        return factors

    def on_combine(self) -> bool:
        """combines the checked subcases; returns True if it worked"""
        gui = self.gui
        if not self.update_results():
            return False
        subcase_id = self.subcase_spin.value()
        try:
            factors = self.get_factors()
            combine_into_gui(gui, self.model, factors, subcase_id, self.title_edit.text().strip())
        except ValueError as error:
            gui.log_error(str(error))
            return False
        # the next combination gets a new id
        self.model.isubcase_name_map[subcase_id] = ['', '', 1, '']
        self.subcase_spin.setValue(subcase_id + 1)
        return True
