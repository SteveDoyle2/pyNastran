"""
Linear load case combination of static subcases (nastran and nastranv).

defines:
 - get_results_filenames(gui)
 - get_results_filename(gui)
 - get_file_labels(filenames)
 - read_static_subcases(op2_filename, log)
 - default_title(factors, nfiles)
 - expand_factors(factors, generated)
 - check_matching_results(models, factors)
 - combine_into_gui(gui, models, factors, subcase_id, title)
 - GeneratedCase
 - LoadCombinationWindow

+--------------------------------------------------------------------+
| Results: wing.op2, wing_revb.op2                                   |
| +----------------------------------------------------------------+ |
| | Use | File / Equation      | Subcase | Title         | Factor  | |
| | [x] | wing.op2             |    1    | DEFAULT; 1G   |  1.5    | |
| | [ ] | wing.op2             |    2    | DEFAULT; GUST |  1.0    | |
| | [x] | wing_revb.op2        |    1    | DEFAULT; 1G   | -1.0    | |
| | [ ] | Generated 3 = 2*S1   |    3    | 2*S1          |  1.0    | |
| +----------------------------------------------------------------+ |
| New Subcase ID: [4]                                                |
| Title: [1.5*wing:S1 + -1*wing_revb:S1]                             |
|                                               [Combine] [Close]    |
+--------------------------------------------------------------------+

The rows are every real, static subcase of every loaded OP2 (the geometry
OP2 and each results file), so two files can both have a subcase 1; a row
is keyed by (file label, subcase id).  Each combination is added as a
``Generated <id>`` row, so it can be used in later combinations.

The combination is done on the OP2 tables by
``pyNastran.op2.tools.solution_combination.multi_combine`` (sum of
factor*table, then the stress/strain invariants are recomputed), and the
combined subcase is loaded as another results set.  So von Mises, principal
stresses, ... are those of the combined load, not sums of the subcase values.

Notes
-----
- Only real, static subcases (analysis code 1) are offered.
- A generated case is stored as its factors on the file subcases (it's
  linear), so combining a generated case re-sums the file subcases; von
  Mises of a combination of combinations is still exact.
- The OP2s are the same model, so their results tables match row for row.
  Mismatched results (a table with different nodes/elements) are an error
  that says which table/files differ; nothing is loaded (never NaN filled).
- Each OP2 is re-read (combine=True) the first time and when it changes on
  disk; the nastran format's results use the 7 part (isubcase,
  analysis_code, ...) keys, so the combined results are re-keyed for it.
"""
from __future__ import annotations
import os
import re
from dataclasses import dataclass
from typing import Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QPushButton, QSpinBox, QTableWidget,
    QTableWidgetItem, QGridLayout, QHBoxLayout, QVBoxLayout, QHeaderView)

from pyNastran.op2.op2 import OP2
from pyNastran.op2.tools.solution_combination import multi_combine
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.gui.main_window import MainWindow

#: tables that aren't results (combine() skips most of these too)
SKIP_TABLES = {'gpdt', 'bgpdt', 'eqexin', 'grid_point_weight', 'psds',
               'monitor1', 'monitor3', 'cstm', 'params', 'eigenvalues'}
#: the source (File / Equation) of a combination is 'Generated <subcase_id>'
GENERATED = 'Generated'
#: (file label or 'Generated <id>', subcase id)
RowKey = tuple[str, int]

USE, SOURCE, SUBCASE, TITLE, FACTOR = range(5)
HEADERS = ['Use', 'File / Equation', 'Subcase', 'Title', 'Factor']


@dataclass
class GeneratedCase:
    """a combination made by the dialog"""
    #: the subtitle/label of the combined subcase
    title: str
    #: the factors the user picked (may reference other generated cases)
    equation: str
    #: (file label, subcase id) -> factor; generated cases expanded
    factors: dict[RowKey, float]


def get_results_filenames(gui: MainWindow) -> list[str]:
    """the loaded OP2s: an OP2 geometry file, then the results files (load order)"""
    filenames = []
    abs_filenames = set()
    for filename in [gui.infile_name, *gui.results_filenames, gui.out_filename]:
        if not (isinstance(filename, str) and filename.lower().endswith('.op2')):
            continue
        abs_filename = os.path.normcase(os.path.abspath(filename))
        if abs_filename not in abs_filenames:
            abs_filenames.add(abs_filename)
            filenames.append(filename)
    return filenames


def get_results_filename(gui: MainWindow) -> Optional[str]:
    """the latest loaded OP2 (the last results file, else an OP2 geometry file)"""
    filenames = get_results_filenames(gui)
    return filenames[-1] if filenames else None


def get_file_labels(filenames: list[str]) -> dict[str, str]:
    """
    label -> filename; the label is the base name, with ' (2)', ' (3)', ...
    for files in different folders with the same name
    """
    labels = {}
    for filename in filenames:
        label = os.path.basename(filename)
        i = 2
        while label in labels:
            label = f'{os.path.basename(filename)} ({i})'
            i += 1
        labels[label] = filename
    return labels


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


def _short_name(key: RowKey, nfiles: int) -> str:
    """('Generated 4', 4) -> 'G4'; ('wing.op2', 1) -> 'S1' (1 file) or 'wing:S1'"""
    source, subcase_id = key
    if source.startswith(f'{GENERATED} '):
        return f'G{subcase_id}'
    if nfiles <= 1:
        return f'S{subcase_id}'
    # 'wing.op2 (2)' -> 'wing (2)'
    stem = re.sub(r'\.op2\b', '', source, flags=re.IGNORECASE)
    return f'{stem}:S{subcase_id}'


def default_title(factors: dict[RowKey, float], nfiles: int=1) -> str:
    """
    {('a.op2', 1): 1.5, ('a.op2', 2): 1.0} -> '1.5*S1 + 1*S2' (1 file)
    {('a.op2', 1): 1.5, ('b.op2', 1): 1.0} -> '1.5*a:S1 + 1*b:S1'
    {('Generated 4', 4): 2.0} -> '2*G4'
    """
    return ' + '.join(f'{factor:g}*{_short_name(key, nfiles)}'
                      for key, factor in factors.items())


def expand_factors(factors: dict[RowKey, float],
                   generated: dict[int, GeneratedCase]) -> dict[RowKey, float]:
    """
    Replaces the generated cases by their file subcases (they're linear)

    {('Generated 4', 4): 2.0, ('a.op2', 1): 1.0} with G4 = 1.5*S1 + 1*S2
    -> {('a.op2', 1): 4.0, ('a.op2', 2): 2.0}; 0.0 factors are dropped
    """
    expanded: dict[RowKey, float] = {}
    for key, factor in factors.items():
        source, subcase_id = key
        if source.startswith(f'{GENERATED} '):
            items = [(keyi, factor * factori)
                     for keyi, factori in generated[subcase_id].factors.items()]
        else:
            items = [(key, factor)]
        for keyi, factori in items:
            expanded[keyi] = expanded.get(keyi, 0.0) + factori
    return {key: factor for key, factor in expanded.items() if factor != 0.0}


#: the row ids of a result table (the first one it has)
ROW_ID_NAMES = ('node_gridtype', 'element_node', 'element_layer', 'element')


def check_matching_results(models: dict[str, OP2], factors: dict[RowKey, float]) -> None:
    """
    Checks that the results of the selected subcases can be summed row for row

    Raises
    ------
    ValueError
        a table's nodes/elements (or shape) differ between the subcases; e.g.,
        "mismatched results: displacements of b.op2 subcase 1 (120 rows) doesn't
        match a.op2 subcase 1 (121 rows)"

    Notes
    -----
    Tables with ``linear_combination_from_tables`` (grid point forces, strain
    energy) align their own rows, so they aren't checked.
    """
    keys = list(factors)
    source0, subcase0 = keys[0]
    model0 = models[source0]
    for table_name in model0.get_table_types():
        if table_name in SKIP_TABLES or table_name.startswith('responses.'):
            continue
        res_dict0 = model0.get_result(table_name)
        if not isinstance(res_dict0, dict) or subcase0 not in res_dict0:
            continue
        obj0 = res_dict0[subcase0]
        data0 = getattr(obj0, 'data', None)
        if not isinstance(data0, np.ndarray) or hasattr(obj0, 'linear_combination_from_tables'):
            continue
        ids0 = next((getattr(obj0, name) for name in ROW_ID_NAMES
                     if isinstance(getattr(obj0, name, None), np.ndarray)), None)
        name0 = f'{source0} subcase {subcase0}'
        for source, subcase in keys[1:]:
            name = f'{source} subcase {subcase}'
            res_dict = models[source].get_result(table_name)
            if not isinstance(res_dict, dict) or subcase not in res_dict:
                raise ValueError(f'mismatched results: {table_name} is in {name0}, but not {name}')
            obj = res_dict[subcase]
            data = obj.data
            ids = None if ids0 is None else next(
                (getattr(obj, name_id) for name_id in ROW_ID_NAMES
                 if isinstance(getattr(obj, name_id, None), np.ndarray)), None)
            if data.shape != data0.shape:
                raise ValueError(
                    f'mismatched results: {table_name} of {name} has shape={data.shape}; '
                    f'{name0} has shape={data0.shape}')
            if ids0 is not None and (ids is None or not np.array_equal(ids, ids0)):
                raise ValueError(
                    f'mismatched results: {table_name} of {name} has different '
                    f'nodes/elements than {name0}')


def combine_into_gui(gui: MainWindow, models: dict[str, OP2],
                     factors: dict[RowKey, float],
                     subcase_id: int, title: str='') -> OP2:
    """
    Combines static subcases (of one or more OP2s) and loads the
    combination into the GUI

    Parameters
    ----------
    models : dict[str, OP2]
        file label -> model from ``read_static_subcases``
    factors : dict[(str, int), float]
        (file label, subcase id) -> factor; 0.0 factors are dropped; use
        ``expand_factors`` for generated cases
    subcase_id : int
        the combination's subcase id; must not be in any of the OP2s
    title : str; default='' -> '1.5*S1 + 1*S2'
        the combination's subtitle/label

    Returns
    -------
    combined : OP2
        the combined subcase (what was loaded)
    """
    factors = {(str(source), int(isubcase)): float(value)
               for (source, isubcase), value in factors.items() if value != 0.0}
    if not factors:
        raise ValueError('no subcases with a nonzero factor were selected')
    for source, _isubcase in factors:
        if source not in models:
            raise ValueError(f'{source!r} is not a loaded OP2; expected one of {list(models)}')
    for label, model in models.items():
        if subcase_id in model.isubcase_name_map:
            raise ValueError(f'subcase_id={subcase_id} is already in {label}')
    if not title:
        title = default_title(factors, nfiles=len(models))
    check_matching_results(models, factors)

    # multi_combine takes the result tables from the first model
    subcases_factors: dict[str, tuple[list[int], list[float]]] = {}
    for (source, isubcase), factor in factors.items():
        subcases, factors_list = subcases_factors.setdefault(source, ([], []))
        subcases.append(isubcase)
        factors_list.append(factor)
    models_used = {source: models[source] for source in subcases_factors}
    model0 = next(iter(models_used.values()))
    mode = getattr(model0, '_nastran_format', None) or 'nx'
    combination = (subcase_id, title,
                   [(source, subcases, factors_list)
                    for source, (subcases, factors_list) in subcases_factors.items()])
    combined, unused_icombination = multi_combine(
        models_used, '', [combination], gui.log, mode=mode, revision='',
        write_op2=False, stop_on_failure=False)
    combined.set_revision_from_model(model0)
    combined.op2_filename = f'{GENERATED} {subcase_id}: {title}'
    for table_name in combined.get_table_types():
        res_dict = combined.get_result(table_name)
        if isinstance(res_dict, dict) and subcase_id in res_dict:
            obj = res_dict[subcase_id]
            obj.label = title
            combined.isubcase_name_map[subcase_id] = [title, '', 1, title]

    model_obj = getattr(getattr(gui, 'load_actions', None), 'model_objs', {}).get('main')
    if gui.format == 'nastranv':
        model_obj.load_op2_results(combined)
    else:
        _to_tuple_keys(combined)
        if model_obj is not None and hasattr(model_obj, 'load_nastran_results'):
            model_obj.load_nastran_results(combined)
        else:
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
        #: file label -> OP2 (read with combine=True)
        self.models: dict[str, OP2] = {}
        #: file label -> (filename, mtime) when it was read
        self._file_keys: dict[str, tuple[str, float]] = {}
        #: the rows: (file label or 'Generated <id>', subcase id) -> title
        self.subcases: dict[RowKey, str] = {}
        #: subcase id -> combination made by this dialog
        self.generated: dict[int, GeneratedCase] = {}

        self.file_label = QLabel('', self)
        self.file_label.setWordWrap(True)
        self.table = QTableWidget(0, len(HEADERS), self)
        self.table.setHorizontalHeaderLabels(HEADERS)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(SOURCE, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(TITLE, QHeaderView.Stretch)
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
        self.resize(720, 380)

        self.combine_button.clicked.connect(self.on_combine)
        self.close_button.clicked.connect(self.close)

    def update_results(self) -> bool:
        """re-reads the OP2s that are new/changed; returns False if there's no OP2"""
        gui = self.gui
        labels = {label: filename
                  for label, filename in get_file_labels(get_results_filenames(gui)).items()
                  if os.path.exists(filename)}
        if not labels:
            gui.log_error('load an OP2 with static subcases first')
            return False

        is_changed = list(labels) != list(self.models)
        models: dict[str, OP2] = {}
        file_subcases: dict[str, dict[int, str]] = {}
        for label, filename in labels.items():
            key = (os.path.abspath(filename), os.path.getmtime(filename))
            if label in self.models and self._file_keys.get(label) == key:
                models[label] = self.models[label]
                file_subcases[label] = {isubcase: title for (source, isubcase), title
                                        in self.subcases.items() if source == label}
                continue
            models[label], file_subcases[label] = read_static_subcases(filename, gui.log)
            self._file_keys[label] = key
            is_changed = True
        self.models = models

        # a generated case of a file that's not loaded anymore can't be made
        for subcase_id, case in list(self.generated.items()):
            if any(source not in models for source, _isubcase in case.factors):
                del self.generated[subcase_id]
                is_changed = True

        if is_changed:
            subcases = {(label, isubcase): title
                        for label, subcasesi in file_subcases.items()
                        for isubcase, title in subcasesi.items()}
            for subcase_id, case in self.generated.items():
                subcases[(f'{GENERATED} {subcase_id}', subcase_id)] = case.title
            self._fill_table(subcases)
        self.file_label.setText('Results: ' + ', '.join(labels.values()))
        return True

    def _used_subcase_ids(self) -> set[int]:
        """the subcase ids in the files and the generated ones"""
        used = set(self.generated)
        for model in self.models.values():
            used.update(key for key in model.isubcase_name_map if isinstance(key, int))
        used.update(isubcase for _source, isubcase in self.subcases)
        return used

    def _fill_table(self, subcases: dict[RowKey, str]) -> None:
        """fills the table; the checked rows/factors that are still there are kept"""
        old_checks = self._get_table_state()
        self.subcases = subcases
        self.table.setRowCount(len(subcases))
        for irow, ((source, subcase_id), title) in enumerate(subcases.items()):
            is_used, factor = old_checks.get((source, subcase_id), (False, '1.0'))
            use = QTableWidgetItem()
            use.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled)
            use.setCheckState(Qt.Checked if is_used else Qt.Unchecked)
            if source.startswith(f'{GENERATED} '):
                case = self.generated[subcase_id]
                source_text = f'{source} = {case.equation}'
                tooltip = default_title(case.factors, nfiles=len(self.models))
            else:
                source_text = source
                tooltip = str(self._file_keys[source][0])
            source_item = QTableWidgetItem(source_text)
            source_item.setFlags(Qt.ItemIsEnabled)
            source_item.setToolTip(tooltip)
            subcase = QTableWidgetItem(str(subcase_id))
            subcase.setFlags(Qt.ItemIsEnabled)
            title_item = QTableWidgetItem(title)
            title_item.setFlags(Qt.ItemIsEnabled)
            self.table.setItem(irow, USE, use)
            self.table.setItem(irow, SOURCE, source_item)
            self.table.setItem(irow, SUBCASE, subcase)
            self.table.setItem(irow, TITLE, title_item)
            self.table.setItem(irow, FACTOR, QTableWidgetItem(factor))
        self.subcase_spin.setValue(max(self._used_subcase_ids(), default=0) + 1)

    def _get_table_state(self) -> dict[RowKey, tuple[bool, str]]:
        """row key -> (is checked, factor text)"""
        state = {}
        for irow, key in enumerate(self.subcases):
            use = self.table.item(irow, USE)
            factor = self.table.item(irow, FACTOR)
            if use is not None and factor is not None:
                state[key] = (use.checkState() == Qt.Checked, factor.text())
        return state

    def set_factors(self, factors: dict[RowKey, float]) -> None:
        """checks the rows and sets their factors (others are unchecked)"""
        for irow, key in enumerate(self.subcases):
            is_used = key in factors
            self.table.item(irow, USE).setCheckState(Qt.Checked if is_used else Qt.Unchecked)
            if is_used:
                self.table.item(irow, FACTOR).setText(f'{factors[key]:g}')

    def get_factors(self) -> dict[RowKey, float]:
        """the checked rows -> factors; ValueError for a bad factor"""
        factors = {}
        for irow, key in enumerate(self.subcases):
            if self.table.item(irow, USE).checkState() != Qt.Checked:
                continue
            text = self.table.item(irow, FACTOR).text()
            try:
                factors[key] = float(text)
            except ValueError:
                source, subcase_id = key
                raise ValueError(f'{source} subcase {subcase_id}: factor={text!r} is not a number')
        return factors

    def on_combine(self) -> bool:
        """combines the checked rows; returns True if it worked"""
        gui = self.gui
        if not self.update_results():
            return False
        subcase_id = self.subcase_spin.value()
        nfiles = len(self.models)
        try:
            factors = self.get_factors()
            factors = {key: factor for key, factor in factors.items() if factor != 0.0}
            if subcase_id in self.generated:
                raise ValueError(f'subcase_id={subcase_id} is already {GENERATED} {subcase_id}')
            file_factors = expand_factors(factors, self.generated)
            title = self.title_edit.text().strip() or default_title(factors, nfiles)
            combine_into_gui(gui, self.models, file_factors, subcase_id, title)
        except (ValueError, RuntimeError, AssertionError) as error:
            # bad user input or mismatched results (check_matching_results;
            # AssertionError is multi_combine's backstop); nothing is loaded
            gui.log_error(str(error))
            return False

        self.generated[subcase_id] = GeneratedCase(
            title=title, equation=default_title(factors, nfiles), factors=file_factors)
        subcases = dict(self.subcases)
        subcases[(f'{GENERATED} {subcase_id}', subcase_id)] = title
        self._fill_table(subcases)
        return True
