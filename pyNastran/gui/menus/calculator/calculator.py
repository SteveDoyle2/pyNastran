"""
defines:
 - CalculatorWindow

+-----------+-----------+------------------------------------+
| Results   | Functions | Variables                          |
| (tree)    | (list)    | +--------+-----------------------+ |
|           |           | | Name   | Expression            | |
| dbl-click | dbl-click | +--------+-----------------------+ |
| -> r12    | -> sqrt(  | Name ______  Expression __________ |
|           |           | [Save Variable] [New] [Delete]     |
|           |           |                                    |
|           |           | Expression:                        |
|           |           | +--------------------------------+ |
|           |           | | sqrt(r3**2 + r4**2)            | |
|           |           | +--------------------------------+ |
|           |           | Result Name ______  Constant at __ |
|           |           | status                             |
|           |           | [Preview] [Apply] [Close]          |
+-----------+-----------+------------------------------------+

Double clicking a result/function/variable inserts it into the last
active editor (the result expression or the variable expression).
Double clicking a result inserts an alias of it (e.g., oxx = r12) with the
active sidebar settings (derivation, transform, nodal combine, layers), so
expressions read like math (sqrt(oxx**2 + oyy**2)).  The same case can be
aliased with different settings (e.g., vm_max/vm_min).  Unused settings are
ignored (e.g., a derivation on a displacement).
"""
from __future__ import annotations
import warnings
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt, QEvent, QObject
from qtpy.QtWidgets import (
    QLabel, QPushButton, QLineEdit, QPlainTextEdit, QComboBox,
    QTreeWidget, QTreeWidgetItem, QTreeWidgetItemIterator, QListWidget, QListWidgetItem,
    QTableWidget, QTableWidgetItem, QAbstractItemView, QHeaderView,
    QGridLayout, QHBoxLayout, QVBoxLayout, QSplitter, QWidget)

from pyNastran.gui.utils.qt.pydialog import PyDialog
from pyNastran.gui.menus.calculator.calculator_utils import (
    FUNCTION_DOCS, CONSTANTS, MODEL_VARIABLES, RESULT_REGEX, settings_to_str)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.menus.calculator.calculator_object import CalculatorObject

ROLE_INSERT = Qt.UserRole
STATUS_OK = 'color: green;'
STATUS_ERROR = 'color: red;'


class CalculatorWindow(PyDialog):
    """
    The Calculator menu: makes new fringe results from expressions of
    existing results (r<icase>), model variables and user variables.
    """
    def __init__(self, data: dict[str, Any], calculator_obj: CalculatorObject,
                 win_parent=None):
        PyDialog.__init__(self, data, win_parent)
        self.calculator_obj = calculator_obj
        self.set_font_size(data['font_size'])
        self.setWindowTitle('Calculator')

        # where double-clicked items get inserted
        self._insert_target: QLineEdit | QPlainTextEdit = None
        # the variable being edited (None -> a new variable)
        self._edit_variable_name: Optional[str] = None
        # the settings of the alias being edited
        self._edit_settings: dict[str, Any] = {}

        self.create_widgets(data)
        self.create_layout()
        self.set_connections()
        self.update_results(data['form'])
        self.update_variables()
        self._set_edit_settings(None)
        self._insert_target = self.expression_edit

    #---------------------------------------------------------------------------
    def create_widgets(self, data: dict[str, Any]) -> None:
        """creates the menu objects"""
        self.results_label = QLabel('Results (r<icase>):')
        self.results_tree = QTreeWidget()
        self.results_tree.setHeaderLabels(['Result', 'Case', 'Alias'])
        self.results_tree.setToolTip('double click to insert the result '
                                     '(its alias if it has one; otherwise r<icase>)')
        self.alias_button = QPushButton('Alias Selected Result')
        self.alias_button.setToolTip(
            'name the selected result (e.g., oxx = r12), so expressions read\n'
            'like math: sqrt(oxx**2 + oyy**2); rename it in the variables editor')

        self.functions_label = QLabel('Functions && Variables:')
        self.functions_list = QListWidget()
        self.functions_list.setToolTip('double click to insert')
        self._fill_functions_list()

        # variables
        self.variables_label = QLabel('User Variables:')
        self.variables_table = QTableWidget(0, 2)
        self.variables_table.setHorizontalHeaderLabels(['Name', 'Definition'])
        self.variables_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.variables_table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.variables_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.variables_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self.variables_table.verticalHeader().setVisible(False)
        self.variables_table.setToolTip('select to edit; double click to insert the name')

        self.variable_name_label = QLabel('Name:')
        self.variable_name_edit = QLineEdit()
        self.variable_name_edit.setPlaceholderText('e.g., vm')
        self.variable_expression_label = QLabel('Expression:')
        self.variable_expression_edit = QLineEdit()
        self.variable_expression_edit.setPlaceholderText(
            'e.g., sqrt(oxx**2 + oyy**2), or r12 for a result alias')
        self.variable_expression_edit.setToolTip(
            'an expression, or r<icase> to alias a result with the settings below')
        self.settings_label = QLabel('Settings:')
        self.settings_value_label = QLabel('')
        self.settings_value_label.setWordWrap(True)
        self.settings_value_label.setToolTip(
            'the sidebar settings (derivation, transform, nodal combine, layers)\n'
            'an alias reads its result with; unused settings are ignored')
        self.use_active_settings_button = QPushButton('Use Active Settings')
        self.use_active_settings_button.setToolTip(
            "use the sidebar's active settings for this alias\n"
            '(show the result with the settings you want first)')
        self.save_variable_button = QPushButton('Save Variable')
        self.new_variable_button = QPushButton('New')
        self.delete_variable_button = QPushButton('Delete')
        self.delete_variable_button.setEnabled(False)

        # result expression
        self.expression_label = QLabel('Result Expression:')
        self.expression_edit = QPlainTextEdit()
        self.expression_edit.setPlainText(data['expression'])
        self.expression_edit.setPlaceholderText(
            'e.g., sqrt(oxx**2 + oyy**2)\n'
            'or several lines:\n'
            '  a = oxx ** 2\n'
            '  sqrt(a + oyy ** 2)')

        self.name_label = QLabel('Result Name:')
        self.name_edit = QLineEdit(data['name'])
        self.location_label = QLabel('Constant at:')
        self.location_pulldown = QComboBox()
        self.location_pulldown.addItems(['node', 'centroid'])
        self.location_pulldown.setToolTip(
            'the location of a result that only uses constants '
            '(otherwise, the location of the inputs is used)')

        self.status_label = QLabel('')
        self.status_label.setWordWrap(True)

        self.preview_button = QPushButton('Preview')
        self.apply_button = QPushButton('Apply')
        self.close_button = QPushButton('Close')

    def _fill_functions_list(self) -> None:
        """fills the functions/variables list"""
        def add_header(text: str) -> None:
            item = QListWidgetItem(text)
            font = item.font()
            font.setBold(True)
            item.setFont(font)
            item.setFlags(Qt.NoItemFlags)
            self.functions_list.addItem(item)

        def add_item(text: str, insert: str, tooltip: str) -> None:
            item = QListWidgetItem(text)
            item.setData(ROLE_INSERT, insert)
            item.setToolTip(tooltip)
            self.functions_list.addItem(item)

        add_header('Model Variables')
        for name, (location, doc) in MODEL_VARIABLES.items():
            add_item(f'  {name}', name, f'{doc} ({location})')
        add_header('Constants')
        for name in CONSTANTS:
            add_item(f'  {name}', name, f'{name} = {CONSTANTS[name]}')
        add_header('Functions')
        for name, (unused_func, doc) in FUNCTION_DOCS.items():
            add_item(f'  {name}()', f'{name}(', doc)

    def create_layout(self) -> None:
        """displays the menu objects"""
        vbox_results = QVBoxLayout()
        vbox_results.addWidget(self.results_label)
        vbox_results.addWidget(self.results_tree)
        vbox_results.addWidget(self.alias_button)

        vbox_functions = QVBoxLayout()
        vbox_functions.addWidget(self.functions_label)
        vbox_functions.addWidget(self.functions_list)

        grid_variable = QGridLayout()
        grid_variable.addWidget(self.variable_name_label, 0, 0)
        grid_variable.addWidget(self.variable_name_edit, 0, 1)
        grid_variable.addWidget(self.variable_expression_label, 1, 0)
        grid_variable.addWidget(self.variable_expression_edit, 1, 1)
        grid_variable.addWidget(self.settings_label, 2, 0)
        grid_variable.addWidget(self.settings_value_label, 2, 1)
        hbox_variable_buttons = QHBoxLayout()
        hbox_variable_buttons.addWidget(self.save_variable_button)
        hbox_variable_buttons.addWidget(self.new_variable_button)
        hbox_variable_buttons.addWidget(self.delete_variable_button)
        hbox_variable_buttons.addWidget(self.use_active_settings_button)

        grid_name = QGridLayout()
        grid_name.addWidget(self.name_label, 0, 0)
        grid_name.addWidget(self.name_edit, 0, 1)
        grid_name.addWidget(self.location_label, 0, 2)
        grid_name.addWidget(self.location_pulldown, 0, 3)

        hbox_buttons = QHBoxLayout()
        hbox_buttons.addWidget(self.preview_button)
        hbox_buttons.addWidget(self.apply_button)
        hbox_buttons.addStretch()
        hbox_buttons.addWidget(self.close_button)

        vbox_main = QVBoxLayout()
        vbox_main.addWidget(self.variables_label)
        vbox_main.addWidget(self.variables_table)
        vbox_main.addLayout(grid_variable)
        vbox_main.addLayout(hbox_variable_buttons)
        vbox_main.addWidget(self.expression_label)
        vbox_main.addWidget(self.expression_edit)
        vbox_main.addLayout(grid_name)
        vbox_main.addWidget(self.status_label)
        vbox_main.addLayout(hbox_buttons)

        splitter = QSplitter()
        for layout in (vbox_results, vbox_functions, vbox_main):
            widget = QWidget()
            widget.setLayout(layout)
            splitter.addWidget(widget)
        splitter.setStretchFactor(0, 2)
        splitter.setStretchFactor(1, 1)
        splitter.setStretchFactor(2, 3)

        hbox = QHBoxLayout()
        hbox.addWidget(splitter)
        self.setLayout(hbox)
        self.resize(1100, 500)

    def set_connections(self) -> None:
        """creates the actions for the menu"""
        self.results_tree.itemDoubleClicked.connect(self.on_result_double_clicked)
        self.alias_button.clicked.connect(self.on_alias_result)
        self.functions_list.itemDoubleClicked.connect(self.on_function_double_clicked)
        self.variables_table.itemSelectionChanged.connect(self.on_variable_selected)
        self.variables_table.cellDoubleClicked.connect(self.on_variable_double_clicked)
        self.save_variable_button.clicked.connect(self.on_save_variable)
        self.new_variable_button.clicked.connect(self.on_new_variable)
        self.delete_variable_button.clicked.connect(self.on_delete_variable)
        self.use_active_settings_button.clicked.connect(self.on_use_active_settings)
        self.preview_button.clicked.connect(self.on_preview)
        self.apply_button.clicked.connect(self.on_apply)
        self.close_button.clicked.connect(self.on_close)

        # track the last focused editor (for inserting)
        self.expression_edit.installEventFilter(self)
        self.variable_expression_edit.installEventFilter(self)

    def eventFilter(self, obj: QObject, event: QEvent) -> bool:
        """remembers the last focused editor"""
        if event.type() == QEvent.FocusIn and obj in (self.expression_edit,
                                                      self.variable_expression_edit):
            self._insert_target = obj
        return super().eventFilter(obj, event)

    #---------------------------------------------------------------------------
    def update_results(self, form: Optional[list]=None) -> None:
        """fills the results tree from the sidebar form"""
        if form is None:
            form = self.calculator_obj.gui.get_form()
        self.results_tree.clear()
        _add_form_items(self.results_tree.invisibleRootItem(), form)
        self.results_tree.expandToDepth(0)
        self.update_aliases()
        self.results_tree.resizeColumnToContents(0)

    def update_aliases(self) -> None:
        """fills the Alias column of the results tree"""
        case_aliases = self.calculator_obj.get_case_aliases()
        iterator = QTreeWidgetItemIterator(self.results_tree)
        while iterator.value():
            item = iterator.value()
            icase = item.data(0, ROLE_INSERT)
            if icase is not None:
                item.setText(2, ', '.join(case_aliases.get(icase, [])))
            iterator += 1

    def update_variables(self) -> None:
        """fills the variables table (aliases, then variables)"""
        rows = [(name, str(alias)) for name, alias in self.calculator_obj.aliases.items()]
        rows += list(self.calculator_obj.user_variables.items())
        self.variables_table.blockSignals(True)
        self.variables_table.setRowCount(len(rows))
        irow_selected = -1
        for irow, (name, definition) in enumerate(rows):
            self.variables_table.setItem(irow, 0, QTableWidgetItem(name))
            self.variables_table.setItem(irow, 1, QTableWidgetItem(definition))
            if name == self._edit_variable_name:
                irow_selected = irow
        self.variables_table.clearSelection()
        if irow_selected >= 0:
            self.variables_table.selectRow(irow_selected)
        self.variables_table.blockSignals(False)
        self.delete_variable_button.setEnabled(irow_selected >= 0)
        self.update_aliases()

    def insert_text(self, text: str) -> None:
        """inserts text into the last active editor"""
        target = self._insert_target
        if target is None:
            target = self.expression_edit
        if isinstance(target, QLineEdit):
            target.insert(text)
        else:
            target.insertPlainText(text)
        target.setFocus()

    def set_status(self, msg: str, is_error: bool=False) -> None:
        """shows a message below the expression"""
        self.status_label.setText(msg)
        self.status_label.setStyleSheet(STATUS_ERROR if is_error else STATUS_OK)

    #---------------------------------------------------------------------------
    def on_result_double_clicked(self, item: QTreeWidgetItem, unused_column: int) -> None:
        """
        inserts an alias of the result with the active sidebar settings
        (reusing an alias with the same case/settings)
        """
        icase = item.data(0, ROLE_INSERT)
        if icase is None:
            return
        try:
            alias = self.calculator_obj.add_alias(icase)
        except ValueError as error:
            self.set_status(str(error), is_error=True)
            return
        self.update_variables()
        self.insert_text(alias)
        self.set_status(f'{alias} = {self.calculator_obj.aliases[alias]}')

    def on_alias_result(self) -> bool:
        """
        Aliases the selected result with the active sidebar settings and a
        name from its label (e.g., 'Max Principal' -> max_principal), and
        loads it into the variable editor, so it can be renamed.
        """
        items = self.results_tree.selectedItems()
        icase = items[0].data(0, ROLE_INSERT) if items else None
        if icase is None:
            self.set_status('select a result to alias', is_error=True)
            return False
        try:
            alias = self.calculator_obj.add_alias(icase)
        except ValueError as error:
            self.set_status(str(error), is_error=True)
            return False
        self._edit_variable_name = alias
        self.update_variables()
        self.on_variable_selected()
        self.variable_name_edit.setFocus()
        self.variable_name_edit.selectAll()
        self.set_status(f'{alias} = {self.calculator_obj.aliases[alias]}; '
                        'rename it and click Update Variable')
        return True

    def on_function_double_clicked(self, item: QListWidgetItem) -> None:
        """inserts a function/variable"""
        text = item.data(ROLE_INSERT)
        if text:
            self.insert_text(text)

    def on_variable_double_clicked(self, irow: int, unused_column: int) -> None:
        """inserts the variable name into the result expression"""
        name = self.variables_table.item(irow, 0).text()
        self._insert_target = self.expression_edit
        self.insert_text(name)

    def on_variable_selected(self) -> None:
        """loads the selected variable/alias into the editor"""
        rows = self.variables_table.selectionModel().selectedRows()
        if not rows:
            return
        irow = rows[0].row()
        name = self.variables_table.item(irow, 0).text()
        alias = self.calculator_obj.aliases.get(name)
        self._edit_variable_name = name
        self.variable_name_edit.setText(name)
        if alias is None:
            self.variable_expression_edit.setText(self.calculator_obj.user_variables[name])
            self._set_edit_settings(None)
        else:
            self.variable_expression_edit.setText(f'r{alias.icase}')
            self._set_edit_settings(alias.settings)
        self.delete_variable_button.setEnabled(True)
        self.save_variable_button.setText('Update Variable')

    def _set_edit_settings(self, settings: Optional[dict[str, Any]]) -> None:
        """shows the settings of the edited alias (None -> not an alias)"""
        self._edit_settings = {} if settings is None else dict(settings)
        if settings is None:
            text = '(an alias is r<icase>; it uses the active settings)'
        else:
            text = settings_to_str(settings) or 'default'
        self.settings_value_label.setText(text)

    def on_use_active_settings(self) -> None:
        """uses the active sidebar settings for the edited alias"""
        name = self._edit_variable_name
        alias = self.calculator_obj.aliases.get(name)
        icase = alias.icase if alias is not None else None
        settings = self.calculator_obj.get_active_settings(icase)
        self._edit_settings = settings
        self.settings_value_label.setText(
            (settings_to_str(settings) or 'default') + ' (click Update Variable)')

    def on_new_variable(self) -> None:
        """clears the editor to create a new variable"""
        self._edit_variable_name = None
        self.variable_name_edit.clear()
        self.variable_expression_edit.clear()
        self._set_edit_settings(None)
        self.variables_table.clearSelection()
        self.delete_variable_button.setEnabled(False)
        self.save_variable_button.setText('Save Variable')
        self.variable_name_edit.setFocus()

    def on_save_variable(self) -> bool:
        """
        creates/updates a variable; a definition of r<icase> is a result
        alias (with the edited settings or, for a new one, the active ones)
        """
        calc = self.calculator_obj
        name = self.variable_name_edit.text().strip()
        expression = self.variable_expression_edit.text().strip()
        old_name = self._edit_variable_name
        was_alias = old_name in calc.aliases
        match = RESULT_REGEX.match(expression)
        # for undoing a variable <-> alias conversion that fails
        old_aliases = dict(calc.aliases)
        old_variables = dict(calc.user_variables)
        try:
            if match:
                icase = int(match.group(1))
                settings = self._edit_settings if was_alias else calc.get_active_settings(icase)
                if old_name is not None and not was_alias:
                    # variable -> alias
                    calc.delete_variable(old_name)
                    old_name = None
                calc.set_alias(name, icase, settings=settings, old_name=old_name)
            else:
                if was_alias:
                    # alias -> variable
                    calc.delete_variable(old_name)
                    old_name = None
                calc.set_variable(name, expression, old_name=old_name)
            value, location = calc.evaluate_variable(name)
        except ValueError as error:
            calc.aliases = old_aliases
            calc.user_variables = old_variables
            self.set_status(str(error), is_error=True)
            return False
        self._edit_variable_name = name
        self.update_variables()
        self.on_variable_selected()
        definition = calc.aliases[name] if name in calc.aliases else calc.user_variables[name]
        self.set_status(f'{name} = {definition}: {_describe(value, location)}')
        return True

    def on_delete_variable(self) -> bool:
        """deletes the selected variable"""
        name = self._edit_variable_name
        if name is None:
            return False
        try:
            self.calculator_obj.delete_variable(name)
        except ValueError as error:
            self.set_status(str(error), is_error=True)
            return False
        self.on_new_variable()
        self.update_variables()
        self.set_status(f'variable {name!r} deleted')
        return True

    def on_preview(self) -> bool:
        """evaluates the expression without adding a result"""
        expression = self.expression_edit.toPlainText()
        location = self.location_pulldown.currentText()
        try:
            scalar, location = self.calculator_obj.preview(expression, default_location=location)
        except ValueError as error:
            self.set_status(str(error), is_error=True)
            return False
        self.set_status(_describe(scalar, location))
        return True

    def on_apply(self) -> bool:
        """adds the result to the Calculator folder of the Results sidebar"""
        expression = self.expression_edit.toPlainText()
        name = self.name_edit.text()
        location = self.location_pulldown.currentText()
        try:
            icase = self.calculator_obj.calculate(expression, name, default_location=location)
        except ValueError as error:
            self.set_status(str(error), is_error=True)
            return False
        self.update_results()
        self.set_status(f'added {name.strip()!r} as r{icase}')
        return True

    def on_close(self) -> None:
        """closes the menu"""
        self.out_data['close'] = True
        self.close()

    on_cancel = on_close

    def closeEvent(self, event) -> None:
        """tells the object the menu is closed"""
        self.calculator_obj.on_calculator_window_closed()
        super().closeEvent(event)


def _add_form_items(parent: QTreeWidgetItem, form: list) -> None:
    """adds the sidebar form ((label, icase/None, children)) to a tree"""
    for item in form:
        label, icase, children = item[0], item[1], item[2]
        if icase is None:
            node = QTreeWidgetItem(parent, [str(label), '', ''])
            _add_form_items(node, children)
        else:
            node = QTreeWidgetItem(parent, [str(label), f'r{icase}', ''])
            node.setData(0, ROLE_INSERT, icase)
            node.setToolTip(0, f'double click to insert r{icase}')


def _describe(value: Any, location: Optional[str]) -> str:
    """summarizes a value for the status bar"""
    array = np.asarray(value)
    where = location if location is not None else 'constant'
    if array.ndim == 0:
        return f'{where}: {array[()]!r}'
    if array.dtype.kind in 'fiub' and array.size:
        with warnings.catch_warnings():
            # all-NaN -> RuntimeWarning; nanmin returns nan, which is fine
            warnings.simplefilter('ignore', RuntimeWarning)
            if array.ndim > 1:
                return (f'{where}: shape={array.shape} min={np.nanmin(array):g} '
                        f'max={np.nanmax(array):g}')
            return (f'{where}: n={array.size} min={np.nanmin(array):g} '
                    f'max={np.nanmax(array):g}')
    return f'{where}: shape={array.shape} dtype={array.dtype}'
