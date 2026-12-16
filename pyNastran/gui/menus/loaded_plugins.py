"""
Tools > Loaded Plugins...: a table of the GUI's plugins (on/off checkbox,
name, path) above their details as read-only, copyable text

For each plugin (``MainWindow.modules``): its class, where it came from
(pyNastran, a package's entry point, or a user tool), the formats it's shown
for, its Tools menu entries, its script methods (with arguments), and
whether it's persistent (or edits the menus); then the plugins that didn't
load and why, and the turned-off plugins.
"""
from __future__ import annotations
import importlib.util
import inspect
import os
from typing import Any, Callable, NamedTuple, TYPE_CHECKING

from qtpy.QtCore import Qt
from qtpy.QtGui import QBrush, QColor, QFontDatabase, QTextCursor
from qtpy.QtWidgets import (
    QAbstractItemView, QApplication, QDialog, QHBoxLayout, QHeaderView, QLabel,
    QPlainTextEdit, QPushButton, QSplitter, QTableWidget, QTableWidgetItem, QVBoxLayout)

from pyNastran.gui.plugins.module import Module

if TYPE_CHECKING:  # pragma: no cover
    from qtpy.QtWidgets import QWidget
    from pyNastran.gui.main_window import MainWindow

LABEL_WIDTH = 16
# the columns of the plugin table
ENABLED_COLUMN, NAME_COLUMN, PATH_COLUMN = 0, 1, 2
FAILED_COLOR = QColor(200, 0, 0)
OFF_COLOR = QColor(128, 128, 128)


class PluginRow(NamedTuple):
    """one row of the plugin table"""
    name: str
    path: str
    enabled: bool
    # 'loaded', 'off', or 'failed'
    status: str
    # 'pyNastran', 'package', or 'user tool'
    source: str
    # why it didn't load ('' if it did)
    reason: str
# longer script method signatures get one argument per line
MAX_SIGNATURE = 90


def _signature_lines(name: str, func: Callable[..., Any]) -> list[str]:
    """
    'load_f06(f06_filename: str = '') -> dict' without self; one argument
    per line when it's longer than ``MAX_SIGNATURE``

    Notes
    -----
    ``eval_str=True`` turns string hints (a module with ``from __future__
    import annotations``) back into types, so 'str' shows as str; a
    TYPE_CHECKING-only name can't be evaluated, so those keep the strings.
    """
    try:
        try:
            signature = inspect.signature(func, eval_str=True)
        except NameError:
            signature = inspect.signature(func)
    except (TypeError, ValueError):
        return [f'{name}(...)']
    params = list(signature.parameters.values())
    if params and params[0].name == 'self':
        params = params[1:]
    signature = signature.replace(parameters=params)
    # typing.Any -> Any (hints evaluated from strings print with the module)
    text = f'{name}{signature}'.replace('typing.', '')
    if len(text) <= MAX_SIGNATURE or not params:
        return [text]
    returns = str(signature).rsplit(')', 1)[1].replace('typing.', '')  # ' -> dict[str, Any]'
    lines = [f'{name}(']
    lines.extend(f'    {param},'.replace('typing.', '') for param in params)
    lines.append(f'){returns}')
    return lines


def _first_line(doc: str | None) -> str:
    """the first paragraph of a docstring on one line ('' if none)"""
    doc = inspect.cleandoc(doc or '')
    paragraph = doc.split('\n\n', 1)[0]
    return ' '.join(line.strip() for line in paragraph.splitlines())


def _script_method_lines(module: Any) -> list[str]:
    """per script method: its signature, then its first docstring line (indented)"""
    get_script_methods = getattr(type(module), 'get_script_methods', None)
    if get_script_methods is None:
        return []
    try:
        methods = get_script_methods()
    except AttributeError as error:
        # a bad script_methods entry; show it instead of failing the list
        return [f'error: {error}']
    lines = []
    for name, func in methods.items():
        lines.extend(_signature_lines(name, func))
        doc = _first_line(func.__doc__)
        if doc:
            lines.append(f'    {doc}')
    return lines


def _tool_lines(gui: MainWindow, name: str) -> list[str]:
    """one line per menu entry: text (action name) [menu if not Tools] [hidden note]"""
    lines = []
    has_model = getattr(gui, 'format', None) is not None
    formats_map = getattr(gui, 'tools_menu_formats', {})
    locations = getattr(gui, 'tools_menu_locations', {})
    for action_name in getattr(gui, 'tools_menu_groups', {}).get(name, []):
        action = gui.actions.get(action_name)
        text = action.text().replace('&', '') if action is not None else action_name
        line = f'{text} ({action_name})'
        menu = locations.get(action_name, 'tools')
        if menu == 'toolbar':
            line += '  [toolbar]'
        elif menu != 'tools':
            line += f'  [{menu} menu]'
        formats = formats_map.get(action_name, ())
        if has_model and formats and not gui.is_tool_available(action_name):
            line += f'  [hidden for {gui.format}; shown for {", ".join(formats)}]'
        lines.append(line)
    return lines


def _edits_menus(module: Any) -> bool:
    """does the plugin override ``Module.edit_menus``?"""
    edit_menus = getattr(type(module), 'edit_menus', None)
    return edit_menus is not None and edit_menus is not Module.edit_menus


def _field(label: str, values: list[str] | str) -> list[str]:
    """'  label:  value' with extra values aligned below"""
    if isinstance(values, str):
        values = [values]
    if not values:
        values = ['(none)']
    prefix = f'  {label + ":":<{LABEL_WIDTH}}'
    lines = [prefix + values[0]]
    lines.extend(' ' * len(prefix) + value for value in values[1:])
    return lines


def _entry_point_path(value: str) -> str:
    """
    the file of an entry point's module ('my_package.my_module:MyPlugin' ->
    .../my_package/my_module.py), without importing the module itself;
    ``value`` if it can't be found
    """
    module_name = value.split(':', 1)[0].strip()
    try:
        spec = importlib.util.find_spec(module_name)
    except Exception:
        # find_spec imports the parent packages; a broken/missing package
        # must not stop the plugin list
        return value
    if spec is None or not spec.origin or not os.path.exists(spec.origin):
        return value
    return os.path.abspath(spec.origin)


def get_plugin_path(gui: MainWindow, name: str, source: str, origin: str) -> str:
    """
    Gets the file a plugin is defined in

    Parameters
    ----------
    gui : MainWindow
        uses ``modules``
    name : str
        the plugin
    source : str
        'pyNastran', 'package' (entry point), or 'user tool'
    origin : str
        the file / entry point value / user tool path

    Returns
    -------
    path : str
        a loaded plugin: its class's source file; an entry point: its
        module's file; otherwise ``origin``
    """
    module = getattr(gui, 'modules', {}).get(name)
    if module is not None:
        try:
            filename = inspect.getsourcefile(type(module))
        except TypeError:
            # a built-in/C class has no source file
            filename = None
        if filename:
            return os.path.abspath(filename)
    if source == 'package':
        return _entry_point_path(origin)
    return origin


def get_plugin_rows(gui: MainWindow) -> list[PluginRow]:
    """
    Gets the plugin table: the loaded plugins, the ones that failed to load,
    then the turned-off ones

    Parameters
    ----------
    gui : MainWindow
        uses ``modules``, ``plugin_sources``, ``plugin_load_errors``, and
        ``disabled_plugin_sources`` (missing ones are skipped, so a test stub works)

    Returns
    -------
    rows : list[PluginRow]
        enabled is False for the turned-off plugins only (a failed plugin is
        still turned on)
    """
    modules: dict[str, Any] = getattr(gui, 'modules', {})
    sources: dict[str, tuple[str, str]] = getattr(gui, 'plugin_sources', {})
    errors: list[tuple[str, str, str, str]] = getattr(gui, 'plugin_load_errors', [])
    disabled: dict[str, tuple[str, str]] = getattr(gui, 'disabled_plugin_sources', {})
    rows = []
    for name in modules:
        source, origin = sources.get(name, ('unknown', ''))
        rows.append(PluginRow(name, get_plugin_path(gui, name, source, origin),
                              True, 'loaded', source, ''))
    for name, source, origin, reason in errors:
        rows.append(PluginRow(name, get_plugin_path(gui, name, source, origin),
                              True, 'failed', source, reason))
    for name, (source, origin) in disabled.items():
        rows.append(PluginRow(name, get_plugin_path(gui, name, source, origin),
                              False, 'off', source, ''))
    return rows


def get_loaded_plugins_text(gui: MainWindow) -> str:
    """
    Describes the GUI's plugins as plain text

    Parameters
    ----------
    gui : MainWindow
        uses ``modules``, ``plugin_sources``, ``plugin_load_errors``,
        ``tools_menu_groups``, and ``actions`` (missing ones are skipped,
        so a test stub works)

    Returns
    -------
    text : str
        a header (counts, loaded format), one block per loaded plugin
        (class, source, formats, tools, script methods, persistent,
        description), then the plugins that didn't load, then the
        turned-off plugins

    Notes
    -----
    A Tools menu entry is marked hidden when a model is loaded and the
    entry isn't shown for its format (e.g., a nastran3 tool on a nastran
    model).
    """
    modules: dict[str, Any] = getattr(gui, 'modules', {})
    sources: dict[str, tuple[str, str]] = getattr(gui, 'plugin_sources', {})
    errors: list[tuple[str, str, str, str]] = getattr(gui, 'plugin_load_errors', [])
    disabled: dict[str, tuple[str, str]] = getattr(gui, 'disabled_plugin_sources', {})
    fmt = getattr(gui, 'format', None)

    lines = [f'Loaded plugins: {len(modules)}'
             f'  (loaded format: {fmt if fmt is not None else "none"})']
    if errors:
        lines.append(f'Not loaded: {len(errors)}')
    if disabled:
        lines.append(f'Turned off: {len(disabled)}')
    for name, module in modules.items():
        cls = type(module)
        source, origin = sources.get(name, ('unknown', ''))
        formats = list(getattr(module, 'formats', ()))
        lines.append('')
        lines.append(name)
        lines.extend(_field('class', f'{cls.__name__} ({cls.__module__})'))
        lines.extend(_field('source', f'{source}  {origin}'.rstrip()))
        lines.extend(_field('formats', ', '.join(formats) if formats else 'all'))
        lines.extend(_field('tools', _tool_lines(gui, name)))
        lines.extend(_field('script methods', _script_method_lines(module)))
        lines.extend(_field('persistent', 'yes' if getattr(module, 'persistent', False) else 'no'))
        if _edits_menus(module):
            lines.extend(_field('edits menus', 'yes (edit_menus)'))
        description = _first_line(cls.__doc__)
        if description:
            lines.extend(_field('description', description))
    if errors:
        lines.append('')
        lines.append('Not loaded')
        for name, source, origin, reason in errors:
            lines.append(f'  {name}  [{source}]  {origin}')
            lines.append(f'      {reason}')
    if disabled:
        lines.append('')
        lines.append('Turned off')
        for name, (source, origin) in disabled.items():
            lines.append(f'  {name}  [{source}]  {origin}')
    return '\n'.join(lines) + '\n'


class LoadedPluginsWindow(QDialog):
    """
    Tools > Loaded Plugins...: a table of the plugins (on/off checkbox,
    name, path) above their details

    Checking/unchecking a plugin loads/unloads it now and on the next start
    (``gui.set_plugin_enabled``).  Clicking a row scrolls the details to
    that plugin.  The details can't be edited, but can be selected (mouse
    or keyboard, Ctrl+A / Ctrl+C) or copied all at once.
    """
    def __init__(self, gui: MainWindow, font_size: int=8, win_parent: QWidget | None=None):
        super().__init__(win_parent)
        self.gui = gui
        self.rows: list[PluginRow] = []
        self.setWindowTitle('Loaded Plugins')

        self.table = QTableWidget(0, 3, self)
        self.table.setHorizontalHeaderLabels(['On', 'Name', 'Path'])
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(ENABLED_COLUMN, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(NAME_COLUMN, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(PATH_COLUMN, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)

        self.text_edit = QPlainTextEdit(self)
        self.text_edit.setReadOnly(True)
        self.text_edit.setTextInteractionFlags(
            Qt.TextSelectableByMouse | Qt.TextSelectableByKeyboard)
        self.text_edit.setLineWrapMode(QPlainTextEdit.NoWrap)
        self.copy_button = QPushButton('Copy', self)
        self.close_button = QPushButton('Close', self)
        self.copied_label = QLabel('', self)

        splitter = QSplitter(Qt.Vertical, self)
        splitter.addWidget(self.table)
        splitter.addWidget(self.text_edit)
        splitter.setSizes([300, 300])
        buttons = QHBoxLayout()
        buttons.addWidget(self.copied_label)
        buttons.addStretch()
        buttons.addWidget(self.copy_button)
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addWidget(splitter, stretch=1)
        vbox.addLayout(buttons)

        self.refresh()
        self.table.itemChanged.connect(self.on_item_changed)
        self.table.currentCellChanged.connect(self.on_current_cell_changed)
        self.copy_button.clicked.connect(self.on_copy)
        self.close_button.clicked.connect(self.close)
        self.set_font_size(font_size)
        self.resize(1000, 700)

    @property
    def text(self) -> str:
        """the shown details"""
        return self.text_edit.toPlainText()

    def refresh(self) -> None:
        """rebuilds the table and details from the gui"""
        self.rows = get_plugin_rows(self.gui)
        self.table.blockSignals(True)
        self.table.setRowCount(len(self.rows))
        for irow, row in enumerate(self.rows):
            check_item = QTableWidgetItem()
            check_item.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            check_item.setCheckState(Qt.Checked if row.enabled else Qt.Unchecked)
            name_item = QTableWidgetItem(row.name)
            path_item = QTableWidgetItem(row.path)
            tip = f'{row.status} [{row.source}]'
            if row.reason:
                tip += f': {row.reason}'
            for item in (check_item, name_item, path_item):
                item.setToolTip(tip)
            for item in (name_item, path_item):
                item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                if row.status == 'failed':
                    item.setForeground(QBrush(FAILED_COLOR))
                elif row.status == 'off':
                    item.setForeground(QBrush(OFF_COLOR))
            self.table.setItem(irow, ENABLED_COLUMN, check_item)
            self.table.setItem(irow, NAME_COLUMN, name_item)
            self.table.setItem(irow, PATH_COLUMN, path_item)
        self.table.blockSignals(False)
        self.text_edit.setPlainText(get_loaded_plugins_text(self.gui))

    def set_enabled(self, irow: int, enabled: bool) -> bool:
        """
        Turns the plugin in a row on/off (``gui.set_plugin_enabled``) and
        refreshes the table

        Returns
        -------
        is_loaded : bool
            is the plugin loaded now
        """
        name = self.rows[irow].name
        is_loaded = self.gui.set_plugin_enabled(name, enabled)
        self.refresh()
        self.select_plugin(name)
        return is_loaded

    def on_item_changed(self, item: QTableWidgetItem) -> None:
        """a checkbox was clicked"""
        if item.column() != ENABLED_COLUMN:
            return
        enabled = item.checkState() == Qt.Checked
        irow = item.row()
        if enabled == self.rows[irow].enabled:
            return
        self.set_enabled(irow, enabled)

    def select_plugin(self, name: str) -> int:
        """selects a plugin's row (and scrolls the details to it); -1 if it's not listed"""
        for irow, row in enumerate(self.rows):
            if row.name == name:
                self.table.selectRow(irow)
                self.scroll_to(name)
                return irow
        return -1

    def on_current_cell_changed(self, irow: int, *unused_args: Any) -> None:
        """scrolls the details to the clicked plugin"""
        if 0 <= irow < len(self.rows):
            self.scroll_to(self.rows[irow].name)

    def scroll_to(self, name: str) -> bool:
        """
        moves the details cursor to the plugin's block (loaded), else its
        'Not loaded'/'Turned off' line; False if it's not there
        """
        text = self.text
        index = text.find(f'\n{name}\n')
        if index < 0:
            index = text.find(f'\n  {name}  [')
        if index < 0:
            return False
        cursor = self.text_edit.textCursor()
        cursor.setPosition(index + 1)
        cursor.movePosition(QTextCursor.EndOfLine, QTextCursor.KeepAnchor)
        self.text_edit.setTextCursor(cursor)
        self.text_edit.centerCursor()
        return True

    def set_font_size(self, font_size: int) -> None:
        """the GUI font size; the details are monospace (so the columns line up)"""
        font = self.font()
        font.setPointSize(font_size)
        self.setFont(font)
        fixed_font = QFontDatabase.systemFont(QFontDatabase.FixedFont)
        fixed_font.setPointSize(font_size)
        self.text_edit.setFont(fixed_font)

    def on_copy(self) -> str:
        """copies all of the details to the clipboard; returns them"""
        text = self.text
        QApplication.clipboard().setText(text)
        self.copied_label.setText('copied')
        return text
