from __future__ import annotations
import os
import sys
from dataclasses import dataclass
from typing import Any, Callable, Optional, TypeVar, TYPE_CHECKING

from pyNastran.gui import ICON_PATH
from pyNastran.gui.menus.menu_layout import MenuLayout
from pyNastran.gui.utils.qt.pydialog import make_font
if TYPE_CHECKING:  # pragma: no cover
    from qtpy.QtWidgets import QWidget

Preferences = dict[str, Any]
WidgetType = TypeVar('WidgetType')
FuncType = TypeVar('FuncType', bound=Callable[..., Any])


@dataclass(frozen=True)
class ToolSpec:
    """a Tools menu entry made by ``@tool`` (see ``tool``)"""
    text: str
    name: str = ''
    icon: str = ''
    shortcut: str = ''
    tip: str = ''
    checked: Optional[bool] = None
    formats: Optional[tuple[str, ...]] = None
    menu: str = 'tools'


def tool(text: str, *, name: str='', icon: str='', shortcut: str='', tip: str='',
         checked: Optional[bool]=None,
         formats: Optional[tuple[str, ...]]=None,
         menu: str='tools') -> Callable[[FuncType], FuncType]:
    """
    Makes a plugin method a menu entry (the easy way to make a plugin)

    Parameters
    ----------
    text : str
        the menu text (e.g., 'Wireframe', '&Mass Summary...')
    name : str; default='' -> '<class name>.<method name>'
        the action name (``gui.actions[name]``); it must be unique in the GUI
    icon : str; default='' (none)
        an image: a full path, a file next to the plugin's .py file, or a
        pyNastran icon name (e.g., 'twireframe.png')
    shortcut : str; default='' (none)
        e.g., 'Ctrl+Shift+W'
    tip : str; default='' -> text without '&' and '...'
        the tooltip / status bar text
    checked : bool; default=None (a plain action)
        True/False makes a checkable action with that initial state; the
        method is then called with the new state (``method(self, is_checked)``)
    formats : tuple[str, ...]; default=None -> the plugin's ``formats``
        only show this entry for these formats (() -> always)
    menu : str; default='tools'
        the menu: 'file', 'view', 'tools', 'window', 'help', 'toolbar'
        (an icon button), or any other text for a new top-level menu
        (e.g., 'My Tools'); the entries go at the end of the menu (override
        ``Module.edit_menus`` to put them somewhere else)

    Examples
    --------
    >>> class Wireframe(Module):
    ...     @tool('Wireframe')
    ...     def on_wireframe(self) -> None:
    ...         self.gui.on_wireframe()

    Notes
    -----
    The entries are in the order the methods are defined (base classes
    first).  Override ``get_tools_checkables`` instead for full control;
    ``@tool`` is only used by the default ``get_tools_checkables``.
    """
    def decorator(func: FuncType) -> FuncType:
        func.plugin_tool = ToolSpec(text, name=name, icon=icon,
                                    shortcut=shortcut, tip=tip, checked=checked,
                                    formats=None if formats is None else tuple(formats),
                                    menu=menu)
        return func
    return decorator


def get_tool_methods(cls: type) -> list[tuple[str, ToolSpec]]:
    """
    The ``@tool`` methods of a plugin class

    Returns
    -------
    methods : list[(method name, ToolSpec)]
        in definition order (base classes first; an override keeps its
        base class position)
    """
    methods: dict[str, ToolSpec] = {}
    for klass in reversed(cls.__mro__):
        for attr_name, value in vars(klass).items():
            spec = getattr(value, 'plugin_tool', None)
            if isinstance(spec, ToolSpec):
                methods[attr_name] = spec
            elif attr_name in methods:  # overridden without @tool
                del methods[attr_name]
    return list(methods.items())


def get_tool_name(cls: type, attr_name: str, spec: ToolSpec) -> str:
    """the action name of a ``@tool`` method: ``spec.name`` or '<class>.<method>'"""
    return spec.name or f'{cls.__name__}.{attr_name}'


def _icon_filename(icon: str, cls: type) -> str:
    """full path of an icon: as is, next to the plugin file, or a pyNastran icon"""
    if not icon or os.path.isabs(icon):
        return icon
    module = sys.modules.get(cls.__module__)
    plugin_file = getattr(module, '__file__', None)
    if plugin_file:
        local = os.path.join(os.path.dirname(os.path.abspath(plugin_file)), icon)
        if os.path.exists(local):
            return local
    return os.path.join(ICON_PATH, icon)


class Module:
    """
    Base class of a GUI plugin

    A plugin is loaded from (first loaded name wins):
     - ``pyNastran/gui/plugins/__init__.py`` (``plugin_name_to_path``)
     - another package's entry point (see ``MainWindow._load_entry_point_plugins``)
     - ``~/pynastrangui_tools.json`` (Tools > User Tools...; see
       ``pyNastran.gui.user_tools``); no package or pyNastran edit is needed

    ``self.gui`` is the MainWindow (e.g., ``self.gui.log_info``,
    ``self.gui.models``, ``self.gui.nelements``).

    ``self.preferences`` is every GUI preference (the Preferences menu
    values, e.g., ``self.preferences['font_size']``); it's kept current
    by ``on_update``.

    Easy to hard (each step is optional; see
    ``pyNastran/gui/plugins/examples``):

    1. decorate a method with ``@tool('Text')`` -> a Tools menu entry
    2. ``@tool(icon=, shortcut=, tip=, checked=)`` -> icon/shortcut/toggle
    3. ``formats`` / ``@tool(formats=)`` / ``post_load_geometry``
    4. results: add fringe cases (``headless_cases.add_fringe_case``)
    5. windows: ``add_window`` (follows the GUI font size), ``on_update``
    6. ``script_methods``: callable from scripts/the headless GUI
    7. ``persistent``: data kept between GUI sessions
    8. full control: override ``get_tools_checkables``/``get_tool_formats``
    9. menus: ``@tool(menu='view')``; reorder/move/remove any menu entry
       or menu with ``edit_menus``
    10. vectors on existing results: append a
        ``pyNastran.gui.gui_objects.vector_glyphs.VectorGlyphProvider`` to
        ``self.gui.vector_glyph_providers``; the Vector checkbox of the cases
        it supports is enabled (unchecked by default) and draws its glyphs
        (arrows, double arrows, or lines)

    Set ``formats`` (e.g., ``('nastran', 'nastranv')``) to only show the
    tools while one of those formats is loaded; () -> always shown.
    Override ``get_tool_formats`` for per-tool formats.

    Windows
    -------
    Pass each window the plugin makes through ``add_window`` (e.g.,
    ``self.window = self.add_window(MyWindow(self.gui))``), so it uses the
    GUI font size and follows later font size changes.

    Scripting
    ---------
    List the plugin methods a script (e.g., the headless GUI,
    ``pyNastran.gui.headless``) can call in ``script_methods``.  A script
    method takes keyword arguments with type hints and defaults (file
    names, numbers, lists; no Qt objects), never opens a modal dialog
    (``QFileDialog``, ``QMessageBox``), and returns JSON-friendly values
    (dict/list/str/float/int/bool or numpy arrays).  Its docstring
    (NumPy style) documents the arguments.  ``get_script_methods`` checks
    and returns them without making the plugin, so a caller can list what
    a plugin can do before a model is loaded.

    Persistence
    -----------
    Set ``persistent = True`` to keep the plugin's data (the files it
    read, its window entries, ...) when the GUI is closed and reopened:

    - ``get_state()`` returns the data as a JSON-serializable dict; it's
      saved when the GUI closes (and by ``save_state()``)
    - ``set_state(state)`` is called once, right after the plugin is made
      (before its window exists), with the saved dict ({} if none)

    The defaults keep the dict in ``self.state``, so a plugin can just
    update ``self.state`` (e.g., in its window's ``closeEvent``) and read
    it back when it makes its window; override ``get_state`` to read a
    window that's open.  The states of every plugin are in one file next to
    the GUI settings (``MainWindow.plugin_states_filename``).  A plugin that
    isn't persistent is never asked.
    """
    formats: tuple[str, ...] = ()
    #: the public methods a script can call (see Scripting); () -> none
    script_methods: tuple[str, ...] = ()
    #: opt in to saving the plugin's data between GUI sessions (see
    #: Persistence); False -> nothing is saved
    persistent: bool = False

    @classmethod
    def get_script_methods(cls) -> dict[str, Callable[..., Any]]:
        """
        Gets the methods listed in ``script_methods``

        Returns
        -------
        methods : dict[str, Callable]
            name -> the function (unbound; ``inspect.signature`` gives the
            arguments, including ``self``)

        Raises
        ------
        AttributeError
            a listed name is private, missing, or not callable
        """
        methods = {}
        for name in cls.script_methods:
            if name.startswith('_'):
                raise AttributeError(f'{cls.__name__}.script_methods: {name!r} is private')
            method = getattr(cls, name, None)
            if not callable(method):
                raise AttributeError(f'{cls.__name__}.script_methods: {name!r} is not a method')
            methods[name] = method
        return methods

    def __init__(self, gui):
        self.gui = gui
        self.preferences: Preferences = get_gui_preferences(gui)
        self.windows: list[QWidget] = []
        #: the saved data of a persistent plugin (see Persistence)
        self.state: dict[str, Any] = {}

    def get_state(self) -> dict[str, Any]:
        """
        Gets the data to save (persistent plugins only; see Persistence)

        Returns
        -------
        state : dict[str, Any]
            JSON-serializable (str/int/float/bool/None, lists, dicts);
            default=``self.state``
        """
        return self.state

    def set_state(self, state: dict[str, Any]) -> None:
        """
        Restores the saved data (persistent plugins only; see Persistence)

        Parameters
        ----------
        state : dict[str, Any]
            what ``get_state`` returned last time ({} if nothing was saved)
        """
        self.state = state

    def save_state(self) -> bool:
        """
        Saves the states of the GUI's persistent plugins now (e.g., when a
        plugin window closes), instead of waiting for the GUI to close

        Returns
        -------
        is_saved : bool
            False for a GUI without plugin states (e.g., a test stub)
        """
        save_plugin_states = getattr(self.gui, 'save_plugin_states', None)
        if save_plugin_states is None:
            return False
        return save_plugin_states()

    def get_tool_formats(self) -> dict[str, tuple[str, ...]]:
        """
        Gets the formats of individual tools

        Returns
        -------
        tool_formats : dict[str, tuple[str, ...]]
            tool name -> formats (overrides ``formats``); () -> all formats;
            default: the ``@tool(formats=...)`` entries
        """
        cls = type(self)
        return {get_tool_name(cls, attr_name, spec): spec.formats
                for attr_name, spec in get_tool_methods(cls) if spec.formats is not None}

    def get_tool_menus(self) -> dict[str, str]:
        """
        Gets the menus of individual tools

        Returns
        -------
        tool_menus : dict[str, str]
            tool name -> menu ('view', 'toolbar', 'My Tools', ...);
            a tool that isn't listed goes in the Tools menu;
            default: the ``@tool(menu=...)`` entries
        """
        cls = type(self)
        return {get_tool_name(cls, attr_name, spec): spec.menu
                for attr_name, spec in get_tool_methods(cls) if spec.menu != 'tools'}

    def edit_menus(self, menus: MenuLayout) -> Optional[MenuLayout]:
        """
        Edits the menus (advanced): reorder, move, insert, or remove entries
        and menus

        Parameters
        ----------
        menus : dict[str, list]
            menu key -> items; edit it in place (or return a new dict)

            - keys: 'file', 'view', 'tools', 'window', 'help', 'toolbar',
              'hidden' (shortcut-only actions), and one per plugin-made
              top-level menu (its text)
            - items: action names (``self.gui.actions``), '' (a
              separator), or ``[submenu text, action name, ...]``
            - the key order is the menu bar order; a new key is a new
              top-level menu
            - a removed built-in menu is emptied; a removed plugin menu is
              deleted

        Returns
        -------
        menus : dict[str, list] or None
            None -> ``menus`` was edited in place

        Notes
        -----
        Called every time the menus are rebuilt (startup, every model load,
        Reload Tools), after the plugin entries were added, in plugin load
        order; each plugin gets the previous plugin's result, so read the
        lists instead of assuming positions.  Unknown action names are
        skipped (logged), entries tied to other formats are hidden after the
        edits, and repeated separators are dropped.  An exception drops this
        plugin's edits (logged).  The default does nothing.
        """
        return None

    def post_load_geometry(self) -> None:
        """called after every geometry load"""
        pass

    def on_cycle_results(self, icase: int) -> None:
        """called after the active result case changes"""
        pass

    def get_on_update(self) -> Callable[[Preferences], None]:
        """
        Gets the callback the GUI calls when the preferences change

        Returns
        -------
        on_update : Callable[[dict[str, Any]], None]
            called with every preference (see ``self.preferences``);
            default=``self.on_update``

        Notes
        -----
        Required: a plugin that returns something that isn't callable gets
        an error in the log on every preference change.  Override
        ``on_update`` (and call ``super().on_update(preferences)``) to react
        to other preferences.
        """
        return self.on_update

    def on_update(self, preferences: Preferences) -> None:
        """
        Applies the GUI preferences (the default ``get_on_update`` callback)

        Stores ``preferences`` and sets the font size of the ``add_window``
        windows.
        """
        self.preferences = preferences
        font_size = preferences.get('font_size')
        if font_size is None:
            return
        for window in self.windows:
            _set_window_font_size(window, font_size)

    def add_window(self, window: WidgetType) -> WidgetType:
        """
        Registers a plugin window, so it uses the GUI font size

        Parameters
        ----------
        window : QWidget
            the window (e.g., a QDialog); a ``set_font_size(font_size)``
            method is used if it has one, else ``setFont``

        Returns
        -------
        window : QWidget
            the same window (``self.window = self.add_window(MyWindow(gui))``)
        """
        if window not in self.windows:
            self.windows.append(window)
        font_size = self.preferences.get('font_size')
        if font_size is not None:
            _set_window_font_size(window, font_size)
        return window

    def on_close(self) -> None:
        """
        Called when the GUI's main window closes; closes the ``add_window``
        windows

        Notes
        -----
        Override (and call ``super().on_close()``) to close windows that
        weren't passed through ``add_window``.  A top-level window (no Qt
        parent) that's left open outlives the main window, so the
        application keeps running after the GUI is closed.
        """
        for window in self.windows:
            window.close()

    def get_tools_checkables(self):
        """
        Gets the module's tools and checkables (default: the ``@tool`` methods)

        Returns
        -------
        tools : list[tool]
            tool : (name, menu text, icon, shortcut, tip, func[, is_visible])
            the tools are added to the Tools menu
            icon is a full path to an image ('' -> no icon)
            ('load_geometry', 'Load &Geometry...', 'load_geometry.png',
             'Ctrl+O', 'Loads a geometry input file', self.on_load_geometry)
        checkables : dict[name]=bool
            is the action checkable

    Examples
    --------
        tools = [
            ('load_bdf', 'Load BDF...', 'load_bdf.png', 'Ctrl+B', 'Loads a file', self.on_load_bdf),
        ]
        checkables = {
            'load_bdf' : False,
        }
        """
        tools = []
        checkables = {}
        cls = type(self)
        for attr_name, spec in get_tool_methods(cls):
            name = get_tool_name(cls, attr_name, spec)
            func = getattr(self, attr_name)
            if spec.checked is not None:
                checkables[name] = spec.checked
                func = self._checkable_callback(name, func)
            else:
                func = _no_checked_arg(func)
            tip = spec.tip or spec.text.replace('&', '').rstrip('.')
            tools.append((name, spec.text, _icon_filename(spec.icon, cls),
                          spec.shortcut or None, tip, func))
        return tools, checkables

    def _checkable_callback(self, name: str,
                            func: Callable[[bool], Any]) -> Callable[[], Any]:
        """calls func with the action's checked state"""
        def callback(*unused_args: Any) -> Any:
            action = self.gui.actions.get(name)
            return func(bool(action.isChecked()) if action is not None else True)
        return callback


def _no_checked_arg(func: Callable[[], Any]) -> Callable[..., Any]:
    """
    calls func without the ``checked`` argument Qt passes to ``triggered``

    Notes
    -----
    QAction.triggered sends ``checked`` (False for a plain action); PyQt
    drops it for a bound method without arguments, but it lands in the
    first argument of anything with defaults (e.g., ``lambda view='x': ...``).
    """
    def callback(*unused_args: Any) -> Any:
        return func()
    return callback


def get_gui_preferences(gui) -> Preferences:
    """
    Gets every GUI preference for a plugin

    Returns
    -------
    preferences : dict[str, Any]
        ``gui.get_plugin_preferences()``; {} for a gui without one
        (e.g., a test stub)
    """
    get_preferences = getattr(gui, 'get_plugin_preferences', None)
    if get_preferences is None:
        return {}
    return get_preferences()


def _set_window_font_size(window, font_size: int) -> None:
    """uses the window's set_font_size (it may resize widgets), else setFont"""
    set_font_size = getattr(window, 'set_font_size', None)
    if set_font_size is not None:
        set_font_size(font_size)
    else:
        window.setFont(make_font(font_size, is_bold=False))
