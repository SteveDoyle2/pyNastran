from __future__ import annotations
from typing import Any, Callable, TypeVar, TYPE_CHECKING

from pyNastran.gui.utils.qt.pydialog import make_font
if TYPE_CHECKING:  # pragma: no cover
    from qtpy.QtWidgets import QWidget

Preferences = dict[str, Any]
WidgetType = TypeVar('WidgetType')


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

    Set ``formats`` (e.g., ``('nastran', 'nastran3')``) to only show the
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
    A plugin loaded at runtime (e.g., by a script from a .py file) is gone
    when that GUI closes.  Set ``persistent = True`` to opt in to being
    registered as a user tool (``~/pynastrangui_tools.json``; see
    ``pyNastran.gui.user_tools.add_user_tool``), so every later GUI loads
    it.  The loader decides when to register; the GUI never writes the
    file on its own.
    """
    formats: tuple[str, ...] = ()
    #: the public methods a script can call (see Scripting); () -> none
    script_methods: tuple[str, ...] = ()
    #: opt in to being registered as a user tool when loaded at runtime
    #: (see Persistence); False -> the plugin lives only in that GUI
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

    def get_tool_formats(self) -> dict[str, tuple[str, ...]]:
        """
        Gets the formats of individual tools

        Returns
        -------
        tool_formats : dict[str, tuple[str, ...]]
            tool name -> formats (overrides ``formats``); () -> all formats
        """
        return {}

    def post_load_geometry(self) -> None:
        """called after every geometry load"""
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
        Gets the module's tools and checkables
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
        return [], {}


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
