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
    """
    formats: tuple[str, ...] = ()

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
