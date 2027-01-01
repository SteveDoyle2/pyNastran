"""defines the MainWindow class"""
# coding: utf-8
# pylint: disable=C0111

# standard library
import sys
import os.path
import getpass
from copy import deepcopy
import json
import importlib
import importlib.metadata
#import traceback
import webbrowser
#webbrowser.open("http://xkcd.com/353/")
import urllib
from typing import Optional, Any

from pyNastran import DEV
from pyNastran.gui.qt_version import qt_version
from pyNastran.gui.utils.qt.qsettings import QSettingsLike2
from qtpy import QtCore
from qtpy.QtWidgets import QApplication

#from qtpy.QtCore import QEvent

#QtCore.Qt.WindowMinimized
#QtCore.Qt.WindowMaximized
#QtCore.Qt.WindowNoState

# 3rd party
import vtkmodules  # if this crashes, make sure you ran setup.py

# hack to not break the gui
#import vtk
from vtkmodules import vtkRenderingOpenGL2

# pyNastran
import pyNastran
from pyNastran import is_pynastrangui_exe
from pyNastran.gui import SCRIPT_PATH, ICON_PATH
from pyNastran.gui.utils.qt.qsettings import QSettingsLike2
from pyNastran.gui.utils.version import check_for_newer_version
from pyNastran.gui.plugins import (
    plugin_name_to_path, get_plugin_entry_points,
    PLUGIN_ENTRY_POINT_GROUP, PLUGIN_BUNDLE_ENTRY_POINT_GROUP)
from pyNastran.gui.formats import (
    FormatClassMap, is_format_enabled_by_default, reset_missing_formats)
from pyNastran.gui.user_formats import (
    USER_FORMATS_FILENAME, read_user_formats, load_user_format_classes,
    load_plugin_class)
from pyNastran.gui.user_tools import (
    USER_TOOLS_FILENAME, read_user_tools, write_user_tools, load_user_tool_classes)
from pyNastran.gui.gui_common import GuiCommon
from pyNastran.gui.menus.download import DownloadWindow
from pyNastran.gui.menus.about.about import AboutWindow
from pyNastran.gui.menus.user_formats.user_formats import UserFormatsWindow
from pyNastran.gui.menus.user_tools.user_tools import UserToolsWindow
from pyNastran.gui.menus.loaded_plugins import LoadedPluginsWindow
#try:
    #import pyNastran2
    #ISPY2 = True
#except ModuleNotFoundError:
ISPY2 = False
# tcolorpick.png and tabout.png trefresh.png icons on LGPL license, see
# http://openiconlibrary.sourceforge.net/gallery2/?./Icons/actions/color-picker-grey.png
# http://openiconlibrary.sourceforge.net/gallery2/?./Icons/actions/help-hint.png
# http://openiconlibrary.sourceforge.net/gallery2/?./Icons/actions/view-refresh-8.png

try:
    import qdarkstyle
    IS_DARK = True
except ModuleNotFoundError:
    IS_DARK = False

from cpylog import SimpleLogger


def get_stylesheet():
    stylesheet = None
    #if IS_DARK:
        #mapper = {
            #'pyside2' : qdarkstyle.load_stylesheet_pyside2,
            #'pyqt5' : qdarkstyle.load_stylesheet_pyqt5,
        #}
        #stylesheet = mapper[qt_version]()
    return stylesheet


def _plugin_source_package(module: Any) -> str:
    """
    Dynamically resolves the top-level source package name of a plugin
    instance (e.g. ``'dynanduril'`` or ``'pyNastran'``).

    Handles both normal dotted imports (``dynanduril.pynastran_tools...``)
    and plugins loaded directly by file path (``spec_from_file_location``),
    walking up ``__init__.py`` directories to find the enclosing package.
    """
    mod_name = getattr(type(module), '__module__', '') or ''
    if '.' in mod_name:
        return mod_name.split('.')[0]
    mod_obj = sys.modules.get(mod_name)
    mod_file = getattr(mod_obj, '__file__', None)
    if mod_file:
        cur = os.path.dirname(os.path.abspath(mod_file))
        top_pkg = ''
        while os.path.isfile(os.path.join(cur, '__init__.py')):
            top_pkg = os.path.basename(cur)
            parent = os.path.dirname(cur)
            if parent == cur:
                break
            cur = parent
        if top_pkg:
            return top_pkg
    return mod_name


def _annotate_plugin_tool_text(tools: list[tuple], module: Any,
                               menus: Optional[dict[str, str]]=None) -> list[tuple]:
    """
    When running as ``sdoyle``, appends the plugin's top-level source package
    (e.g., ``MyTool (dynanduril)`` or ``MyTool (pyNastran)``) to each GUI menu
    label so it's obvious which repo/package a tool came from.
    """
    try:
        user = getpass.getuser().lower()
    except Exception:
        return tools
    if user != 'sdoyle':
        return tools
    pkg = _plugin_source_package(module)
    if not pkg:
        return tools
    tag = f'({pkg})'
    menus = menus or {}
    annotated = []
    for entry in tools:
        menu_loc = menus.get(entry[0], 'tools') if entry else 'tools'
        if (len(entry) >= 2 and isinstance(entry[1], str) and tag not in entry[1]
                and menu_loc not in ('toolbar', 'hidden')):
            text = entry[1]
            if text.endswith('...'):
                text = f'{text[:-3]} {tag}...'
            else:
                text = f'{text} {tag}'
            entry = (entry[0], text, *entry[2:])
        annotated.append(entry)
    return annotated


def get_plugin_states_filename(settings_filename: Optional[str]) -> str:
    """
    Gets the persistent plugin states file next to the GUI settings file

    Parameters
    ----------
    settings_filename : str; default=None -> ~/pyNastranGUI.json
        the GUI settings json

    Returns
    -------
    plugin_states_filename : str
        <settings base>_plugins.json (e.g., ~/pyNastranGUI_plugins.json)
    """
    if settings_filename is None:
        settings_filename = os.path.join(os.path.expanduser('~'), 'pyNastranGUI.json')
    return os.path.splitext(str(settings_filename))[0] + '_plugins.json'


def get_disabled_plugins_filename(settings_filename: Optional[str]) -> str:
    """
    Gets the turned-off plugins file next to the GUI settings file

    Parameters
    ----------
    settings_filename : str; default=None -> ~/pyNastranGUI.json
        the GUI settings json

    Returns
    -------
    disabled_plugins_filename : str
        <settings base>_disabled_plugins.json
        (e.g., ~/pyNastranGUI_disabled_plugins.json)
    """
    if settings_filename is None:
        settings_filename = os.path.join(os.path.expanduser('~'), 'pyNastranGUI.json')
    return os.path.splitext(str(settings_filename))[0] + '_disabled_plugins.json'


def read_disabled_plugins(filename: str, log: Optional[SimpleLogger]=None) -> set[str]:
    """
    Reads the names of the turned-off plugins

    Parameters
    ----------
    filename : str
        the json file (a list of plugin names)
    log : SimpleLogger; default=None
        logs a bad file; None -> silently ignored

    Returns
    -------
    disabled_plugins : set[str]
        the plugin names; {} for a missing/bad file
    """
    if not os.path.exists(filename):
        return set()
    try:
        with open(filename, 'r', encoding='utf-8') as json_file:
            names = json.load(json_file)
    except (OSError, ValueError) as error:
        # a bad file must not keep the GUI from opening
        if log is not None:
            log.error(f'failed to read the turned-off plugins {filename}; {error}')
        return set()
    if not isinstance(names, list) or not all(isinstance(name, str) for name in names):
        if log is not None:
            log.error(f'{filename}: expected a list of plugin names; ignoring it')
        return set()
    return set(names)


def write_disabled_plugins(filename: str, disabled_plugins: set[str]) -> None:
    """writes the names of the turned-off plugins (sorted json list)"""
    with open(filename, 'w', encoding='utf-8') as json_file:
        json.dump(sorted(disabled_plugins), json_file, indent=4)
        json_file.write('\n')


class MainWindow(GuiCommon):
    """
    The MainWindow class combines the base GuiCommon class with format
    and plugin management.  It also defines which formats will be
    supported in the exe.

    MainWindow -> GuiCommon -> GuiQtCommon
    gui.py     -> gui_common -> gui_qt_common

    warp vector might finally work
    http://vtk.1045678.n5.nabble.com/How-to-get-grid-result-from-vtkWarpVector-td5727100.html

    glyphs
    http://www.itk.org/Wiki/VTK/Examples/Python/Visualization/ElevationBandsWithGlyphs

    list of VTK6 classes
    http://www.vtk.org/doc/nightly/html/annotated.html

    background grid
    http://www.vtk.org/Wiki/VTK/Examples/Python/Visualization/CubeAxesActor

    pick visible
    http://www.vtk.org/Wiki/VTK/Examples/Cxx/Filtering/ExtractVisibleCells

    plane projection
    http://www.igstk.org/Wiki/VTK/Examples/Cxx/SimpleOperations/ProjectPointPlane

    warping
    http://engronline.ee.memphis.edu/eece4731/djr_lec16.pdf

    banded filter
    http://www.igstk.org/Wiki/VTK/Examples/Cxx/VisualizationAlgorithms/BandedPolyDataContourFilter

    speeding up vtk cell loading in unstructured grids
    http://vtk.1045678.n5.nabble.com/Speed-up-cell-allocation-td5733208.html#a5733214
    """
    def __init__(self, inputs, **kwds):
        """
        inputs=None
        """
        html_logging = True
        self.stylesheet = get_stylesheet()

        # these are in alphabetical order except for Nastran
        # this includes the bedge, surf, ugrid line (listed as AFLR in the gui)
        # DEV_FORMATS are included, but disabled by default if not DEV
        # (see the Preferences "Formats" tab)
        fmt_order = [
            # no results unless specified
            'nastran', 'nastran_aero', # results
            'nastranv', # ['h5nastran', 'nastran2']
        ]

        fmt_order += [
            'abaqus',
            'bedge', 'surf', 'ugrid', 'ugrid3d', # aflr
            'cart3d',  # results
            'fld', 'fluent',
            'fast',
            'lawgs',
            'panair',  # results
            'shabp',  # results
            'stl',
            'su2',
            'tecplot',  # results
            'tetgen',
            'usm3d',  # results
            'avl', # no results
            'vtk',
        ]
        # no results
        fmt_order.extend(['avus', 'degen_geom', 'obj', 'vrml'])
        #GuiCommon2.__init__(self, fmt_order, html_logging, inputs, parent)
        kwds['inputs'] = inputs
        kwds['fmt_order'] = fmt_order
        kwds['html_logging'] = html_logging
        super(MainWindow, self).__init__(**kwds)
        #fmt_order=fmt_order, inputs=inputs,
        #html_logging=html_logging,

        if qt_version not in {'pyqt5', 'pyqt6', 'pyside2', 'pyside6'}:  # pragma: no cover
            raise NotImplementedError('qt_version=%r is not supported' % qt_version)

        # the built-in formats; user formats are added on top of these
        self.base_fmt_order = list(fmt_order)
        self.user_formats_filename = inputs.get('user_formats_filename', USER_FORMATS_FILENAME)
        self.user_tools_filename = inputs.get('user_tools_filename', USER_TOOLS_FILENAME)
        # the plugins from ~/pynastrangui_tools.json (reloadable)
        self.user_tool_names: list[str] = []
        # always at the bottom of the Tools menu
        self.tools_menu_footer: list[str] = ['loaded_plugins', 'user_tools', 'reload_tools']
        # where each loaded plugin came from (Tools > Loaded Plugins...):
        # name -> (source, origin); source is 'pyNastran', 'package' (entry
        # point), or 'user tool'; origin is the file/entry point/json path
        self.plugin_sources: dict[str, tuple[str, str]] = {}
        # the plugins that didn't load: (name, source, origin, reason)
        self.plugin_load_errors: list[tuple[str, str, str, str]] = []
        # the saved data of the persistent plugins (Module.persistent), next
        # to the settings file: ~/pyNastranGUI.json -> ~/pyNastranGUI_plugins.json
        self.plugin_states_filename: str = get_plugin_states_filename(self.settings_filename)
        # the plugins turned off in Tools > Loaded Plugins... (not loaded on
        # start): ~/pyNastranGUI.json -> ~/pyNastranGUI_disabled_plugins.json
        self.disabled_plugins_filename: str = inputs.get(
            'disabled_plugins_filename', get_disabled_plugins_filename(self.settings_filename))
        self.disabled_plugins: set[str] = set()
        # the turned-off plugins (and the user tools with "enabled": false in
        # the json): name -> (source, origin), like plugin_sources
        self.disabled_plugin_sources: dict[str, tuple[str, str]] = {}
        # how to load a turned-off plugin when it's turned back on:
        # pyNastran plugin -> (file, class); package plugin -> entry point
        self.builtin_plugin_files: dict[str, tuple[str, str]] = {}
        self.plugin_entry_points: dict[str, importlib.metadata.EntryPoint] = {}

        self.logo = os.path.join(ICON_PATH, 'logo.png')
        self.set_script_path(SCRIPT_PATH)
        self.set_icon_path(ICON_PATH)

        is_gui = True
        if 'is_gui' in inputs:
            is_gui = inputs['is_gui']
            assert isinstance(is_gui, bool), is_gui
        self.start_logging()
        if self.html_logging:
            self._startup_log_messages = []
        try:
            # needs the log, so it's after start_logging; setup_gui builds the
            # formats after loading the enabled formats (so disabled formats aren't imported)
            self.load_user_formats(self.user_formats_filename, update_formats=False)
            self.disabled_plugins = read_disabled_plugins(self.disabled_plugins_filename, log=self.log)
            self._load_plugins(plugin_name_to_path)
            self._load_entry_point_plugins()
            self._load_user_tool_modules()
            self.setup_gui(is_gui)
            self._add_plugin_menus()
            self.setup_controls()
            self.setup_post(inputs)
            # the plugins are made before setup_gui loads the saved settings
            self.update_plugin_preferences()
            self.restore_plugin_states()

            if 0:  # pragma: no cover
                print(f'is_pynastrangui_exe = {is_pynastrangui_exe}')
                if is_pynastrangui_exe:
                    print(f'os.environ = {os.environ}')
                    print('_PYIBoot_SPLASH', '_PYIBoot_SPLASH' in os.environ)
                    if '_PYIBoot_SPLASH' in os.environ:
                        is_pysplash = importlib.util.find_spec("pyi_splash")
                        print(f'is_pysplash', is_pysplash)

            if is_pynastrangui_exe: # and '_PYIBoot_SPLASH' in os.environ and importlib.util.find_spec("pyi_splash"):
                import pyi_splash   # pip install py-splash
                # Update the text on the splash screen
                pyi_splash.update_text("PyInstaller is a great software!")
                #pyi_splash.update_text("Second time's a charm!")

                # Close the splash screen. It does not matter when the call
                # to this function is made, the splash screen remains open until
                # this function is called or the Python program is terminated.
                pyi_splash.close()

            self._check_for_latest_version()
        except Exception:
            self.dump_startup_log()
            raise
        finally:
            self._startup_log_messages = None

    #def changeEvent(self, event):
        # trying to fix the maximize bug by updating the window...doesn't work
        #if event.type() == QEvent.WindowStateChange:
            #if event.oldState() and QtCore.Qt.WindowMinimized:
                #super().changeEvent(event)
                #print("WindowMinimized")
            #elif event.oldState() == QtCore.Qt.WindowNoState or self.windowState() == QtCore.Qt.WindowMaximized:
                #super().changeEvent(event)
                #self.repaint()
                #self.update()
                #print("WindowMaximized")

    def setup_controls(self):
        """
        Catia
        Pan:    Click and hold the middle mouse button, then drag
        Zoom:   Press and hold the middle mouse button, then click and drag the left or right mouse button
        Rotate: Press and hold the middle mouse button, then press and drag the left or right mouse button
        Center a graph: Use the RH-click menu in the Navigation window
        Return to pan mode: Release the mouse buttons and middle-click
        Toggle between rotation and zoom mode: Press or release the side button

        Solidworks
        The middle mouse button can be used for various view commands, including:
        Rotate view: Drag with the middle mouse button to rotate the model view
        Pan: Hold down Ctrl and drag with the middle mouse button
        Zoom in/out: Hold down Shift and drag with the middle mouse button

        Femap
        Rotate, pan, or zoom: Use the middle mouse button to rotate, pan, or zoom in a dialog box or when you're not in a command.
        Select: Use the left mouse button to select in a dialog.
          Scroll through the list of entities: Use the Next or Previous buttons to scroll through the list of entities.
          Move to the next defined selection: Use Control and Shift with the middle mouse wheel to move to the next defined selection.
          Access the Quick Access Menu: Hold down the Alt key while clicking the right mouse button.
        Set the center of rotation:   Hold Ctrl and middle mouse click on the model.
        Reset the center of rotation: Hold Ctrl and middle mouse click in empty space.
        Control the model clipping:   Use the Alt key and the middle mouse
             button to interactively slide the plane through the model.

        Patran
        Shift + Middle mouse button to Pan X/Y
        Control + Middle mouse button to Zoom
        Shift + Control + Middle mouse button to Rotate Z

        NX
        Deselect: Press and hold “Shift” and click the “Left Mouse Button”
                  selected items to deselect.
        Rotate:   Press and hold the “Middle Mouse Button” and drag to rotate.
                  (Note: If the rotation velocity is too fast for you, you can
                  decrease speed by activating “Precise Rotation”.   It is
                  currently hidden. You can find it by using “Command Finder”.)
        Pan:      Press and hold the “Middle Mouse Button” then press the
                  “Right Mouse Button” and drag the mouse. Press and hold
                  “Shift” then press and hold the “Middle Mouse Button”
                  and drag the mouse to pan.
        Zoom In /Out: Scroll the “Middle Mouse Button” forward/reverse to zoom in/out.
                  Press and hold “CTRL” then press and hold the “Middle Mouse Button”
                  and drag the mouse to zoom in/out. Press and hold the “Middle
                  Mouse Button” then press the “Left Mouse Button” and drag the
                  mouse. (I don’t use this method. Because I use the index
                  finger for both “Left Mouse Button” and “Middle Mouse Button”.
                  It might be hard for someone to press both “Left Mouse Button”
                  and “Middle Mouse Button”. I use zoom in/out by scrolling the
                  “Middle Mouse Button”. It is very fast and easy to use.)
        """
        pass

    def _load_plugins(self, plugin_name_to_path: Optional[list[tuple[str, str, str]]]=None):
        """loads the plugins from pyNastran/gui/plugins.py

        plugin_name_to_path = [
            ('auto_wireframe', os.path.join(PLUGIN_DIR, 'auto_wireframe.py'), 'AutoWireframe'),
            ('rfs_viewer', os.path.join(PLUGIN_DIR, 'rfs', 'rfs_viewer.py'), 'RFSViewer'),
        ]

        .. see:: https://stackoverflow.com/questions/19009932/import-arbitrary-python-source-file-python-3-3
        """
        if plugin_name_to_path is None:
            return
        for module_name, plugin_file, class_name in plugin_name_to_path:  # list
            if module_name in self.modules:
                raise RuntimeError('module_name=%r is already defined' % module_name)
            self.builtin_plugin_files[module_name] = (plugin_file, class_name)
            if module_name in self.disabled_plugins:
                self.disabled_plugin_sources[module_name] = ('pyNastran', os.path.abspath(plugin_file))
                continue
            self._load_builtin_plugin(module_name, plugin_file, class_name)

    def _load_builtin_plugin(self, module_name: str, plugin_file: str, class_name: str) -> bool:
        """loads one pyNastran plugin (see ``_load_plugins``); True if it loaded"""
        if not os.path.exists(plugin_file):
            # auto_wireframe is a test module and is not intended to
            # actually load unless you're testing
            #print('Failed to load plugin %r because %s doesnt exist' % (
                #module_name, plugin_file))

            if module_name != 'auto_wireframe':
                self.log_warning('Failed to load plugin %r because %s doesnt exist' % (
                    module_name, plugin_file))
                self.plugin_load_errors.append(
                    (module_name, 'pyNastran', plugin_file, 'file not found'))
            return False

        my_class = load_plugin_class(module_name, plugin_file, class_name, self.log)
        if my_class is None:
            self.plugin_load_errors.append(
                (module_name, 'pyNastran', plugin_file, f'could not load class {class_name}'))
            return False
        class_obj = my_class(self)
        self.modules[module_name] = class_obj
        self.plugin_sources[module_name] = ('pyNastran', os.path.abspath(plugin_file))
        return True

    def _load_entry_point_plugins(self, group: str=PLUGIN_ENTRY_POINT_GROUP,
                                  bundle_group: Optional[str]=PLUGIN_BUNDLE_ENTRY_POINT_GROUP,
                                  ) -> list[str]:
        """
        Loads the plugins other packages register as Python entry points, so
        they show up in a plain ``pyNastranGUI``.

        In the plugin package's ``pyproject.toml``::

            [project.entry-points."pynastran.gui.plugins"]
            my_plugin = "my_package.my_module:MyPlugin"

        or, for a package with several plugins, one bundle that lists them
        (see :func:`pyNastran.gui.plugins.get_plugin_entry_points`)::

            [project.entry-points."pynastran.gui.plugin_bundles"]
            my_package = "my_package.gui_plugins:get_plugins"

        ``MyPlugin`` is a :class:`pyNastran.gui.plugins.module.Module`
        (``MyPlugin(gui)``); its ``get_tools_checkables`` tools go in the
        Tools menu.

        Returns
        -------
        names : list[str]
            the plugins that loaded

        Notes
        -----
        The entry points are read from the installed package metadata, so an
        editable install has to be reinstalled (``pip install -e .``) after
        a ``group`` entry point is added.  A bundle's plugins are read at
        startup, so adding one to the bundle doesn't need a reinstall.
        """
        names = []
        entry_points, bundle_errors = get_plugin_entry_points(group, bundle_group, log=self.log)
        self.plugin_load_errors.extend(bundle_errors)
        for entry_point in entry_points:
            name = entry_point.name
            if name in self.modules:
                self.log_warning(f'plugin {name!r} is already loaded; skipping {entry_point.value}')
                self.plugin_load_errors.append(
                    (name, 'package', entry_point.value, 'name already loaded'))
                continue
            self.plugin_entry_points[name] = entry_point
            if name in self.disabled_plugins:
                self.disabled_plugin_sources[name] = ('package', entry_point.value)
                continue
            if self._load_entry_point_plugin(name, entry_point):
                names.append(name)
        return names

    def _load_entry_point_plugin(self, name: str,
                                 entry_point: importlib.metadata.EntryPoint) -> bool:
        """loads one package plugin (see ``_load_entry_point_plugins``); True if it loaded"""
        try:
            my_class = entry_point.load()
            self.modules[name] = my_class(self)
        except Exception as error:
            # a broken plugin (bad import, missing dependency, ...) must not
            # stop the GUI from starting
            self.log_error(f'failed to load plugin {name!r} ({entry_point.value}): {error}')
            self.plugin_load_errors.append(
                (name, 'package', entry_point.value, f'{type(error).__name__}: {error}'))
            return False
        self.plugin_sources[name] = ('package', entry_point.value)
        return True

    def _load_user_tool_modules(self) -> list[str]:
        """
        Creates the plugins in ``self.user_tools_filename``
        (``~/pynastrangui_tools.json``); the menus are built separately.

        Returns
        -------
        names : list[str]
            the user tools that loaded

        Notes
        -----
        A user tool with the same name as an already loaded plugin
        (e.g., an entry point) is skipped.  Disabled tools ("enabled": false
        in the json or turned off in Loaded Plugins...) aren't loaded; they're
        put in ``disabled_plugin_sources``.
        """
        user_tools = read_user_tools(self.user_tools_filename, log=self.log)
        for name, value in user_tools.items():
            if not value.get('enabled', True):
                # "enabled": false in the json (User Tools...)
                self.disabled_plugin_sources[name] = ('user tool', value['path'])
        enabled_tools = {name: value for name, value in user_tools.items()
                         if name not in self.disabled_plugins}
        for name in user_tools.keys() - enabled_tools.keys():
            self.disabled_plugin_sources[name] = ('user tool', user_tools[name]['path'])
        class_map = load_user_tool_classes(enabled_tools, self.log)
        names = []
        for name, my_class in class_map.items():
            # a directory's tools are named <name>/<stem>.<class>
            source = user_tools[name]['path'] if name in user_tools else my_class.__module__
            if name in self.disabled_plugins:
                # one tool of a directory
                self.disabled_plugin_sources[name] = ('user tool', source)
                continue
            if name in self.modules:
                self.log_warning(f'plugin {name!r} is already loaded; skipping user tool {source}')
                self.plugin_load_errors.append(
                    (name, 'user tool', source, 'name already loaded'))
                continue
            try:
                self.modules[name] = my_class(self)
            except Exception as error:
                # a broken user tool must not stop the GUI from starting
                self.log_error(f'failed to create user tool {name!r} ({source}): {error}')
                self.plugin_load_errors.append(
                    (name, 'user tool', source, f'{type(error).__name__}: {error}'))
                continue
            self.plugin_sources[name] = ('user tool', source)
            names.append(name)
        self.user_tool_names = names
        return names

    def _add_plugin_menus(self) -> None:
        """
        Builds the Tools menu (after the menus exist): the built-in format
        tools (e.g., Shear, Moment, Torque for nastran/nastranv), one group
        per plugin, then "Loaded Plugins...", "User Tools...", and "Reload Tools".
        """
        if not hasattr(self, 'menu_tools'):
            return
        manage_tools = [
            ('loaded_plugins', 'Loaded Plugins...', '', None,
             'Lists the loaded plugins: source, tools, script methods (copyable text)',
             self.on_show_loaded_plugins, True),
            ('user_tools', 'User Tools...', '', None,
             f'Define user tools ({self.user_tools_filename})',
             self.on_set_user_tools, True),
            ('reload_tools', 'Reload Tools', '', None,
             'Re-reads the user tools and rebuilds the Tools menu',
             self.reload_tools, True),
        ]
        manage_tools = [tool for tool in manage_tools if tool[0] not in self.actions]
        self._prepare_actions_helper('', manage_tools, self.actions)
        self._create_nastran_tools_menu()
        for module_name in self.modules:
            self._add_plugin_actions(module_name)
        self.update_tools_menu()

    def _create_nastran_tools_menu(self) -> None:
        """adds Nastran-specific Tools menu entries (shown when a Nastran model is active)"""
        is_visible = True
        tools = []
        if hasattr(self, 'shear_moment_torque_obj'):
            # grid point forces come from nastran/nastranv models
            tools.append(
                ('shear_moment_torque', 'Shear, Moment, Torque...', 'python48.png', 'Ctrl+T',
                 'Creates a Shear, Moment, Torque Plot',
                 self.shear_moment_torque_obj.set_shear_moment_torque_menu, is_visible))
        tools.append(
            ('create_coord', 'Create Coordinate System...', '', '',
             'Creates a coordinate system for the result Transform pulldown',
             self._on_create_coord, is_visible))
        self.add_tools_menu_group('nastran', tools,
                                  formats={'create_coord': ('nastran',)},
                                  default_formats=('nastran', 'nastranv'))

    def _on_create_coord(self) -> None:
        """dispatches 'Create Coordinate System...' to the active NastranIO object"""
        model_obj = getattr(getattr(self, 'load_actions', None), 'model_objs', {}).get('main')
        if model_obj is not None and hasattr(model_obj, 'on_create_coord'):
            model_obj.on_create_coord()
        else:
            self.log_error('Load a Nastran model before creating a coordinate system.')

    def _add_plugin_actions(self, module_name: str) -> list[str]:
        """adds a plugin's tools to the Tools menu or their own menus (group=module_name)"""
        if module_name in self.tools_menu_groups:
            return self.tools_menu_groups[module_name]
        module = self.modules[module_name]
        try:
            tools, checkables = module.get_tools_checkables()
            formats = module.get_tool_formats()
            menus = module.get_tool_menus() if hasattr(module, 'get_tool_menus') else {}
        except Exception as error:
            # a broken plugin shouldn't take down the gui
            self.log_error(f'plugin {module_name!r}: get_tools_checkables() failed; {error}')
            return []
        tools = _annotate_plugin_tool_text(tools, module, menus=menus)
        default_formats = tuple(getattr(module, 'formats', ()))
        return self.add_tools_menu_group(
            module_name, tools, formats=formats, default_formats=default_formats,
            checkables=checkables, menus=menus)

    def _unload_user_tools(self) -> None:
        """removes the user tools (plugins + actions) so they can be reloaded"""
        for name in self.user_tool_names:
            self.remove_tools_menu_group(name)
            self.modules.pop(name, None)
            self.plugin_sources.pop(name, None)
        self.user_tool_names = []
        # the user tools are re-read; the other errors stay
        self.plugin_load_errors = [error for error in self.plugin_load_errors
                                   if error[1] != 'user tool']
        self.disabled_plugin_sources = {name: source for name, source in self.disabled_plugin_sources.items()
                                        if source[0] != 'user tool'}

    def load_user_tools(self, user_tools_filename: Optional[str]=None) -> list[str]:
        """
        (Re)loads the user-defined tools (``~/pynastrangui_tools.json``)
        and rebuilds the Tools menu.

        Parameters
        ----------
        user_tools_filename : str; default=None -> self.user_tools_filename
            the json file

        Returns
        -------
        user_tool_names : list[str]
            the user tools that loaded

        Notes
        -----
        ``*.py`` tools are re-executed, so edits are picked up without a
        restart; dotted-module tools are only imported once.
        Entry-point plugins are not reloaded.
        """
        if user_tools_filename is not None:
            self.user_tools_filename = user_tools_filename
        self._unload_user_tools()
        names = self._load_user_tool_modules()
        if hasattr(self, 'menu_tools'):
            for name in names:
                self._add_plugin_actions(name)
            self.update_tools_menu()
        if names:
            self.log_info(f'loaded user tools {names} from {self.user_tools_filename}')
        self.update_plugin_preferences(names)
        self.restore_plugin_states(names)
        return names

    def get_plugin_preferences(self) -> dict[str, Any]:
        """
        Gets every GUI preference for the plugins (``Module.preferences``)

        Returns
        -------
        preferences : dict[str, Any]
            the Preferences menu values (``Settings.add_settings_to_dict``;
            e.g., 'font_size', 'colormap', 'legend_text_size') and
            'formats' (``get_format_preferences``)

        Notes
        -----
        Plugins are made before the saved settings are loaded, so this is
        the defaults then; ``update_plugin_preferences`` sends the loaded
        values after startup.
        """
        preferences: dict[str, Any] = {}
        settings = getattr(self, 'settings', None)
        if settings is not None:
            settings.add_settings_to_dict(preferences)
        if 'formats' not in preferences and hasattr(self, 'all_fmt_order'):
            preferences['formats'] = self.get_format_preferences()
        return preferences

    def update_plugin_preferences(self, names: Optional[list[str]]=None) -> None:
        """
        Sends every preference to the plugins' ``get_on_update()`` callbacks

        Parameters
        ----------
        names : list[str]; default=None -> all plugins
            the plugins to update

        Notes
        -----
        Called on startup, after a font size change, after the Preferences
        menu is applied, and after Reload Tools.  A plugin that doesn't
        return a callable or whose callback raises is logged and skipped.
        """
        if names is None:
            names = list(self.modules)
        if not names:
            return
        preferences = self.get_plugin_preferences()
        for name in names:
            module = self.modules.get(name)
            get_on_update = getattr(module, 'get_on_update', None)
            if get_on_update is None:
                self.log_error(f'plugin {name!r} is missing get_on_update(); '
                               'subclass pyNastran.gui.plugins.module.Module')
                continue
            try:
                on_update = get_on_update()
                if not callable(on_update):
                    self.log_error(f'plugin {name!r}: get_on_update() must return a '
                                   f'callable; got {on_update!r}')
                    continue
                # each plugin gets its own copy, so it can't change the others'
                on_update(dict(preferences))
            except Exception as error:
                # a broken plugin shouldn't take down the gui
                self.log_error(f'plugin {name!r}: on_update failed; {error}')

    def reload_tools(self) -> list[str]:
        """reloads the user tools (Tools > Reload Tools)"""
        return self.load_user_tools()

    def is_plugin_enabled(self, name: str) -> bool:
        """is the plugin turned on (loaded, or turned on but failed to load)?"""
        return name not in self.disabled_plugin_sources

    def set_plugin_enabled(self, name: str, enabled: bool) -> bool:
        """
        Turns a plugin on/off now and on the next start
        (Tools > Loaded Plugins... checkbox)

        Parameters
        ----------
        name : str
            the plugin (a key of ``modules``, ``disabled_plugin_sources``, or
            ``plugin_load_errors``)
        enabled : bool
            True: load it (its menus, preferences, and saved state too);
            False: close and unload it

        Returns
        -------
        is_loaded : bool
            is the plugin loaded now

        Notes
        -----
        The turned-off names are saved to ``disabled_plugins_filename``.
        Turning on a user tool with "enabled": false in the json sets it to
        true there and reloads the user tools.  A persistent plugin's state
        is saved before it's unloaded.
        """
        if enabled:
            self.disabled_plugins.discard(name)
        else:
            self.disabled_plugins.add(name)
        try:
            write_disabled_plugins(self.disabled_plugins_filename, self.disabled_plugins)
        except OSError as error:
            # it's still turned on/off for this session
            self.log_error(f'failed to write the turned-off plugins {self.disabled_plugins_filename}; {error}')
        if enabled:
            return self._enable_plugin(name)
        self._disable_plugin(name)
        return False

    def _disable_plugin(self, name: str) -> None:
        """closes and unloads a plugin; it goes in ``disabled_plugin_sources``"""
        if name in self.disabled_plugin_sources:
            return
        module = self.modules.get(name)
        if module is None:
            # it failed to load; now it's off instead of an error
            errors = [error for error in self.plugin_load_errors if error[0] == name]
            if errors:
                self.disabled_plugin_sources[name] = (errors[0][1], errors[0][2])
                self.plugin_load_errors = [error for error in self.plugin_load_errors
                                           if error[0] != name]
            return
        if getattr(module, 'persistent', False):
            self.save_plugin_states()
        on_close = getattr(module, 'on_close', None)
        if on_close is not None:
            try:
                on_close()
            except Exception as error:
                # a broken plugin must not stop it from being turned off
                self.log_error(f'plugin {name!r} failed to close: {error}')
        self.remove_tools_menu_group(name)
        del self.modules[name]
        self.disabled_plugin_sources[name] = self.plugin_sources.pop(name, ('unknown', ''))
        if name in self.user_tool_names:
            self.user_tool_names.remove(name)
        self.log_info(f'turned off plugin {name!r}')

    def _enable_plugin(self, name: str) -> bool:
        """loads a turned-off plugin (menus, preferences, saved state); True if it loaded"""
        if name in self.modules:
            return True
        source = self.disabled_plugin_sources.get(name, ('', ''))[0]
        if not source:
            # a failed plugin: try it again
            errors = [error for error in self.plugin_load_errors if error[0] == name]
            source = errors[0][1] if errors else ''
        self.plugin_load_errors = [error for error in self.plugin_load_errors if error[0] != name]
        if source == 'user tool':
            user_tools = read_user_tools(self.user_tools_filename, log=self.log)
            if name in user_tools and not user_tools[name].get('enabled', True):
                user_tools[name]['enabled'] = True
                write_user_tools(user_tools, self.user_tools_filename)
            # also adds the menus, preferences, and saved state
            self.load_user_tools()
            return name in self.modules

        self.disabled_plugin_sources.pop(name, None)
        if source == 'pyNastran' and name in self.builtin_plugin_files:
            plugin_file, class_name = self.builtin_plugin_files[name]
            is_loaded = self._load_builtin_plugin(name, plugin_file, class_name)
        elif source == 'package' and name in self.plugin_entry_points:
            is_loaded = self._load_entry_point_plugin(name, self.plugin_entry_points[name])
        else:
            self.log_error(f'plugin {name!r} is unknown; it can\'t be loaded')
            return False
        if not is_loaded:
            return False
        if hasattr(self, 'menu_tools'):
            self._add_plugin_actions(name)
            self.update_tools_menu()
        self.update_plugin_preferences([name])
        self.restore_plugin_states([name])
        self.log_info(f'turned on plugin {name!r}')
        return True

    def on_show_loaded_plugins(self) -> LoadedPluginsWindow:
        """
        shows the plugins: a table (on/off checkbox, name, path) and the
        read-only details (Tools > Loaded Plugins...)
        """
        window = LoadedPluginsWindow(self, font_size=self.settings.font_size, win_parent=self)
        window.show()
        return window

    def on_set_user_tools(self) -> None:
        """opens the user-defined tools menu (Tools > User Tools...)"""
        data = {
            'font_size': self.settings.font_size,
            'filename': self.user_tools_filename,
            'user_tools': read_user_tools(self.user_tools_filename, log=self.log),
        }
        window = UserToolsWindow(data, win_parent=self)
        window.show()

    def load_user_formats(self, user_formats_filename: Optional[str]=None,
                          update_formats: bool=True) -> list[str]:
        """
        Adds the user-defined formats (``~/pynastrangui_formats.json``) to
        the built-in formats and rebuilds the supported formats.

        Parameters
        ----------
        user_formats_filename : str; default=None -> self.user_formats_filename
            the json file
        update_formats : bool; default=True
            rebuild the supported formats; False at startup, where the
            enabled formats (Preferences) aren't loaded yet

        Returns
        -------
        user_format_names : list[str]
            the user formats that loaded

        Notes
        -----
        A user format with the same name as a built-in format
        (e.g., cart3d) overwrites the built-in format.

        """
        if user_formats_filename is None:
            user_formats_filename = self.user_formats_filename
        self.user_formats_filename = user_formats_filename
        user_formats = read_user_formats(user_formats_filename, log=self.log)
        user_class_map = load_user_format_classes(user_formats, self.log)

        # don't modify the module-level CLASS_MAP; reloading starts from the built-ins
        # the built-in classes are only imported when used (e.g., enabled)
        self.format_class_map = FormatClassMap(user_class_map)

        all_fmt_order = list(self.base_fmt_order)
        for name in user_class_map:
            if name not in all_fmt_order:
                all_fmt_order.append(name)
        self.all_fmt_order = all_fmt_order
        if update_formats:
            self.update_formats()

        user_format_names = list(user_class_map)
        if user_format_names:
            self.log_info(f'loaded user formats {user_format_names} from {user_formats_filename}')
        return user_format_names

    def is_format_enabled(self, fmt: str) -> bool:
        """
        Is the format enabled (Preferences "Formats" tab)?

        DEV formats default to the DEV flag; others default to enabled.
        ``nastran_aero`` requires ``nastran`` or ``nastranv`` to be enabled
        (unless overridden as a user format).
        """
        if (fmt == 'nastran_aero'
                and fmt not in getattr(self.format_class_map, 'overrides', {})
                and not (self.is_format_enabled('nastran') or self.is_format_enabled('nastranv'))):
            return False
        return self.settings.format_enabled.get(fmt, is_format_enabled_by_default(fmt))

    def get_format_preferences(self) -> list[tuple[str, bool, bool]]:
        """gets [(fmt, is_enabled, is_enabled_by_default), ...] for the preferences menu"""
        return [(fmt, self.is_format_enabled(fmt), is_format_enabled_by_default(fmt))
                for fmt in self.all_fmt_order]

    def update_formats(self) -> None:
        """rebuilds the supported formats from the enabled formats"""
        self.fmt_order = [fmt for fmt in self.all_fmt_order
                          if self.is_format_enabled(fmt)]
        self.build_fmts(self.fmt_order, stop_on_failure=False)

    def reload_formats(self) -> list[tuple[str, bool, bool]]:
        """
        Rebuilds the format class map (Preferences "Reload Formats").

        Re-reads the user formats json, retries the built-in formats with
        a missing dependency, and rebuilds the supported formats.

        Returns
        -------
        format_preferences : list[tuple[str, bool, bool]]
            [(fmt, is_enabled, is_enabled_by_default), ...] for the preferences menu

        Notes
        -----
        A successfully imported module isn't re-imported, so edits to a
        converter's source still require a restart.
        """
        reset_missing_formats()
        self.load_user_formats(self.user_formats_filename, update_formats=True)
        self.log_info(f'reloaded formats; supported_formats={self.supported_formats}')
        return self.get_format_preferences()

    def on_set_user_formats(self) -> None:
        """opens the user-defined formats menu"""
        data = {
            'font_size': self.settings.font_size,
            'filename': self.user_formats_filename,
            'user_formats': read_user_formats(self.user_formats_filename, log=self.log),
        }
        window = UserFormatsWindow(data, win_parent=self)
        window.show()

    def _check_for_latest_version(self, check: bool=True) -> bool:
        """
        checks the website for information regarding the latest gui version

        Looks for:
            ## pyNastran v0.7.2 has been Released (4/25/2015)
        """
        #import time
        #time0 = time.time()
        version_latest, unused_version_current, is_newer = check_for_newer_version()
        if is_newer and check:
            url = pyNastran.__website__
            win = DownloadWindow(url, version_latest, win_parent=self)
            win.show()
            return True
        #dt = time.time() - time0
        #print('dt_version_check = %.2f' % dt)
        return False

    def mousePressEvent(self, event):
        if not self.run_vtk:
            return
        #print('press x,y = (%s, %s)' % (ev.x(), ev.y()))
        if self.is_pick:
            #self.___saveX = ev.x()
            #self.___saveY = ev.y()
            pass
        else:
            self.vtk_interactor.mousePressEvent(event)

    #def LeftButtonPressEvent(self, ev):

    def mouseReleaseEvent(self, event):
        #print('release x,y = (%s, %s)' % (ev.x(), ev.y()))
        if self.is_pick:
            pass
        else:
            self.vtk_interactor.mousePressEvent(event)

    def open_website(self):
        """loads the pyNastran main website"""
        self._openbrowswer(pyNastran.__website__)

    def open_docs(self):
        """loads the pyNastran docs website"""
        url = pyNastran.__docs__
        try:
            urllib.request.urlopen(url)
        except (urllib.error.HTTPError, urllib.error.URLError):
            return
        self._openbrowswer(url)

    def open_issue(self):
        """loads the pyNastran issue tracker"""
        self._openbrowswer(pyNastran.__issue__)

    def open_discussion_forum(self):
        """loads the pyNastran discussion forum website"""
        self._openbrowswer(pyNastran.__discussion_forum__)

    def _openbrowswer(self, url):
        """opens a URL"""
        if self.is_gui:
            webbrowser.open(url)

    def about_dialog(self):
        """Display about dialog"""
        data = {
            'font_size': self.settings.font_size,
        }
        win = AboutWindow(data, win_parent=self, show_tol=True)
        win.show()

    def on_reload(self):
        """
        Runs the reload button.

        Reload allows you to edit the input model and "reload" the data
        without having to go to the pulldown menu, preserving previous
        settings (camera, results files, active result case(s), geometry
        properties, coordinate system visibility, and active group).
        If you don't like this behavior, implement the self.on_reload_nastran()
        or similar method for a given format.
        """
        if getattr(self, '_is_loading', False):
            self.log_warning('A file is already being loaded; please wait until it finishes.')
            return
        if self.infile_name is None or self.format is None:
            self.log_error('No model has been loaded to reload.')
            return

        camera = self.get_camera_data()
        prev_icase = self.icase
        prev_icase_fringe = self.icase_fringe
        prev_icase_disp = self.icase_disp
        prev_icase_vector = self.icase_vector
        prev_results_filenames = list(self.results_filenames)
        if not prev_results_filenames and self.out_filename is not None:
            prev_results_filenames = [self.out_filename]
        prev_geom_props = {
            key: deepcopy(prop) for key, prop in self.geometry_properties.items()
        }
        prev_axes_visible = {
            cid: bool(axis.GetVisibility()) for cid, axis in self.axes.items()
        }
        prev_group_active = self.group_active

        on_reload_name = 'on_reload_%s' % self.format
        model_obj = getattr(self.load_actions, 'model_objs', {}).get('main')
        if hasattr(self, on_reload_name):
            getattr(self, on_reload_name)()  # on_reload_nastran
        elif model_obj is not None and hasattr(model_obj, on_reload_name):
            getattr(model_obj, on_reload_name)()  # e.g. on_reload_usm3d
        else:
            is_failed = self.on_load_geometry(
                self.infile_name, self.format, stop_on_failure=False)
            if is_failed:
                return

        # reload any previously loaded results files that still exist on disk
        for res_filename in prev_results_filenames:
            if isinstance(res_filename, (str, os.PathLike)) and os.path.exists(res_filename):
                self.on_load_results(res_filename)

        # restore previous geometry properties for actors that still exist
        matching_props = {}
        for prop_name, old_prop in prev_geom_props.items():
            if prop_name in self.geometry_properties:
                new_prop = self.geometry_properties[prop_name]
                if type(old_prop) is type(new_prop):
                    matching_props[prop_name] = old_prop
        if matching_props:
            self.edit_geometry_properties_obj.on_update_geometry_properties(
                matching_props, write_log=False)
            self.edit_geometry_properties_obj._save_geometry_properties(matching_props)

        # restore coordinate system visibility for matching coordinate IDs
        for cid, is_visible in prev_axes_visible.items():
            if cid in self.axes:
                self.axes[cid].SetVisibility(is_visible)

        # restore active group if it still exists in the reloaded model
        if prev_group_active != 'main' and prev_group_active in self.groups:
            self.post_group_by_name(prev_group_active)

        if self.out_filename is None:
            msg = '%s - %s' % (self.format, self.infile_name)
        else:
            msg = '%s - %s - %s' % (self.format, self.infile_name, self.out_filename)
        self.window_title = msg
        self.log_command('self.on_reload()')

        # restore previous active result case(s) safely
        if prev_icase in self.result_cases:
            self.cycle_results(prev_icase)
        elif prev_icase_fringe is not None and prev_icase_fringe in self.result_cases:
            self.cycle_results(prev_icase_fringe)
        if (prev_icase_disp is not None and prev_icase_disp in self.result_cases
                and self.icase_disp != prev_icase_disp):
            self._set_case(
                self.result_cases[prev_icase_disp][1][1],
                prev_icase_disp, explicit=True,
                is_fringe=False, is_disp=True, is_vector=False)
        if (prev_icase_vector is not None and prev_icase_vector in self.result_cases
                and self.icase_vector != prev_icase_vector):
            self._set_case(
                self.result_cases[prev_icase_vector][1][1],
                prev_icase_vector, explicit=True,
                is_fringe=False, is_disp=False, is_vector=True)

        self.on_set_camera_data(camera, show_log=False)

    def _save_settings(self):
        """writes the json file"""
        qsettings = QSettingsLike2(self.settings_filename)
        qsettings.clear()
        self.settings.save(qsettings)
        if hasattr(qsettings, 'save_json'):
            qsettings.save_json()

    def _read_plugin_states(self) -> dict[str, dict[str, Any]]:
        """the saved plugin states ({} for a missing/bad file)"""
        filename = self.plugin_states_filename
        if not os.path.exists(filename):
            return {}
        try:
            with open(filename, 'r', encoding='utf-8') as json_file:
                states = json.load(json_file)
        except (OSError, ValueError) as error:
            # a bad file must not keep the GUI from opening
            self.log_error(f'failed to read the plugin states {filename}; {error}')
            return {}
        if not isinstance(states, dict):
            self.log_error(f'{filename}: expected a {{plugin: state}} dict; ignoring it')
            return {}
        return states

    def restore_plugin_states(self, names: Optional[list[str]]=None) -> list[str]:
        """
        Sends the saved data to the persistent plugins' ``set_state``

        Parameters
        ----------
        names : list[str]; default=None -> all plugins
            the plugins to restore (e.g., the ones just loaded)

        Returns
        -------
        restored : list[str]
            the persistent plugins that were sent a state ({} if none was
            saved)
        """
        if names is None:
            names = list(self.modules)
        states = self._read_plugin_states()
        restored = []
        for name in names:
            module = self.modules.get(name)
            if not getattr(module, 'persistent', False):
                continue
            state = states.get(name, {})
            try:
                module.set_state(state if isinstance(state, dict) else {})
            except Exception as error:
                # a broken plugin must not keep the GUI from opening
                self.log_error(f'plugin {name!r}: set_state failed; {error}')
                continue
            restored.append(name)
        return restored

    def save_plugin_states(self) -> bool:
        """
        Writes the persistent plugins' ``get_state`` to
        ``plugin_states_filename``

        Returns
        -------
        is_saved : bool
            False if there are no persistent plugins (nothing is written) or
            the file couldn't be written

        Notes
        -----
        The states of plugins that aren't loaded now (e.g., a user tool that
        was turned off) are kept.  A plugin whose state isn't
        JSON-serializable is skipped (its old state is kept) and logged.
        """
        names = [name for name, module in self.modules.items()
                 if getattr(module, 'persistent', False)]
        if not names:
            return False
        states = self._read_plugin_states()
        for name in names:
            try:
                state = self.modules[name].get_state()
                json.dumps(state)
            except Exception as error:
                # a broken plugin/state must not stop the others from saving
                self.log_error(f'plugin {name!r}: get_state failed or not json; {error}')
                continue
            states[name] = state
        try:
            with open(self.plugin_states_filename, 'w', encoding='utf-8') as json_file:
                json.dump(states, json_file, indent=4)
        except OSError as error:
            self.log_error(f'failed to write the plugin states {self.plugin_states_filename}; {error}')
            return False
        return True

    def _close_plugins(self) -> None:
        """
        Saves the persistent plugins' states, then calls every plugin's
        ``on_close``, so plugin windows close with the main window (a
        parentless plugin window otherwise keeps the application running)
        """
        self.save_plugin_states()
        for name, module in self.modules.items():
            on_close = getattr(module, 'on_close', None)  # not every plugin is a Module
            if on_close is None:
                continue
            try:
                on_close()
            except Exception as error:
                # a broken plugin must not stop the GUI from closing
                self.log_error(f'plugin {name!r} failed to close: {error}')

    def closeEvent(self, *args):
        """
        Handling saving state before application when application is
        being closed.
        """
        if getattr(self, '_is_loading', False):
            # Never destroy the QMainWindow while a background QThread is still running.
            if args and hasattr(args[0], 'ignore'):
                args[0].ignore()
            self._close_after_load = True
            if hasattr(self, 'statusBar') and self.statusBar() is not None:
                self.statusBar().showMessage('Closing after load finishes...')
            return
        self._close_plugins()
        self._save_settings()
        if hasattr(self, 'split_view_manager'):
            self.split_view_manager.finalize()
        interactor = getattr(self, 'vtk_interactor', None)
        if interactor is not None and hasattr(interactor, 'Finalize'):
            interactor.Finalize()
        if not self.quit_on_close:
            # embedded in another tool's QApplication; just close this window
            return
        q_app = QApplication.instance()
        if q_app is None:
            sys.exit()
        q_app.quit()


# def load_module(loader):
#     if sys.version_info < (3, 15):
#         module = loader.load_module()
#     else:
#         module = loader.exec_module()
#     return module

def load_module_compat(loader, spec):
    # For Python 3.15 and newer
    if sys.version_info >= (3, 15):
        # 1. Create the module object from the spec
        module = importlib.util.module_from_spec(spec)
        # 2. Add it to sys.modules before executing it
        sys.modules[spec.name] = module
        # 3. Execute the module code in-place (returns None)
        loader.exec_module(module)
    else:
        # Fallback for older legacy setups
        module = loader.load_module(spec.name)
    return module


# def load_plugin_class(module_name: str, plugin_file: str, class_name: str,
#                       log: SimpleLogger):
#     """old code (doesn't work in python 3.15, but kept for legacy"""
#     loader = importlib.machinery.SourceFileLoader(module_name, plugin_file)
#     module = loader.load_module()
#     try:
#         my_class = getattr(module, class_name)
#     except AttributeError:
#         log.warning('Failed to load plugin %r because class %s doesnt exist' % (
#             module_name, class_name))
#         return
#     return my_class

