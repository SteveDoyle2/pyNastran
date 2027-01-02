# coding: utf-8
# pylint: disable=W0201,C0301
import os.path
import sys
import contextlib
import copy
import importlib.util
from math import ceil
from functools import partial
from collections import defaultdict
from typing import Callable, Optional, Any, cast

import numpy as np
from cpylog import SimpleLogger
from cpylog.html_utils import str_to_html

from pyNastran.gui.arg_handling import determine_format, determine_input_output_formats
from pyNastran.gui.qt_version import qt_int, qt_version

from qtpy import QtCore, QtGui #, API
from qtpy.QtGui import QTextCursor
from qtpy.QtWidgets import (
    QMessageBox, QWidget,
    QMainWindow, QDockWidget, QFrame, QHBoxLayout, QAction, QToolBar,
    QMenu, QToolButton, QMenuBar)
#QKeySequence = QtGui.QKeySequence
MenuTuple = tuple[QMenu, tuple[str, ...]]

from vtkmodules.vtkFiltersExtraction import vtkExtractSelection
from vtkmodules.vtkCommonDataModel import vtkSelection, vtkSelectionNode
from vtkmodules.vtkRenderingCore import vtkImageActor, vtkProperty
from vtkmodules.vtkIOImage import vtkJPEGReader, vtkPNGReader, vtkTIFFReader, vtkBMPReader

from pyNastran.gui.default_controls import BASE_TOOL_SHORTCUTS
from pyNastran.gui.utils.qt.qsettings import QSettingsLike
from pyNastran.gui.vtk_rendering_core import vtkCamera, vtkRenderer
import pyNastran
#print('qt_version = %r' % qt_version)

# vtk makes poor choices regarding the selection of a backend and has no way
# to work around it
from pyNastran.gui.utils.vtk.base_utils import VTK_VERSION_SPLIT
from pyNastran.gui.utils.vtk.vtk_utils import get_cell_point_ids
from .qt_files.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor

from pyNastran.utils import check_path
from pyNastran.utils.numpy_utils import integer_types

from .qt_files.gui_attributes import IS_CUTTING_PLANE
from .qt_files.gui_vtk_common import GuiVTKCommon
from .qt_files.scalar_bar import ScalarBar
from .qt_files.split_view import SplitViewManager

from .gui_objects.alt_geometry_storage import AltGeometry

from .menus.menu_layout import (
    MENU_KEY_ALIASES, NON_MENUBAR_KEYS, MenuLayout, check_layout, clean_separators, get_menu_key)
from .plugins.module import Module
from .menus.menus import (
    on_set_modify_groups, Group,
    ResultsSidebar,
    ApplicationLogWidget,
    PythonConsoleWidget)

from .menus.legend.write_gif import (
    setup_animation, update_animation_inputs, write_gif, make_two_sided,
    DEBUG_ANIMATION)
from .utils.vtk.animation_callback import AnimationCallback
from .utils.vtk.base_utils import numpy_to_vtk_idtype


#from pyNastran.gui.menus.multidialog import MultiFileDialog
from pyNastran.gui.formats import CLASS_MAP
from pyNastran.utils.numpy_utils import integer_types

Tool = tuple[str, str, str, str, str, Callable[..., Any], bool]
BANNED_SHORTCUTS: set[str] = set([])
IS_TABLES = importlib.util.find_spec('tables') is not None

from pyNastran.gui.gui_objects.settings import Settings, NFILES_TO_SAVE
from pyNastran.gui.gui_objects.gui_result import GuiResult # , NormalResult
from pyNastran.gui.gui_objects.displacements import (
    DisplacementResults, # ForceTableResults, ElementalTableResults,
)
from pyNastran.gui.gui_objects.vector_glyphs import get_vector_glyph_provider

#if qt_version == 'pyqt6':
    #def _update_shortcut(shortcut: str):
        #return QKeySequence(shortcut)
#else:
    #def _update_shortcut(shortcut: str):
        #return shortcut


# http://pyqt.sourceforge.net/Docs/PyQt5/multiinheritance.html
class GuiCommon(QMainWindow, GuiVTKCommon):
    """this class adds in interactive/menu capability into the GUI"""
    # emitted when an element is picked with the mouse (probe, highlight cell, or
    # ``mouse_actions.on_pick_element``): (element_id, cell_id, (x, y, z))
    element_picked = QtCore.Signal(int, int, object)
    node_picked = QtCore.Signal(int, int, object)
    # marshals HTML log writes from worker threads onto the Qt main thread
    _log_msg_signal = QtCore.Signal(str)

    def __init__(self, **kwds):
        """
        fmt_order, html_logging, inputs, parent=None,
        """
        # this will reset the background color/label color if things break
        #super(QMainWindow, self).__init__(self)
        if qt_version in {'pyqt5', 'pyqt6'}:
            super(GuiCommon, self).__init__(**kwds)
        elif qt_version in {'pyside2', 'pyside6'}:
            QMainWindow.__init__(self)
            GuiVTKCommon.__init__(self, **kwds)
        else:  #: pragma: no cover
            raise NotImplementedError(qt_version)

        self.format_class_map = CLASS_MAP
        fmt_order = kwds['fmt_order']
        inputs = kwds['inputs']

        #self.app = inputs['app']
        #del inputs['app']

        if inputs['log'] is not None:
            html_logging = False
        else:
            html_logging = kwds['html_logging']
        del kwds['html_logging']

        #-----------------------------------------------------------------------
        self._active_background_image = None
        self.reset_settings = False
        self.fmt_order = fmt_order
        self.base_window_title = f'pyNastran v{pyNastran.__version__}'

        #defaults
        self.wildcard_delimited = 'Delimited Text (*.txt; *.dat; *.csv)'

        # initializes tools/checkables
        #self.set_tools()

        self.html_logging = html_logging
        self._startup_log_messages: Optional[list[tuple[str, str, int, str]]] = None
        self._log_msg_signal.connect(self._log_msg, QtCore.Qt.QueuedConnection)
        self.execute_python = True

        # inputs a tool that embeds the GUI can set:
        #   settings_filename : the settings json (None: ~/pyNastranGUI.json)
        #   quit_on_close : closing the window quits the QApplication
        self.settings_filename: Optional[str] = inputs.get('settings_filename')
        self.quit_on_close: bool = inputs.get('quit_on_close', True)

        self.scalar_bar = ScalarBar(self.settings)
        self.split_view_manager = SplitViewManager(self)
        self._pane_animations: dict[int, AnimationCallback] = {}
        self._animation_timer: Optional[QtCore.QTimer] = None

        # in,lb,s
        self.input_units = ['', '', ''] # '' means not set
        self.display_units = ['', '', '']
        self.setAcceptDrops(True)

    def dragEnterEvent(self, event):
        if event.mimeData().hasUrls():
            event.accept()
        else:
            event.ignore()

    def dropEvent(self, event):
        filenames = [url.toLocalFile() for url in event.mimeData().urls()]
        if not filenames:
            return
        filename = filenames[0]
        if filename.lower().endswith('.pynas'):
            self.log.info(f'Dropped file: {filename}')
            self.on_load_pynas(filename)
            return
        format = ''

        # get format of primary file
        formats = determine_input_output_formats(
            self.log, filenames, allowed_formats=self.fmt_order)
        if len(formats) == 0:
            self.log.warning(f'Dropped file: {filename}')
            return

        try:
            format = determine_format(filename, allowed_formats=self.fmt_order)
        except Exception as error:
            self.log_error(str(error))
            self.log_error(f'problem determining format: {filename}')

        # TODO: add popups
        # 1. if no input file:
        #  - load the specified format
        # 2. if input specified and format doesn't match:
        #  - load the specified format
        # 3. if input specified and format matches:
        #  - pop window (geometry/results); results is default
        #
        if format != self.format:  # 1, 2
            self.log.info(f'Dropped file: {filename}')
            self.on_load_geometry(filename, geometry_format=format)
            return
        else:
            #self.format, self.infile_name, self.out_filename
            for filename in filenames:
                self.log.info(f'Dropped file: {filename}')
                self.on_load_results(filename)

    #def dragEnterEvent(self, e):
        #print(e)
        #print('drag event')
        #if e.mimeData().hasFormat('text/plain'):
            #e.accept()
        #else:
            #e.ignore()

    #def dropEvent(self, e):
        #print(e)
        #print('drop event')

    def init_ui(self):
        """
        Initialize user interface

        +--------------+
        | Window Title |
        +--------------+----------------+
        |  Menubar                      |
        +-------------------------------+
        |  Toolbar                      |
        +---------------------+---------+
        |                     |         |
        |                     |         |
        |                     | Results |
        |       VTK Frame     |  Dock   |
        |                     |         |
        |                     |         |
        +---------------------+---------+
        |                               |
        |      HTML Logging Dock        |
        |                               |
        +-------------------------------+
        """
        settings: Settings = self.settings

        #self.resize(1100, 700)
        self.statusBar().showMessage('Ready')

        # windows title and application icon
        self.setWindowTitle('Statusbar')
        if self._logo is not None:
            self.setWindowIcon(QtGui.QIcon(self._logo))
        self.window_title = self.base_window_title

        #=========== Results widget ===================
        self.res_dock = QDockWidget('Results', self)
        self.res_dock.setObjectName('results_obj')
        #self.res_widget = QtGui.QTextEdit()
        #self.res_widget.setReadOnly(True)
        #self.res_dock.setWidget(self.res_widget)

        self.res_widget = ResultsSidebar(
            self,
            left_click_callback=self._set_methods_by_icase,
            include_vector_checks=True,
            use_new_sidebar=settings.use_new_sidebar,
        )
        #self.res_widget.update_results(data)
        #self.res_widget.setWidget(sidebar)

        self.res_dock.setWidget(self.res_widget)

        self.addDockWidget(QtCore.Qt.RightDockWidgetArea, self.res_dock)
        self.create_log_python_docks()
        #===============================================

        self.run_vtk = True
        if self.run_vtk:
            self.scalar_bar.update_position(
                is_horizontal=settings.is_horizontal_scalar_bar)
            self._create_vtk_objects()
        self._build_menubar()
        #self._hide_menubar()

        if self.run_vtk:
            self.build_vtk_frame()

        #compassRepresentation = vtkCompassRepresentation()
        #compassWidget = vtkCompassWidget()
        #compassWidget.SetInteractor(self.vtk_interactor)
        #compassWidget.SetRepresentation(compassRepresentation)
        #compassWidget.EnabledOn()

    def create_log_python_docks(self):
        """
        Creates the
         - HTML Log dock
         - Python Console dock
        """
        #=========== Logging widget ===================

        if self.html_logging is True:
            self.log_dock_widget = ApplicationLogWidget(self)
            self.log_widget = self.log_dock_widget.log_widget
            self.log_dock_widget.setVisible(self.settings.log_dock_visible)
            self.addDockWidget(QtCore.Qt.BottomDockWidgetArea, self.log_dock_widget)
        else:
            self.log_widget = self.log

        if self.execute_python:
            self.python_dock_widget = PythonConsoleWidget(self)
            self.python_dock_widget.setObjectName('python_console')
            self.python_dock_widget.setVisible(self.settings.python_dock_visible)
            self.addDockWidget(QtCore.Qt.BottomDockWidgetArea, self.python_dock_widget)

    def reset_window_visibility(self) -> None:
        """
        Shows/hides the docked windows and toolbars (Window menu) like a
        new GUI (Preferences -> Default).

        Shown: Results sidebar, Application Log, toolbar, Nastran toolbar
        (if a Nastran model is loaded).  Hidden: Python Console.
        """
        settings = self.settings
        self.res_dock.setVisible(True)
        if hasattr(self, 'toolbar'):
            self.toolbar.setVisible(True)
        if hasattr(self, 'nastran_toolbar') and self.actions['nastran'].isVisible():
            # the action is hidden when another format is loaded
            self.nastran_toolbar.setVisible(True)
        if self.html_logging is True:
            self.log_dock_widget.setVisible(settings.log_dock_visible)
        if self.execute_python:
            self.python_dock_widget.setVisible(settings.python_dock_visible)

    def _on_execute_python_button(self, clear=False):
        """executes the docked python console"""
        try:
            enter_data = self.python_dock_widget.enter_data
        except Exception as error:
            self.log_error(str(error))
            self.log_error('problem getting enter_data from python console')
            return
        txt = str(enter_data.toPlainText()).rstrip()
        is_passed = self._execute_python_code(txt)
        if is_passed and clear:
            enter_data.clear()

    def set_tools(self,
                  tools: Optional[list[tuple[str, str, str, Optional[str], str, Callable]]]=None,
                  checkables: Optional[dict[str, bool]]=None):
        """Creates the GUI tools"""
        if checkables is None:
            checkables = {
                # name, is_checked
                'show_info' : True,
                'show_debug' : True,
                'show_command' : True,
                'show_warning' : True,
                'show_error' : True,
                'anti_alias_0' : True,
                'anti_alias_1' : False,
                'anti_alias_2' : False,
                'anti_alias_4' : False,
                'anti_alias_8' : False,

                'rotation_center' : False,
                'measure_distance' : False,
                'probe_result' : False,
                'probe_result_all' : False,
                'highlight_cell' : False,
                'highlight_node' : False,
                'area_pick' : False,
                'polygon_pick' : False,
                'pick_visible' : False,
                'highlight' : False,
                'zoom' : False,
                'show_ruler' : False,
                'split_view_1' : True,
                'split_view_2v' : False,
                'split_view_2h' : False,
                'split_view_4' : False,
                'split_view_sync_cameras' : False,
            }

        is_visible = True
        #                   flag,label,picture,shortcut,tooltip             func
        file_tools: list[tuple[str, str, str, str, Callable]] = []
        if tools is None:
            recent_file_tools: list[Tool] = self.get_recent_file_tools(self.settings.recent_files)

            file_tools += [
                # flag,  label,   picture,     tooltip             func
                ('exit', '&Exit', 'texit.png', 'Exit application', self.closeEvent, is_visible),

                ('reload',               'Reload Model...',           'treload.png',       'Remove the model and reload the same geometry file', self.on_reload, is_visible),
                ('load_geometry',        'Load &Geometry...',         'load_geometry.png', 'Loads a geometry input file', self.on_load_geometry, is_visible),
                ('load_results',         'Load &Results...',          'load_results.png',  'Loads a results file', self.on_load_results, is_visible),
                ('load_pynas',           'Open Session...',           '',                  'Opens a saved pyNastranGUI session (.pynas)', self.on_load_pynas, IS_TABLES),
                ('save_pynas',           '&Save',                     '',                  'Saves the current GUI session (.pynas)', self.on_save_pynas, IS_TABLES),
                ('save_pynas_as',        'Save &As...',               '',                  'Saves the current GUI session to a new .pynas file', self.on_save_pynas_as, IS_TABLES),
                ('load_csv_user_geom',   'Load CSV User Geometry...', '',                  'Loads custom geometry file', self.on_load_user_geom, is_visible),
                ('load_csv_user_points', 'Load CSV User Points...',   'user_points.png',   'Loads CSV points', self.on_load_csv_points, is_visible),
                ('load_custom_result',   'Load Custom Results...',    '',                  'Loads a custom results file', self.on_load_custom_results, is_visible),

                ('save_vtk',      'VTK...',             '',             'Export a VTK file', self.on_save_vtk, is_visible),
                ('export_3d',     '3D...',              '',             'Export interactive 3D HTML, glTF/GLB, or VTK', self.on_export_3d, is_visible),
                ('export_recipe', 'Headless Recipe...', '',             'Export the current view as a headless JSON recipe', self.on_export_recipe, is_visible),
                ('script',        'Run Script...',             'python48.png', 'Runs a Python script (.py) or headless recipe (.json)', self.on_run_script, is_visible),
            ] + recent_file_tools
            # User Formats... lives on the Preferences "Formats" tab

            tools: list[tuple[str, str, str, str, Callable]] = [
                # labels
                ('label_clear', 'Clear Current Labels', '', 'Clear current labels', self.clear_labels, is_visible),
                ('label_reset', 'Clear All Labels',     '', 'Clear all labels',     self.reset_labels, is_visible),
                ('min',         'Min',                  '', 'Show/Hide Min Label',  self.view_actions.on_show_hide_min_actor, is_visible),
                ('max',         'Max',                  '', 'Show/Hide Max Label',  self.view_actions.on_show_hide_max_actor, is_visible),

                # view
                ('wireframe',  'Wireframe Model',      'twireframe.png', 'Show Model as a Wireframe Model', self.on_wireframe, is_visible),
                ('surface',    'Surface Model',        'tsolid.png',     'Show Model as a Surface Model', self.on_surface, is_visible),
                ('screenshot', 'Take a Screenshot...', 'tcamera.png',    'Take a Screenshot of current view', self.tool_actions.on_take_screenshot, is_visible),

                # split view
                ('split_view_1',  '1 View',               '', 'Single viewport',                    lambda: self.set_split_view('1'), is_visible),
                ('split_view_2v', '2 Views (Vertical)',   '', 'Two side-by-side viewports',         lambda: self.set_split_view('2v'), is_visible),
                ('split_view_2h', '2 Views (Horizontal)', '', 'Two stacked viewports',              lambda: self.set_split_view('2h'), is_visible),
                ('split_view_4',  '4 Views',              '', 'Four viewports (clockwise 1-2-3-4)', lambda: self.set_split_view('4'), is_visible),
                ('split_view_sync_cameras', 'Sync Cameras', '', 'Synchronize cameras across split views', self.on_toggle_sync_cameras, is_visible),

                # geometry
                # Geometry:
                #  - Create
                #  - Modify
                ('geometry', 'Geometry', 'geometry.png', 'Geometry', self.geometry_obj.show, is_visible),
                #
                # core menus
                ('legend',             'Modify Legend...',           'legend.png',      'Set Legend', self.legend_obj.set_legend_menu, is_visible),
                ('show_ruler',         'Show Ruler',                 '',                'Show/Hide the physical ruler', self.on_show_ruler, is_visible),
                ('animation',          'Create Animation...',        'animation.png',   'Create Animation', self.legend_obj.set_animation_menu, is_visible),
                ('calculator',         'Result Calculator...',       '',                'Create results from expressions of other results', self.calculator_obj.set_calculator_menu, is_visible),
                ('clipping',           'Set Clipping...',            '',                'Set Clipping', self.clipping_obj.set_clipping_menu, is_visible),
                ('set_preferences',    'Preferences...',             'preferences.png', 'Set GUI Preferences', self.preferences_obj.set_preferences_menu, is_visible),
                ('geo_properties',     'Edit Geometry Properties...', '',               'Change Model Color/Opacity/Line Width', self.edit_geometry_properties_obj.edit_geometry_properties, is_visible),
                ('map_element_fringe', 'Map Element Fringe',          '',               'Map Elemental Centroidal Fringe Result to Nodes', self.map_element_centroid_to_node_fringe_result, is_visible),

                #('axis', 'Show/Hide Axis', 'axis.png', None, 'Show/Hide Global Axis', self.on_show_hide_axes),

                # groups
                # show/hide
                ('model_browser',     'Model Browser...',  '', 'Show/Hide elements by property, material, element type, or include file', self.model_browser_obj.show_menu, is_visible),
                ('goto_id',           'Go To ID...',       '', 'Find, label, and center on node/element ids', self.goto_id_obj.set_menu, is_visible),
                ('model_check',       'Model Check...',    '', 'Find disconnected/unconstrained parts and coincident nodes of the shown elements', self.model_check_obj.show_menu, is_visible),
                ('show_all_elements', 'Show All Elements', '', 'Show every element (undoes Hide/Show Only)', self.visibility_actions.show_all_elements, is_visible),

                ('modify_groups',                     'Modify Groups...',                '', 'Create/Edit/Delete Groups', self.on_set_modify_groups, is_visible),
                ('create_groups_by_visible_result',   'Create Groups By Visible Result', '', 'Create Groups', self.create_groups_by_visible_result, is_visible),
                ('create_groups_by_property_id',      'Create Groups By Property ID',    '', 'Create Groups', self.create_groups_by_property_id, is_visible),
                ('create_groups_by_model_group',      'Create Groups By Model Group',    '', 'Create Groups', self.create_groups_by_model_group, is_visible),
                #('create_list', 'Create Lists through Booleans', '', None, 'Create List', self.create_list),

                # logging
                ('show_info',    'Show INFO',    'show_info.png',    'Show "INFO" messages', self.on_show_info, is_visible),
                ('show_debug',   'Show DEBUG',   'show_debug.png',   'Show "DEBUG" messages', self.on_show_debug, is_visible),
                ('show_command', 'Show COMMAND', 'show_command.png', 'Show "COMMAND" messages', self.on_show_command, is_visible),
                ('show_warning', 'Show WARNING', 'show_warning.png', 'Show "COMMAND" messages', self.on_show_warning, is_visible),
                ('show_error',   'Show ERROR',   'show_error.png',   'Show "COMMAND" messages', self.on_show_error, is_visible),

                # zoom
                ('magnify', 'Zoom In', 'plus_zoom.png',  'Increase Magnfication', self.on_increase_magnification, is_visible),
                ('shrink', 'Zoom Out', 'minus_zoom.png', 'Decrease Magnfication', self.on_decrease_magnification, is_visible),

                # rotation
                ('rotate_clockwise',  'Rotate Clockwise',         'tclock.png',  'Rotate Clockwise', self.on_rotate_clockwise, is_visible),
                ('rotate_cclockwise', 'Rotate Counter-Clockwise', 'tcclock.png', 'Rotate Counter-Clockwise', self.on_rotate_cclockwise, is_visible),


                #('cell_pick', 'Cell Pick', '', 'c', 'Centroidal Picking', self.on_cell_picker),
                #('node_pick', 'Node Pick', '', 'n', 'Nodal Picking', self.on_node_picker),

                # help
                ('website',          'Open pyNastran Website...',       '',           'Open the pyNastran website', self.open_website, is_visible),
                ('docs',             'Open pyNastran Docs Website...',  '',           'Open the pyNastran documentation website', self.open_docs, is_visible),
                ('report_issue',     'Report a Bug/Feature Request...', '',           'Open the pyNastran issue tracker', self.open_issue, is_visible),
                ('discussion_forum', 'Discussion Forum Website...',     '',           'Open the discussion forum to ask questions', self.open_discussion_forum, is_visible),
                ('about',            'About pyNastran GUI...',          'tabout.png', 'About pyNastran GUI and help on shortcuts', self.about_dialog, is_visible),

                # camera
                ('view',         'Camera Views...',   'view.png',     'Save and restore camera views', self.camera_obj.set_camera_menu, is_visible),
                ('camera_reset', 'Reset Camera View', 'trefresh.png', 'Reset the camera view to default', self.on_reset_camera, is_visible),

                # results
                ('cycle_results',  'Cycle Results', 'cycle_results.png',  'Changes the result case', self.on_cycle_results, is_visible),
                ('rcycle_results', 'Cycle Results', 'rcycle_results.png', 'Changes the result case', self.on_rcycle_results, is_visible),

                # view actions
                ('back_view',   'Back View',   'back.png',   'Flips to +X Axis', lambda: self.view_actions.update_camera('+x'), is_visible),
                ('right_view',  'Right View',  'right.png',  'Flips to +Y Axis', lambda: self.view_actions.update_camera('+y'), is_visible),
                ('top_view',    'Top View',    'top.png',    'Flips to +Z Axis', lambda: self.view_actions.update_camera('+z'), is_visible),
                ('front_view',  'Front View',  'front.png',  'Flips to -X Axis', lambda: self.view_actions.update_camera('-x'), is_visible),
                ('left_view',   'Left View',   'left.png',   'Flips to -Y Axis', lambda: self.view_actions.update_camera('-y'), is_visible),
                ('bottom_view', 'Bottom View', 'bottom.png', 'Flips to -Z Axis', lambda: self.view_actions.update_camera('-z'), is_visible),

                ('edges',       'Show/Hide Edges',   'tedges.png',       'Show/Hide Model Edges', self.on_flip_edge_visibility, is_visible),
                ('edges_black', 'Color Edges Black', 'tedges_color.png', 'Set Edge Color to Color/Black', self.on_flip_edge_color, is_visible),
                ('anti_alias_0', 'Off',              '',                 'Disable Anti-Aliasing',   lambda: self.on_set_anti_aliasing(0), is_visible),
                ('anti_alias_1', '1x',               '',                 'Set Anti-Aliasing to 1x', lambda: self.on_set_anti_aliasing(1), is_visible),
                ('anti_alias_2', '2x',               '',                 'Set Anti-Aliasing to 2x', lambda: self.on_set_anti_aliasing(2), is_visible),
                ('anti_alias_4', '4x',               '',                 'Set Anti-Aliasing to 4x', lambda: self.on_set_anti_aliasing(4), is_visible),
                ('anti_alias_8', '8x',               '',                 'Set Anti-Aliasing to 8x', lambda: self.on_set_anti_aliasing(8), is_visible),

                # mouse buttons
                ('rotation_center',  'Set the Rotation Center', 'trotation_center.png', 'Pick a node for the rotation center/focal point', self.mouse_actions.on_rotation_center, is_visible),
                ('measure_distance', 'Measure Distance',        'measure_distance.png', 'Measure the distance between two nodes', self.mouse_actions.on_measure_distance, is_visible),
                ('highlight_cell',   'Highlight Cell',          '',                     'Highlight a single cell', self.mouse_actions.on_highlight_cell, is_visible),
                ('highlight_node',   'Highlight Node',          '',                     'Highlight a single node', self.mouse_actions.on_highlight_node, is_visible),

                # name, gui_name, png, shortcut, desc, func
                ('probe_result',       'Probe the model and mark it with the value of a node/element', 'tprobe.png', 'Probe the displayed result', self.mouse_actions.on_probe_result, is_visible),
                ('quick_probe_result', 'Quick Probe',                                                  '',           'Probe the displayed result', self.mouse_actions.on_quick_probe_result, is_visible),

                #Probe all the results at the given location (slow!)
                ('probe_result_all',       'Probe All Results', 'tprobe_all.png', 'Probe results for all cases', self.mouse_actions.on_probe_result_all, is_visible),
                ('quick_probe_result_all', 'Quick Probe All',   '',               'Probe all cases', self.mouse_actions.on_quick_probe_result_all, is_visible),

                ('zoom', 'Zoom', 'zoom.png', 'Zoom In', self.mouse_actions.on_zoom, is_visible),

                # font size
                ('font_size_increase', 'Increase Font Size', 'text_up.png',   'Increase Font Size', self.on_increase_font_size, is_visible),
                ('font_size_decrease', 'Decrease Font Size', 'text_down.png', 'Decrease Font Size', self.on_decrease_font_size, is_visible),

                # picking
                ('area_pick',                'Area Pick',               'tarea_pick.png', 'Get a list of nodes/elements inside a box', self.mouse_actions.on_area_pick, is_visible),
                ('polygon_pick',             'Polygon Pick',            'tarea_pick.png', 'Get a list of nodes/elements inside a freehand polygon', self.mouse_actions.on_polygon_pick, is_visible),
                ('pick_visible',             'Pick Front Face Only',    '',               'Only pick visible (front-face) nodes/elements during Area/Polygon Pick', self.mouse_actions.on_pick_visible, is_visible),
                ('highlight',                'Highlight', 'thighlight.png', 'Highlight a list of nodes/elements', self.mouse_actions.on_highlight, is_visible),
                ('highlight_nodes_elements', 'Highlight', 'thighlight.png', 'Highlight a list of nodes/elements', self.highlight_obj.set_menu, is_visible),
                ('mark_nodes_elements',      'Mark',      'tmark.png',      'Mark a list of nodes/elements', self.mark_obj.set_menu, is_visible),
            ]

        if hasattr(self, 'cutting_plane_obj'):
            tools.append(('cutting_plane', 'Cutting Plane...', 'cutting_plane.png', 'Create Cutting Plane', self.cutting_plane_obj.set_cutting_plane_menu, is_visible))

        if ('nastran' in self.fmt_order or 'nastranv' in self.fmt_order) and 'nastran_toolbar' not in getattr(self, 'modules', {}):
            # Fallback when GuiCommon is instantiated without plugins (e.g., unit tests);
            # in MainWindow, NastranToolbarPlugin registers these actions.
            tools += [
                ('caero',       'Show/Hide CAERO Panels', '', 'Show/Hide CAERO Panel Outlines', self.toggle_caero_panels, is_visible),
                ('caero_boxes', 'Toggle CAERO Boxes', '', 'Show/Hide CAERO Box Outlines', self.toggle_caero_boxes, is_visible),
                ('conm2', 'Toggle CONM2s', '', 'Show/Hide CONM2s', self.toggle_conms, is_visible),
                ('scale_conm2', 'Scale Masses', '', 'Draw the masses (CONM2/CMASS) as spheres sized by mass, or as points', self.toggle_mass_scaling, is_visible),
            ]
        tools2 = tools_to_shortcut_tools(file_tools + tools)
        self.tools: list[Tool] = tools2
        self.checkables: dict[str, bool] = checkables

    def get_recent_file_tools(self, recent_files: list[tuple[str, str]],
                              ) -> list[Tool]:
        """
        file1, file2 are 1-based
        shortcuts are 1-based Control+1

        It's assumed that the files are already filtered
        """
        is_visible = True
        recent_file_tools = []
        ifile = -1
        for ifile, (fname, geometry_format) in enumerate(recent_files):
            if ifile == NFILES_TO_SAVE:
                break
            label = fname
            tooltip = f'Load {fname}'
            image = ''
            shortcut = f'Ctrl+{ifile+1}'
            func = partial(self.on_load_geometry, fname, geometry_format)
            #print(f'ifile={ifile} shortcut={shortcut}')
            file_tool = (f'file{ifile+1:d}', label, image, shortcut, tooltip, func, is_visible)
            recent_file_tools.append(file_tool)

        # add the tools that are not shown (until you load a new model)
        if len(recent_file_tools) < NFILES_TO_SAVE:
            is_visible = False
            for jfile in range(ifile+1, NFILES_TO_SAVE):
                label = f'<blank> file {jfile:d}'
                tooltip = f'Load <blank>'
                image = ''
                shortcut = f'Ctrl+{jfile+1}'
                #print(f'jfile={jfile} shortcut={shortcut}')
                func = None
                file_tool = (f'file{jfile+1:d}', label, image, shortcut, tooltip, func, is_visible)
                recent_file_tools.append(file_tool)
        return recent_file_tools

    def keyPressEvent(self, qkey_event):
        #print('qkey_event =', qkey_event.key())
        super(GuiCommon, self).keyPressEvent(qkey_event)

    def _create_menu_bar(self, menu_bar_order: Optional[list[str]]=None) -> None:
        self.menu_bar_order = menu_bar_order
        if menu_bar_order is None:
            menu_bar_order = ['menu_file', 'menu_view', 'menu_model', 'menu_tools', 'menu_window', 'menu_help']

        menubar: QMenuBar = self.menubar
        for key in menu_bar_order:
            if key == 'menu_file':
                self.menu_file: QMenu = menubar.addMenu('&File')
            elif key == 'menu_view':
                self.menu_view: QMenu = menubar.addMenu('&View')
            elif key == 'menu_model':
                self.menu_model: QMenu = menubar.addMenu('&Model')
            elif key == 'menu_tools':
                self.menu_tools: QMenu = menubar.addMenu('Tools')
                self.menu_tools.setEnabled(False)
                #self.menu_tools.setVisible(False)
            elif key == 'menu_window':
                self.menu_window: QMenu = menubar.addMenu('&Window')
            elif key == 'menu_help':
                self.menu_help: QMenu = menubar.addMenu('&Help')
            elif isinstance(key, tuple):
                attr_name, name = key
                submenu = menubar.addMenu(name)
                setattr(self, attr_name, submenu)
            else:  # pragma: no cover
                raise NotImplementedError(key)
        # always last
        self.menu_hidden = menubar.addMenu('&Hidden')
        self.menu_hidden.menuAction().setVisible(False)

    def _create_menu_items(self, actions=None,
                           create_menu_bar: bool=True,
                           menu_bar_order=None) -> dict[str, MenuTuple]:
        if actions is None:
            actions = self.actions

        if create_menu_bar:
            self._create_menu_bar(menu_bar_order=menu_bar_order)

        scripts = []
        if self._script_path is not None and os.path.exists(self._script_path):
            scripts = [script for script in os.listdir(self._script_path) if '.py' in script]
        scripts = tuple(scripts)

        #if 0:
            #print('script_path =', script_path)
            #print('scripts =', scripts)
            #self.menu_scripts = self.menubar.addMenu('&Scripts')
            #for script in scripts:
                #fname = os.path.join(script_path, script)
                #tool = (script, script, 'python48.png', None, '',
                        #lambda: self.on_run_script(fname) )
                #tools.append(tool)
        #else:
        self.menu_scripts = None

        menu_window = ['toolbar', 'reswidget']
        cutting_plane = ['cutting_plane'] if IS_CUTTING_PLANE else []
        menu_view = [
            'set_preferences', ''] + cutting_plane + [
            'camera_reset',
            ['Split View', 'split_view_1', 'split_view_2v', 'split_view_2h', 'split_view_4', 'split_view_sync_cameras'],
            '',
            'wireframe', 'surface', 'edges', 'edges_black', '',
            'label_clear', 'label_reset', '',
            'legend', 'show_ruler', 'animation', 'geo_properties',
            #['Anti-Aliasing', 'anti_alias_0', 'anti_alias_1', 'anti_alias_2',
            #'anti_alias_4', 'anti_alias_8',],
        ]

        menu_model = ['model_browser', 'goto_id', 'show_all_elements',
                      ['Picking', 'area_pick', 'polygon_pick', 'pick_visible']]
        if self.is_groups:
            menu_model += ['', 'modify_groups', 'create_groups_by_property_id',
                           'create_groups_by_visible_result',
                           'create_groups_by_model_group']

        menu_view += [
            '', 'clipping', 'view', #'axis',
        ]
        if self.html_logging:
            self.actions['log_dock_widget'] = self.log_dock_widget.toggleViewAction()
            self.actions['log_dock_widget'].setStatusTip("Show/Hide application log")
            menu_view += ['', 'show_info', 'show_debug', 'show_command', 'show_warning', 'show_error']
            menu_window += ['log_dock_widget']
        if self.execute_python:
            self.actions['python_dock_widget'] = self.python_dock_widget.toggleViewAction()
            self.actions['python_dock_widget'].setStatusTip("Show/Hide Python Console")
            menu_window += ['python_dock_widget']

        menu_file = [
            'load_geometry', 'load_results', '',
            'load_pynas', 'save_pynas', 'save_pynas_as', '',
            'load_custom_result',
            ['Export', 'save_vtk', 'export_3d', 'export_recipe'],
            '',
            'load_csv_user_points', 'load_csv_user_geom', 'script', '',
            'screenshot', '']
        if NFILES_TO_SAVE:
            filei = [f'file{ifile+1:d}' for ifile in range(NFILES_TO_SAVE)]
            #print(f'filei={filei}')
            menu_file.extend(filei)
            menu_file.append('')
        menu_file.append('exit')

        toolbar_tools = [
            'reload', 'load_geometry', 'load_results',
            'front_view', 'back_view', 'top_view', 'bottom_view',
            'left_view', 'right_view',
            'magnify', 'shrink', 'zoom',
            'rotate_clockwise', 'rotate_cclockwise',
            'rotation_center', 'measure_distance',
            'probe_result', 'probe_result_all',
            #'highlight_cell', 'highlight_node',
            'area_pick', 'polygon_pick', 'highlight_nodes_elements', 'mark_nodes_elements',
            'wireframe', 'surface', 'edges']
        toolbar_tools += [
            'camera_reset',
            'min', 'max', 'map_element_fringe',
            '', # 'exit'
        ]
        hidden_tools = ('cycle_results', 'rcycle_results',
                        'font_size_increase', 'font_size_decrease', 'highlight',
                        'quick_probe_result_all')

        menu_items: dict[str, MenuTuple] = {}
        if create_menu_bar:
            menu_items['file'] = (self.menu_file, menu_file)
            menu_items['view'] = (self.menu_view, menu_view)
            menu_items['model'] = (self.menu_model, menu_model)
            menu_items['main'] = (self.menu_window, menu_window)
            menu_items['help'] = (self.menu_help, ('website', 'docs', 'report_issue', 'discussion_forum', 'about',))
            menu_items['scripts'] = (self.menu_scripts, scripts)
            menu_items['toolbar'] = (self.toolbar, toolbar_tools)
            menu_items['hidden'] = (self.menu_hidden, hidden_tools)
        return menu_items

    def _hide_menubar(self) -> None:
        self.toolbar.setVisible(False)
        #self.menuBar.setVisible(False)

    def _build_menubar(self) -> None:
        ## toolbar
        self.toolbar = self.addToolBar('Show toolbar')
        self.toolbar.setObjectName('main_toolbar')

        # the dummy toolbar stores actions but doesn't get shown
        # in other words, it can set shortcuts
        #self._dummy_toolbar = self.addToolBar('Dummy toolbar')
        #self._dummy_toolbar.setObjectName('dummy_toolbar')
        self.menubar: QMenuBar = self.menuBar()

        actions = self._prepare_actions(self._icon_path, self.tools, self.checkables)
        action_names = list(self.actions.keys())
        action_names.sort()

        #print("self.actions =", action_names)
        #for plugin in self.plugins:

        menu_items = self._create_menu_items(actions)
        self._populate_menu(menu_items)
        # the layout that update_menus starts from (plugins add to/edit it)
        # (in menu bar order: Tools goes after Model)
        self.base_menu_items = {}
        for key, (menu, items) in menu_items.items():
            if menu is None:
                continue
            key = MENU_KEY_ALIASES.get(key, key)
            self.base_menu_items[key] = (menu, list(items))
            self.applied_menu_layout[key] = clean_separators(list(items))
            if key == 'model' and hasattr(self, 'menu_tools'):
                # built-in tools (not view/model related); plugins' tools go after
                self.base_menu_items['tools'] = (self.menu_tools, ['calculator', 'model_check'])

        settings: Settings = self.settings
        self.actions['show_info'].setChecked(settings.show_info)
        self.actions['show_debug'].setChecked(settings.show_debug)
        self.actions['show_command'].setChecked(settings.show_command)
        self.actions['show_warning'].setChecked(settings.show_warning)
        self.actions['show_error'].setChecked(settings.show_error)
        if 'show_ruler' in self.actions:
            self.actions['show_ruler'].setChecked(settings.show_ruler)

    def on_show_ruler(self, checked: Optional[bool]=None) -> None:
        """Shows/hides the physical ruler"""
        if checked is None:
            if 'show_ruler' in self.actions:
                checked = self.actions['show_ruler'].isChecked()
            else:
                checked = not self.settings.show_ruler
        self.settings.set_ruler(show=bool(checked))

    def set_split_view(self, layout: Any='1') -> str:
        """
        Sets the split-view layout: '1', '2v', '2h', or '4' (clockwise 1-2-3-4).
        """
        mode = self.split_view_manager.set_layout(layout)
        mode_to_action = {
            '1': 'split_view_1',
            '2v': 'split_view_2v',
            '2h': 'split_view_2h',
            '4': 'split_view_4',
        }
        for key, action_name in mode_to_action.items():
            if action_name in self.actions:
                self.actions[action_name].setChecked(key == mode)
        self.log_command(f'self.set_split_view({mode!r})')
        return mode

    def set_active_view(self, view_id: int) -> int:
        """Selects the active split view (1..4 in clockwise order)."""
        active_id = self.split_view_manager.set_active_view(view_id)
        self.log_command(f'self.set_active_view({active_id})')
        return active_id

    def cycle_active_view(self) -> int:
        """Cycles the active split view in clockwise order (1 -> 2 -> 3 -> 4)."""
        active_id = self.split_view_manager.cycle_active_view()
        self.log_command(f'self.set_active_view({active_id})')
        return active_id

    def on_toggle_sync_cameras(self, checked: Optional[bool]=None) -> None:
        """Toggles camera synchronization across visible split views."""
        if checked is None:
            if 'split_view_sync_cameras' in self.actions:
                checked = self.actions['split_view_sync_cameras'].isChecked()
            else:
                checked = not self.split_view_manager.sync_cameras
        self.split_view_manager.set_sync_cameras(bool(checked))
        if 'split_view_sync_cameras' in self.actions:
            self.actions['split_view_sync_cameras'].setChecked(bool(checked))
        self.log_command(f'self.on_toggle_sync_cameras({bool(checked)})')

    def add_tools_menu_group(self, group: str, tools: list[Tool],
                             formats: Optional[dict[str, tuple[str, ...]]]=None,
                             default_formats: tuple[str, ...]=(),
                             checkables: Optional[dict[str, bool]]=None,
                             icon_path: str='',
                             menus: Optional[dict[str, str]]=None) -> list[str]:
        """
        Creates actions and adds them to the Tools menu (or another menu) as a group

        Parameters
        ----------
        group : str
            the group name (e.g., 'nastran' or a plugin name); groups are
            separated in the menu
        tools : list[Tool]
            (name, txt, icon, shortcut, tip, func[, is_visible])
        formats : dict[str, tuple[str, ...]]; default=None
            action name -> formats it applies to; overrides default_formats
        default_formats : tuple[str, ...]; default=() -> all formats
            the formats (e.g., ('nastran', 'nastranv')) for the other tools
        checkables : dict[str, bool]; default=None
            action name -> is_checked for checkable actions
        icon_path : str; default=''
            the directory of the icons ('' -> the icon is a full path)
        menus : dict[str, str]; default=None -> all in the Tools menu
            action name -> the menu it goes in: 'file', 'view', 'model', 'tools',
            'window', 'help', 'toolbar', or the text of a new top-level
            menu (see ``pyNastran.gui.menus.menu_layout``)

        Returns
        -------
        names : list[str]
            the actions that were added (a duplicate name is logged and skipped)

        Notes
        -----
        A tool tied to formats is only in the Tools menu (and its shortcut
        only works) while one of those formats is the loaded format.
        """
        if formats is None:
            formats = {}
        if menus is None:
            menus = {}
        tools = [tuple(tool) if len(tool) == 7 else tuple(tool) + (True,)
                 for tool in tools]
        unique_tools = []
        for tool in tools:
            if tool[0] in self.actions:
                self.log_error(f'Tools menu group {group!r}: duplicate action {tool[0]!r}; skipping')
                continue
            unique_tools.append(tool)
        self._prepare_actions_helper(icon_path, unique_tools, self.actions, checkables=checkables)
        names = [tool[0] for tool in unique_tools]
        for name in names:
            fmts = formats.get(name, default_formats)
            self.tools_menu_formats[name] = tuple(fmt.lower() for fmt in fmts)
            self.tools_menu_locations[name] = get_menu_key(menus.get(name, 'tools'))
        self.tools_menu_groups.setdefault(group, []).extend(names)
        if hasattr(self, 'menu_tools'):
            self.update_tools_menu()
        return names

    def remove_tools_menu_group(self, group: str) -> None:
        """removes a Tools menu group and deletes its actions"""
        for name in self.tools_menu_groups.pop(group, []):
            self.tools_menu_formats.pop(name, None)
            self.tools_menu_locations.pop(name, None)
            action = self.actions.pop(name, None)
            if action is not None:
                action.deleteLater()
        if hasattr(self, 'menu_tools'):
            self.update_tools_menu()

    def is_tool_available(self, name: str) -> bool:
        """is the Tools menu action usable for the loaded format (self.format)?"""
        formats = self.tools_menu_formats.get(name, ())
        if not formats:
            return True
        fmt = '' if self.format is None else self.format.lower()
        return fmt in formats

    def update_tools_menu(self) -> None:
        """Rebuilds the menus for the loaded format (see ``update_menus``)"""
        self.update_menus()

    def get_menu_layout(self) -> MenuLayout:
        """
        The menus before the plugins' ``edit_menus``

        Returns
        -------
        layout : dict[str, list]
            menu key -> items (see ``pyNastran.gui.menus.menu_layout``):
            the built-in entries, then one group per Tools menu group
            (e.g., 'nastran' or a plugin) in the menu each action asked for;
            the Tools menu ends with ``tools_menu_footer`` (e.g., "User Tools...")
        """
        layout: MenuLayout = {key: list(items)
                              for key, (unused_menu, items) in self.base_menu_items.items()}
        for names in self.tools_menu_groups.values():
            by_menu: dict[str, list[str]] = {}
            for name in names:
                key = self.tools_menu_locations.get(name, 'tools')
                by_menu.setdefault(key, []).append(name)
            for key, group_names in by_menu.items():
                items = layout.setdefault(key, [])
                if items:
                    items.append('')
                items.extend(group_names)
        footer = [name for name in getattr(self, 'tools_menu_footer', [])
                  if name in self.actions]
        if 'tools' in layout and footer:
            layout['tools'].extend([''] + footer)

        # plugin-made top-level menus go after Tools (before Window, Help)
        base_keys = list(self.base_menu_items)
        new_keys = [key for key in layout if key not in self.base_menu_items]
        if new_keys and 'tools' in base_keys:
            itools = base_keys.index('tools') + 1
            keys = base_keys[:itools] + new_keys + base_keys[itools:]
            layout = {key: layout[key] for key in keys}
        return layout

    def update_menus(self) -> MenuLayout:
        """
        Rebuilds the menus: the built-in entries, the plugins' entries, then
        each plugin's ``edit_menus`` (in load order)

        Returns
        -------
        layout : dict[str, list]
            the menus that were built (see ``pyNastran.gui.menus.menu_layout``)

        Notes
        -----
        Called at startup, after a model is loaded (the format changes
        which tools are available), and when the tools are reloaded.
        Entries tied to other formats are hidden (and their shortcuts
        disabled) after the edits, so ``edit_menus`` can move them.  A menu
        is only cleared and refilled when its entries changed, so the
        untouched built-in menus keep anything added to them by hand.
        """
        if not self.base_menu_items:
            return {}
        layout = self.get_menu_layout()
        for module_name, module in getattr(self, 'modules', {}).items():
            edit_menus = getattr(module, 'edit_menus', None)
            if edit_menus is None or getattr(edit_menus, '__func__', None) is Module.edit_menus:
                continue
            edited = copy.deepcopy(layout)
            try:
                out = edit_menus(edited)
                layout = check_layout(edited if out is None else out)
            except Exception as error:
                # a broken plugin shouldn't take down the gui; its edits are dropped
                self.log_error(f'plugin {module_name!r}: edit_menus failed; '
                               f'{type(error).__name__}: {error}')
        for name in self.tools_menu_formats:
            self.actions[name].setVisible(self.is_tool_available(name))
        for key, items in layout.items():
            self._update_one_menu(key, self._available_menu_items(key, items))
        for key in list(self.applied_menu_layout):
            if key not in layout:
                # a built-in menu a plugin dropped is emptied; a plugin menu is removed
                self._update_one_menu(key, [])
                plugin_menu = self.plugin_menus.pop(key, None)
                if plugin_menu is not None:
                    self.menubar.removeAction(plugin_menu.menuAction())
                    plugin_menu.deleteLater()
                    del self.applied_menu_layout[key]
        self._order_menubar(list(layout))
        return layout

    def _available_menu_items(self, key: str, items: list[Any]) -> list[Any]:
        """drops unknown actions (logged) and the ones hidden for the format"""
        available = []
        for item in items:
            if isinstance(item, list):
                missing = [name for name in item[1:] if name not in self.actions]
                if missing:
                    self.log_warning(f'menu {key!r}: unknown actions {missing}; skipping submenu {item[0]!r}')
                    continue
                available.append(item)
            elif item == '':
                available.append(item)
            elif item not in self.actions:
                self.log_warning(f'menu {key!r}: unknown action {item!r}; skipping')
            elif self.is_tool_available(item):
                available.append(item)
        return clean_separators(available)

    def _update_one_menu(self, key: str, items: list[Any]) -> None:
        """refills a menu/toolbar if its items changed (makes a plugin's top-level menu)"""
        menu = self.base_menu_items[key][0] if key in self.base_menu_items else self.plugin_menus.get(key)
        if menu is None:
            menu = QMenu(key, self)
            menu.setFont(self.font())
            self.plugin_menus[key] = menu
            self.menubar.addMenu(menu)
            self.applied_menu_layout[key] = None
        if key == 'tools':
            menu.setEnabled(bool(items))
        elif key in self.plugin_menus:
            # e.g., every entry is for another format
            menu.menuAction().setVisible(bool(items))
        if self.applied_menu_layout.get(key) == items:
            return
        # QMenu/QToolBar.clear doesn't delete the actions (the main window owns them)
        menu.clear()
        self._populate_menu({key: (menu, items)}, actions=self.actions)
        self.applied_menu_layout[key] = items

    def _order_menubar(self, keys: list[str]) -> None:
        """puts the menu bar in layout order (the hidden menu stays last)"""
        menus = []
        for key in keys:
            if key in NON_MENUBAR_KEYS:
                continue
            menu = self.base_menu_items[key][0] if key in self.base_menu_items else self.plugin_menus.get(key)
            if isinstance(menu, QMenu):
                menus.append(menu)
        wanted = [menu.menuAction() for menu in menus]
        current = self.menubar.actions()
        # menus that aren't in the layout keep their order, after the layout's
        hidden = getattr(self, 'menu_hidden', None)
        hidden_action = None if hidden is None else hidden.menuAction()
        wanted += [action for action in current
                   if action not in wanted and action is not hidden_action]
        if hidden_action is not None:
            wanted.append(hidden_action)
        if current == wanted:
            return
        for action in current:
            self.menubar.removeAction(action)
        self.menubar.addActions(wanted)

    def _populate_menu(self, menu_items: dict[str, tuple[Any, Any]],
                       actions=None) -> None:
        """populate menus and toolbar"""
        assert isinstance(menu_items, dict), menu_items

        if actions is None:
            actions = self.actions
        for unused_menu_name, (menu, items) in menu_items.items():
            if menu is None:
                continue

            for item in items:
                if not item:
                    menu.addSeparator()
                else:
                    if isinstance(item, list):
                        unused_sub_menu_name = item[0]

                        if isinstance(menu, QToolBar):
                            populate_sub_qtoolbar(menu, item, actions)
                        elif isinstance(menu, QMenu):
                            populate_sub_qmenu(menu, item, actions)
                        else:  # pragma: no cover
                            raise TypeError(menu)
                        continue
                    elif not isinstance(item, str):
                        raise RuntimeError('what is this...action item() = %r' % item())

                    try:
                        action = self.actions[item] #if isinstance(item, str) else item()
                    except Exception:  # pragma: no cover
                        keysi = list(self.actions.keys())
                        self.log.error(str(keysi))
                        raise
                    menu.addAction(action)

            # In Qt6, actions in a hidden menu don't have their shortcuts
            # active. Register them at the window level so shortcuts work.
            if isinstance(menu, QMenu) and not menu.menuAction().isVisible():
                for item in items:
                    if item and isinstance(item, str) and item in self.actions:
                        self.addAction(self.actions[item])
        #self._create_plane_from_points(None)

    def _update_menu(self, menu_items: dict[str, tuple[QMenu, Any]]):
        assert isinstance(menu_items, dict), menu_items
        for unused_name, (menu, unused_items) in menu_items.items():
            menu.clear()
        self._populate_menu(menu_items)

    #def _create_plane_from_points(self, points):
        #origin, vx, vy, vz, x_limits, y_limits = self._fit_plane(points)

        ## We create a 100 by 100 point plane to sample
        #splane = vtkPlaneSource()
        #plane = splane.GetOutput()

        #dx = max(x_limits) - min(x_limits)
        #dy = max(y_limits) - min(y_limits)
        #dx = 1.
        #dy = 3.

        ## we need to offset the origin of the plane because the "origin"
        ## is at the lower left corner of the plane and not the centroid
        #offset = (dx * vx + dy * vy) / 2.
        #origin -= offset
        #splane.SetCenter(origin)

        #splane.SetNormal(vz)

        ## Point 1 defines the x-axis and the x-size
        ## Point 2 defines the y-axis and the y-size
        #splane.SetPoint1(origin + dx * vx)
        #splane.SetPoint2(origin + dy * vy)

        #actor = vtkLODActor()
        #mapper = vtkPolyDataMapper()
        ##mapper.InterpolateScalarsBeforeMappingOn()
        ##mapper.UseLookupTableScalarRangeOn()

        #mapper.SetInput(plane)

        #actor.GetProperty().SetColor(1., 0., 0.)
        #actor.SetMapper(mapper)
        #self.rend.AddActor(actor)
        #splane.Update()

    #def _fit_plane(self, points):
        #origin = np.array([34.60272856552356, 16.92028913186242, 37.805958003209184])
        #vx = np.array([1., 0., 0.])
        #vy = np.array([0., 1., 0.])
        #vz = np.array([0., 0., 1.])
        #x_limits = [-1., 2.]
        #y_limits = [0., 1.]
        #return origin, vx, vy, vz, x_limits, y_limits

    def _prepare_actions(self, icon_path: str,
                         tools: list[Tool],
                         checkables: Optional[dict[str, bool]]=None):
        """
        Prepare actions that will  be used in application in a way
        that's independent of the  menus & toolbar
        """
        self._prepare_actions_helper(icon_path, tools, self.actions,
                                     checkables=checkables)

        self.actions['toolbar'] = self.toolbar.toggleViewAction()
        self.actions['toolbar'].setStatusTip('Show/Hide application toolbar')

        self.actions['reswidget'] = self.res_dock.toggleViewAction()
        self.actions['reswidget'].setStatusTip('Show/Hide results selection')
        return self.actions

    def _prepare_actions_helper(self, icon_path: str,
                                tools: list[Tool],
                                actions: dict[str, QAction],
                                checkables: Optional[dict[str, bool]]=None):
        """
        Prepare actions that will  be used in application in a way
        that's independent of the  menus & toolbar
        """
        if checkables is None:
            checkables = {}

        used_shortcuts: dict[str, str] = {}
        for tool in tools:
            (name, txt, icon, shortcut, tip, func, is_visible) = tool

            #print(f'Tool name={name!r} txt={txt!r} shortcut={shortcut!r}')
            if name in actions:
                self.log_error('trying to create a duplicate action %r' % name)
                continue

            if icon is None:
                print(f'missing_icon = {name!r}!!!')
                ico = None
            else:
                ico = QtGui.QIcon()
                pth = os.path.join(icon_path, icon)
                ico.addPixmap(QtGui.QPixmap(pth), QtGui.QIcon.Normal, QtGui.QIcon.Off)

            if name in checkables:
                is_checked = checkables[name]
                action = QAction(ico, txt, self, checkable=True)
                action.setChecked(is_checked)
            else:
                action = QAction(ico, txt, self)
            update_shortcut_tip_func_visible(used_shortcuts, action, name,
                                             shortcut, tip, func, is_visible)
            actions[name] = action

    def update_recent_files_menu(self) -> None:
        """updates the File Menu with the updated input files"""
        recent_file_tools = self.get_recent_file_tools(self.settings.recent_files)
        #(f'file{jfile:d}', label, image, shortcut, tooltip, func, is_visible)
        used_shortcuts: dict[str, str] = {}
        for (name, label, image, shortcut, tooltip, func, is_visible) in recent_file_tools:
            #print(f'updating name={name} -> {label}')
            action: QAction = self.actions[name]
            shortcut = ''

            # the action is file0 which changes, so we have to disconnect
            # the function; an action that was never connected (e.g., no
            # recent files yet) raises TypeError (PyQt) or RuntimeError (PySide)
            with contextlib.suppress(RuntimeError, TypeError):
                action.triggered.disconnect()
            # if not is_visible:
            #     i don't think removing the shortcut is neccessary
            #     since we disconnect the function
            #     action.setShortcut(QKeySequence())  # remove shortcut
            update_shortcut_tip_func_visible(used_shortcuts, action, name,
                                             shortcut, tooltip, func, is_visible,
                                             text=label)
        del image

    def _logg_msg(self, log_type: str, filename: str, lineno: int, msg: str) -> str:
        """
        Add message to log widget trying to choose right color for it.

        Parameters
        ----------
        log_type : str
            {DEBUG, INFO, ERROR, COMMAND, WARNING} or prepend 'GUI '
        filename : str
            the active file
        lineno : int
            line number
        msg : str
            message to be displayed
        """
        if not self.html_logging:
            # standard logger
            name = '%-8s' % (log_type + ':')
            filename_n = '%s:%s' % (filename, lineno)
            msg2 = ' %-28s %s\n' % (filename_n, msg)
            print(name, msg2)
            return msg

        if log_type in ['GUI ERROR', 'GUI COMMAND', 'GUI DEBUG', 'GUI INFO', 'GUI WARNING']:
            log_type = log_type[4:] # drop the GUI

        if self._startup_log_messages is not None:
            with self._log_lock:
                if self._startup_log_messages is not None:
                    self._startup_log_messages.append((log_type, filename, lineno, msg))

        settings = self.settings
        if 'DEBUG' in log_type and not settings.show_debug:
            return msg
        elif 'INFO' in log_type and not settings.show_info:
            return msg
        elif 'COMMAND' in log_type and not settings.show_command:
            return msg
        elif 'WARNING' in log_type and not settings.show_warning:
            return msg
        elif 'ERROR' in log_type and not settings.show_error:
            return msg

        html_msg = str_to_html(log_type, filename, lineno, msg)

        if self.performance_mode or self.log_widget is None:
            with self._log_lock:
                self._log_messages.append(html_msg)
        else:
            self._log_msg(html_msg)
        return html_msg

    def _log_msg(self, msg: str) -> None:
        """prints an HTML log message (marshaled to the main Qt thread if needed)"""
        if QtCore.QThread.currentThread() != self.thread():
            self._log_msg_signal.emit(msg)
            return
        self.log_mutex.lockForWrite()
        text_cursor = self.log_widget.textCursor()
        end = QTextCursor.MoveOperation.End
        text_cursor.movePosition(end)
        text_cursor.insertHtml(msg)
        self.log_widget.ensureCursorVisible() # new message will be visible
        self.log_mutex.unlock()

    def dump_startup_log(self) -> None:
        """
        Writes buffered HTML startup log messages to stdout.

        Called when startup fails before the GUI event loop runs so that
        log messages that would otherwise only live in the closed log
        widget are visible on the screen.  Uses ``SimpleLogger.stdout_logging``
        (available in cpylog 1.6.0+).
        """
        messages = self._startup_log_messages
        self._startup_log_messages = None
        if not messages or sys.stdout is None:
            return
        log = self.log
        for log_type, filename, lineno, msg in messages:
            if log is not None and hasattr(log, 'stdout_logging'):
                log.stdout_logging(log_type, filename, lineno, msg)
            else:
                name = '%-8s' % (log_type + ':')
                filename_n = f'{filename}:{lineno}'
                print(f'{name} {filename_n:<28s} {msg}')
        sys.stdout.flush()

    def log_info(self, msg: str) -> None:
        """ Helper function: log a message msg with a 'INFO:' prefix """
        if msg is None:
            msg = 'msg is None; must be a string'
            return self.log.simple_msg(msg, 'GUI ERROR')
        return self.log.simple_msg(msg, 'GUI INFO')

    def log_debug(self, msg: str) -> None:
        """ Helper function: log a message msg with a 'DEBUG:' prefix """
        if msg is None:
            msg = 'msg is None; must be a string'
            return self.log.simple_msg(msg, 'GUI ERROR')
        return self.log.simple_msg(msg, 'GUI DEBUG')

    def log_command(self, msg: str) -> None:
        """ Helper function: log a message msg with a 'COMMAND:' prefix """
        if msg is None:
            msg = 'msg is None; must be a string'
            return self.log.simple_msg(msg, 'GUI ERROR')
        return self.log.simple_msg(msg, 'GUI COMMAND')

    def log_error(self, msg: str) -> None:
        """ Helper function: log a message msg with a 'GUI ERROR:' prefix """
        if msg is None:
            msg = 'msg is None; must be a string'
            return self.log.simple_msg(msg, 'GUI ERROR')
        return self.log.simple_msg(msg, 'GUI ERROR')

    def log_warning(self, msg: str) -> None:
        """ Helper function: log a message msg with a 'WARNING:' prefix """
        if msg is None:
            msg = 'msg is None; must be a string'
            return self.log.simple_msg(msg, 'GUI ERROR')
        return self.log.simple_msg(msg, 'GUI WARNING')

    def on_escape_null(self) -> None:
        """
        The default state for Escape key is nothing.
        """
        pass

    def on_escape(self) -> None:
        """
        Escape key should cancel:
         - on_rotation_center

        TODO: not done...
        """
        pass

    #def remove_picker(self):
        #self.vtk_interactor.

    def set_node_picker(self) -> None:
        self.vtk_interactor.SetPicker(self.node_picker)

    def set_cell_picker(self) -> None:
        self.vtk_interactor.SetPicker(self.cell_picker)

    def set_background_image(self, image_filename: str='GeologicalExfoliationOfGraniteRock.jpg'):
        """adds a background image"""
        if not os.path.exists(image_filename):
            return

        #image_reader = vtkJPEGReader()
        #image_reader = vtkPNGReader()
        #image_reader = vtkTIFFReader()
        #image_reader = vtkBMPReader()
        #image_reader = vtkPostScriptReader()  # doesn't exist?

        has_background_image = self._active_background_image is not None
        self._active_background_image = image_filename
        #if has_background_image:
            #self.image_reader.Delete()

        image_reader = get_image_reader(image_filename)
        if not image_reader.CanReadFile(image_filename):
            print(f'Error reading file {image_filename}')
            return

        image_reader.SetFileName(image_filename)
        image_reader.Update()
        image_data = image_reader.GetOutput()

        self.image_reader = image_reader
        if has_background_image:
            self.image_actor.SetInputData(image_data)
            self.Render()
            return

        # Create an image actor to display the image
        self.image_actor = vtkImageActor()
        self.image_actor.SetInputData(image_data)

        self.background_rend = vtkRenderer()
        self.background_rend.SetLayer(0)
        self.background_rend.InteractiveOff()
        self.background_rend.AddActor(self.image_actor)

        self.rend.SetLayer(1)
        render_window = self.vtk_interactor.GetRenderWindow()
        render_window.SetNumberOfLayers(2)

        render_window.AddRenderer(self.background_rend)

        # Set up the background camera to fill the renderer with the image
        origin = image_data.GetOrigin()
        spacing = image_data.GetSpacing()
        extent = image_data.GetExtent()

        camera = self.background_rend.GetActiveCamera()
        camera.ParallelProjectionOn()

        xcentroid = origin[0] + 0.5 * (extent[0] + extent[1]) * spacing[0]
        ycentroid = origin[1] + 0.5 * (extent[2] + extent[3]) * spacing[1]
        #xd = (extent[1] - extent[0] + 1) * spacing[0]
        yd = (extent[3] - extent[2] + 1) * spacing[1]
        distance = camera.GetDistance()
        camera.SetParallelScale(0.5 * yd)
        camera.SetFocalPoint(xcentroid, ycentroid, 0.0)
        camera.SetPosition(xcentroid, ycentroid, distance)

    def _create_vtk_objects(self):
        """creates some of the vtk objects"""
        #Frame that VTK will render on
        self.vtk_frame = QFrame()

        # can't build an interactor without a GUI (for testing)
        self.vtk_interactor = QVTKRenderWindowInteractor(parent=self.vtk_frame)
        #self.vtk_interactor = PyNastranRenderWindowInteractor(parent=self.vtk_frame)
        #self.set_anti_aliasing(2)

        #self._camera_event_name = 'LeftButtonPressEvent'
        self.mouse_actions.setup_mouse_buttons(mode='default')

    def build_vtk_frame(self):
        """uses the vtk objects to set up the window (frame)"""
        vtk_hbox = QHBoxLayout()
        vtk_hbox.setContentsMargins(2, 2, 2, 2)

        vtk_hbox.addWidget(self.vtk_interactor)
        self.vtk_frame.setLayout(vtk_hbox)
        self.vtk_frame.setFrameStyle(QFrame.NoFrame | QFrame.Plain)
        # this is our main, 'central' widget
        self.setCentralWidget(self.vtk_frame)

        #=============================================================
        # +-----+-----+
        # |     |     |
        # |  A  |  B  |
        # |     |     |
        # +-----+-----+
        # xmin, xmax, ymin, ymax
        nframes = 1
        #nframes = 2
        if nframes == 2:
            # xmin, ymin, xmax, ymax
            frame1 = [0., 0., 0.5, 1.0]
            frame2 = [0.5, 0., 1., 1.0]
            #frames = [frame1, frame2]
            self.rend.SetViewport(*frame1)
        self.vtk_interactor.GetRenderWindow().AddRenderer(self.rend)

        if nframes == 2:
            rend = vtkRenderer()
            rend.SetViewport(*frame2)
            self.vtk_interactor.GetRenderWindow().AddRenderer(rend)

        self.set_background_image()
        self.vtk_interactor.GetRenderWindow().Render()
        #self.load_nastran_geometry(None, None)

        #for cid, axes in self.axes.items():
            #rend.AddActor(axes)
        self.add_geometry()
        if nframes == 2:
            rend.AddActor(self.geom_actor)

        # initialize geometry_actors
        self.geometry_actors['main'] = self.geom_actor

        # bar scale set so you can't edit the bar scale
        white = (255, 255, 255)
        geom_props = AltGeometry(
            self, 'main', color=white, line_width=1, opacity=1.0, point_size=1,
            bar_scale=0.0, representation='main', is_visible=True)
        self.geometry_properties['main'] = geom_props

        #self.addAltGeometry()
        rend = self.rend
        settings: Settings = self.settings
        if settings.use_parallel_projection:
            rend.GetActiveCamera().ParallelProjectionOn()
        rend.SetBackground(*settings.background_color)
        #self.rend.SetBackground2(*self.background_color2)

        rend.ResetCamera()
        self.mouse_actions.set_style()
        self._build_vtk_frame_post()

    def on_reset_camera(self):
        self.log_command('self.on_reset_camera()')
        self._simulate_key_press('r')
        self.vtk_interactor.Render()

    def on_flip_edge_visibility(self) -> None:
        """turn edges on/off"""
        settings = self.settings
        is_edges_visible = not settings.is_edges_visible
        self.on_set_edge_visibility(is_edges_visible, render=True)

    def on_flip_edge_color(self) -> None:
        settings = self.settings
        is_edges_black = not settings.is_edges_black
        self.on_set_edge_color(is_edges_black, render=True)

    def on_set_edge_visibility(self, is_edges_visible: bool,
                               render: bool=True) -> None:
        """shows/hides the main model edges (see ``apply_edge_settings``)"""
        self.settings.is_edges_visible = is_edges_visible
        self.apply_edge_settings()
        if render:
            self.Render()
        self.log_command(f'self.on_set_edge_visibility(is_edges_visible={is_edges_visible}, render={render})')

    def on_set_edge_color(self, is_edges_black: bool,
                          render: bool=True) -> None:
        """
        Sets the main model edges to black (fast) or the result color (slow)

        See ``apply_edge_settings``
        """
        self.settings.is_edges_black = is_edges_black
        self.apply_edge_settings()
        if render:
            self.vtk_interactor.Render()
        self.log_command(f'self.on_set_edge_color(is_edges_black={is_edges_black}, render={render})')
        return

    #---------------------------------------------------------------------
    # groups

    def get_all_eids(self) -> np.ndarray:
        """get the list of all the element IDs"""
        return self.element_ids
        #name, result = self.get_name_result_data(0)
        #if name != 'ElementID':
            #name, result = self.get_name_result_data(1)
            #assert name == 'ElementID', name
        #return result

    def show_eids(self, eids: np.ndarray) -> None:
        """
        shows the specified element IDs

        Notes
        -----
        element_ids may be unsorted (e.g., nastranv orders them by card
        type), so the cells are found with isin, not searchsorted.  IDs
        that aren't in the model are ignored.
        """
        all_eids = self.get_all_eids()
        ishow = np.flatnonzero(np.isin(all_eids, eids))
        # keeps the CFD Regions/Clipping menus' hidden elements hidden
        self.visibility_actions.show_cells(ishow)

    def hide_eids(self, eids: np.ndarray) -> None:
        """hides the specified element IDs"""
        all_eids = self.get_all_eids()
        # A-B; element_ids may be unsorted (see show_eids)
        ishow = np.flatnonzero(~np.isin(all_eids, eids))
        self.show_ids_mask(ishow)

    def _ensure_element_mask(self) -> None:
        """Builds the element mask pipeline on first use"""
        if getattr(self, 'selection', None) is not None:
            return
        self._setup_element_mask()

    def _get_active_display_grid(self):
        """Returns the active SplitMesh.ugrid when a split nodal fringe is shown, else self.grid."""
        active_split = getattr(self, '_active_split_mesh', None)
        if active_split is not None:
            return active_split.ugrid
        return self.grid

    def show_ids_mask(self, ids_to_show: np.ndarray) -> None:
        """
        Shows only the specified cells of the main model

        Parameters
        ----------
        ids_to_show : (n, ) int ndarray
            the 0-based cells to show

        Notes
        -----
        The mask is a live pipeline (grid -> vtkExtractSelection ->
        mapper/edges), so a new fringe, displacement, or vector result
        flows through it without re-posting the group.  Re-posting the
        same cells is a no-op, and showing every cell bypasses the
        extraction, so the 'main' group is as fast as no group.
        """
        self._ensure_element_mask()
        ids_to_show = np.asarray(ids_to_show, dtype='int64')
        mask_key = (id(self.grid), self.nelements)
        if (self._mask_key == mask_key and self._mask_ids is not None and
                np.array_equal(self._mask_ids, ids_to_show)):
            return
        self._mask_key = mask_key
        self._mask_ids = ids_to_show.copy()

        is_all = len(np.unique(ids_to_show)) == self.nelements
        prop: vtkProperty = self.geom_actor.GetProperty()
        if not is_all:
            prop.BackfaceCullingOff()

        display_grid = self._get_active_display_grid()
        if is_all:
            self.grid_selected = display_grid
            self.grid_mapper.SetInputData(display_grid)
        else:
            self.selection_node.SetSelectionList(numpy_to_vtk_idtype(ids_to_show))
            self.selection_node.Modified()
            self.selection.Modified()
            self.extract_selection.SetInputData(0, display_grid)
            self.extract_selection.Update()
            # the output is updated in place when the grid changes
            self.grid_selected = self.extract_selection.GetOutput()
            self.grid_mapper.SetInputConnection(self.extract_selection.GetOutputPort())
        self._connect_edges(is_all)
        self._mask_point_ids = None if is_all else get_cell_point_ids(self.grid, ids_to_show)
        self._update_glyph_points(is_all)
        # the Clipping menu's CPU cut (>6 planes) sits in front of the mappers
        self.clipping_obj.on_mapper_inputs_changed()
        self.Render()

    def _connect_edges(self, is_all: bool) -> None:
        """points the (result colored) edge filter at the shown cells"""
        # not GetInputAlgorithm(): the Clipping menu's CPU cut may sit in front
        edge_filter = self.clipping_obj.get_input_algorithm(self.edge_mapper)
        if edge_filter is None:
            return
        if is_all:
            edge_filter.SetInputData(self._get_active_display_grid())
        else:
            edge_filter.SetInputConnection(self.extract_selection.GetOutputPort())

    def _update_glyph_points(self, is_all: bool) -> None:
        """
        Draws the nodal arrows (e.g., SPC forces) only on the shown elements' nodes

        Parameters
        ----------
        is_all : bool
            every cell is shown; else the points are self._mask_point_ids

        Notes
        -----
        The glyphs are built from self.grid, not the masked grid, so without
        this a group still shows the arrows of the hidden nodes.  The point
        extraction is a live pipeline on self.grid, so a new vector result
        or a deflection updates it.  When everything is shown, self.grid is
        used directly, so nodes without elements (e.g., CONM2 only) keep
        their arrows.
        """
        if not hasattr(self, 'glyphs'):
            return
        if is_all:
            self.glyphs.SetInputData(self.grid)
            self._glyph_point_extract = None
            return

        ipoints = self._mask_point_ids
        selection_node = vtkSelectionNode()
        selection_node.SetFieldType(vtkSelectionNode.POINT)
        selection_node.SetContentType(vtkSelectionNode.INDICES)
        selection_node.SetSelectionList(numpy_to_vtk_idtype(ipoints))
        selection = vtkSelection()
        selection.AddNode(selection_node)

        extract = vtkExtractSelection()
        extract.SetInputData(0, self.grid)
        extract.SetInputData(1, selection)
        self.glyphs.SetInputConnection(extract.GetOutputPort())
        # holds a reference
        self._glyph_point_extract = extract

    def hide_ids_mask(self, ids_to_hide: np.ndarray) -> None:
        """hides the specified 0-based cells of the main model"""
        ids_to_show = np.setdiff1d(np.arange(self.nelements), ids_to_hide)
        self.show_ids_mask(ids_to_show)

    def _setup_element_mask(self) -> None:
        """
        Builds the cell selection used to mask the main model (all shown)

        Notes
        -----
        grid_selected is self.grid until a subset is shown; then it's the
        live output of extract_selection (vtkOriginalCellIds maps its cells
        back to self.grid).
        """
        self.selection_node = vtkSelectionNode()
        self.selection_node.SetFieldType(vtkSelectionNode.CELL)
        self.selection_node.SetContentType(vtkSelectionNode.INDICES)
        self.selection_node.SetSelectionList(numpy_to_vtk_idtype(np.zeros(0, dtype='int64')))

        self.selection = vtkSelection()
        self.selection.AddNode(self.selection_node)

        self.extract_selection = vtkExtractSelection()
        self.extract_selection.SetInputData(0, self.grid)
        self.extract_selection.SetInputData(1, self.selection)
        self.grid_selected = self.grid
        self._mask_key = None
        self._mask_ids = None
        self._mask_point_ids = None

    def start_logging(self) -> None:
        if self.log is not None:
            return
        if self.html_logging is True:
            log = SimpleLogger(
                level='debug', encoding='utf-8',
                log_func=lambda w, x, y, z: self._logg_msg(w, x, y, z))
            # logging needs synchronizing, so the messages from different
            # threads would not be interleave
            self.log_mutex = QtCore.QReadWriteLock()
        else:
            log = SimpleLogger(
                level='debug', encoding='utf-8',
                #log_func=lambda x, y: print(x, y)  # no colorama
            )
        self.log = log

    def on_load_geometry_button(self, infile_name=None, geometry_format=None,
                                name: str='main',
                                stop_on_failure: bool=False) -> None:
        """action version of ``on_load_geometry``"""
        self.on_load_geometry(infile_name=infile_name, geometry_format=geometry_format,
                              name=name, plot=True, stop_on_failure=stop_on_failure)

    def _get_model_obj(self, name: str='main') -> Any:
        """returns the active format IO object for ``name``, or None"""
        load_actions = getattr(self, 'load_actions', None)
        if load_actions is None:
            return None
        return getattr(load_actions, 'model_objs', {}).get(name)

    def _call_model_obj(self, method_name: str, *args, **kwargs) -> Any:
        """calls ``method_name`` on the active format IO object if it exists"""
        model_obj = self._get_model_obj()
        if model_obj is not None and hasattr(model_obj, method_name):
            return getattr(model_obj, method_name)(*args, **kwargs)
        return None

    def _call_nastran_toolbar(self, method_name: str) -> Any:
        """calls ``method_name`` on the nastran_toolbar plugin, else the active format IO object"""
        plugin = getattr(self, 'modules', {}).get('nastran_toolbar')
        if plugin is not None and hasattr(plugin, method_name):
            return getattr(plugin, method_name)()
        return self._call_model_obj(method_name)

    def toggle_caero_panels(self) -> None:
        self._call_nastran_toolbar('toggle_caero_panels')

    def toggle_caero_boxes(self) -> None:
        self._call_nastran_toolbar('toggle_caero_boxes')

    def toggle_conms(self) -> None:
        self._call_nastran_toolbar('toggle_conms')

    def toggle_mass_scaling(self) -> None:
        self._call_nastran_toolbar('toggle_mass_scaling')

    def _update_menu_bar_to_format(self, fmt: str, method: str, owner: Any=None) -> None:
        """customizes the gui to be nastran/cart3d-focused"""
        if owner is None:
            owner = self
        self.menu_bar_format = fmt
        cleanup_name = f'_cleanup_{fmt}_tools_and_menu_items'
        self._menu_bar_cleanup = getattr(owner, cleanup_name, None)
        tools, menu_items = getattr(owner, method)()
        unused_actions = self._prepare_actions(self._icon_path, tools, self.checkables)
        self._update_menu(menu_items)

    def update_menu_bar(self) -> None:
        # the format we're switching to
        method_new = f'_create_{self.format}_tools_and_menu_items'
        method_cleanup = f'_cleanup_{self.menu_bar_format}_tools_and_menu_items'

        if self.menu_bar_format != self.format:
            if self.menu_bar_format is not None:
                cleanup = getattr(self, '_menu_bar_cleanup', None)
                if cleanup is None and hasattr(self, method_cleanup):
                    cleanup = getattr(self, method_cleanup)
                self.menu_bar_format = None
                self._menu_bar_cleanup = None
                if cleanup is not None:
                    cleanup()

        model_obj = self._get_model_obj()
        if model_obj is not None and hasattr(model_obj, method_new):
            self._update_menu_bar_to_format(self.format, method_new, owner=model_obj)
        elif hasattr(self, method_new):
            self._update_menu_bar_to_format(self.format, method_new, owner=self)
                #self._update_menu_bar_to_format(self.format)
                #actions = self._prepare_actions(self._icon_path, self.tools, self.checkables)
                #menu_items = self._create_menu_items(actions)
                #menu_items = self._create_menu_items()
                #self._populate_menu(menu_items)

    #def _load_force(self, out_filename):
        #"""loads a deflection file"""
        #self._load_deflection_force(out_filename, is_deflection=True, is_force=False)

    def setup_gui(self, is_gui: bool=True) -> None:
        """
        Setup the gui

        1.  starts the logging
        2.  reapplies the settings
        3.  create pickers
        4.  create main vtk actors
        5.  shows the Qt window
        """
        self.start_logging()
        #qsettings = QtCore.QSettings()
        qsettings = QSettingsLike(self.settings_filename)
        if hasattr(qsettings, 'load_json'):
            qsettings.load_json()

        self.create_vtk_actors()

        # build GUI and restore saved application state
        #nice_blue = (0.1, 0.2, 0.4)
        qpos_default = self.pos()
        unused_pos_default = qpos_default.x(), qpos_default.y()

        self.reset_settings = False
        #if self.reset_settings or qt_version in [5, 'pyside']:
            #self.settings.reset_settings()
        #else:
        self.settings.load(qsettings)
        if hasattr(self, 'update_formats'):
            # MainWindow: build only the enabled formats (Preferences "Formats" tab),
            # which were just loaded, so disabled formats are never imported
            self.update_formats()
        assert self.fmts != [], f'supported_formats={self.supported_formats}'

        self.set_tools()
        self.init_ui()
        # the menus are built after settings.load, so they need the saved font size
        self.set_menu_font(self.font())
        if self.reset_settings:
            self.res_dock.toggleViewAction()
        self.init_cell_picker()

        #unused_main_window_state = qsettings.value('main_window_state', default='')
        self.tool_actions.create_corner_axis()
        self.settings.finish_startup()
        #-------------
        # loading
        if is_gui:
            self.show()

    def setup_post(self, inputs) -> None:
        """interface for user defined post-scripts"""
        self.load_batch_inputs(inputs)

        if inputs['user_points'] is not None:
            for fname in inputs['user_points']:
                self.on_load_user_points(fname)

        if inputs['user_geom'] is not None:
            for fname in inputs['user_geom']:
                self.on_load_user_geom(fname)
        #self.set_anti_aliasing(16)

    def init_cell_picker(self) -> None:
        self.is_pick = False
        if not self.run_vtk:
            return
        self.vtk_interactor.SetPicker(self.node_picker)
        self.vtk_interactor.SetPicker(self.cell_picker)
        self.mouse_actions.setup_mouse_buttons(mode='probe_result')
        self.mouse_actions.setup_mouse_buttons(mode='default')

    def convert_units(self, unused_result_name: str,
                      result_value: np.ndarray,
                      xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """not 100% on types"""
        #self.input_units
        #self.display_units
        return result_value, xyz

    def _on_multi_pick(self, unused_a) -> None:
        """
        vtkFrustumExtractor
        vtkAreaPicker
        """
        pass

    def _on_cell_picker(self, unused_a) -> None:
        self.vtk_interactor.SetPicker(self.cell_picker)
        picker = self.cell_picker
        world_position = picker.GetPickPosition()
        cell_id = self.mouse_actions.get_picked_cell_id(picker)
        select_point = picker.GetSelectionPoint()  # get x,y pixel coordinate

        self.log_info('world_position = %s' % str(world_position))
        self.log_info(f'cell_id = {cell_id}')
        self.log_info('select_point = %s' % str(select_point))

    def _on_node_picker(self, unused_a) -> None:
        self.vtk_interactor.SetPicker(self.node_picker)
        picker = self.node_picker
        world_position = picker.GetPickPosition()
        node_id = picker.GetPointId()
        select_point = picker.GetSelectionPoint()  # get x,y pixel coordinate

        self.log_info("world_position = %s" % str(world_position))
        self.log_info(f'node_id = {node_id}')
        self.log_info("select_point = %s" % str(select_point))

    #def on_cell_picker(self):
        #self.log_command("self.on_cell_picker()")
        #picker = self.cell_picker
        #world_position = picker.GetPickPosition()
        #cell_id = picker.GetCellId()
        ##ds = picker.GetDataSet()
        #select_point = picker.GetSelectionPoint()  # get x,y pixel coordinate
        #self.log_info("world_position = %s" % str(world_position))
        #self.log_info("cell_id = %s" % cell_id)
        #self.log_info("select_point = %s" % str(select_point))
        #self.log_info("data_set = %s" % ds)

    #def get_2d_point(self, point3d, view_matrix,
                     #projection_matrix,
                     #width, height):
        #view_projection_matrix = projection_matrix * view_matrix
        ## transform world to clipping coordinates
        #point3d = view_projection_matrix.multiply(point3d)
        #win_x = math.round(((point3d.getX() + 1) / 2.0) * width)
        ## we calculate -point3D.getY() because the screen Y axis is
        ## oriented top->down
        #win_y = math.round(((1 - point3d.getY()) / 2.0) * height)
        #return Point2D(win_x, win_y)

    #def get_3d_point(self, point2D, width, height, view_matrix, projection_matrix):
        #x = 2.0 * win_x / client_width - 1
        #y = -2.0 * win_y / client_height + 1
        #view_projection_inverse = inverse(projection_matrix * view_vatrix)
        #point3d = Point3D(x, y, 0)
        #return view_projection_inverse.multiply(point3d)

    def make_gif(self, gif_filename: str, scale: float,
                 istep=None,
                 min_value=None, max_value=None,
                 animate_scale=True, animate_phase=False, animate_time=False,
                 icase_fringe=None, icase_disp=None, icase_vector=None,
                 animate_fringe=False, animate_disp=True, animate_vector=False,
                 icase_fringe_start=None, icase_fringe_end=None, icase_fringe_delta=None,
                 icase_disp_start=None, icase_disp_end=None, icase_disp_delta=None,
                 icase_vector_start=None, icase_vector_end=None, icase_vector_delta=None,
                 time: float=2.0, fps: int=30,
                 animation_profile: str='0 to scale',
                 nrepeat: int=0, magnify: int=1,
                 make_images: bool=True, delete_images: bool=False,
                 make_gif: bool=True,
                 stop_animation: bool=False, animate_in_gui: bool=True,
                 stop_animation_after_cycle: bool=True,
                 animate_trajectory: bool=False,
                 scene_animator=None,
                 animate_all_views: bool=False) -> bool:
        """
        Makes an animated gif

        Parameters
        ----------
        gif_filename : str
            path to the output gif & png folder
        scale : float
            the deflection scale factor; true scale
        istep : int; default=None
            the png file number (let's you pick a subset of images)
            useful for when you press ``Step``
        stop_animation : bool; default=False
            stops the animation immediately; don't make any images/gif
        stop_animation_after_cycle : bool; default=True
            stop the animation after doing a single cycle of animation
            used when making gifs?
        animate_in_gui : bool; default=True
            animates the model; don't make any images/gif
            stop_animation overrides animate_in_gui
            animate_in_gui overrides make_gif
        animate_scale : bool; default=True
            does a deflection plot (single subcase)
        animate_phase : bool; default=False
            does a complex deflection plot (single subcase)
        animate_time : bool; default=False
            does a deflection plot (multiple subcases)
        istep : int
            the png file number (let's you pick a subset of images)
            useful for when you press ``Step``
        time : float; default=2.0
            the runtime of the gif (seconds)
        fps : int; default=30
            the frames/second
        icase_fringe/disp/vector : int; default=None
            None : unused
            int : the result case to plot the deflection for
                  active if animate_scale=True or animate_phase=True
        icase_start : int; default=None
            starting case id
            None : unused
            int : active if animate_time=True
        icase_end : int; default=None
            starting case id
            None : unused
            int : active if animate_time=True
        icase_delta : int; default=None
            step size
            None : unused
            int : active if animate_time=True
        max_value : float; default=None
            the max value on the plot
        min_value : float; default=None
            the min value on the plot
        animation_profile : str; default='0 to scale'
            animation profile to follow
                '0 to Scale',
                '0 to Scale to 0',
                #'0 to Scale to -Scale to 0',
                '-Scale to Scale',
                '-scale to scale to -scale',
        nrepeat : int; default=0
            0 : loop infinitely
            1 : loop 1 time
            2 : loop 2 times
        make_images : bool; default=True
            make the images
        delete_images : bool; default=False
            cleanup the png files at the end
        make_gif : bool; default=True
            actually make the gif at the end
        animate_trajectory : bool; default=False
            flies the model along ``self.trajectory_obj`` (load it first);
            time/fps set the number of frames.  The fringe/disp/vector
            cases are fixed, or step through the icase_*_start/end/delta
            cases (if given) over the flight.  See ``_make_trajectory_gif``.

        For one sided data
        ------------------
         - scales/phases should be one-sided
         - time should be one-sided
         - analysis_time should be one-sided
         - set onesided=True

        For two-sided data
        ------------------
         - scales/phases should be one-sided
         - time should be two-sided
         - analysis_time should be one-sided
         - set onesided=False

        """
        # duration : float
        #     frame time (seconds)
        # stop_ after_cycle        animate  source
        # ----  ----------------   -------  ------
        # False ~animate=True      False    on_run
        # False ~animate=False     True     on_run
        #
        call_make_gif = make_gif or make_images
        if DEBUG_ANIMATION:
            print(f'  gui.make_gif: make_gif={make_gif} call_make_gif={call_make_gif}; '
                  f'stop_animation={stop_animation} stop_animation_after_cycle={stop_animation_after_cycle} animate_in_gui={animate_in_gui}')
        if stop_animation:
            self.stop_animation()
            return False

        if (animate_all_views and animate_in_gui
                and self.split_view_manager.nviews > 1):
            mgr = self.split_view_manager
            orig_view_id = mgr.active_view_id
            any_failed = False
            try:
                for vid in mgr.visible_view_ids:
                    self.set_active_view(vid)
                    if vid == orig_view_id:
                        v_fringe = icase_fringe
                        v_disp = icase_disp
                        v_vec = icase_vector
                        v_scale = scale
                    else:
                        v_fringe = self.icase_fringe
                        v_disp = self.icase_disp
                        v_vec = self.icase_vector
                        if v_disp is None and self.icase in self.result_cases:
                            obj_i, (ii, rname_i) = self.result_cases[self.icase]
                            if obj_i.get_scale(ii, rname_i) != 0.0:
                                v_disp = self.icase
                        if v_disp is not None and v_disp in self.result_cases:
                            obj_d, (id_i, rname_d) = self.result_cases[v_disp]
                            v_scale = obj_d.get_scale(id_i, rname_d) or scale
                        else:
                            v_scale = scale
                    if scene_animator is None and v_disp is None and not animate_time:
                        continue
                    failed = self.make_gif(
                        gif_filename, v_scale, istep=istep,
                        min_value=min_value, max_value=max_value,
                        animate_scale=animate_scale, animate_phase=animate_phase,
                        animate_time=animate_time,
                        icase_fringe=v_fringe, icase_disp=v_disp, icase_vector=v_vec,
                        animate_fringe=animate_fringe, animate_disp=animate_disp,
                        animate_vector=animate_vector,
                        icase_fringe_start=icase_fringe_start,
                        icase_fringe_end=icase_fringe_end,
                        icase_fringe_delta=icase_fringe_delta,
                        icase_disp_start=icase_disp_start,
                        icase_disp_end=icase_disp_end,
                        icase_disp_delta=icase_disp_delta,
                        icase_vector_start=icase_vector_start,
                        icase_vector_end=icase_vector_end,
                        icase_vector_delta=icase_vector_delta,
                        time=time, fps=fps, animation_profile=animation_profile,
                        nrepeat=nrepeat, magnify=magnify,
                        make_images=make_images, delete_images=delete_images,
                        make_gif=make_gif, stop_animation=False,
                        animate_in_gui=True,
                        stop_animation_after_cycle=stop_animation_after_cycle,
                        animate_trajectory=animate_trajectory,
                        scene_animator=scene_animator,
                        animate_all_views=False,
                    )
                    any_failed = any_failed or bool(failed)
            finally:
                self.set_active_view(orig_view_id)
            return any_failed

        if animate_trajectory:
            return self._make_trajectory_gif(
                gif_filename, scale, istep=istep,
                icase_fringe=icase_fringe, icase_disp=icase_disp, icase_vector=icase_vector,
                animate_disp=animate_disp, animate_vector=animate_vector,
                icase_fringe_start=icase_fringe_start, icase_fringe_end=icase_fringe_end,
                icase_fringe_delta=icase_fringe_delta,
                icase_disp_start=icase_disp_start, icase_disp_end=icase_disp_end,
                icase_disp_delta=icase_disp_delta,
                time=time, fps=fps, nrepeat=nrepeat, magnify=magnify,
                make_images=make_images, delete_images=delete_images, make_gif=make_gif,
                animate_in_gui=animate_in_gui,
                stop_animation_after_cycle=stop_animation_after_cycle,
                min_value=min_value, max_value=max_value)

        is_failed = True
        if not(animate_fringe or animate_disp or animate_vector) and scene_animator is None:
            msg = 'Either animate_fringe, animate_disp or animate_vector must be True'
            self.log_error(msg)
            self.stop_animation()
            return is_failed

        animate_scene = (
            scene_animator is not None and
            not (animate_scale or animate_phase or animate_time)
        )
        icase_disp_setup = icase_disp if animate_disp else None
        icase_vector_setup = icase_vector if animate_vector else None

        try:
            out = setup_animation(
                scale, istep=istep,
                animate_scale=animate_scale, animate_phase=animate_phase, animate_time=animate_time,
                icase_fringe=icase_fringe, icase_disp=icase_disp_setup, icase_vector=icase_vector_setup,
                icase_fringe_start=icase_fringe_start, icase_fringe_end=icase_fringe_end, icase_fringe_delta=icase_fringe_delta,
                icase_disp_start=icase_disp_start, icase_disp_end=icase_disp_end, icase_disp_delta=icase_disp_delta,
                icase_vector_start=icase_vector_start, icase_vector_end=icase_vector_end, icase_vector_delta=icase_vector_delta,
                time=time, fps=fps,
                animation_profile=animation_profile,
                animate_in_gui=animate_in_gui, # not used
                animate_scene=animate_scene)
        except (AssertionError, ValueError, RuntimeError, NotImplementedError) as error:
            self.log_error(str(error))
            self.stop_animation()
            return is_failed
        (phases, icases_fringe, icases_disp, icases_vector,
         isteps, scales,
         analysis_time, onesided, unused_endpoint) = out

        if scene_animator is not None:
            self.stop_animation(show_msg=False)
            try:
                scene_animator.setup(len(isteps))
            except (ValueError, RuntimeError) as error:
                self.log_error(f'Scene animation setup failed: {error}')
                scene_animator.reset()
                return is_failed
            self._active_scene_animator = scene_animator
            if istep is not None and animate_scene:
                i = int(istep) % len(isteps)
                is_valid = self.animation_update(
                    -1, -1, -1, icases_fringe[i], icases_disp[i], icases_vector[i],
                    scales[i], phases[i], animate_fringe, animate_vector,
                    1.0, min_value, max_value)
                scene_animator.update_frame(i)
                self.vtk_interactor.Render()
                return not is_valid

        icase_msg = _animation_icase_msg(
            animate_time,
            icase_fringe_start, icase_fringe_end, icase_fringe_delta,
            icase_disp_start, icase_disp_end, icase_disp_delta,
            icase_vector_start, icase_vector_end, icase_vector_delta,
            icase_fringe, icase_disp, icase_vector,
            animate_fringe, animate_disp, animate_vector,
        )

        if call_make_gif:
            try:
                is_failed = self.make_gif_helper(
                    gif_filename, icases_fringe, icases_disp, icases_vector, scales,
                    phases=phases, isteps=isteps,
                    animate_fringe=animate_fringe, animate_vector=animate_vector,
                    max_value=max_value, min_value=min_value,
                    time=time, analysis_time=analysis_time, fps=fps, magnify=magnify,
                    onesided=onesided, nrepeat=nrepeat,
                    make_images=make_images, delete_images=delete_images, make_gif=make_gif,
                    scene_animator=scene_animator)
            except Exception as error:
                self.log_error(str(error))
                if scene_animator is not None:
                    self.stop_animation(show_msg=False)
                raise
                # self.log_error(traceback.print_stack(f))
                # self.log_error('\n' + ''.join(traceback.format_stack()))
                # traceback.print_exc(file=self.log_error)


            #animate_in_gui = False
            if stop_animation_after_cycle:
                self.stop_animation()
                is_failed = False
                if DEBUG_ANIMATION:
                    print('returning stop_animation_after_cycle')
                return is_failed

        if len(icases_disp) == 1:
            if DEBUG_ANIMATION:
                print('returning len(icases_disp) == 1')
            return

        if animate_in_gui:
            msg = (
                f'self.make_gif({gif_filename!r}, scale={scale}, istep={istep},\n'
                f'    min_value={min_value}, max_value={max_value},\n'
                f'    animate_scale={animate_scale}, animate_phase={animate_phase},\n'
                f'    animate_time={animate_time},\n{icase_msg}'
                #'    icase_fringe=%s, icase_disp=%s, icase_vector=%s, \n'
                #'    icase_start=%s, icase_end=%s, icase_delta=%s,\n'
                f'    time={time}, fps={fps}, nrepeat={nrepeat}, magnify={magnify},\n'
                f'    animation_profile={animation_profile!r},\n'
                f'    make_images={make_images}, delete_images={delete_images}, make_gif={make_gif},\n'
                f'    stop_animation={stop_animation}, animate_in_gui={animate_in_gui},\n'
                f'    stop_animation_after_cycle={stop_animation_after_cycle})\n'
            )
            self.log_command(msg)
            # onesided has no advantages for in-gui animations and creates confusion
            if not animate_scene:
                scales, phases, icases_fringe, icases_disp, icases_vector, isteps = make_two_sided(
                    scales, phases, icases_fringe, icases_disp, icases_vector, isteps, onesided)

            self._animate_in_gui(
                min_value, max_value,
                scales, phases,
                icases_fringe, icases_disp, icases_vector,
                animate_fringe, animate_vector,
                fps, scene_animator=scene_animator)
            #is_failed = False
            #return is_failed

        is_failed = False
        if DEBUG_ANIMATION:
            print('returning animate_in_gui')
        return is_failed

    def _make_trajectory_gif(self, gif_filename: Optional[str], scale: float,
                             istep: Optional[int]=None,
                             icase_fringe: Optional[int]=None,
                             icase_disp: Optional[int]=None,
                             icase_vector: Optional[int]=None,
                             animate_disp: bool=True, animate_vector: bool=False,
                             icase_fringe_start=None, icase_fringe_end=None, icase_fringe_delta=None,
                             icase_disp_start=None, icase_disp_end=None, icase_disp_delta=None,
                             time: float=2.0, fps: int=30, nrepeat: int=0, magnify: int=1,
                             make_images: bool=True, delete_images: bool=False,
                             make_gif: bool=True, animate_in_gui: bool=True,
                             stop_animation_after_cycle: bool=True,
                             min_value=None, max_value=None) -> bool:
        """
        Flies the model along ``self.trajectory_obj`` (see ``make_gif``)

        There are time * fps frames spread evenly over the trajectory (or
        its tstart/tend).  The results are either fixed (icase_fringe,
        icase_disp * scale) or step through the icase_*_start/end/delta
        cases over the flight (case = floor(iframe * ncases / nframes)).

        Notes
        -----
        The flight plays once (no back and forth like Animate Scale).
        Stop (or the end of a gif) puts the model and camera back.
        """
        is_failed = True
        traj_obj = self.trajectory_obj
        self.stop_animation(show_msg=False)
        if traj_obj.trajectory is None:
            self.log_error('Animate Trajectory: load a trajectory first')
            return is_failed

        nframes = max(2, int(round(time * fps)))
        try:
            icases_fringe = _trajectory_cases(icase_fringe, icase_fringe_start,
                                              icase_fringe_end, icase_fringe_delta, nframes)
            if not animate_disp:
                icases_disp = [None] * nframes
            else:
                icases_disp = _trajectory_cases(icase_disp, icase_disp_start,
                                                icase_disp_end, icase_disp_delta, nframes)
            traj_obj.setup(nframes)
        except (ValueError, RuntimeError) as error:
            self.log_error(f'Animate Trajectory: {error}')
            traj_obj.reset()
            return is_failed

        iframes = np.arange(nframes)
        icases_vector = [icase_vector if animate_vector else None] * nframes
        if icase_fringe is None and icase_fringe_start is None and icases_disp[0] is not None:
            icases_fringe = icases_disp
        scales = np.full(nframes, scale if animate_disp else 1.0)
        phases = np.zeros(nframes)

        self.log_command(
            f'self.make_gif({gif_filename!r}, scale={scale}, istep={istep},\n'
            f'    animate_trajectory=True, icase_fringe={icase_fringe}, icase_disp={icase_disp},\n'
            f'    icase_vector={icase_vector}, animate_disp={animate_disp}, animate_vector={animate_vector},\n'
            f'    icase_fringe_start={icase_fringe_start}, icase_fringe_end={icase_fringe_end}, '
            f'icase_fringe_delta={icase_fringe_delta},\n'
            f'    icase_disp_start={icase_disp_start}, icase_disp_end={icase_disp_end}, '
            f'icase_disp_delta={icase_disp_delta},\n'
            f'    time={time}, fps={fps}, nrepeat={nrepeat}, magnify={magnify},\n'
            f'    make_images={make_images}, delete_images={delete_images}, make_gif={make_gif},\n'
            f'    animate_in_gui={animate_in_gui}, stop_animation_after_cycle={stop_animation_after_cycle})')

        if istep is not None:
            # Step: one frame; the model stays there until Stop/Wipe
            i = istep % nframes
            is_valid = self.animation_update(
                -1, -1, -1, icases_fringe[i], icases_disp[i], icases_vector[i],
                scales[i], phases[i], False, animate_vector, 1.0, min_value, max_value)
            traj_obj.update_frame(i)
            self.vtk_interactor.Render()
            return not is_valid

        if (make_images or make_gif) and gif_filename is not None:
            is_failed = self.make_gif_helper(
                gif_filename, icases_fringe, icases_disp, icases_vector, scales,
                phases=phases, isteps=iframes,
                animate_fringe=False, animate_vector=animate_vector,
                max_value=max_value, min_value=min_value,
                time=time, analysis_time=time, fps=fps, magnify=magnify,
                onesided=True, nrepeat=nrepeat,
                make_images=make_images, delete_images=delete_images, make_gif=make_gif,
                animate_trajectory=True)
            if stop_animation_after_cycle or not animate_in_gui:
                # write_gif returns True when the gif was made (same as make_gif)
                self.stop_animation()
                return False

        if animate_in_gui:
            self._animate_in_gui(
                min_value, max_value, scales, phases,
                np.array(icases_fringe), np.array(icases_disp), np.array(icases_vector),
                False, animate_vector, fps, animate_trajectory=True)
        is_failed = False
        return is_failed

    def _animate_in_gui(self, min_value: float, max_value: float,
                        scales: list[float], phases: list[float],
                        icases_fringe: int, icases_disp: int, icases_vector: int,
                        animate_fringe: bool, animate_vector: bool,
                        fps: int, animate_trajectory: bool=False,
                        scene_animator=None, view_id: Optional[int]=None):
        """helper method for ``make_gif`` (supports independent & lockstep multi-pane animation)"""
        if view_id is None:
            view_id = self.split_view_manager.active_view_id
        view_id = int(view_id)
        if view_id in self._pane_animations:
            # replace only this pane's animation; other panes keep running in lockstep
            self.stop_animation(show_msg=False,
                                reset_trajectory=not animate_trajectory,
                                reset_scene=scene_animator is None,
                                view_id=view_id)
        callback = AnimationCallback(self, scales, phases,
                                     icases_fringe, icases_disp, icases_vector,
                                     animate_fringe, animate_vector,
                                     min_value, max_value,
                                     animate_trajectory=animate_trajectory,
                                     scene_animator=scene_animator,
                                     view_id=view_id)
        self._pane_animations[view_id] = callback

        delay = int(1. / fps * 1000)
        if delay < 100:
            delay = 100
        if DEBUG_ANIMATION:
            print(f'delay = {delay} (view_id={view_id})')

        if self._animation_timer is None:
            self._animation_timer = QtCore.QTimer(self)
            self._animation_timer.timeout.connect(self._on_animation_tick)
        self._animation_timer.start(delay)

    def _on_animation_tick(self) -> None:
        """Steps every active pane animation in lockstep on one timer tick."""
        for callback in list(self._pane_animations.values()):
            callback.execute()

    def stop_animation(self, show_msg: bool=True, reset_trajectory: bool=True,
                       reset_scene: bool=True, view_id: Optional[int]=None):
        """
        removes the animation timer for one split-view pane (``view_id``) or
        all panes (``view_id=None``).

        reset_trajectory : bool; default=True
            puts a model that was flown along a trajectory back (and its camera)
        reset_scene : bool; default=True
            resets any active scene animator (turntable/clip/explode)
        """
        is_failed = False
        if reset_trajectory and self.trajectory_obj.is_active:
            self.trajectory_obj.reset()
        active_scene = getattr(self, '_active_scene_animator', None)
        if reset_scene and active_scene is not None:
            active_scene.reset()
            self._active_scene_animator = None
        if DEBUG_ANIMATION and show_msg:
            print('  gui.stop_animation')
            print(self.observers)

        if view_id is None:
            self._pane_animations.clear()
        else:
            self._pane_animations.pop(int(view_id), None)

        if not self._pane_animations and self._animation_timer is not None:
            self._animation_timer.stop()

        if view_id is None:
            if hasattr(self, '_animation_timer_id'):
                try:
                    self.vtk_interactor._Iren.DestroyTimer(self._animation_timer_id)
                except Exception:
                    pass
                delattr(self, '_animation_timer_id')

            if 'TimerEvent' in self.observers:
                observer_name = self.observers['TimerEvent']
                self.vtk_interactor.RemoveObserver(observer_name)
                del self.observers['TimerEvent']
                self.mouse_actions.setup_mouse_buttons(mode='default', force=True)
        return is_failed

    def animation_update(self,
                         icase_fringe0: int, icase_disp0: int, icase_vector0: int,
                         icase_fringe: int, icase_disp: int, icase_vector: int,
                         scale: float, phase: float,
                         animate_fringe: bool, unused_animate_vector: bool,
                         normalized_fringe_scale: Optional[float],
                         min_value: float, max_value: float) -> bool:
        """applies the animation update callback"""
        #print('icase_fringe=%r icase_fringe0=%r' % (icase_fringe, icase_fringe0))
        arrow_scale = None  # self.glyph_scale_factor * scale
        #icase_vector = None
        is_legend_shown = self.scalar_bar.is_shown
        # None: no deflection (cycle_results_explicit(None) would go to the next case)
        if icase_disp is not None and icase_disp != icase_disp0:
            # apply the fringe
            #
            # min/max value is used only for the time plot
            # it's assumed to be a displacement result, so the fringe=displacement
            #
            # keep the derivation/transform/etc. the user picked (#810)
            self.cycle_results_explicit(icase_disp, explicit=True,
                                        min_value=min_value, max_value=max_value,
                                        show_msg=False, reset_sidebar_args=False)

        #-----------------------------------------------------------------------
        if icase_disp is not None:
            try:
                # apply the deflection
                self.update_grid_by_icase_scale_phase(icase_disp, scale, phase=phase)
            except(AttributeError, KeyError) as error:
                self.log_error(f'Invalid Displacement Case {icase_disp:d}{str(error)}')
                return False

        if icase_vector is not None:
            providers = getattr(self, 'vector_glyph_providers', [])
            vec_obj, (vec_i, vec_res_name) = self.result_cases[icase_vector]
            if get_vector_glyph_provider(providers, vec_obj, vec_i, vec_res_name) is not None:
                vec_scale = 1.0 if normalized_fringe_scale is None else normalized_fringe_scale
                self._show_provider_vector_glyphs(
                    vec_obj, vec_i, vec_res_name,
                    scale=vec_scale, phase=phase)
            elif icase_vector != icase_vector0:
                try:
                    # apply the nodal forces
                    self.update_forces_by_icase_scale_phase(icase_vector, arrow_scale, phase=phase)
                except(AttributeError, KeyError) as error:
                    self.log_error(f'Invalid Vector Case {icase_vector:d}{str(error)}')
                    return False

        #-----------------------------------------------------------------------
        if icase_fringe is not None and icase_fringe != icase_fringe0:
            is_valid = self.on_fringe(icase_fringe,
                                      update_legend_window=False, show_msg=False)
            if not is_valid:
                self.log_error(f'Invalid Fringe Case {icase_fringe:d}')
                return False

        # on_fringe (and cycle_results_explicit) always turn the legend on,
        # so restore a hidden legend; otherwise it reappears in the gif (#598)
        if not is_legend_shown and self.scalar_bar.is_shown:
            self.hide_legend()

        is_valid = self.animation_update_fringe(
            icase_fringe, animate_fringe, normalized_fringe_scale)
        if not is_valid:
            return is_valid

        is_valid = True
        return is_valid

    def animation_update_fringe(self, icase_fringe: int,
                                animate_fringe: bool,
                                normalized_fringe_scale: Optional[float]) -> bool:
        """
        Updates the:
         - vtk fringe
         - scalar bar
         - min/max actor location

        """
        if animate_fringe:
            # e^(i*(theta + phase)) = sin(theta + phase) + i*cos(theta + phase)
            is_valid, data = self._update_vtk_fringe(icase_fringe, normalized_fringe_scale)
            if not is_valid:
                return is_valid

            #icase = data.icase
            legend_title = data.legend_title
            location = data.location
            min_value = data.min_value
            max_value = data.max_value
            #norm_value = data.norm_value
            imin = data.imin
            imax = data.imax
            data_format = data.data_format
            nlabels = data.nlabels
            labelsize = data.labelsize
            ncolors = data.ncolors
            colormap = data.colormap
            location = data.location
            #subcase_id = data.subcase_id
            #subtitle = data.subtitle
            #label = data.label

            settings: Settings = self.settings
            is_legend_shown = self.scalar_bar.is_shown
            is_horizontal = settings.is_horizontal_scalar_bar
            self.update_scalar_bar(legend_title, min_value, max_value,
                                   data_format,
                                   nlabels=nlabels, labelsize=labelsize,
                                   ncolors=ncolors, colormap=colormap,
                                   is_horizontal=is_horizontal,
                                   is_shown=is_legend_shown,
                                   labels=self.get_result_labels(icase_fringe))

            #obj.get_vector_array_by_phase(i, name, )
            self._update_min_max_actors(location, icase_fringe,
                                        imin, min_value,
                                        imax, max_value)
        is_valid = True
        return is_valid

    def make_gif_helper(self, gif_filename: str,
                        icases_fringe: int, icases_disp: int, icases_vector: int,
                        scales: list[float], phases: Optional[list[float]]=None,
                        isteps=None,
                        animate_fringe: bool=False, animate_vector: bool=False,
                        max_value=None, min_value=None,
                        time: float=2.0, analysis_time: float=2.0,
                        fps: int=30, magnify: int=1,
                        onesided: bool=True, nrepeat: int=0,
                        make_images: bool=True, delete_images: bool=False,
                        make_gif: bool=True, animate_trajectory: bool=False,
                        scene_animator=None) -> bool:
        """
        Makes an animated gif

        Parameters
        ----------
        gif_filename : str
            path to the output gif & png folder
        icases_fringe : int / list[int]
            the result case to plot the deflection for
        icases_disp : int / list[int]
            the result case to plot the deflection for
        icases_vector : int / list[int]
            the result case to plot the deflection for
        scales : list[float]
            list[float] : the deflection scale factors; true scale
        phases : list[float]; default=None
            list[float] : the phase angles (degrees)
            None -> animate scale
        animate_fringe : bool; default=False
            animate the fringe/colors
        animate_vector : bool; default=False
            animate the arrow actor
        max_value : float; default=None
            the max value on the plot
        min_value : float; default=None
            the min value on the plot
        isteps : list[int]
            the png file numbers (let's you pick a subset of images)
            useful for when you press ``Step``
        time : float; default=2.0
            the runtime of the gif (seconds)
        analysis_time : float; default=2.0
            The time we actually need to simulate (seconds).
            We don't need to take extra pictures if they're just copies.
        fps : int; default=30
            the frames/second
        onesided : bool; default=True
            should the animation go up and back down
            True : the video will use images [0...N]
            False : the video will use images [0...N...0]
        nrepeat : int; default=0
            0 : loop infinitely
            1 : loop 1 time
            2 : loop 2 times
        make_images : bool; default=True
            make the images
        delete_images : bool; default=False
            cleanup the png files at the end
        make_gif : bool; default=True
            actually make the gif at the end
        magnify : int; default=1
            magnification factor to increase the resolution
        animate_trajectory : bool; default=False
            moves the model to the istep-th frame of ``self.trajectory_obj``

        For one sided data
        ------------------
         - scales/phases should be one-sided
         - time should be one-sided
         - analysis_time should be one-sided
         - set onesided=True

        For two-sided data
        ------------------
         - scales/phases should be one-sided
         - time should be two-sided
         - analysis_time should be one-sided
         - set onesided=False
        """
        assert fps >= 1, fps
        nframes = ceil(analysis_time * fps)
        if scene_animator is not None and isteps is not None:
            nframes = max(nframes, len(isteps))
        assert nframes >= 2, nframes
        unused_duration = time / nframes  # frame time
        nframes = int(nframes)

        phases, icases_fringe, icases_disp, icases_vector, isteps, scales = update_animation_inputs(
            phases, icases_fringe, icases_disp, icases_vector,
            isteps, scales, analysis_time, fps)

        if gif_filename is not None:
            png_dirname = os.path.dirname(os.path.abspath(gif_filename))
            if not os.path.exists(png_dirname):
                os.makedirs(png_dirname)

            png_filenames = []
            fmt = gif_filename[:-4] + '_%%0%dd.png' % (len(str(nframes)))

        own_scene_setup = (
            scene_animator is not None and
            not getattr(scene_animator, 'is_active', False)
        )
        if own_scene_setup:
            scene_animator.setup(len(isteps))

        icase_fringe0 = -1
        icase_disp0 = -1
        icase_vector0 = -1
        is_failed = True
        camera0 = vtkCamera()
        camera0.DeepCopy(self.rend.GetActiveCamera())
        try:
            if make_images:
                scale_max = max(abs(scales.max()), abs(scales.min()))
                for istep, icase_fringe, icase_disp, icase_vector, scale, phase in zip(
                        isteps, icases_fringe, icases_disp, icases_vector, scales, phases):

                    # no deflection (e.g., a fringe-only time animation): full fringe
                    normalized_fringe_scale = scale / scale_max if scale_max > 0. else 1.
                    is_valid = self.animation_update(
                        icase_fringe0, icase_disp0, icase_vector0,
                        icase_fringe, icase_disp, icase_vector,
                        scale, phase,
                        animate_fringe, animate_vector,
                        normalized_fringe_scale,
                        min_value, max_value)
                    if not is_valid:
                        return is_failed
                    if animate_trajectory:
                        self.trajectory_obj.update_frame(istep)
                    if scene_animator is not None:
                        scene_animator.update_frame(istep)
                    # same as AnimationCallback; don't reload the case every frame
                    icase_fringe0 = icase_fringe
                    icase_disp0 = icase_disp
                    icase_vector0 = icase_vector
                    if gif_filename is not None:
                        png_filename = fmt % istep
                        self.on_take_screenshot(fname=png_filename, magnify=magnify,
                                                show_msg=False)
                        png_filenames.append(png_filename)
                if gif_filename is None:
                    # every frame was valid and there's no gif to write
                    is_failed = False
            else:
                for istep in isteps:
                    png_filename = fmt % istep
                    png_filenames.append(png_filename)
                    check_path(png_filename, 'png_filename')
        finally:
            if own_scene_setup:
                scene_animator.reset()
            self.rend.GetActiveCamera().DeepCopy(camera0)
            self.vtk_interactor.Render()

        if gif_filename is not None and png_filenames:
            is_failed = write_gif(
                gif_filename, png_filenames, time=time,
                onesided=onesided,
                nrepeat=nrepeat, delete_images=delete_images,
                make_gif=make_gif)
        return is_failed

    def ResetCamera(self):
        self.GetCamera().ResetCamera()

    def GetCamera(self):
        return self.rend.GetActiveCamera()

    def _simulate_key_press(self, key):
        """
        A little hack method that simulates pressing the key for the VTK
        interactor. There is no easy way to instruct VTK to e.g. change mouse
        style to 'trackball' (as by pressing 't' key),
        (see http://public.kitware.com/pipermail/vtkusers/2011-November/119996.html)
        therefore we trick VTK to think that a key has been pressed.

        Parameters
        ----------
        key : str
            a key that VTK should be informed about, e.g. 't'
        """
        #print("key_press = ", key)
        if key == 'f':  # change focal point
            #print('focal_point!')
            return
        self.vtk_interactor._Iren.SetEventInformation(0, 0, 0, 0, key, 0, None)
        self.vtk_interactor._Iren.KeyPressEvent()
        self.vtk_interactor._Iren.CharEvent()

        #if key in ['y', 'z', 'X', 'Y', 'Z']:
            #self.update_camera(key)

    def _finish_results_io2(self, model_name: str,
                            form, cases,
                            reset_labels: bool=True):
        """
        Adds results to the Sidebar

        Parameters
        ----------
        model_name : str
            the name of the model; unused
        form : list[pairs]
            There are two types of pairs
            header_pair : (str, None, list[pair])
                defines a heading
                str : the sidebar label
                None : flag that there are sub-results
                list[pair] : more header/result pairs
            result_pair : (str, int, list[])
                str : the sidebar label
                int : the case id
                list[] : flag that there are no sub-results
        cases : dict[case_id] = result
            case_id : int
                the case id
            result : GuiResult
                the class that stores the result
        reset_labels : bool; default=True
            should the label actors be reset

        form = [
            'Model', None, [
                ['NodeID', 0, []],
                ['ElementID', 1, []]
                ['PropertyID', 2, []]
            ],
            'time=0.0', None, [
                ['Stress', 3, []],
                ['Displacement', 4, []]
            ],
            'time=1.0', None, [
                ['Stress', 5, []],
                ['Displacement', 6, []]
            ],
        ]
        cases = {
            0 : GuiResult(...),  # NodeID
            1 : GuiResult(...),  # ElementID
            2 : GuiResult(...),  # PropertyID
            3 : GuiResult(...),  # Stress; t=0.0
            4 : GuiResult(...),  # Displacement; t=0.0
            5 : GuiResult(...),  # Stress; t=1.0
            6 : GuiResult(...),  # Displacement; t=1.0
        }
        case_keys = [0, 1, 2, 3, 4, 5, 6]
        """
        for obj, (i, resname) in cases.items():
            assert resname != 'main', obj
        self.turn_corner_text_on()
        self._set_results(form, cases)
        # assert len(cases) > 0, cases
        # self.case_keys = cases.keys()
        # self.case_keys = sorted(cases.keys())
        assert isinstance(cases, dict), type(cases)

        self.on_update_geometry_properties(self.geometry_properties, write_log=False)
        # self.result_cases = cases

        #print("cases =", cases)
        #print("case_keys =", self.case_keys)

        self.reset_labels(reset_minus1=reset_labels)
        self.cycle_results_explicit()  # start at nCase=0
        if self.ncases:
            self.scalar_bar_actor.VisibilityOn()
            self.scalar_bar_actor.Modified()

        #data = [
        #    ('A', []),
        #    ('B', []),
        #    ('C', []),
        #]

        data = []
        for key in self.case_keys:
            assert isinstance(key, integer_types), key
            unused_obj, (i, resname) = self.result_cases[key]
            assert resname != 'main', resname
            tuple_data = (i, [])
            data.append(tuple_data)

        self.res_widget.set_case_keys(self.case_keys)
        self.res_widget.update_results(form, self.name)

        key = self.case_keys[0]
        location = self.get_case_location(key)
        method = 'centroid' if location else 'nodal'

        data2 = [(method, None, [])]
        self.res_widget.update_methods(data2)

        if self.node_ids is None:  # pragma: no cover
            raise RuntimeError('implement self.node_ids for this format')
        #if self.element_ids is None:  # pragma: no cover
            #raise RuntimeError('implement self.element_ids for this format')

        #eids = np.arange(172)
        #eids = []
        #self.hide_elements_mask(eids)
        if self.element_ids is None or len(self.element_ids) == 0:
            self.element_ids = np.array([], dtype='int32')
            elements_pound = 1
        else:
            elements_pound = self.element_ids[-1]
        nodes_pound = self.node_ids[-1]
        main_group = Group(
            'main',
            '', elements_pound,
            '', nodes_pound,
            editable=False)
        main_group.element_ids = self.element_ids
        main_group.node_ids = self.node_ids
        self.groups['main'] = main_group
        if self.is_groups:
            self.post_group(main_group)
            #self.show_elements_mask(np.arange(self.nelements))
        elif getattr(self, 'selection', None) is not None:
            # the mask was built on demand (e.g., CFD Regions); show the new model
            self.show_ids_mask(np.arange(self.nelements))

        for unused_module_name, module in self.modules.items():
            module.post_load_geometry()
        self.split_view_manager.sync_geometry_from_active(reset_labels=reset_labels)
        #self.create_groups_by_model_group()

    def _set_methods_by_icase(self, icase: Optional[int]) -> bool:
        """
        fills up the Methods in the Sidebar

        This is a callback function from the Sidebar
        """
        if icase is None:
            return False
        obj, (i, resname) = self.result_cases[icase]

        obj = cast(GuiResult | DisplacementResults, obj)
        methods = obj.get_methods(i, resname)

        data = []
        for method in methods:
            datai = (method, None, [])
            data.append(datai)
        self.res_widget.update_methods(data)

        is_methods_visible = obj.has_methods_table(i, resname)
        is_coord_visible, coords = obj.has_coord_transform(i, resname)
        is_derivation_visible, min_max_averages_dict = obj.has_derivation_transform(i, resname)
        is_nodal_combine_visible, combine_methods = obj.has_nodal_combine_transform(i, resname)
        is_domain_visible, averaging_domains = obj.has_averaging_domain(i, resname)
        is_avg_method_visible, averaging_methods = obj.has_averaging_method(i, resname)
        (is_enabled_fringe, is_checked_fringe,
         is_enabled_disp, is_checked_disp,
         is_enabled_vector, is_checked_vector) = self.get_output_checks(obj, i, resname)

        self.res_widget.set_methods_table_visible(is_methods_visible)
        self.res_widget.set_coord_transform_visible(is_coord_visible, coords)
        self.res_widget.set_derivation_visible(is_derivation_visible, min_max_averages_dict) # min/max/avg
        self.res_widget.set_nodal_combine_visible(is_nodal_combine_visible, combine_methods)
        if hasattr(self.res_widget, 'set_averaging_domain_visible'):
            self.res_widget.set_averaging_domain_visible(is_domain_visible, averaging_domains)
        if hasattr(self.res_widget, 'set_averaging_method_visible'):
            self.res_widget.set_averaging_method_visible(is_avg_method_visible, averaging_methods)
        self.res_widget.set_output_checkbox(
            is_enabled_fringe, is_checked_fringe,
            is_enabled_disp, is_checked_disp,
            is_enabled_vector, is_checked_vector)

        #self.res_widget.set_displacement_scale_visible(is_visible)

        return True


    def clear_application_log(self, force: bool=False) -> None:
        """
        Clears the application log

        Parameters
        ----------
        force : bool; default=False
            clears the dialog without asking
        """
        # popup menu
        if force:
            self.log_widget.clear()
            self.log_command(f'self.clear_application_log(force={force})')
        else:
            widget = QWidget()
            title = 'Clear Application Log'
            msg = 'Are you sure you want to clear the Application Log?'
            result = QMessageBox.question(widget, title, msg,
                                          QMessageBox.Yes | QMessageBox.No, QMessageBox.No)
            if result == QMessageBox.Yes:
                self.log_widget.clear()
                self.log_command(f'self.clear_application_log(force={force})')

    #---------------------------------------------------------------------------------------
    # PICKER
    @property
    def node_picker_size(self):
        """Gets the node picker size"""
        return self.node_picker.GetTolerance()

    @node_picker_size.setter
    def node_picker_size(self, size):
        """Sets the node picker size"""
        assert size >= 0., size
        self.node_picker.SetTolerance(size)

    @property
    def element_picker_size(self):
        """Gets the element picker size"""
        return self.cell_picker.GetTolerance()

    @element_picker_size.setter
    def element_picker_size(self, size):
        """Sets the element picker size"""
        assert size >= 0., size
        self.cell_picker.SetTolerance(size)

    #---------------------------------------------------------------------------------------
    def on_set_anti_aliasing(self, scale=0):
        assert isinstance(scale, int), f'scale={scale!r}; type={type(scale)}'
        renwin = self.render_window
        renwin.LineSmoothingOn()
        renwin.PolygonSmoothingOn()
        renwin.PointSmoothingOn()
        renwin.SetMultiSamples(scale)
        self.vtk_interactor.Render()
        self.log_command(f'self.on_set_anti_aliasing({scale!r})')

    #---------------------------------------------------------------------------------------

    def on_set_modify_groups(self):
        """
        Opens a dialog box to set:

        +--------+----------+
        |  Name  |  String  |
        +--------+----------+
        |  Min   |  Float   |
        +--------+----------+
        |  Max   |  Float   |
        +--------+----------+
        | Format | pyString |
        +--------+----------+
        """
        on_set_modify_groups(self)

    def _apply_modify_groups(self, data):
        """called by on_set_modify_groups when apply is clicked"""
        self.on_update_modify_groups(data)
        imain = self._modify_groups_window.imain
        name = self._modify_groups_window.keys[imain]
        self.post_group_by_name(name)
        self.update_group_actors()

    def on_update_modify_groups(self, out_data):
        """
        Applies the changed groups to the different groups if
        something changed.
        """
        #self.groups = out_data
        data = {}
        groups_dict = {group_id: group for group_id, group in out_data.items()
                       if isinstance(group_id, integer_types)}
        for unused_group_id, group in sorted(groups_dict.items()):
            if not isinstance(group, Group):
                continue
            data[group.name] = group
        self.groups = data

def populate_sub_qmenu(menu, items, actions):
    sub_menu_name = items[0]
    sub_menu = menu.addMenu(sub_menu_name)
    for ii_count, ii in enumerate(items[1:]):
        if not isinstance(ii, str):
            raise RuntimeError('what is this...action ii() = %r' % ii())
        action = actions[ii]
        if ii_count > 0:
            action.setChecked(False)
        sub_menu.addAction(action)

def populate_sub_qtoolbar(toolbar, items, actions):
    """
    refs
    https://www.walletfox.com/course/customqtoolbutton.php
    https://stackoverflow.com/questions/9076332/qt-pyqt-how-do-i-create-a-drop-down-widget-such-as-a-qlabel-qtextbrowser-etc
    """
    sub_menu_name = items[0]
    action0 = actions[sub_menu_name]

    drop_down_menu = QMenu()

    custom_button = QToolButton()
    custom_button.setPopupMode(QToolButton.InstantPopup)
    custom_button.setMenu(drop_down_menu)
    custom_button.setDefaultAction(action0)

    toolbar.addWidget(custom_button)

    for unused_ii_count, itemi in enumerate(items[1:]):
        if not isinstance(itemi, str):
            raise RuntimeError('what is this...action ii() = %r' % itemi())
        action = actions[itemi]
        # temp
        #if ii_count > 0:
            #action.setChecked(False)
        drop_down_menu.addAction(action)  # thrown in the trash?

def get_image_reader(image_filename: str):
    fmt = os.path.splitext(image_filename)[1].lower()
    if fmt not in ['.jpg', '.jpeg', '.png', '.tif', '.tiff', '.bmp']:
        msg = f'invalid image type={fmt!r}; filename={image_filename!r}'
        raise NotImplementedError(msg)

    if fmt in ['.jpg', '.jpeg']:
        image_reader = vtkJPEGReader()
    elif fmt == '.png':
        image_reader = vtkPNGReader()
    elif fmt in ['.tif', '.tiff']:
        image_reader = vtkTIFFReader()
    elif fmt == '.bmp':
        image_reader = vtkBMPReader()
    #elif fmt == '.ps': # doesn't exist?
        #self.image_reader = vtkPostScriptReader()
    else:
        raise NotImplementedError(f'invalid image type={fmt!r}; filename={image_filename!r}')
    return image_reader

def update_shortcut_tip_func_visible(used_shortcuts: dict[str, str],
                                     action: QAction,
                                     name: str,
                                     shortcut: str,
                                     tip: str,
                                     func: Callable,
                                     is_visible: bool,
                                     text: str='') -> None:

    if shortcut:
        #print(f'Tool name={name!r} txt={txt!r} shortcut={shortcut!r}')
        if shortcut in BANNED_SHORTCUTS:
            raise RuntimeError(f'tool name={name!r} has a shortcut='
                               f'{shortcut!r} that is banned.  '
                               'Pick a different letter')
        if shortcut in used_shortcuts:
            raise RuntimeError(f'tool name={name!r} has a shortcut='
                               f'{shortcut!r} that is already used.  '
                               'Pick a different letter.  '
                               f'Used={used_shortcuts[shortcut]}')
        used_shortcuts[shortcut] = shortcut

        #shortcut = _update_shortcut(shortcut)
        action.setShortcut(shortcut)
        #actions[name].setShortcutContext(QtCore.Qt.WidgetShortcut)

    if text:
        action.setText(text)
    if tip:
        action.setStatusTip(tip)
    if func:
        action.triggered.connect(func)
    action.setVisible(is_visible)


def tools_to_shortcut_tools(tools) -> list[Tool]:
    base_tool_shortcuts = defaultdict(str)
    for key, shortcut in BASE_TOOL_SHORTCUTS.items():
        base_tool_shortcuts[key] = shortcut

    # flag,  label,   picture,     shortcut, tooltip             func
    tools2 = []
    for tooli in tools:
        if len(tooli) == 6:
            (key, label, picture, tooltip, func, visible) = tooli
            tool2 = (key, label, picture, base_tool_shortcuts[key], tooltip, func, visible)
            tools2.append(tool2)
        else:
            tools2.append(tooli)
    return tools2

def _trajectory_cases(icase: Optional[int],
                      icase_start: Optional[int], icase_end: Optional[int],
                      icase_delta: Optional[int], nframes: int) -> list[Optional[int]]:
    """
    The result case of each trajectory frame: fixed (icase) or spread
    over the frames (icase_start:icase_end+1:icase_delta)
    """
    if icase_start is None:
        return [icase] * nframes
    icases = np.arange(icase_start, icase_end + 1, icase_delta or 1)
    if len(icases) == 0:
        raise ValueError(f'no cases from icase_start={icase_start} to icase_end={icase_end}')
    index = (np.arange(nframes) * len(icases)) // nframes
    return [int(icase) for icase in icases[index]]


def _animation_icase_msg(animate_time: bool,
                         icase_fringe_start, icase_fringe_end, icase_fringe_delta,
                         icase_disp_start, icase_disp_end, icase_disp_delta,
                         icase_vector_start, icase_vector_end, icase_vector_delta,
                         icase_fringe, icase_disp, icase_vector,
                         animate_fringe, animate_disp, animate_vector,) -> str:
    if animate_time:
        icase_msg = (
            '    icase_fringe_start=%s, icase_fringe_end=%s, icase_fringe_delta=%s,\n'
            '    icase_disp_start=%s, icase_disp_end=%s, icase_disp_delta=%s,\n'
            '    icase_vector_start=%s, icase_vector_end=%s, icase_vector_delta=%s,\n' % (
            icase_fringe_start, icase_fringe_end, icase_fringe_delta,
            icase_disp_start, icase_disp_end, icase_disp_delta,
            icase_vector_start, icase_vector_end, icase_vector_delta))
    else:
        icase_msg = (
            '    icase_fringe=%s, icase_disp=%s, icase_vector=%s, \n'
            '    animate_fringe=%s, animate_disp=%s, animate_vector=%s, \n' % (
                icase_fringe, icase_disp, icase_vector,
                animate_fringe, animate_disp, animate_vector,
            ))
    return icase_msg
