import os
import sys
import traceback
import time as time_module
from typing import Optional, Any, cast, Callable, TYPE_CHECKING

import numpy as np
from qtpy.compat import getopenfilename

from pyNastran.utils import check_path, print_bad_path
from pyNastran.femutils.io import loadtxt_nice
from pyNastran.gui.utils.paths import get_delimiter_from_filename

from pyNastran.bdf.patran_utils.read_patran_custom_results import load_patran_nod

from pyNastran.gui.qt_files.base_gui import BaseGui
from pyNastran.gui.utils.load_results import (
    load_csv, load_deflection_csv, create_res_obj,
    load_user_geom,
)
from pyNastran.gui.qt_files.user_geometry import add_user_geometry
from pyNastran.gui.utils.vtk.vtk_utils import (
    create_vtk_cells_of_constant_element_type, numpy_to_vtk_points)

from pyNastran.gui.gui_objects.settings import Settings, filter_recent_files
from pyNastran.gui.menus.groups_modify.group_actors import remove_group_actors
if TYPE_CHECKING:  # pragma: no cover
    #from pyNastran.gui.menus.results_sidebar import ResultsSidebar
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.gui.qt_files.tool_actions import ToolActions
IS_TESTING = 'test' in sys.argv[0]
try:
    import tables as _tables  # noqa: F401
    IS_TABLES = True
except ImportError:  # pragma: no cover
    IS_TABLES = False


class LoadActions(BaseGui):
    """performance mode should be handled in the main gui to minimize flipping"""

    def __init__(self, gui):
        super().__init__(gui)
        self.model_objs: dict[str, Any] = {}

    #@property
    #def log(self):
        #"""links the the GUI's log"""
        #return self.gui.log

    def on_load_geometry(self, infile_name=None, geometry_format=None,
                         name: str='main',
                         plot: bool=True,
                         stop_on_failure: bool=False) -> bool:
        """
        Loads a baseline geometry

        Parameters
        ----------
        infile_name : str / model object; default=None -> popup
            path to the filename
            model object : an in-memory model the format's loader accepts
                (e.g., a ``BDF`` with geometry_format='nastran'); nothing is
                written to disk and the recent files aren't changed
        geometry_format : str; default=None
            the geometry format for programmatic loading
        name : str; default='main'
            the name of the actor; don't use this
        plot : bool; default=True
            Should the baseline geometry have results created and plotted/rendered?
            If you're calling the on_load_results method immediately after, set it to False
        stop_on_failure : bool; default=True
            stop the code if True

        Returns
        -------
        is_failed : bool
            did the function fail?

        """
        if getattr(self.gui, '_is_loading', False):
            self.gui.log_warning('A file is already being loaded; please wait until it finishes.')
            return True
        assert isinstance(name, str), f'name={name!r} type={type(name)}; infile_name={infile_name} geometry_format={geometry_format!r}; plot={plot}; stop_on_failure={stop_on_failure}'
        if isinstance(infile_name, bool):
            # the menu/toolbar action passes QAction.triggered's checked
            # flag; it's not a model object -> popup
            infile_name = None
        is_model = infile_name is not None and not isinstance(infile_name, (str, os.PathLike))
        if is_model and not geometry_format:
            self.gui.log_error('a model object needs a geometry_format (e.g., nastran)')
            return True
        if not is_model and infile_name is not None:
            infile_str = os.fspath(infile_name)
            if ((geometry_format is not None and geometry_format.lower() == 'pynas')
                    or infile_str.lower().endswith('.pynas')):
                return self._load_pynas_from_geometry(
                    infile_str, plot=plot, stop_on_failure=stop_on_failure)
        # what the log / window title show
        display_name = (f'<{type(infile_name).__name__} object>' if is_model
                        else infile_name)
        is_failed, out = self._load_geometry_filename(
            geometry_format, infile_name)
        if is_failed:
            print("is_failed =", is_failed)
            return is_failed

        if not hasattr(self, 'model_objs'):
            self.model_objs = {}

        gui = self.gui
        has_results = False
        infile_name, load_function, filter_index, formats, geometry_format2 = out
        if (not is_model and infile_name is not None
                and ((geometry_format2 and geometry_format2.lower() == 'pynas')
                     or os.fspath(infile_name).lower().endswith('.pynas'))):
            return self._load_pynas_from_geometry(
                os.fspath(infile_name), plot=plot, stop_on_failure=stop_on_failure)
        if load_function is not None:
            if not is_model and not os.path.exists(infile_name) and geometry_format:
                msg = f'input file={infile_name!r} does not exist'
                gui.log_error(msg)
                gui.log_error(print_bad_path(infile_name))
                return True

            #settings: Settings = gui.settings
            #if settings.use_startup_directory and os.path.exists(settings.startup_directory):
                #last_dir = settings.startup_directory
            #else:
            if not is_model:
                self._set_last_dir(infile_name)

            if gui.name == '':
                name = 'main'
            else:
                print('name = %r' % name)

            if name != gui.name:
                #scalar_range = self.grid_selected.GetScalarRange()
                #self.grid_mapper.SetScalarRange(scalar_range)
                gui.grid_mapper.ScalarVisibilityOff()
                #self.grid_mapper.SetLookupTable(self.color_function)
            gui.name = name

            # clear out old format-specific data before resetting grids/actors
            prev_model_obj = self.model_objs.pop(name, None)
            if gui.model_type is not None:
                clear_name = 'clear_' + gui.model_type
                if prev_model_obj is not None and hasattr(prev_model_obj, clear_name):
                    getattr(prev_model_obj, clear_name)()
                elif hasattr(gui, clear_name):
                    getattr(gui, clear_name)()
                gui.model_type = None

            gui._reset_model(name)

            # clear out old menu/group data
            if name == 'main':
                # the Fluent/Cart3D loaders refill this
                if gui.cfd_regions_obj is not None:
                    gui.cfd_regions_obj.clear()
                # the section planes are for the old model
                gui.clipping_obj.clear()
                # the groups have the old model's ids; the loader makes a
                # new 'main' (and the Nastran loader rebuilds the
                # property/material groups)
                gui.groups = {}
                gui.group_active = 'main'
                remove_group_actors(gui, render=False)
                # the loader sets the categories of the new model (if it has any)
                gui.model_browser_obj.clear()
                gui.model_check_obj.clear()
                if gui.contact_display_obj is not None:
                    gui.contact_display_obj.clear()

            gui.log_info(f'reading {geometry_format} file {display_name!r}')

            try:
                time0 = time_module.time()
                #print(gui.format_class_map)

                if hasattr(gui, 'resolve_format_class'):
                    found_cls, cls = gui.resolve_format_class(geometry_format2)
                elif geometry_format2 in gui.format_class_map:
                    found_cls, cls = True, gui.format_class_map[geometry_format2]
                else:
                    found_cls, cls = False, None

                if found_cls:
                    # initialize the class
                    if cls is None:
                        has_results = load_function(infile_name, name=name, plot=plot)  # self.last_dir,
                    else:
                        cls_obj = cls(gui)
                        self.model_objs[name] = cls_obj
                        function_name2 = f'load_{geometry_format2}_geometry'
                        load_function2 = getattr(cls_obj, function_name2)
                        has_results = load_function2(infile_name, name=name, plot=plot)
                else:
                    print(load_function)
                    has_results = load_function(infile_name, name=name, plot=plot) # self.last_dir,

                dt = time_module.time() - time0
                print('dt_load = %.2f sec = %.2f min' % (dt, dt / 60.))
                #else:
                    #name = load_function.__name__
                    #self.log_error(str(args))
                    #self.log_error("'plot' needs to be added to %r; "
                                   #"args[-1]=%r" % (name, args[-1]))
                    #has_results = load_function(infile_name) # , self.last_dir
                    #form, cases = load_function(infile_name) # , self.last_dir
            except Exception as error:
                #raise
                msg = traceback.format_exc()
                gui.log_error(msg)
                if stop_on_failure or gui.dev:
                    raise
                return True
            #self.vtk_panel.Update()
            gui.rend.ResetCamera()
            if plot and getattr(gui, 'vtk_interactor', None) is not None:
                gui.vtk_interactor.Render()

        # the model has been loaded, so we enable load_results
        if filter_index >= 0:
            geometry_format_out = formats[filter_index].lower()
            gui.format = geometry_format_out
            if hasattr(gui, 'menu_tools'):
                # hide the tools that don't apply to this format
                gui.update_tools_menu()
            unused_enable = has_results
            #self.load_results.Enable(enable)
        else: # no file specified
            return is_failed
        #print("on_load_geometry(infile_name=%r, geometry_format=None)" % infile_name)
        gui.infile_name = infile_name
        gui.out_filename = None
        gui.results_filenames = []
        #if self.out_filename is not None:
            #msg = '%s - %s - %s' % (self.format, self.infile_name, self.out_filename)

        if name == 'main':
            msg = '%s - %s' % (geometry_format_out, display_name)
            gui.window_title = msg
            gui.update_menu_bar()
            main_str = ''
        else:
            main_str = ', name=%r' % name
        if is_model:
            # can't be replayed from the log
            gui.log_info(f'loaded {geometry_format_out} model {display_name}')
        else:
            self._add_recent_file(infile_name, geometry_format_out)
            gui.log_command("self.on_load_geometry(infile_name=%r, geometry_format=%r%s)" % (
                infile_name, geometry_format_out, main_str))
        is_failed = False
        return is_failed

    def _load_pynas_from_geometry(self, infile_name: str,
                                  plot: bool=True,
                                  stop_on_failure: bool=False) -> bool:
        """Dispatches a ``.pynas`` session file from ``on_load_geometry``."""
        gui = self.gui
        if not os.path.exists(infile_name):
            msg = f'input file={infile_name!r} does not exist'
            gui.log_error(msg)
            gui.log_error(print_bad_path(infile_name))
            return True
        self._set_last_dir(infile_name)
        try:
            loaded = gui.on_load_pynas(infile_name, plot=plot)
        except Exception:
            msg = traceback.format_exc()
            gui.log_error(msg)
            if stop_on_failure or gui.dev:
                raise
            return True
        return not bool(loaded)

    def _set_last_dir(self, infile_name: str) -> None:
        """
        Update the directory after finding a file not after completing
        sucessfully.  If the user explicitly loaded a file as part of
        the script, that doesn't count.
        """
        gui: MainWindow = self.gui
        last_dir = os.path.dirname(infile_name)
        gui.last_dir = last_dir
        gui.settings.startup_directory = last_dir

    def _add_recent_file(self, infile_name: str,
                         geometry_format: str) -> None:
        gui: MainWindow = self.gui
        abs_filename = os.path.abspath(infile_name)
        arg = (abs_filename, geometry_format)
        recent_files = gui.settings.recent_files
        if arg in recent_files:
            recent_files.remove(arg)
        recent_files.insert(0, arg)
        gui.settings.recent_files = filter_recent_files(recent_files)
        gui.update_recent_files_menu()
        #gui.settings.recent_files

    def _load_geometry_filename(self, geometry_format: str, infile_name: str) -> tuple[bool, Any]:
        """gets the filename and format"""
        wildcard = ''
        is_failed = False

        if (geometry_format and geometry_format.lower() == 'nastran'
                and 'nastran' not in self.gui.supported_formats
                and 'nastranv' in self.gui.supported_formats):
            self.gui.log_warning("The 'nastran' format is disabled; falling back to 'nastranv'.")
            geometry_format = 'nastranv'

        if geometry_format and geometry_format.lower() not in self.gui.supported_formats:
            is_failed = True
            gui = self.gui
            all_fmt_order = getattr(gui, 'all_fmt_order', [])
            if (geometry_format.lower() in all_fmt_order and hasattr(gui, 'is_format_enabled')
                    and not gui.is_format_enabled(geometry_format.lower())):
                msg = (f'The {geometry_format!r} format is disabled; enable it in '
                       'Preferences -> Formats.\n')
            else:
                msg = f'The import for the {geometry_format!r} module failed.\n'
            self.gui.log_error(msg)
            if IS_TESTING:  # pragma: no cover
                raise RuntimeError(msg)
            return is_failed, None

        if infile_name:
            if geometry_format is None:
                is_failed = True
                msg = 'infile_name=%r and geometry_format=%r; both must be specified\n' % (
                    infile_name, geometry_format)
                self.gui.log_error(msg)
                return is_failed, None

            geometry_format = geometry_format.lower()

            for fmt in self.gui.fmts:
                fmt_name, _major_name, _geom_wildcard, geom_func, res_wildcard, _resfunc = fmt
                if geometry_format == fmt_name:
                    load_function = geom_func
                    if res_wildcard is None:
                        unused_has_results = False
                    else:
                        unused_has_results = True
                    break
            else:
                self.gui.log_error('---invalid format=%r' % geometry_format)
                is_failed = True
                return is_failed, None
            formats = [geometry_format]
            filter_index = 0
        else:
            # load a pyqt window
            formats = []
            load_functions = []
            has_results_list = []
            wildcard_list = []

            # setup the selectable formats
            for fmt in self.gui.fmts:
                fmt_name, _major_name, geom_wildcard, geom_func, res_wildcard, _res_func = fmt
                _major_name = cast(str, _major_name)
                geom_wildcard = cast(str, geom_wildcard)
                geom_func = cast(Callable, geom_func)
                formats.append(_major_name)
                wildcard_list.append(geom_wildcard)
                load_functions.append(geom_func)

                if res_wildcard is None:
                    has_results_list.append(False)
                else:
                    has_results_list.append(True)

            if IS_TABLES:
                formats.append('pynas')
                wildcard_list.append('pyNastranGUI Session (*.pynas)')
                load_functions.append(None)
                has_results_list.append(False)

            # the list of formats that will be selectable in some odd syntax
            # that pyqt uses
            wildcard = ';;'.join(wildcard_list)

            # get the filter index and filename
            if infile_name is not None and geometry_format is not None:
                filter_index = formats.index(geometry_format)
            else:
                title = 'Choose a Geometry File to Load'
                wildcard_index, infile_name = self.create_load_file_dialog(wildcard, title)
                if not infile_name:
                    # user clicked cancel
                    is_failed = True
                    return is_failed, None
                filter_index = wildcard_list.index(wildcard_index)

            geometry_format = formats[filter_index]
            load_function = load_functions[filter_index]
            unused_has_results = has_results_list[filter_index]
        return is_failed, (infile_name, load_function, filter_index, formats, geometry_format)

    def on_load_results(self, out_filename=None):
        """
        Loads a results file.  Must have called on_load_geometry first.

        Parameters
        ----------
        out_filename : str / None
            the path to the results file

        """
        gui: MainWindow = self.gui
        if getattr(gui, '_is_loading', False):
            gui.log_warning('A file is already being loaded; please wait until it finishes.')
            return
        geometry_format = gui.format
        if gui.format is None:
            msg = 'on_load_results failed:  You need to load a file first...'
            gui.log_error(msg)
            return
            #raise RuntimeError(msg)

        if out_filename is None or out_filename is False:
            title = 'Select a Results File for %s' % gui.format
            wildcard = None
            load_function = None

            for fmt in gui.fmts:
                fmt_name, _major_name, _geowild, _geofunc, _reswild, _resfunc = fmt
                if geometry_format == fmt_name:
                    wildcard = _reswild
                    load_function = _resfunc
                    break
            else:
                msg = f'format={geometry_format!r} is not supported'
                gui.log_error(msg)
                raise RuntimeError(msg)

            if wildcard is None:
                msg = f'format={geometry_format!r} has no method to load results'
                gui.log_error(msg)
                return
            out_filename = self.create_load_file_dialog(wildcard, title)[1]
        else:

            for fmt in gui.fmts:
                fmt_name, _major_name, _geowild, _geofunc, _reswild, _resfunc = fmt
                #print('fmt_name=%r geometry_format=%r' % (fmt_name, geometry_format))
                if fmt_name == geometry_format:
                    load_function = _resfunc
                    break
            else:
                msg = (f'format={geometry_format!r} is not supported.  '
                       'Did you load a geometry model?')
                gui.log_error(msg)
                raise RuntimeError(msg)

        if isinstance(out_filename, str) and out_filename == '':
            return
        if isinstance(out_filename, (str, os.PathLike)):
            out_filename = [str(out_filename)]
        elif not isinstance(out_filename, (list, tuple)):
            out_filename = [out_filename]

        for out_filenamei in out_filename:
            is_path = isinstance(out_filenamei, (str, os.PathLike))
            if is_path:
                out_filenamei = str(out_filenamei)
                if not os.path.exists(out_filenamei):
                    msg = f'result file={out_filenamei!r} does not exist'
                    gui.log_error(msg)
                    return
                    #raise IOError(msg)
                gui.last_dir = os.path.split(out_filenamei)[0]

            name = 'main'
            if name in self.model_objs:
                model = self.model_objs[name]
                geom_results_funcs = f'get_{fmt[0]}_wildcard_geometry_results_functions'
                if hasattr(model, geom_results_funcs):
                    data = getattr(model, geom_results_funcs)()
                    if isinstance(data, list):
                        data = data[0]
                    if data[4] is not None:
                        load_function = data[4]

            try:
                load_function(out_filenamei)
            except Exception: #  as e
                msg = traceback.format_exc()
                gui.log_error(msg)
                print(msg)
                return
                #raise

            out_label = (out_filenamei if is_path else
                         (getattr(out_filenamei, 'op2_filename', None) or
                          f'<{type(out_filenamei).__name__}>'))
            gui.out_filename = out_label
            if is_path and out_filenamei not in gui.results_filenames:
                gui.results_filenames.append(out_filenamei)
            msg = '%s - %s - %s' % (gui.format, gui.infile_name, out_label)
            gui.window_title = msg
            if is_path:
                print("self.load_actions.on_load_results(%r)" % out_filenamei)
                gui.log_command("self.on_load_results(%r)" % out_filenamei)

    #---------------------------------------------------------------------------
    def on_load_custom_results(self, out_filename=None,
                               restype=None,
                               stop_on_failure: bool=False) -> bool:
        """will be a more generalized results reader"""
        if getattr(self.gui, '_is_loading', False):
            self.gui.log_warning('A file is already being loaded; please wait until it finishes.')
            return True
        is_failed, out_filename, iwildcard = self._on_load_custom_results_load_filename(
            out_filename=out_filename, restype=restype)

        if is_failed:
            if stop_on_failure:  # pragma: no cover
                raise RuntimeError(f'failed getting filename={out_filename!r}')
            return is_failed
        if out_filename == '':
            is_failed = True
            return is_failed

        is_failed = True
        if not os.path.exists(out_filename):
            msg = 'result file=%r does not exist' % out_filename
            self.gui.log_error(msg)
            if stop_on_failure:  # pragma: no cover
                raise RuntimeError(msg)
            return is_failed

        self._set_last_dir(out_filename)
        try:
            if iwildcard == 0:
                self._on_load_nodal_elemental_results(
                    'Nodal', out_filename, stop_on_failure=stop_on_failure)
                restype = 'Node'
            elif iwildcard == 1:
                self._on_load_nodal_elemental_results(
                    'Elemental', out_filename, stop_on_failure=stop_on_failure)
                restype = 'Element'
            elif iwildcard == 2:
                self._load_deflection(out_filename)
                restype = 'Deflection'
            elif iwildcard == 3:
                self._load_force(out_filename)
                restype = 'Force'
            elif iwildcard == 4:
                self.load_patran_nod(out_filename)
                restype = 'Patran_nod'
            else:  # pramga: no cover
                raise NotImplementedError('iwildcard = %s' % iwildcard)
        except Exception:
            msg = traceback.format_exc()
            self.gui.log_error(msg)
            if stop_on_failure:  # pragma: no cover
                raise RuntimeError(msg)
            return is_failed
        self.gui.log_command('self.load_actions.on_load_custom_results('
                             f'{out_filename!r}, restype={restype!r})')
        is_failed = False
        return is_failed

    def _on_load_custom_results_load_filename(self, out_filename=None,
                                              restype=None) -> tuple[bool, str, int]:
        """
        Parameters
        ----------
        restype: str
            'node', 'element', 'deflection', 'force', 'patran_nod'
        """
        is_failed = True
        #unused_geometry_format = self.format
        if self.gui.format is None:
            msg = 'on_load_results failed:  You need to load a file first...'
            self.gui.log_error(msg)
            return is_failed, '', -1

        if out_filename in (None, False):
            title = f'Select a Custom Results File for {self.gui.format}'

            #print('wildcard_level =', wildcard_level)
            #self.wildcard_delimited = 'Delimited Text (*.txt; *.dat; *.csv)'
            fmts = [
                'Node - Delimited Text (*.txt; *.dat; *.csv)',
                'Element - Delimited Text (*.txt; *.dat; *.csv)',
                'Nodal Deflection - Delimited Text (*.txt; *.dat; *.csv)',
                'Nodal Force - Delimited Text (*.txt; *.dat; *.csv)',
                'Patran nod (*.nod)',
            ]
            fmt = ';;'.join(fmts)
            wildcard_level, out_filename = self.create_load_file_dialog(fmt, title)
            if not out_filename:
                return is_failed, '', -1 # user clicked cancel
            iwildcard = fmts.index(wildcard_level)
        else:
            fmts = [
                'node', 'element', 'deflection', 'force', 'patran_nod',
            ]
            iwildcard = fmts.index(restype.lower())
        is_failed = False
        return is_failed, out_filename, iwildcard

    def _load_deflection(self, out_filename: str) -> None:
        """loads a deflection file"""
        self._load_deflection_force(out_filename, is_deflection=True, is_force=False)

    def _load_force(self, out_filename: str) -> None:
        """loads a force file"""
        self._load_deflection_force(out_filename, is_deflection=False, is_force=True)

    def _load_deflection_force(self, out_filename: str,
                               is_deflection: bool=False,
                               is_force: bool=False) -> None:
        """loads a force/deflection file"""
        out_filename_short = os.path.basename(out_filename)
        A, nids_index, fmt_dict, headers = self.gui.run_in_background(
            load_deflection_csv, out_filename,
            message=f'Loading {out_filename_short}...',
        )
        #nrows, ncols, fmts
        header0 = headers[0]
        result0 = A[header0]
        nrows = result0.shape[0]

        nnodes = self.gui.nnodes
        if nrows != nnodes:
            #'nrows=%s nnodes=%s' % (nrows, self.gui.nnodes)
            self.log.warning(f'The deflection CSV has {nrows:d} rows, but '
                             f'there are {nnodes:d} nodes in the model.  '
                             'Verify that the result is for the correct '
                             "model and that it's not an elemental result.")
            A = _resize_array(A, nids_index, self.gui.node_ids, nrows, nnodes)

        result_type = 'node'
        self._add_cases_to_form(A, fmt_dict, headers, result_type,
                                out_filename_short, update=True, is_scalar=False,
                                is_deflection=is_deflection, is_force=is_force)

    def _on_load_nodal_elemental_results(self, result_type: str,
                                         out_filename=None,
                                         stop_on_failure: bool=False) -> None:
        """
        Loads a CSV/TXT results file.  Must have called on_load_geometry first.

        Parameters
        ----------
        result_type : str
            'Nodal', 'Elemental'
        out_filename : str / None
            the path to the results file

        """
        try:
            self._load_csv(result_type, out_filename, stop_on_failure=stop_on_failure)
        except Exception:
            msg = traceback.format_exc()
            self.gui.log_error(msg)
            if stop_on_failure:  # pragma: no cover
                raise
            #return
            raise

        #if 0:
            #self.out_filename = out_filename
            #msg = '%s - %s - %s' % (self.format, self.infile_name, out_filename)
            #self.window_title = msg
            #self.out_filename = out_filename

    #---------------------------------------------------------------------------
    def on_load_user_geom(self, csv_filename: Optional[str]=None,
                          name: Optional[str]=None,
                          color: Optional[list[float]]=None) -> None:
        """
        Loads a User Geometry CSV File of the form:

        #    id  x    y    z
        GRID, 1, 0.2, 0.3, 0.3
        GRID, 2, 1.2, 0.3, 0.3
        GRID, 3, 2.2, 0.3, 0.3
        GRID, 4, 5.2, 0.3, 0.3
        grid, 5, 5.2, 1.3, 2.3  # case insensitive

        #    ID, nodes
        BAR,  1, 1, 2
        TRI,  2, 1, 2, 3
        # this is a comment

        QUAD, 3, 1, 5, 3, 4
        QUAD, 4, 1, 2, 3, 4  # this is after a blank line

        #RESULT,4,CENTROID,AREA(%f),PROPERTY_ID(%i)
        # in element id sorted order: value1, value2
        #1.0, 2.0 # bar
        #1.0, 2.0 # tri
        #1.0, 2.0 # quad
        #1.0, 2.0 # quad

        #RESULT,NODE,NODEX(%f),NODEY(%f),NODEZ(%f)
        # same difference

        #RESULT,VECTOR3,GEOM,DXYZ
        # 3xN

        Parameters
        ----------
        csv_filename : str (default=None -> load a dialog)
            the path to the user geometry CSV file
        name : str (default=None -> extract from fname)
            the name for the user points
        color : (float, float, float)
            RGB values as 0.0 <= rgb <= 1.0

        """
        gui = self.gui
        if csv_filename in [None, False]:
            title = 'Load User Geometry'
            csv_filename = gui.load_actions.create_load_file_dialog(
                #gui.wildcard_delimited + ';;STL (*.stl)', title)[1]
                gui.wildcard_delimited, title)[1]
            if not csv_filename:
                return
            self._set_last_dir(csv_filename)
        assert isinstance(csv_filename, str), csv_filename

        if color is None:
            # we mod the num_user_points so we don't go outside the range
            icolor = gui.num_user_points % len(gui.color_order)
            color = gui.color_order[icolor]
        if name is None:
            name = os.path.basename(csv_filename).rsplit('.', 1)[0]

        self._add_user_geometry(csv_filename, name, color)
        gui.log_command(f'self.on_load_user_geom({csv_filename}, name={name!r}, color={str(color)})')

    def _add_user_geometry(self, csv_filename: str,
                           name: str,
                           color: list[float]) -> None:
        """
        helper method for ``on_load_user_geom``

        A custom geometry can be the pyNastran custom form or an STL

        """
        gui: MainWindow = self.gui
        tool_actions: ToolActions = gui.tool_actions
        if name in gui.geometry_actors:
            msg = f'Name: {name!r} is already in geometry_actors\nChoose a different name.'
            raise ValueError(msg)
        if len(name) == 0:
            msg = f'Invalid Name: name={name!r}'
            raise ValueError(msg)

        point_name = name + '_point'
        geom_name = name + '_geom'

        grid_ids, xyz, bars, tris, quads = gui.run_in_background(
            load_user_geom, csv_filename, self.gui.log, encoding='latin1',
            message=f'Loading {os.path.basename(csv_filename)}...',
        )
        nbars = len(bars)
        ntris = len(tris)
        nquads = len(quads)
        nelements = nbars + ntris + nquads
        gui.create_alternate_vtk_grid(point_name, color=color, opacity=1.0,
                                      point_size=5, representation='point')

        if nelements > 0:
            nid_map = {}
            i = 0
            for nid in grid_ids:
                nid_map[nid] = i
                i += 1
            gui.create_alternate_vtk_grid(geom_name, color=color, opacity=1.0,
                                          line_width=5, representation='toggle')

        # allocate
        nnodes = len(grid_ids)
        #self.alt_grids[point_name].Allocate(npoints, 1000)
        #if nelements > 0:
            #self.alt_grids[geom_name].Allocate(npoints, 1000)

        alt_grid = gui.alt_grids[point_name]
        geom_grid = gui.alt_grids[geom_name]

        add_user_geometry(
            alt_grid, geom_grid,
            xyz, nid_map, nnodes,
            bars, tris, quads)

        # create actor/mapper
        tool_actions.add_alt_geometry(alt_grid, point_name)
        if nelements > 0:
            tool_actions.add_alt_geometry(geom_grid, geom_name)

        # set representation to points
        #self.geometry_properties[point_name].representation = 'point'
        #self.geometry_properties[geom_name].representation = 'toggle'
        #actor = self.geometry_actors[name]
        #prop = actor.GetProperty()
        #prop.SetRepresentationToPoints()
        #prop.SetPointSize(4)

    #---------------------------------------------------------------------------
    def on_load_csv_points(self, csv_filename: Optional[str]=None,
                           name: Optional[str]=None,
                           color: Optional[list[float]]=None) -> bool:
        """
        Loads a User Points CSV File of the form:

        1.0, 2.0, 3.0
        1.5, 2.5, 3.5

        Parameters
        -----------
        csv_filename : str (default=None -> load a dialog)
            the path to the user points CSV file
        name : str (default=None -> extract from fname)
            the name for the user points
        color : (float, float, float)
            RGB values as 0.0 <= rgb <= 1.0

        .. note:: no header line is required
        .. note:: nodes are in the global frame

        .. todo:: support changing the name
        .. todo:: support changing the color
        .. todo:: support overwriting points

        """
        is_failed = True
        gui = self.gui
        if csv_filename in {None, False}:
            title = 'Load User Points'
            csv_filename = gui.load_actions.create_load_file_dialog(
                gui.wildcard_delimited, title)[1]
            if not csv_filename:
                return is_failed
            self._set_last_dir(csv_filename)
        assert isinstance(csv_filename, str), csv_filename

        if color is None:
            # we mod the num_user_points so we don't go outside the range
            icolor = gui.num_user_points % len(gui.color_order)
            color = gui.color_order[icolor]
        if name is None:
            sline = os.path.basename(csv_filename).rsplit('.', 1)
            name = sline[0]
        name = _get_unique_name(gui.geometry_actors, name)

        is_failed = self._add_user_points_from_csv(csv_filename, name, color)
        if not is_failed:
            gui.num_user_points += 1
            gui.log_command(f'self.on_load_csv_points({csv_filename!r}, name{name!r}, color={str(color)})')
        return is_failed

    def _add_user_points_from_csv(self, csv_points_filename: str, name: str,
                                  color: list[float], point_size: int=4) -> bool:
        """
        Helper method for adding csv nodes to the gui

        Parameters
        ----------
        csv_points_filename : str
            CSV filename that defines one xyz point per line
        name : str
            name of the geometry actor
        color : list[float, float, float]
            RGB values; [0. to 1.]
        point_size : int; default=4
            the nominal point size

        """
        is_failed = True
        try:
            check_path(csv_points_filename, 'csv_points_filename')
            # read input file
            delimiter = get_delimiter_from_filename(csv_points_filename)
            try:
                user_points = np.loadtxt(csv_points_filename, comments='#', delimiter=delimiter)
            except ValueError:
                user_points = loadtxt_nice(csv_points_filename, comments='#', delimiter=delimiter)
                # can't handle leading spaces?
                #raise
        except ValueError as error:
            #self.log_error(traceback.print_stack(f))
            self.gui.log_error('\n' + ''.join(traceback.format_stack()))
            #traceback.print_exc(file=self.log_error)
            self.gui.log_error(str(error))
            return is_failed

        self._add_user_points(user_points, name, color, csv_points_filename,
                              point_size=point_size)
        is_failed = False
        return False

    def _add_user_points(self, user_points: np.ndarray,
                         name: str, color: list[float],
                         csv_points_filename: str='',
                         point_size: int=4) -> None:
        """
        Helper method for adding csv nodes to the gui

        Parameters
        ----------
        user_points : (n, 3) float ndarray
            the points to add
        name : str
            name of the geometry actor
        color : list[float, float, float]
            RGB values; [0. to 1.]
        point_size : int; default=4
            the nominal point size

        """
        gui: MainWindow = self.gui
        if name in gui.geometry_actors:
            msg = f'Name: {name} is already in geometry_actors\nChoose a different name.'
            raise ValueError(msg)
        if len(name) == 0:
            msg = f'Invalid Name: name={name!r}'
            raise ValueError(msg)

        tool_actions: ToolActions = gui.tool_actions

        # create grid
        gui.create_alternate_vtk_grid(
            name, color=color, line_width=5, opacity=1.0,
            point_size=point_size, representation='point')

        npoints = user_points.shape[0]
        if npoints == 0:
            raise RuntimeError('npoints=0 in %r' % csv_points_filename)
        if len(user_points.shape) == 1:
            user_points = user_points.reshape(1, npoints)

        # allocate grid
        alt_grid = gui.alt_grids[name]
        #alt_grid.Allocate(npoints, 1000)

        # set points
        points = numpy_to_vtk_points(user_points)

        # set elements
        vertex_cell_type = 1
        elements = np.ones((npoints, 1), dtype='int32')
        elements[:, 0] = np.arange(npoints)
        create_vtk_cells_of_constant_element_type(alt_grid, elements, vertex_cell_type)
        alt_grid.SetPoints(points)

        # create actor/mapper
        tool_actions.add_alt_geometry(alt_grid, name)

        # set representation to points
        gui.model_data.geometry_properties[name].representation = 'point'
        actor = gui.geometry_actors[name]
        prop = actor.GetProperty()
        prop.SetRepresentationToPoints()
        prop.RenderPointsAsSpheresOn()
        prop.SetLighting(False)
        #prop.SetInterpolationToFlat()
        prop.SetPointSize(point_size)

    #---------------------------------------------------------------------------
    def load_patran_nod(self, nod_filename: str) -> None:
        """reads a Patran formatted *.nod file"""
        A, fmt_dict, headers = self.gui.run_in_background(
            load_patran_nod, nod_filename, self.gui.node_ids,
            message=f'Loading {os.path.basename(nod_filename)}...',
        )

        out_filename_short = os.path.relpath(nod_filename)
        result_type = 'node'
        self._add_cases_to_form(A, fmt_dict, headers, result_type,
                                out_filename_short, update=True,
                                is_scalar=True)

    def _load_csv(self, result_type: str,
                  out_filename: str,
                  stop_on_failure: bool=False) -> None:
        """
        common method between:
          - on_add_nodal_results(filename)
          - on_add_elemental_results(filename)

        Parameters
        ----------
        result_type : str
            ???
        out_filename : str
            the CSV filename to load

        """
        gui: MainWindow = self.gui
        out_filename_short = os.path.relpath(out_filename)
        A, fmt_dict, headers = gui.run_in_background(
            load_csv, out_filename,
            message=f'Loading {os.path.basename(out_filename)}...',
        )
        #nrows, ncols, fmts
        header0 = headers[0]
        result0 = A[header0]
        nrows = result0.size

        if result_type == 'Nodal':
            nnodes = gui.nnodes
            if nrows != nnodes:
                gui.log.warning(f'The fringe CSV has {nrows!r} rows, but '
                                f'there are {nnodes} nodes in the model.  '
                                'Verify that the result is for the correct model and '
                                "that it's not an elemental result.")
                A = _resize_array(A, A['index'], gui.node_ids, nrows, nnodes)
            result_type2 = 'node'
        elif result_type == 'Elemental':
            nelements = gui.nelements
            if nrows != nelements:
                gui.log.warning(f'The fringe CSV has {nrows!r} rows, but '
                                f'there are {nelements} elements in the model.  '
                                'Verify that the result is for the correct model and '
                                "that it's not a nodal result.")
                A = _resize_array(A, A['index'], gui.element_ids, nrows, nelements)
            result_type2 = 'centroid'
        else:  # pragma: no cover
            raise NotImplementedError(f'result_type={result_type!r}')

        #num_ids = len(ids)
        #if num_ids != nrows:
            #A2 = {}
            #for key, matrix in A.items():
                #fmt = fmt_dict[key]
                #assert fmt not in ['%i'], 'fmt=%r' % fmt
                #if len(matrix.shape) == 1:
                    #matrix2 = np.full(num_ids, dtype=matrix.dtype)
                    #iids = np.searchsorted(ids, )
            #A = A2
        self._add_cases_to_form(A, fmt_dict, headers, result_type2,
                                out_filename_short, update=True, is_scalar=True)

    def _add_cases_to_form(self, A: dict[str, np.ndarray],
                           fmt_dict: dict[str, str],
                           headers: list[str],
                           result_type: str,
                           out_filename_short: str,
                           update: bool=True,
                           is_scalar: bool=True,
                           is_deflection: bool=False,
                           is_force: bool=False):
        """
        common method between:
          - _load_csv
          - _load_deflection_csv

        Parameters
        ----------
        A : dict[key] = (n, m) array
            the numpy arrays
            key : str
                the name
            n : int
                number of nodes/elements
            m : int
                secondary dimension
                N/A : 1D array
                3 : deflection
        fmt_dict : dict[header] = fmt
            the format of the arrays
            header : str
                the name
            fmt : str
                '%i', '%f'
        headers : list[str]???
            the titles???
        result_type : str
            'node', 'centroid'
        out_filename_short : str
            the display name
        update : bool; default=True
            update the res_widget

        # A = np.loadtxt('loadtxt_spike.txt', dtype=('float,int'))
        # dtype=[('f0', '<f8'), ('f1', '<i4')])
        # A['f0']
        # A['f1']
        """
        gui: MainWindow = self.gui
        formi: list[tuple[str, Any]] = []
        islot = 0
        for case_key in gui.case_keys:
            if isinstance(case_key, tuple):
                islot = case_key[0]
                break

        #assert len(headers) > 0, 'headers=%s' % (headers)
        #assert len(headers) < 50, 'headers=%s' % (headers)
        settings: Settings = gui.settings
        for header in headers:
            if is_scalar:
                out = create_res_obj(islot, headers, header, A, fmt_dict, result_type,
                                     colormap='')
            else:
                out = create_res_obj(islot, headers, header, A, fmt_dict, result_type,
                                     is_deflection=is_deflection, is_force=is_force,
                                     dim_max=settings.dim_max, xyz_cid0=gui.xyz_cid0,
                                     colormap='')
            res_obj, title = out
            formi.append((header, res_obj, title))
        self.add_results([(out_filename_short, formi)], update=update)

    def add_results(self, form: list[tuple[Any, ...]],
                    update: bool=True) -> list[int]:
        """
        Adds results to the Results sidebar (appended to the current form).

        Parameters
        ----------
        form : list[tuple]
            nested (label, item) pairs
            (label, [pairs]) : a folder
            (label, result) : a result case, result is a GuiResult-like object
                (e.g., ``GuiResult(0, 'Stress', 'Stress', 'centroid', values)``
                with one value per node / element in the GUI's
                ``node_ids`` / ``element_ids`` order)
            (label, result, title) : the same with the legend title
                (default: the label)
        update : bool; default=True
            update the sidebar; use False when adding several forms in a row
            and call ``gui.res_widget.update_results(gui.get_form(), 'main')``

        Returns
        -------
        icases : list[int]
            the new result case ids, in the order of the form's results
            (depth first); use with ``gui.cycle_results_explicit(icase)``

        Examples
        --------
        >>> res = GuiResult(0, 'Thickness', 'Thickness', 'centroid', thickness)
        >>> folder = [(f'{f} Hz', GuiResult(0, 'ASD', f'ASD {f} Hz', 'centroid', asd[i]))
        ...           for i, f in enumerate(freqs)]
        >>> icases = gui.add_results([('My tool', [('Thickness', res), ('ASD', folder)])])
        """
        gui: MainWindow = self.gui
        icases: list[int] = []
        sidebar_form = self._register_form(form, icases)
        gui.get_form().extend(sidebar_form)
        if update:
            gui.res_widget.update_results(gui.get_form(), 'main')
        return icases

    def _register_form(self, form: list[tuple[Any, ...]],
                       icases: list[int]) -> list[tuple[str, Optional[int], list]]:
        """registers the results of a form; returns the sidebar form"""
        gui: MainWindow = self.gui
        sidebar_form = []
        for item in form:
            label, value = item[0], item[1]
            if isinstance(value, (list, tuple)):
                sidebar_form.append((label, None, self._register_form(value, icases)))
                continue
            title = item[2] if len(item) > 2 else label
            # deleted cases leave holes in case_keys, so don't reuse len(case_keys)
            icase = max(max(gui.result_cases, default=-1) + 1, len(gui.case_keys))
            islot = getattr(value, 'subcase_id', 0)
            gui.case_keys.append(icase)
            gui.result_cases[icase] = (value, (islot, title))
            gui.label_actors[icase] = []
            gui.label_ids[icase] = set()
            gui.ncases += 1
            icases.append(icase)
            sidebar_form.append((label, icase, []))
        return sidebar_form

    #---------------------------------------------------------------------------
    def create_load_file_dialog(self, qt_wildcard: str, title: str,
                                default_filename: str='') -> tuple[str, str]:
        #options = QFileDialog.Options()
        #options |= QFileDialog.DontUseNativeDialog
        #fname, flt = QFileDialog.getOpenFileName(
            #self, title, default_filename, file_types, options=options)
        #flt = str(filt).strip()
        #return fname, flt

        use_startup_directory = self.settings.use_startup_directory
        startup_directory = self.settings.startup_directory.strip()
        last_dir = self.gui.last_dir

        basedir = ''
        if use_startup_directory and os.path.exists(startup_directory):
            basedir = startup_directory
        else:
            basedir = last_dir

        if not os.path.exists(basedir):
            basedir = ''

        #if startup_directory == '' and default_filename is None and os.path.exists(last_dir):
        #elif os.path.exists(startup_directory):
            #basedir = startup_directory

        fname, wildcard_level = getopenfilename(
            parent=self.gui, caption=title,
            basedir=basedir, filters=qt_wildcard,
            selectedfilter='', options=None)
        return wildcard_level, fname

    #def create_load_file_dialog2(self, qt_wildcard, title):
        ## getOpenFileName return QString and we want Python string
        ##title = 'Load a Tecplot Geometry/Results File'
        #last_dir = ''
        ##qt_wildcard = ['Tecplot Hex Binary (*.tec; *.dat)']
        #dialog = MultiFileDialog()
        #dialog.setWindowTitle(title)
        #dialog.setDirectory(self.last_dir)
        #dialog.setFilters(qt_wildcard.split(';;'))
        #if dialog.exec_() == QtGui.QDialog.Accepted:
            #outfiles = dialog.selectedFiles()
            #wildcard_level = dialog.selectedFilter()
            #return str(wildcard_level), str(fname)
        #return None, None
    # --------------------------------------------------------------------------

    def on_run_script(self, python_file=False) -> bool:
        """pulldown for running a python script (.py) or headless recipe (.json)"""
        is_passed = False
        gui: MainWindow = self.gui
        if python_file in [None, False]:
            title = 'Choose a Script to Run'
            wildcard = 'Script (*.py *.json);;Python (*.py);;Headless Recipe (*.json)'
            infile_name = self.create_load_file_dialog(
                wildcard, title, gui._default_python_file)[1]
            if not infile_name:
                return is_passed # user clicked cancel

            #python_file = os.path.join(script_path, infile_name)
            python_file = os.path.join(infile_name)
            self._set_last_dir(python_file)

        if not os.path.exists(python_file):
            msg = f'python_file = {python_file!r} does not exist'
            gui.log_error(msg)
            return is_passed

        if os.path.splitext(python_file)[1].lower() == '.json':
            from pyNastran.gui.headless_recipe import read_recipe, run_recipe
            old_size = None
            if getattr(gui, 'run_vtk', False) and gui.vtk_interactor is not None:
                old_size = gui.render_window.GetSize()
            try:
                recipe_dict, unused_dirname = read_recipe(python_file)
                if recipe_dict.get('input') is None and gui.infile_name is not None:
                    filenames = run_recipe(
                        python_file, input_filename=gui.infile_name,
                        gui=gui, load=False)
                else:
                    filenames = run_recipe(python_file, gui=gui)
            except Exception as error:
                gui.log_error(f'failed to run headless recipe {python_file!r}: {error}')
                return False
            finally:
                if old_size is not None and old_size[0] > 0 and old_size[1] > 0:
                    gui.render_window.SetSize(*old_size)
                    gui.Render()
            gui.log_info(f'ran headless recipe {python_file!r} ({len(filenames)} output(s))')
            for filename in filenames:
                gui.log_info(f'  wrote {filename}')
            is_passed = True
        else:
            with open(python_file, 'r') as python_file_obj:
                txt = python_file_obj.read()
            is_passed = gui._execute_python_code(txt, show_msg=False)
            if not is_passed:
                return is_passed
        gui._default_python_file = python_file
        gui.log_command(f'self.on_run_script({python_file!r})')
        print(f'self.on_run_script({python_file!r})')
        return is_passed


def _resize_array(A: dict[str, np.ndarray],
                  nids_index: np.ndarray,
                  node_ids: np.ndarray,
                  nrows: int, nnodes: int) -> dict[str, np.ndarray]:
    """
    Resizes an array to be the right size.

    Let's say we have 5 nodes in the output csv that aren't in the model.
    We need to filter them out.  Alternatively, we may have extra nodes.

    We need to get the array to have results at all the node ids.

    Parameters
    ----------
    A : np.ndarray
        the dictionary-like results array
    node_ids : int np.ndarray
        the node ids in the model
    nrows : int
        the number of rows in the csv; same length as nids_index
    nnodes : int
        the number of nodes in the real model; same length as node_ids

    Returns
    -------
    A2 : np.ndarray
        the properly sized dictionary-like results array

    """
    # we might have extra nodes or missing nodes, so
    # find the list of valid indices
    inids = np.searchsorted(node_ids, nids_index)
    iexist = np.where(inids < nnodes)[0]

    A2 = {}
    for key, Ai in A.items():
        #print('Ai.shape', Ai.shape, len(iexist))
        if key == 'index':
            A2[key] = node_ids
            continue

        if len(Ai.shape) == 1:
            if isinstance(Ai[0], (np.float32, np.float64)):
                new_array = np.full((nnodes, ), np.nan, dtype=Ai.dtype)
            elif isinstance(Ai[0], (np.int32, np.int64)):
                new_array = np.full((nnodes, ), -1, dtype=Ai.dtype)
            else:
                raise NotImplementedError(Ai[0].dtype)
            #print('iexist', iexist.shape, Ai.shape)
            new_array[iexist] = Ai[iexist]
            A2[key] = new_array

        elif len(Ai.shape) == 2:
            ncols = Ai.shape[1]
            if isinstance(Ai[0, 0], (np.float32, np.float64)):
                new_array = np.full((nnodes, ncols), np.nan, dtype=Ai.dtype)
            elif isinstance(Ai[0, 0], (np.int32, np.int64)):
                new_array = np.full((nnodes, ncols), -1, dtype=Ai.dtype)
            else:
                raise NotImplementedError(Ai[0].dtype)
            #print('iexist', iexist.shape, Ai.shape)
            new_array[iexist] = Ai[iexist]
            A2[key] = new_array
        else:
            raise  NotImplementedError(Ai.shape)

        #A2[key] = Ai[iexist]
        #print('A2[%s].shape = %s' % (key, A2[key].shape))
    #print()
    return A2

def _get_unique_name(geometry_actors: dict[str, Any],
                     name: str) -> str:
    """
    Duplicate names in a dictionary are not allowed,
    so append a number to the name if it's invalid
    """
    if name in geometry_actors:
        i = 1
        name2 = f'{name}_{i}'
        while name2 in geometry_actors:
            i += 1
            name2 = f'{name}_{i}'
        name = name2
    return name
