"""
defines GuiQtCommon

This file defines functions related to the result updating that are VTK specific

"""
# coding: utf-8
# pylint: disable=C0111
from __future__ import annotations
import sys
from collections import namedtuple
from typing import Callable, Optional, Any, TYPE_CHECKING

import numpy as np
from numpy.linalg import norm  # type: ignore

from vtkmodules.vtkCommonDataModel import vtkCellData, vtkPointData
from vtkmodules.vtkCommonCore import vtkTypeFloat32Array, vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray
from vtkmodules.vtkRenderingCore import (
    vtkProperty, vtkActor, vtkDataSetMapper, vtkActor2D, vtkPolyDataMapper,
    vtkColorTransferFunction)
from vtkmodules.vtkCommonCore import vtkLookupTable
from vtkmodules.vtkFiltersCore import vtkContourFilter, vtkStripper, vtkCellCenters
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkRenderingLabel import vtkLabeledDataMapper

from pyNastran.femutils.utils import hypot_norm
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid, vtkPolyData
from pyNastran.utils.numpy_utils import integer_types

from pyNastran.gui.gui_objects.names_storage import NamesStorage
from pyNastran.gui.gui_objects.alt_geometry_storage import AltGeometry
from pyNastran.gui.gui_objects.face_result import FaceResult
from pyNastran.gui.gui_objects.vector_glyphs import (
    VectorGlyphs, VectorGlyphProvider, get_vector_glyph_provider)
from pyNastran.gui.qt_files.gui_attributes import GuiAttributes
from pyNastran.gui.qt_files.colors import RED_FLOAT, WHITE_FLOAT, BLUE_FLOAT
from pyNastran.gui.utils.vtk.base_utils import numpy_to_vtk, VTK_VERSION_SPLIT
from pyNastran.gui.qt_files.scalar_bar import fill_color_function, color_function_to_lookup_table
from pyNastran.gui.utils.vtk.vtk_utils import numpy_to_vtk_points
from pyNastran.gui.utils.vtk.gui_utils import numpy_array_to_vtk_array
from pyNastran.gui.utils.vtk.vtk_vector import build_vector_glyph_actor
from pyNastran.gui.utils.utils import is_blank
#from pyNastran.gui import IS_DEV
IS_TESTING = 'test' in sys.argv[0]

if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkRenderingAnnotation import vtkScalarBarActor
    from pyNastran.gui.menus.results_sidebar import ResultsSidebar
    from pyNastran.gui.typing import ColorInt


FringeData = namedtuple(
    'FringeData',
    'icase, legend_title, location,'
    'min_value, max_value, norm_value,'
    'default_min_value, default_max_value,'
    'data_format, scale, methods,'
    'subcase_id, subtitle, label,'
    'nlabels, labelsize, ncolors, colormap,'
    'imin, imax')

DispData = namedtuple(
    'DispData',
    'icase, legend_title, location,'
    'min_value, max_value, norm_value,'
    'data_format, scale, phase, methods,'
    'subcase_id, subtitle, label,'
    'nlabels, labelsize, ncolors, colormap,'
    'xyz_nominal, vector_data,'
    'is_checked,'
    'imin, imax')


class GuiQtCommon(GuiAttributes):
    def __init__(self, **kwds):
        inputs = kwds['inputs']
        kwds['res_widget'] = None
        super(GuiQtCommon, self).__init__(**kwds)
        self.is_groups = inputs['is_groups']

        #self.groups = set()
        self._group_elements = {}
        self._group_coords = {}
        self._group_shown = {}
        self._names_storage = NamesStorage()
        # shell normal arrows for the 'Normal' case
        self.normal_arrow_actor: Optional[vtkActor] = None
        # loaded faces (Fringe) and their arrows (Vector) for a FaceResult
        self.face_fringe_actor: Optional[vtkActor] = None
        self.face_vector_actor: Optional[vtkActor] = None
        # the Vector checkbox of a case a provider supports (see VectorGlyphProvider);
        # plugins append to vector_glyph_providers
        self.vector_glyph_providers: list[VectorGlyphProvider] = []
        self.vector_glyph_actor: Optional[vtkActor] = None

        self.vtk_version = VTK_VERSION_SPLIT
        #if not IS_TESTING or not pyNastran.is_pynastrangui_exe:  # pragma: no cover
            #print('vtk_version = %s' % (self.vtk_version))

    def _cycle_results(self, icase: int=0) -> None:
        """used for testing"""
        self.icase = icase
        self.on_cycle_results(show_msg=True)
        i = 0
        while self.icase != 0:
            self.on_cycle_results(show_msg=False)
            if i > 10000:   # pragma: no cover
                raise RuntimeError(f'max cycle count; i={i}')
            i += 1
        return None

    def on_rcycle_results(self, show_msg: bool=True) -> None:
        """the reverse of on_cycle_results"""
        if len(self.case_keys) <= 1:
            return

        #ncases = len(self.case_keys)
        #icasei = self.case_keys.index(self.icase)
        #icasei2 = ncases + icasei - 1
        #icase = (self.case_keys + self.case_keys)[icasei2]
        #self.cycle_results(icase)
        #self.icase = icase

        # icase is a result_cases key (case_keys can have holes after
        # delete_cases) and is -1 when no case is active (e.g., right after
        # the results are loaded), so step back through the sorted keys;
        # no active case -> the last case.  Stepping icase-1 numerically
        # looped forever from icase=-1.
        keys = sorted(self.case_keys)
        nkeys = len(keys)
        ikey = keys.index(self.icase) if self.icase in keys else nkeys
        for unused_i in range(nkeys):
            ikey = (ikey - 1) % nkeys
            try:
                self.cycle_results(keys[ikey], show_msg=show_msg)
                break
            except IndexError:
                continue
        self.update_icase()

    def on_cycle_results(self, show_msg: bool=True) -> None:
        """the gui method for calling cycle_results"""
        if len(self.case_keys) <= 1:
            return

        #ncases = len(self.case_keys)
        #icasei = self.case_keys.index(self.icase)
        #icasei2 = icasei + 1
        #icase = (self.case_keys + self.case_keys)[icasei2]
        #self.cycle_results(icase)
        #self.icase = icase

        icase = self.icase + 1
        while 1:  # TODO: speed this up
            if icase == self.ncases:
                icase = 0
            try:
                self.cycle_results(icase, show_msg=show_msg)
                break
            except IndexError:
                icase += 1
        self.update_icase()

    def update_icase(self) -> None:
        """updates the Qt sidebar"""
        res_widget: ResultsSidebar = self.res_widget
        res_widget.update_icase(self.icase)

    def cycle_results(self, case=None,
                      show_msg: bool=True,
                      update: bool=True) -> None:
        """
        Selects the next case

        Parameters
        ----------
        case : int; default=None
            selects the icase
            None : defaults to self.icase+1
        update : bool; default=True
            True:  normal operation
            False: dont update legend/render

        """
        #print('-----------------')
        #print('real-cycle_results(case=%r)' % case)
        if case is None:
            #print('adding 1 to case (%s)' % (self.icase))
            case = self.icase + 1

        assert case is not False, case
        ncases = len(self.case_keys)
        if ncases <= 1:
            self.log_warning('self.cycle_results(result_name=%r); ncases=%i' % (
                case, ncases))
            if self.ncases == 0:
                self.scalar_bar_actor.SetVisibility(False)
            return
        case = self.cycle_results_explicit(case, explicit=False,
                                           show_msg=show_msg, update=update)
        assert case is not False, case
        if show_msg:
            self.log_command('self.cycle_results(case=%r)' % self.icase)

    def get_new_icase(self) -> int:
        if len(self.result_cases):
            return max(self.result_cases) + 1
        return 0

    def update_result_cases(self, cases: dict[int, Any]) -> None:
        """acts like result_cases.update(cases)"""
        for key, case in cases.items():
            assert key not in self.result_cases, 'key=%r is already used' % key
            self.result_cases[key] = case

    def get_subtitle_label(self, subcase_id: int) -> tuple[str, str]:
        try:
            subtitle, label = self.isubcase_name_map[subcase_id]
        except TypeError:
            subtitle = 'case=NA'
            label = 'label=NA'
        except KeyError:
            subtitle = 'case=NA'
            label = 'label=NA'
        return subtitle, label

    def on_clear_results(self, show_msg: bool=True) -> None:
        """clears the model of all results"""
        if self.icase == -1:
            return
        (obj, (i, resname)) = self.result_cases[self.icase]
        unused_location = obj.get_location(i, resname)

        #unused_name_str = self._names_storage.get_name_string(resname)
        grid = self.grid

        if self._is_displaced:
            if self._xyz_nominal is None:
                self.log_error('the model is displaced, but self._xyz_nominal is None...')
                return
            self._is_displaced = False
            self._update_grid(self._xyz_nominal)
        if show_msg:
            self.log_command(f'self.on_clear_results(show_msg={show_msg})')

    #def clear_grid_fringe(grid):
        point_data: vtkPointData = grid.GetPointData()
        npoint_arrays = point_data.GetNumberOfArrays()
        for i in range(npoint_arrays):
            array_name = point_data.GetArrayName(i)
            if array_name is not None:
                #print("pointArray ", i, ": ", array_name)
                point_data.RemoveArray(array_name)

        cell_data: vtkCellData = grid.GetCellData()
        ncell_arrays = cell_data.GetNumberOfArrays()
        for i in range(ncell_arrays):
            array_name = cell_data.GetArrayName(i)
            if array_name is not None:
                #print("cellArray ", i, ": ", array_name)
                cell_data.RemoveArray(array_name)

        cell_data.SetActiveScalars(None)
        point_data.SetActiveScalars(None)
        cell_data.SetActiveVectors(None)
        point_data.SetActiveVectors(None)
        self.arrow_actor.SetVisibility(False)
        self.arrow_actor_centroid.SetVisibility(False)
        self._hide_normal_arrows()
        self._hide_face_result()
        self._hide_vector_glyphs()

        prop = self.geom_actor.GetProperty()
        prop.SetColor(WHITE_FLOAT)

        # the backface property could be null
        back_prop = vtkProperty()
        back_prop.SetColor(WHITE_FLOAT)
        self.geom_actor.SetBackfaceProperty(back_prop)
        self.geom_actor.Modified()

        self.hide_legend()
        self.scalar_bar.is_shown = False

        self.clear_legend()
        self.vtk_interactor.Render()

        tree_view = self.res_widget.result_case_window.tree_view
        tree_view.fringe.setChecked(False)
        tree_view.disp.setChecked(False)
        tree_view.vector.setChecked(False)
        self.icase = -1
        self.icase_fringe = None
        self.icase_disp = None
        self.icase_vector = None

    #def _get_fringe_location_imin_min_imin_max(self) -> tuple[]:
        #location, imin, min_value, imin, max_value
    def _get_fringe_data(self, icase: int,
                         scale: Optional[float]=None) -> tuple[bool, Any]:
        """helper for ``on_fringe``"""
        is_valid = False
        # (grid_result, name_tuple, name_str, data)
        failed_data = (None, None, None, None)

        if not isinstance(icase, integer_types):
            self.log_error('icase=%r is not an integer; type=%s' % (icase, type(icase)))
            return is_valid, failed_data
            #assert isinstance(icase, integer_types), icase

        try:
            case = self.result_cases[icase]
        except KeyError:
            self.log_error(f'icase={icase:d} is not a valid result_case')
            return is_valid, failed_data

        label2 = ''
        (obj, (i, resname)) = case
        subcase_id = obj.subcase_id

        #method = obj.get_methods(i, resname)[0]
        if 0:  # pragma: no cover
            # works, slow
            fringe, vector = obj.get_fringe_vector_result(i, resname)
            if vector is None:
                assert fringe is not None, 'fringe is none, but vector is not'

            if scale is None:
                scale = 1.0
            else:
                # we can have ints...
                #case *= scale
                vector = np.multiply(vector, scale, casting="unsafe")
            #else:
                # phase is not None
                #xyz_nominal, vector_data = obj.get_vector_result(i, resname, phase)
        else:
            averaging_domain = obj.get_averaging_domain(i, resname)
            location_pre = obj.get_location(i, resname)
            is_split_fringe = (
                location_pre == 'node'
                and averaging_domain != 'All'
                and hasattr(obj, 'get_domain_fringe_result')
                and getattr(self, 'grid', None) is not None
            )
            split_mesh = None
            if is_split_fringe:
                from pyNastran.gui.utils.vtk.split_mesh import map_domain_values_to_split_points
                split_mesh = self._get_or_build_split_mesh(obj, averaging_domain)
                rnids, rdids, rvals = obj.get_domain_fringe_result(i, resname)
                fringe = map_domain_values_to_split_points(
                    split_mesh, self.node_ids, rnids, rdids, rvals)
                vector = None
            else:
                fringe = obj.get_fringe_result(i, resname)
                vector = None

        if fringe is None and vector is None:
            # normal result
            self.res_widget.result_case_window.tree_view.fringe.setChecked(False)
            #self.res_widget.result_case_window.tree_view.disp.setChecked(False)
            #self.res_widget.result_case_window.tree_view.vector.setChecked(False)

            #is_legend_shown = False
            self.set_normal_result(icase, resname, subcase_id)
            # this is valid, but we want to skip out
            return is_valid, failed_data

        threshold_min = getattr(self.settings, 'threshold_min', None)
        threshold_max = getattr(self.settings, 'threshold_max', None)
        fringe = _apply_fringe_threshold(fringe, threshold_min, threshold_max)

        legend_title = obj.get_legend_title(i, resname)
        data_format = obj.get_data_format(i, resname)
        #vector_size = obj.get_vector_size(i, resname)
        location = obj.get_location(i, resname)
        methods = obj.get_methods(i, resname)
        #scale = obj.get_scale(i, resname)
        phase = obj.get_phase(i, resname)
        label2 = obj.get_annotation(i, resname)
        out = obj.get_nlabels_labelsize_ncolors_colormap(i, resname)
        nlabels, labelsize, ncolors, colormap = out

        #normi = _get_normalized_data(self.result_cases[icase])
        #normi = _get_normalized_data(case)

        imin, imax = obj.get_imin_imax(i, resname)
        if is_blank(imin) and is_blank(imax):
            if fringe.size > 0 and np.all(np.isnan(fringe)):
                imin = 0
                imax = 0
            else:
                imin = np.nanargmin(fringe)
                imax = np.nanargmax(fringe)
                if split_mesh is not None and len(split_mesh.split_to_orig_point):
                    imin = int(split_mesh.split_to_orig_point[imin])
                    imax = int(split_mesh.split_to_orig_point[imax])
        else:
            assert isinstance(imin, integer_types), imin
            assert isinstance(imax, integer_types), imax

        #if min_value is None and max_value is None:
            #max_value = normi.max()
            #min_value = normi.min()

        #if min_value is None and max_value is None:
        min_value, max_value = obj.get_min_max(i, resname)
        default_min_value, default_max_value = obj.get_default_min_max(i, resname)
        subtitle, label = self.get_subtitle_label(subcase_id)
        if label2:
            label += '; ' + label2

        #================================================
        # flips sign to make colors go from blue -> red
        norm_value = float(max_value - min_value)

        if scale is not None and scale != 1.0:
            # animation: scale the fringe, but keep the legend at the unscaled
            # min/max, so the colors change from frame to frame
            fringe = _scale_fringe(fringe, scale)

        vector_size = 1
        name_tuple = (vector_size, subcase_id, legend_title, label,
                      min_value, max_value, scale,
                      threshold_min, threshold_max)
        name_str = self._names_storage.get_name_string(name_tuple)
        #return resname, normi, vector_size, min_value, max_value, norm_value

        vtk_fringe = self.numpy_array_to_vtk_array(name_tuple, fringe, vector_size, phase)
        data = FringeData(
            icase, legend_title, location,
            min_value, max_value, norm_value,
            default_min_value, default_max_value,
            data_format, scale, methods,
            subcase_id, subtitle, label,
            nlabels, labelsize, ncolors, colormap,
            imin, imax,
        )
        self._pending_split_mesh = split_mesh
        is_valid = True
        return is_valid, (vtk_fringe, name_tuple, name_str, data)

    def get_mapping_for_location(self, location: str) -> tuple[str, np.ndarray]:
        """helper method for ``export_case_data``"""
        if location == 'centroid':
            word = 'ElementID'
            eids_nids = self.element_ids
        elif location == 'node':
            word = 'NodeID'
            eids_nids = self.node_ids
        else:
            raise NotImplementedError(location)
        return word, eids_nids

    def _get_disp_data(self, icase: int, is_disp: bool,
                       stop_on_failure: bool=False) -> tuple[int, Any]:
        """helper for ``on_disp``"""
        is_valid = False
        failed_data = (None, None, None, None)
        #is_checked = self.res_widget.get_checked()
        is_checked = False

        if not isinstance(icase, integer_types):
            self.log_error('icase=%r is not an integer; type=%s' % (icase, type(icase)))
            #self.res_widget.set_checked('normals', is_checked)

            return is_valid, failed_data
            #assert isinstance(icase, integer_types), icase

        try:
            case = self.result_cases[icase]
        except KeyError:
            self.log_error('icase=%r is not a valid result_case' % icase)
            return is_valid, failed_data

        label2 = ''
        (obj, (i, name)) = case
        subcase_id = obj.subcase_id
        #fringe, case = obj.get_fringe_vector_result(i, name)  # TODO: remove
        #if case is None:
            ## normal result
            #self.log_error('icase=%r is not a displacement/force' % icase)
            #return is_valid, failed_data

        legend_title = obj.get_legend_title(i, name)
        vector_size = obj.get_vector_size(i, name)
        if vector_size == 1:
            msg = f'icase={icase} is not a displacement/force'
            self.log_error(msg)
            if stop_on_failure:
                raise ValueError(msg)
            return is_valid, failed_data
        location = obj.get_location(i, name)
        if is_disp and location != 'node':
            self.log_error(f'icase={icase} is not a displacement-like (nodal vector) result')
            return is_valid, failed_data

        #method = obj.get_methods(i, name)[0]
        if is_disp:
            xyz_nominal, vector_data = obj.get_vector_result(i, name)
        else:
            xyz_nominal, vector_data = obj.get_force_vector_result(i, name)

        if is_disp and xyz_nominal is None:
            self.log_error(f'icase={icase} is not a displacement-like '
                           '(nodal vector) result and xyz_nominal is None')
            return is_valid, failed_data

        assert vector_data.ndim == 2, vector_data.shape
        methods = obj.get_methods(i, name)
        data_format = obj.get_data_format(i, name)
        scale = obj.get_scale(i, name)
        phase = obj.get_phase(i, name)
        label2 = obj.get_annotation(i, name)
        out = obj.get_nlabels_labelsize_ncolors_colormap(i, name)
        nlabels, labelsize, ncolors, colormap = out

        # setup
        #-----
        # make results
        #if len(case.shape) == 1:
            #normi = case
        #else:
            #normi = norm(case, axis=1)

        #if min_value is None and max_value is None:
            #max_value = normi.max()
            #min_value = normi.min()

        #if min_value is None and max_value is None:
        min_value, max_value = obj.get_min_max(i, name)
        unused_subtitle, label = self.get_subtitle_label(subcase_id)
        if label2:
            label += '; ' + label2

        #================================================
        # flips sign to make colors go from blue -> red
        norm_value = float(max_value - min_value)

        vector_size = 3
        name_tuple = (vector_size, subcase_id, legend_title, label, scale)
        name_str = self._names_storage.get_name_string(name_tuple)
        #return name, normi, vector_size, min_value, max_value, norm_value

        #grid_result = self.numpy_array_to_vtk_array(name_tuple, normi, vector_size)
        grid_result = None
        min_value = None
        max_value = None
        norm_value = None


        imin = None
        imax = None
        subtitle = None
        data = DispData(
            icase, legend_title, location, min_value, max_value, norm_value,
            data_format, scale, phase, methods,
            subcase_id, subtitle, label,
            nlabels, labelsize, ncolors, colormap,
            xyz_nominal, vector_data,
            is_checked,
            imin, imax,
        )
        is_valid = True
        return is_valid, (grid_result, name_tuple, name_str, data)

    def on_fringe(self, icase: int,
                  update_legend_window: bool=True,
                  show_msg: bool=True,
                  stop_on_failure: bool=False) -> bool:
        """
        Sets the icase data to the active fringe

        Parameters
        ----------
        icase : int; default=None
            selects the icase
            None : defaults to self.icase+1

        """
        self.icase = icase
        is_valid, data = self._update_vtk_fringe(icase)
        if not is_valid:
            return is_valid

        icase = data.icase
        legend_title = data.legend_title
        location = data.location
        min_value = data.min_value
        max_value = data.max_value
        data_format = data.data_format
        scale = data.scale
        methods = data.methods
        nlabels = data.nlabels
        labelsize = data.labelsize
        ncolors = data.ncolors
        colormap = data.colormap
        imin = data.imin
        imax = data.imax
        #subcase_id = data.subcase_id
        #subtitle = data.subtitle
        #label = data.label

        #is_legend_shown = True
        #if is_legend_shown is None:
        self.show_legend()
        #scalar_bar: ScalarBar =
        self.scalar_bar.is_shown = True
        is_legend_shown = self.scalar_bar.is_shown

        # TODO: normal -> fringe screws up legend
        #print('is_legend_shown = ', is_legend_shown)
        if not is_legend_shown:
            #print('showing')
            self.show_legend()

        self.update_contour_filter(nlabels, location, min_value, max_value)

        self.update_scalar_bar(legend_title, min_value, max_value,
                               data_format,
                               nlabels=nlabels, labelsize=labelsize,
                               ncolors=ncolors, colormap=colormap,
                               is_shown=is_legend_shown,
                               labels=self.get_result_labels(icase))

        icase_fringe = icase
        icase_disp = self.icase_disp
        icase_vector = self.icase_vector

        phase = 0.0
        arrow_scale = 0.0
        if update_legend_window:
            filter_value = None
            self.legend_obj.update_legend(
                icase_fringe, icase_disp, icase_vector,
                legend_title, min_value, max_value, filter_value,
                data_format, scale, phase,
                arrow_scale,
                nlabels, labelsize, ncolors, colormap,
                use_disp_internal=True, use_vector_internal=True)
            self._set_legend_fringe(True)
        self.res_widget.update_method(methods)

        self.icase_fringe = icase
        self.grid.Modified()
        # the group mask is a live pipeline, so it isn't re-posted
        self._update_min_max_actors(location, icase_fringe,
                                    imin, min_value,
                                    imax, max_value)
        self.vtk_interactor.Render()
        self.res_widget.result_case_window.tree_view.fringe.setChecked(True)
        is_valid = True
        return is_valid

    def _update_min_max_actors(self, location: str, icase_fringe: int,
                               imin: int, min_value: float,
                               imax: int, max_value: float) -> None:
        """updates the values for the min and max actors"""
        settings = self.settings
        #self.is_min_actor = True
        #self.is_max_actor = True

        if location == 'node':
            if hasattr(self, 'xyz_cid0') and self.xyz_cid0 is None:
                return
            points: vtkPoints = self.grid.GetPoints()
            if points is None:
                return
            npoints = points.GetNumberOfPoints()
            xyz_min = (np.array(points.GetPoint(imin), dtype='float64')
                       if 0 <= imin < npoints else None)
            xyz_max = (np.array(points.GetPoint(imax), dtype='float64')
                       if 0 <= imax < npoints else None)
            xyzs = [xyz_min, xyz_max]
            #xyzs = [
            #    self.xyz_cid0[imin, :], # min
            #    self.xyz_cid0[imax, :], # max
            #]
        elif location == 'centroid':
            #print(self.models['main'].elements)
            #print('neids', len(self.models['main'].elements))
            xyzs = [
                self.cell_centroid_grid(self.grid, imin),
                self.cell_centroid_grid(self.grid, imax),
            ]
        else:  # pragma: no cover
            raise NotImplementedError(location)

        min_maxs = [
            (imin, min_value, xyzs[0], settings.is_min_visible),
            (imax, max_value, xyzs[1], settings.is_max_visible),
        ]

        for (imin_max, unused_value, xyz, is_visible), text_actor in zip(min_maxs, self.min_max_actors):
            if xyz is None:
                self.log.error('couldnt update min/max actor')
                continue
            self.imin = imin
            self.imax = imax
            text_actor.SetPosition(*xyz)
            text_actor.SetVisibility(is_visible)

            text_prop = text_actor.GetTextProperty()
            text_prop.SetFontSize(settings.annotation_size)
            text_prop.SetColor(settings.annotation_color)
            text_actor.Modified()

    def _update_vtk_fringe(self, icase: int,
                           scale: Optional[float]=None) -> tuple[bool, Any]:
        """helper method for ``on_fringe``"""
        is_valid, (grid_result, name, name_str, data) = self._get_fringe_data(icase, scale)
        #print("is_valid=%s scale=%s" % (is_valid, scale))
        if not is_valid:
            return is_valid, data

        icase = data.icase
        location = data.location
        default_min_value = data.default_min_value
        default_max_value = data.default_max_value
        imin = data.imin
        imax = data.imax
        subcase_id = data.subcase_id
        subtitle = data.subtitle
        label = data.label

        #-----------------------------------
        split_mesh = getattr(self, '_pending_split_mesh', None)
        self._pending_split_mesh = None
        if split_mesh is not None:
            self._active_split_mesh = split_mesh
            grid = split_mesh.ugrid
        else:
            if getattr(self, '_active_split_mesh', None) is not None:
                self._active_split_mesh = None
                self._set_display_grid(self.grid)
            grid = self.grid

        grid_result.SetName(name_str)
        if self._names_storage.has_close_name(name):
            self._names_storage.remove(name)
        self._names_storage.add(name)

        cell_data: vtkCellData = grid.GetCellData()
        point_data: vtkPointData = grid.GetPointData()
        if location == 'centroid':
            #cell_data.RemoveArray(name_str)
            self._names_storage.remove(name)
            cell_data.AddArray(grid_result)

            #if location != obj_location:
            point_data.SetActiveScalars(None)
            cell_data.SetActiveScalars(name_str)

        elif location == 'node':
            #point_data.RemoveArray(name_str)
            self._names_storage.remove(name)
            point_data.AddArray(grid_result)

            #if location != obj_location:
            cell_data.SetActiveScalars(None)
            point_data.SetActiveScalars(name_str)
        else:  # pragma: no cover
            raise RuntimeError(location)

        if split_mesh is not None:
            self._set_display_grid(grid)
            grid.Modified()

        self.scalar_bar.apply_to_mapper(self.grid_mapper, grid_result)

        self.tool_actions.update_corner_text_actors(
            location=location,
            subcase_id=subcase_id,
            subtitle=subtitle,
            label=label,
            imin=imin, min_value=default_min_value,
            imax=imax, max_value=default_max_value,
        )
        is_valid = True
        return is_valid, data

    def on_disp(self, icase: int,
                apply_fringe: bool=False,
                update_legend_window: bool=True,
                show_msg: bool=True,
                stop_on_failure: bool=False) -> None:
        """Sets the icase data to the active displacement"""
        is_disp = True
        self._on_disp_vector(
            icase, is_disp, apply_fringe, update_legend_window,
            show_msg=show_msg,
            stop_on_failure=stop_on_failure)
        self.res_widget.result_case_window.tree_view.disp.setChecked(True)

    def on_vector(self, icase: int,
                  apply_fringe: bool=False,
                  update_legend_window: bool=True,
                  show_msg: bool=True,
                  stop_on_failure: bool=False) -> None:
        """Sets the icase data to the active vector"""
        is_disp = False
        self._on_disp_vector(
            icase, is_disp, apply_fringe, update_legend_window,
            show_msg=show_msg,
            stop_on_failure=stop_on_failure)
        self.res_widget.result_case_window.tree_view.vector.setChecked(True)

    def _on_disp_vector(self, icase: int,
                        is_disp: bool,
                        apply_fringe: bool=False,
                        update_legend_window: bool=True,
                        show_msg: bool=True,
                        stop_on_failure: bool=False) -> None:
        """
        Sets the icase data to the active displacement/vector

        Parameters
        ----------
        case : int; default=None
            selects the icase
            None : defaults to self.icase+1

        """
        self.icase = icase
        is_valid, (unused_grid_result, unused_name, unused_name_str, data) = self._get_disp_data(
            icase, is_disp, stop_on_failure=stop_on_failure)

        if not is_valid:
            return

        icase = data.icase
        scale = data.scale
        location = data.location
        min_value = data.min_value
        max_value = data.max_value
        xyz_nominal = data.xyz_nominal
        vector_data = data.vector_data
        #imin = data.imin
        #imax = data.imax
        #unused_subcase_id = data.subcase_id
        #subtitle = data.subtitle
        #unused_label = data.label

        #deflects = obj.deflects(i, res_name)

        #(obj, (obj_i, obj_name)) = self.result_cases[self.icase]
        #obj_location = obj.get_location(obj_i, obj_name)
        #obj_location = ''
        #-----------------------------------
        grid = self.grid

        #print('disp=%s location=%r' % (is_disp, location))
        if is_disp: # or obj.deflects(i, res_name):
            #grid_result1 = self.numpy_array_to_vtk_array(name, case, 1)
            #point_data.AddArray(grid_result1)

            self._is_displaced = True
            self._is_forces = False
            self._xyz_nominal = xyz_nominal
            self._update_grid(vector_data)

            grid.Modified()
            self.icase_disp = icase
        else:
            self.icase_vector = icase
            if location == 'node':
                #self._is_displaced = False
                self._is_forces = True
                #xyz_nominal, vector_data = obj.get_vector_result(i, res_name)
                self._update_forces(vector_data, set_scalars=apply_fringe, scale=scale)
            else:
                #self._is_displaced = False
                self._is_forces = True
                #xyz_nominal, vector_data = obj.get_vector_result(i, res_name)
                self._update_elemental_vectors(vector_data, set_scalars=apply_fringe, scale=scale)
            self.icase_vector = icase

        icase_fringe = self.icase_fringe
        icase_disp = self.icase_disp
        icase_vector = self.icase_vector

        legend_title = None
        max_value = None
        min_value = None
        data_format = None
        nlabels = None
        ncolors = None
        colormap = None
        labelsize = None

        scale = None
        phase = None
        arrow_scale = None
        if update_legend_window:
            filter_value = None
            self.legend_obj.update_legend(
                icase_fringe, icase_disp, icase_vector,
                legend_title, min_value, max_value, filter_value,
                data_format, scale, phase,
                arrow_scale,
                nlabels, labelsize, ncolors, colormap, use_fringe_internal=True,
                use_disp_internal=True, use_vector_internal=True,
                external_call=False)

        self.vtk_interactor.Render()


    def cycle_results_explicit(self, case=None,
                               explicit: bool=True,
                               min_value: Optional[int | float]=None,
                               max_value: Optional[int | float]=None,
                               show_msg: bool=True,
                               update: bool=True,
                               reset_sidebar_args: bool=True) -> int:
        """
        Forces the result to cycle regardless of whether or not the
        icase value is the same.  You'd do this when you've just
        loaded a model.

        Parameters
        ----------
        update : bool; default=True
            True:  normal operation
            False: dont update legend/render
        reset_sidebar_args : bool; default=True
            True:  reset the result's sidebar options (derivation, transform,
                   nodal combine, layers) to the defaults
            False: keep the options the user picked (used by animations)

        """
        assert case is not False, case
        #if explicit:
            #self.log_command('self.cycle_results(case=%r)' % case)
        found_cases = self.increment_cycle(case)
        if found_cases:
            icase = self._set_case(case, self.icase, explicit=explicit, cycle=True,
                                   min_value=min_value, max_value=max_value,
                                   show_msg=show_msg, update=update,
                                   reset_sidebar_args=reset_sidebar_args)
            assert icase is not False, case
        else:
            icase = None
        return icase

    def get_name_result_data(self, icase: int,
                             restype: str='either') -> tuple[str, np.ndarray]:
        """
        Parameters
        ----------
        restype: str; default='either'
            fringe: return the fringe
            vector: return the vector
            either: return vector if it's not None; otherwise return the fringe
        """
        assert isinstance(icase, integer_types), icase
        (obj, (i, name)) = self.result_cases[icase]
        #subcase_id = obj.subcase_id
        #method = obj.get_methods(i, name)[0]
        fringe, vector = obj.get_fringe_vector_result(i, name)  ## TODO: buggy?
        if restype == 'fringe':
            return name, fringe
        elif restype == 'vector':
            return name, vector
        elif restype == 'either':
            if vector is not None:
                return name, vector
            return name, fringe
        raise RuntimeError(restype)

    def delete_cases(self, icases_to_delete: list[int], ask: bool=True) -> None:
        """
        Used by the ResultsSidebar to delete results

        Parameters
        ----------
        icases_to_delete : list[int]
            the result cases to delete
        ask : bool; default=True
            TODO: does nothing...

        Notes
        -----
        The case ids are not renumbered (case_keys gets holes), so icase is
        always the result_cases key, never a position in case_keys.
        If a shown case (fringe/disp/vector) is deleted, the results are
        cleared and the sidebar moves to the next remaining case.

        """
        icases_deleted = [icase for icase in icases_to_delete
                          if icase in self.result_cases]
        active_cases = {self.icase, self.icase_fringe,
                        self.icase_disp, self.icase_vector}
        icase_old = self.icase
        is_active_deleted = bool(active_cases.intersection(icases_deleted))
        if is_active_deleted:
            # clear before deleting; on_clear_results needs the active case
            self.on_clear_results(show_msg=False)

        for icase in icases_deleted:
            if icase in self.case_keys:
                self.case_keys.remove(icase)
            del self.result_cases[icase]

            # we leave this, so we can still cycle the results without renumbering the cases
            #self.ncases -= 1

        res_widget: ResultsSidebar = self.res_widget
        if is_active_deleted and icase_old >= 0:
            # The spinner isn't synced on every path (e.g., cycle_results_explicit),
            # so point it at the deleted case; set_case_keys then moves to the
            # next remaining case.
            res_widget.icase = icase_old
            res_widget.update_icase(icase_old)
        res_widget.set_case_keys(self.case_keys)
        self.log_command(f'self.delete_cases(icases_to_delete={icases_to_delete}, ask={ask})')

    def replace_cases(self, icase_map: dict[int, int]) -> None:
        """
        Moves result cases onto existing case ids, so a reloaded result
        (e.g., a re-solved mode shape) keeps its case ids instead of growing
        them

        Parameters
        ----------
        icase_map : dict[int, int]
            {icase_from: icase_to}; icase_to must exist and its result is
            replaced; icase_from is removed

        Notes
        -----
        The sidebar form isn't changed: the caller points its nodes at
        icase_to and renames them (``update_form_names``).
        If a shown case is replaced, the results are cleared (the caller
        shows the case again).
        The vtk arrays are cached by (subcase, title, label), not by case id,
        so the new result must have a different subcase or label than the
        one it replaces, or the old cached array is shown.

        """
        for icase_from, icase_to in icase_map.items():
            if icase_from not in self.result_cases:
                raise KeyError(f'icase_from={icase_from} is not a case')
            if icase_to not in self.result_cases:
                raise KeyError(f'icase_to={icase_to} is not a case')
        active_cases = {self.icase, self.icase_fringe,
                        self.icase_disp, self.icase_vector}
        if active_cases.intersection(set(icase_map) | set(icase_map.values())):
            # clear before replacing; on_clear_results needs the active case
            self.on_clear_results(show_msg=False)
            self.icase = -1

        for icase_from, icase_to in icase_map.items():
            self.result_cases[icase_to] = self.result_cases.pop(icase_from)
            if icase_from in self.case_keys:
                self.case_keys.remove(icase_from)
        self.res_widget.set_case_keys(self.case_keys)
        self.log_command(f'self.replace_cases(icase_map={icase_map})')

    def get_sidebar_state(self) -> dict[str, Any]:
        """
        Gets the Results sidebar view state (expanded rows, current row,
        scroll) by row path (see ``set_sidebar_state``)
        """
        return self.res_widget.result_case_window.get_state()

    def set_sidebar_state(self, state: dict[str, Any]) -> None:
        """
        Puts back a ``get_sidebar_state`` view state (e.g., after
        ``set_form`` rebuilt the tree, which collapses it)
        """
        self.res_widget.result_case_window.set_state(state)

    def update_form_names(self, names: dict[int | tuple[int, ...], str]) -> int:
        """
        Renames sidebar entries without changing anything else (order,
        expanded rows, current row, scroll)

        Parameters
        ----------
        names : dict[int | tuple[int, ...], str]
            {key: new name}; key is a result case id (int) or a row path
            in the form (tuple; e.g., (5, 0) is form[5]'s first child),
            which is how folders (icase=None) are renamed

        Returns
        -------
        nrenamed : int
            the number of renamed sidebar entries

        Notes
        -----
        Form nodes are (name, icase, children) tuples, so the renamed nodes
        and their parents are new tuples; the form list is changed in place.

        """
        nrenamed = 0

        def _rename(nodes: list[Any], path: tuple[int, ...]) -> list[Any]:
            nonlocal nrenamed
            out = []
            for row, (name, icase, children) in enumerate(nodes):
                pathi = path + (row,)
                if pathi in names:
                    name = names[pathi]
                    nrenamed += 1
                elif icase is not None and icase in names:
                    name = names[icase]
                    nrenamed += 1
                out.append((name, icase, _rename(children, pathi)))
            return out

        state = self.get_sidebar_state()
        form = self.get_form()
        form[:] = _rename(form, ())  # in place: callers may hold the list
        self.set_form(form)
        self.set_sidebar_state(state)
        return nrenamed

    def _get_sidebar_data(self, unused_name: str) -> list[Any]:
        """
        gets the form for the selected name

        Parameters
        ----------
        name : str
            the name that was selected

        Returns
        -------
        form : list[tuple]
            the form data

        """
        return []

    def _set_case(self, unused_result_name: str, icase: int,
                  sidebar_kwargs=None,
                  explicit: bool=False,
                  cycle: bool=False,
                  skip_click_check: bool=False,
                  min_value: Optional[int | float]=None,
                  max_value: Optional[int | float]=None,
                  is_legend_shown: Optional[bool]=None,
                  show_msg: bool=True,
                  update: bool=True,
                  reset_sidebar_args: bool=True) -> Optional[int]:
        """
        Internal method for doing results updating
        Called by the Sidebar and used for cycle_results_explicit

        Parameters
        ----------
        unused_result_name : str
            the name of the case for debugging purposes
        icase : int
            the case id
        cycle : bool; default=False
            ???
        skip_click_check : bool; default=False
            There is no reason to update if the case didn't change on the
            ResultsSidebar
            True  : Legend Menu
            False : ResultsSidebar
        min_value : float; default=None
            the min value
            None : use the default
        max_value  : float; default=None
            the max value
            None : use the default
        is_legend_shown : bool; default=None
            is the scalar bar shown
            None : stick with the current value
            True : show the legend
            False : hide the legend
        explicit : bool; default=False
            show the command when we're doing in the log
        show_msg : bool; default=True
            ???
        update : bool; default=True
            True:  normal operation
            False: dont update legend/render
        reset_sidebar_args : bool; default=True
            True:  call ``obj.set_sidebar_args`` (empty sidebar_kwargs
                   resets the derivation/transform/nodal combine/layers)
            False: keep the result object's current options

        """
        if sidebar_kwargs is None:
            sidebar_kwargs = {}

        #if icase is None:
            #self.log.warning("icase is None and you're trying to set a result...")
            #return
        _update_icase = (
            self.icase != self.icase_fringe and self.icase_fringe is not None or
            self.icase != self.icase_disp  and self.icase_disp is not None or
            self.icase != self.icase_vector and self.icase_vector is not None
        )
        if _update_icase:
            skip_click_check = True

        if not skip_click_check:
            if not cycle and icase == self.icase:
                # don't click the button twice
                # cycle=True means we're cycling
                # cycle=False skips that check
                return None

        # icase is the result_cases key, not a position in case_keys;
        # delete_cases leaves holes, so case_keys[icase] would shift.
        # IndexError lets on_cycle_results/on_rcycle_results skip the hole.
        if icase not in self.model_data.result_cases:
            raise IndexError(f'icase={icase!r} is not a valid case; '
                             f'case_keys={self.case_keys}')
        key = icase
        self.icase = icase
        #assert self.icase >= 0, 'icase=%i key=%s case_keys=%s' % (icase, key, self.case_keys)


        self._hide_normal_arrows()
        self._hide_face_result()
        self._hide_vector_glyphs()

        # these will be fixed later in this function
        self.icase_fringe = None
        self.icase_disp = None
        self.icase_vector = None

        case = self.model_data.result_cases[key]
        label2 = ''
        assert isinstance(key, integer_types), key
        (obj, (i, resname)) = self.model_data.result_cases[key]
        assert resname != 'main', resname

        #-----------------------------------------------------------------------
        # update the model for when we use the cycle options
        is_methods_visible = obj.has_methods_table(i, resname)
        is_coord_visible, coords = obj.has_coord_transform(i, resname)
        is_derivation_visible, min_max_averages_dict = obj.has_derivation_transform(i, resname)
        is_nodal_combine_visible, combine_methods = obj.has_nodal_combine_transform(i, resname)
        is_domain_visible, averaging_domains = obj.has_averaging_domain(i, resname)
        is_avg_method_visible, averaging_methods = obj.has_averaging_method(i, resname)
        (_is_enabled_fringe, is_checked_fringe,
         _is_enabled_disp, is_checked_disp,
         _is_enabled_vector, is_checked_vector) = self.get_output_checks(obj, i, resname)

        # assume the thingy is checked if it's active and you cycled
        user_is_checked_fringe = sidebar_kwargs.get('is_checked_fringe', is_checked_fringe)
        user_is_checked_disp = sidebar_kwargs.get('is_checked_disp', is_checked_disp)
        user_is_checked_vector = sidebar_kwargs.get('is_checked_vector', is_checked_vector)

        # can i make so things don't clear out?
        is_checked_disp = True if _is_enabled_disp else user_is_checked_disp

        # objects don't store checkbox flags
        remove_keys_from_dict(
            sidebar_kwargs,
            ('is_checked_fringe', 'is_checked_disp', 'is_checked_vector'),
        )
        if not is_domain_visible:
            sidebar_kwargs.pop('averaging_domain', None)
        if not is_avg_method_visible:
            sidebar_kwargs.pop('averaging_method', None)
        if reset_sidebar_args:
            obj.set_sidebar_args(i, resname, **sidebar_kwargs)
            # the active sidebar settings (derivation, transform, nodal
            # combine, layers); e.g., the Calculator captures them
            self.active_sidebar_kwargs = dict(sidebar_kwargs)
        res_widget = self.res_widget
        res_widget.set_methods_table_visible(is_methods_visible)
        res_widget.set_coord_transform_visible(is_coord_visible, coords)
        res_widget.set_derivation_visible(is_derivation_visible, min_max_averages_dict)  # min/max/avg
        res_widget.set_nodal_combine_visible(is_nodal_combine_visible, combine_methods)
        if hasattr(res_widget, 'set_averaging_domain_visible'):
            res_widget.set_averaging_domain_visible(is_domain_visible, averaging_domains)
        if hasattr(res_widget, 'set_averaging_method_visible'):
            res_widget.set_averaging_method_visible(is_avg_method_visible, averaging_methods)
        res_widget.set_output_checkbox(
            _is_enabled_fringe, is_checked_fringe,
            _is_enabled_disp, is_checked_disp,
            _is_enabled_vector, is_checked_vector)

        methods = obj.get_methods(i, resname)
        #methodi = methods[0]
        #-----------------------------------------------------------------------
        # methodi is ignored
        #user_is_desp_vector = (user_is_checked_disp or user_is_checked_vector)
        #if 0 and user_is_checked_fringe and user_is_desp_vector:
            #fringe, vector = obj.get_fringe_vector_result(i, resname)
        #elif is_checked_fringe0:
            #fringe = self.get_fringe_result(i, resname)
            #vector = None
        #elif 0 and user_is_desp_vector:
            #fringe = None
            #vector = obj.get_vector_data_dense(i, resname)
        #else:
        # default
        averaging_domain = obj.get_averaging_domain(i, resname)
        location_pre = obj.get_location(i, resname)
        is_split_fringe = (
            location_pre == 'node'
            and averaging_domain != 'All'
            and hasattr(obj, 'get_domain_fringe_result')
            and getattr(self, 'grid', None) is not None
        )
        split_mesh = None
        if is_split_fringe:
            from pyNastran.gui.utils.vtk.split_mesh import map_domain_values_to_split_points
            split_mesh = self._get_or_build_split_mesh(obj, averaging_domain)
            rnids, rdids, rvals = obj.get_domain_fringe_result(i, resname)
            fringe = map_domain_values_to_split_points(
                split_mesh, self.node_ids, rnids, rdids, rvals)
            vector = None
        else:
            fringe, vector = obj.get_fringe_vector_result(i, resname)
        if isinstance(obj, FaceResult):
            # the faces are colored (see _show_face_result), not the elements
            fringe = np.full(len(fringe), np.nan, dtype=fringe.dtype)

        subcase_id = obj.subcase_id
        legend_title = obj.get_legend_title(i, resname)
        if user_is_checked_fringe:
            data_format = obj.get_data_format(i, resname)
            out = obj.get_nlabels_labelsize_ncolors_colormap(i, resname)
            nlabels, labelsize, ncolors, colormap = out
            label2 = obj.get_annotation(i, resname)

            #default_max, default_min = obj.get_default_min_max(i, resname)
            if min_value is None or max_value is None:
                min_valuei, max_valuei = obj.get_min_max(i, resname)
                if min_value is None:
                    min_value = min_valuei
                if max_value is None:
                    max_value = max_valuei

            complex_types = ['complex64']
            if hasattr(max_value, 'dtype') and max_value.dtype.name in complex_types:
                raise TypeError(max_value)  # pragma: no cover
            if hasattr(min_value, 'dtype') and min_value.dtype.name in complex_types:
                raise TypeError(min_value)  # pragma: no cover
        else:
            data_format = None
            # don't update anything
            nlabels = -1
            labelsize = -1
            ncolors = -1
            colormap = -1

        vector_size0 = obj.get_vector_size(i, resname)
        location = obj.get_location(i, resname)
        phase = obj.get_phase(i, resname)
        #if is_checked_disp or is_checked_vector:
        scalei = obj.get_scale(i, resname)
        imin, imax = obj.get_imin_imax(i, resname)
        scale = 0.0
        arrow_scale = 0.0
        if vector_size0 == 3:
            if obj.deflects(i, resname):
                scale = scalei
            else:
                arrow_scale = scalei

        #obj.mins[(0, )] = [0.0]
        #obj.maxs[(0, )] = [0.01211053]
        subtitle, label = self.get_subtitle_label(subcase_id)
        if label2:
            label += '; ' + label2
        #print("subcase_id=%s legend_title=%r subtitle=%r label=%r"
              #% (subcase_id, legend_title, subtitle, label))

        #================================================
        if fringe is None:
            self.icase_fringe = icase
            self.set_normal_result(icase, resname, subcase_id)
            return icase

        elif not self._is_fringe:
            self.icase_fringe = icase
            # we maybe hacked the scalar bar to turn off for Normals/Clear Results
            # so we turn it back on
            self.show_legend()
            self._set_legend_fringe(True)

        name_fringe = None
        name_vector = None
        vtk_fringe = None
        vtk_vector = None
        if user_is_checked_fringe:
            threshold_min = getattr(self.settings, 'threshold_min', None)
            threshold_max = getattr(self.settings, 'threshold_max', None)
            fringe = _apply_fringe_threshold(fringe, threshold_min, threshold_max)
            #print(vector, len(vector))
            if is_blank(imin) or is_blank(imax):
                # we need to calculate imin/imax
                if fringe.size > 0 and np.all(np.isnan(fringe)):
                    imin = 0
                    imax = 0
                else:
                    try:
                        imin = np.nanargmin(fringe)
                        imax = np.nanargmax(fringe)
                        if split_mesh is not None and len(split_mesh.split_to_orig_point):
                            imin = int(split_mesh.split_to_orig_point[imin])
                            imax = int(split_mesh.split_to_orig_point[imax])
                    except ValueError:
                        #print(fringe)
                        #print(obj)
                        print(case)
                        #imethod = name[1]
                        #print(imethod)
                        #print(i, methodi)
                        return self.icase
            else:
                pass  #  true unless it's all nan (grid point forces)
                #imini = np.nanargmin(fringe)
                #imaxi = np.nanargmax(fringe)
                #assert imin == imini
                #assert imax == imaxi
                x = 1
            #print(imin, imax, normi[imin], normi[imax])

            #if min_value is None and max_value is None:
                #max_value = normi.max()
                #min_value = normi.min()

            #================================================
            # flips sign to make colors go from blue -> red
            #norm_value = float(max_value - min_value)

            vector_size = 1
            name_fringe = (vector_size, subcase_id, legend_title, label, 0.,
                           threshold_min, threshold_max)
            if not self._names_storage.has_exact_name(name_fringe):
                vtk_fringe = self.numpy_array_to_vtk_array(
                    name_fringe, fringe, vector_size, phase)

        #if vector_size0 >= 3:
        if (user_is_checked_disp or user_is_checked_vector) and vector is not None:
            vector_size = 3
            name_vector = (vector_size, subcase_id, legend_title, label, scalei)
            if not self._names_storage.has_exact_name(name_vector):
                vtk_vector = self.numpy_array_to_vtk_array(
                    name_vector, vector, vector_size, phase)

        if user_is_checked_fringe or user_is_checked_disp or user_is_checked_vector:
            if split_mesh is not None:
                self._apply_split_mesh_fringe(
                    icase, split_mesh, name_fringe, vtk_fringe,
                    subcase_id, legend_title, subtitle, label, show_msg)
            else:
                if getattr(self, '_active_split_mesh', None) is not None:
                    self._active_split_mesh = None
                    self._set_display_grid(self.grid)
                self.final_grid_update(icase,
                                       name_fringe, vtk_fringe,
                                       name_vector, vtk_vector,
                                       key, subtitle, label,
                                       min_value, max_value, show_msg)
        if not update:
            return self.icase

        scalar_bar = self.scalar_bar

        # should update this...
        icase_fringe = icase
        icase_disp = self.icase_disp
        icase_vector = self.icase_vector
        if user_is_checked_fringe:
            if is_legend_shown is None:
                is_legend_shown = scalar_bar.is_shown

            self.update_scalar_bar(
                legend_title, min_value, max_value,
                data_format,
                nlabels=nlabels, labelsize=labelsize,
                ncolors=ncolors, colormap=colormap,
                is_shown=is_legend_shown,
                labels=self.get_result_labels(icase_fringe))

            self._update_min_max_actors(location, icase_fringe,
                                        imin, min_value,
                                        imax, max_value)

            self.tool_actions.update_corner_text_actors(
                location=location,
                subcase_id=subcase_id,
                subtitle=subtitle,
                label=label,
                imin=imin, min_value=min_value,
                imax=imax, max_value=max_value,
            )

        if isinstance(obj, FaceResult):
            self._show_face_result(obj, user_is_checked_fringe, user_is_checked_vector)
            if user_is_checked_vector:
                icase_vector = icase
        elif user_is_checked_vector:
            # icase_vector isn't set; the animation only knows nodal vectors
            self._show_provider_vector_glyphs(obj, i, resname)

        filter_value = None
        self.legend_obj.update_legend(
            icase_fringe, icase_disp, icase_vector,
            legend_title, min_value, max_value, filter_value,
            data_format, scale, phase,
            arrow_scale,
            nlabels, labelsize, ncolors, colormap,
            use_fringe_internal=True,
            external_call=False)

        is_grid_point_forces = (data_format is None)
        if is_grid_point_forces:
            # RealGridPointForces
            scalar_bar.scalar_bar.VisibilityOff()
            scalar_bar.scalar_bar.Modified()
        else:
            # there might be a difference between the expected state and
            # the actual state of the scalar bar
            scalar_bar_actor: vtkScalarBarActor = scalar_bar.scalar_bar
            is_visible = scalar_bar_actor.GetVisibility()
            if is_visible != scalar_bar.is_shown:
                scalar_bar_actor.SetVisibility(scalar_bar.is_shown)

        # updates the type of the result that is displayed
        # method:
        #     for a nodeID, the method is [node]
        #     for an elementID, the method is [centroid]
        #     for a displacement, the methods are [magnitude, tx, ty, tz, rx, ry, rz]
        # location:
        #     for a nodeID, the location is [node]
        #     for an elementID, the location is [centroid]
        #     for a displacement, the location is [node]

        #location = self.get_case_location(key)
        res_widget.update_method(methods)
        if explicit and show_msg:
            self.log_command(f'self.cycle_results(case={self.icase:d})')
        assert self.icase is not False, self.icase
        for module in getattr(self, 'modules', {}).values():
            module.on_cycle_results(self.icase)
        return self.icase

    def set_normal_result(self, icase: int, name: str, unused_subcase_id: int) -> None:
        """plots a NormalResult"""
        unused_name_str = self._names_storage.get_name_string(name)
        prop = self.geom_actor.GetProperty()

        prop.SetColor(RED_FLOAT)

        # the backface property is null
        #back_prop = self.geom_actor.GetBackfaceProperty()
        back_prop = vtkProperty()
        back_prop.SetColor(BLUE_FLOAT)
        self.geom_actor.SetBackfaceProperty(back_prop)

        grid = self.grid
        if self._is_displaced:
            self._is_displaced = False
            self._update_grid(self._xyz_nominal)
            self.icase_disp = None

        if self._is_forces:
            self.arrow_actor.SetVisibility(False)
            self.icase_vector = None

        cell_data: vtkCellData = grid.GetCellData()
        cell_data.SetActiveScalars(None)

        point_data: vtkPointData = grid.GetPointData()
        point_data.SetActiveScalars(None)
        self.icase_fringe = icase

        obj = self.model_data.result_cases[icase][0]
        self._show_normal_arrows(getattr(obj, 'normals', None))

        #if is_legend_shown is None:
            #is_legend_shown = self.scalar_bar.is_shown
        #self.update_scalar_bar(legend_title, min_value, max_value,
                               #data_format,
                               #nlabels=nlabels, labelsize=labelsize,
                               #ncolors=ncolors, colormap=colormap,
                               #is_shown=is_legend_shown)
        #scale = 0.0
        #phase = None

        #min_value = -1.
        #max_value = 1.
        #icase_fringe = icase
        #self.legend_obj.update_legend(
            #icase_fringe, icase_disp, icase_vector,
            #legend_title, min_value, max_value, filter_value,
            #data_format, scale, phase,
            #nlabels, labelsize, ncolors, colormap, external_call=False)
        self.hide_legend()
        self.scalar_bar.is_shown = False
        self._set_legend_fringe(False)
        min_value = 'Red:  Front Face'
        max_value = 'Blue: Back Face'

        label = ''
        location = 'normal'
        subtitle = 'case=Surface Normal'
        imin = -1
        imax = -1
        subcase_id = 0
        self.tool_actions.update_corner_text_actors(
            location=location,
            subcase_id=subcase_id,
            subtitle=subtitle,
            label=label,
            imin=imin, min_value=min_value,
            imax=imax, max_value=max_value,
        )
        self.vtk_interactor.Render()

    def _show_normal_arrows(self, normals: Optional[np.ndarray]) -> None:
        """
        Draws a normal arrow at the center of each shell cell

        Parameters
        ----------
        normals : (ncells, 3) float ndarray or None
            unit normals in grid-cell order; NaN/0 rows (non-shells) are skipped
            None : hide the arrows

        Notes
        -----
        The arrow length is ``dim_mean``, the mean element edge length
        (Nastran: mean of the per-element min edge length).
        """
        self._hide_normal_arrows()
        if normals is None:
            return
        grid: vtkUnstructuredGrid = self.grid
        ncells = grid.GetNumberOfCells()
        if normals.shape != (ncells, 3):
            self.log.warning(f'cannot plot normal arrows; normals.shape={normals.shape} '
                             f'and ncells={ncells}')
            return

        mag = norm(np.nan_to_num(normals), axis=1)
        ishell = np.where(np.isfinite(normals).all(axis=1) & (mag > 0.))[0]
        nshells = len(ishell)
        if nshells == 0:
            return

        cell_centers = vtkCellCenters()
        cell_centers.SetInputData(grid)
        cell_centers.Update()
        centers = vtk_to_numpy(cell_centers.GetOutput().GetPoints().GetData())
        if centers.shape[0] != ncells:  # pragma: no cover
            # vtkCellCenters can drop empty cells (VTK_EMPTY_CELL)
            self.log.warning(f'cannot plot normal arrows; ncenters={centers.shape[0]} '
                             f'and ncells={ncells}')
            return

        unit_normals = normals[ishell, :] / mag[ishell, np.newaxis]
        glyphs = VectorGlyphs(centers[ishell, :], self.dim_mean * unit_normals)
        actor = build_vector_glyph_actor(glyphs, color=(1., 1., 0.))  # yellow; visible on red/blue faces
        if actor is None:
            return
        self.rend.AddActor(actor)
        self.normal_arrow_actor = actor

    def _hide_normal_arrows(self) -> None:
        """removes the shell normal arrows (see ``_show_normal_arrows``)"""
        # getattr: FakeGUIMethods (testing) doesn't call GuiQtCommon.__init__
        actor = getattr(self, 'normal_arrow_actor', None)
        if actor is not None:
            self.rend.RemoveActor(actor)
            self.normal_arrow_actor = None

    def _show_face_result(self, obj: FaceResult,
                          is_fringe: bool, is_vector: bool) -> None:
        """
        Draws a FaceResult: the faces colored by the value (Fringe) and an
        arrow on each face (Vector)

        Notes
        -----
        The faces are pushed off the elements by 1% of ``dim_mean`` (the
        mean edge length), so they're not hidden by the element faces.
        The arrow of the largest |value| is ``dim_mean`` long.
        The faces/arrows use the legend's color function, so they follow
        the legend min/max/colormap.  An arrow-only plot is yellow.
        """
        self._hide_face_result()
        dim_mean = self.dim_mean
        color_function = self.scalar_bar.color_function
        if is_fringe:
            xyz, polygons = obj.get_face_polygons(0.01 * dim_mean)
            points = vtkPoints()
            numpy_to_vtk_points(xyz, points=points, dtype='<f', deep=1)
            cells = vtkCellArray()
            for polygon in polygons:
                cells.InsertNextCell(len(polygon), polygon.tolist())
            poly = vtkPolyData()
            poly.SetPoints(points)
            poly.SetPolys(cells)
            poly.GetCellData().SetScalars(numpy_to_vtk(obj.face_value.astype('float32'), deep=1))

            mapper = vtkPolyDataMapper()
            mapper.SetInputData(poly)
            mapper.SetScalarModeToUseCellData()
            mapper.SetLookupTable(color_function)
            mapper.UseLookupTableScalarRangeOn()
            actor = vtkActor()
            actor.SetMapper(mapper)
            self.rend.AddActor(actor)
            self.face_fringe_actor = actor

        if is_vector:
            tail, arrow = obj.get_face_arrows(dim_mean)
            # an arrow-only plot is yellow
            glyphs = VectorGlyphs(tail, arrow, values=obj.face_value)
            lookup_table = color_function if is_fringe else None
            actor = build_vector_glyph_actor(glyphs, lookup_table=lookup_table)
            if actor is None:
                return
            self.rend.AddActor(actor)
            self.face_vector_actor = actor

    def get_output_checks(self, obj, i: int, resname) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        """
        Gets the sidebar Fringe/Disp/Vector checkbox states of a case

        ``obj.has_output_checks``, with the Vector checkbox enabled (and
        unchecked) when a ``vector_glyph_providers`` entry supports the
        case and the result has no vector of its own.
        """
        out = obj.has_output_checks(i, resname)
        (is_enabled_fringe, is_checked_fringe,
         is_enabled_disp, is_checked_disp,
         is_enabled_vector, is_checked_vector) = out
        if is_enabled_vector or is_checked_vector:
            return out
        providers = getattr(self, 'vector_glyph_providers', [])  # FakeGUIMethods
        if get_vector_glyph_provider(providers, obj, i, resname) is None:
            return out
        return (is_enabled_fringe, is_checked_fringe,
                is_enabled_disp, is_checked_disp,
                True, False)

    def _show_provider_vector_glyphs(self, obj, i: int, resname,
                                     scale: float = 1.0,
                                     phase: Optional[float] = None) -> bool:
        """
        Draws the vector glyphs of a ``vector_glyph_providers`` entry.

        Parameters
        ----------
        obj / i / resname
            the result case
        scale : float; default=1.0
            optional animation scale factor (e.g., normalized scale in
            ``animate_scale``); scales glyph vector lengths by ``|scale|``
            and glyph values by ``scale``
        phase : float or None; default=None
            optional phase angle (degrees) for complex animations; temporarily
            applied via ``obj.set_phase`` while querying the provider

        Returns
        -------
        handled : bool
            True if a provider supports ``(obj, i, resname)``

        Notes
        -----
        The longest glyph is about ``dim_mean`` (the mean element edge
        length).  The glyphs are black: legend-colored glyphs vanish into
        a fringe of the same color, and yellow is lost on the yellow band.
        """
        self._hide_vector_glyphs()
        providers = getattr(self, 'vector_glyph_providers', [])  # FakeGUIMethods
        provider = get_vector_glyph_provider(providers, obj, i, resname)
        if provider is None:
            return False
        prev_phase = None
        set_phase = (
            phase is not None and
            getattr(obj, 'is_complex', False) and
            hasattr(obj, 'set_phase') and
            hasattr(obj, 'get_phase')
        )
        if set_phase:
            prev_phase = obj.get_phase(i, resname)
            obj.set_phase(i, resname, float(phase))
        try:
            glyphs = provider.get_vector_glyphs(obj, i, resname, self.dim_mean)
        finally:
            if set_phase:
                obj.set_phase(i, resname, 0.0 if prev_phase is None else prev_phase)
        if glyphs is None:
            return True
        if scale != 1.0:
            vectors = glyphs.vectors * abs(float(scale))
            values = None if glyphs.values is None else glyphs.values * float(scale)
            glyphs = VectorGlyphs(glyphs.xyz, vectors, values=values, style=glyphs.style)
        actor = build_vector_glyph_actor(glyphs, color=(0., 0., 0.))
        if actor is None:
            return True
        self.rend.AddActor(actor)
        self.vector_glyph_actor = actor
        return True

    def _hide_vector_glyphs(self) -> None:
        """removes the provider vector glyphs (see ``_show_provider_vector_glyphs``)"""
        # getattr: FakeGUIMethods (testing) may not call GuiQtCommon.__init__
        actor = getattr(self, 'vector_glyph_actor', None)
        if actor is not None:
            self.rend.RemoveActor(actor)
            self.vector_glyph_actor = None

    def _hide_face_result(self) -> None:
        """removes the FaceResult faces/arrows (see ``_show_face_result``)"""
        # getattr: FakeGUIMethods (testing) doesn't call GuiQtCommon.__init__
        fringe_actor = getattr(self, 'face_fringe_actor', None)
        if fringe_actor is not None:
            self.rend.RemoveActor(fringe_actor)
            self.face_fringe_actor = None
        vector_actor = getattr(self, 'face_vector_actor', None)
        if vector_actor is not None:
            self.rend.RemoveActor(vector_actor)
            self.face_vector_actor = None

    def numpy_array_to_vtk_array(self,
                                 name: str,
                                 case: np.ndarray,
                                 vector_size: int,
                                 phase: float) -> Optional[vtkTypeFloat32Array]:
        if self._names_storage.has_exact_name(name):
            return None
        #print('name=%r case=%r' % (name, case))
        grid_result = numpy_array_to_vtk_array(self.grid_mapper, case, vector_size, phase,
                                               is_discrete=self.settings.is_discrete_colors)
        return grid_result

    def update_grid_by_icase_scale_phase(self,
                                         icase: int,
                                         scale: float,
                                         phase: float=0.0) -> None:
        """
        Updates to the deflection state defined by the cases

        Parameters
        ----------
        icase : int
            result number in self.result_cases
        scale : float
            deflection scale factor; true scale
        phase : float; default=0.0
            phase angle (degrees); unused for real results

        Returns
        -------
        xyz : (nnodes, 3) float ndarray
            the nominal state
        deflected_xyz : (nnodes, 3) float ndarray
            the deflected state

        """
        #print('update_grid_by_icase_scale_phase')
        (obj, (i, res_name)) = self.result_cases[icase]
        xyz_nominal, vector_data = obj.get_vector_result_by_scale_phase(
            i, res_name, scale, phase)

        #grid_result1 = self.numpy_array_to_vtk_array(name, case, 1,
            #min_value, max_value, norm_value)
        #point_data.AddArray(grid_result1)

        self._is_displaced = True
        self._xyz_nominal = xyz_nominal
        self._update_grid(vector_data)

    def update_forces_by_icase_scale_phase(self, icase: int,
                                           arrow_scale: float,
                                           phase: float=0.0) -> None:
        """
        Updates to the force state defined by the cases

        Parameters
        ----------
        icase : int
            result number in self.result_cases
        arrow_scale : float
            force scale factor; ??? scale
        phase : float; default=0.0
            phase angle (degrees); unused for real results

        """
        #print('update_grid_by_icase_scale_phase')
        (obj, (i, res_name)) = self.result_cases[icase]
        unused_xyz_nominal, vector_data = obj.get_vector_result_by_scale_phase(
            i, res_name, arrow_scale, phase)

        #grid_result1 = self.numpy_array_to_vtk_array(name, case, 1)
        #point_data.AddArray(grid_result1)

        self._is_forces = True
        ## TODO: support elemental forces
        self._update_forces(vector_data, set_scalars=False, scale=arrow_scale)
        #self._update_elemental_vectors(forces_array, set_scalars=True, scale=None)

    def final_grid_update(self, icase: int, name_fringe: tuple[int, int, str, str, float],
                          grid_result: vtkTypeFloat32Array,
                          name_vector: tuple[int, int, str, str, float],
                          grid_result_vector: Optional[vtkTypeFloat32Array],
                          key: int, subtitle: str, label: str,
                          min_value: float, max_value: float,
                          show_msg: bool):
        assert isinstance(key, integer_types), key
        (obj, (i, res_name)) = self.result_cases[key]
        subcase_id = obj.subcase_id
        legend_title = obj.get_legend_title(i, res_name)
        vector_size = obj.get_vector_size(i, res_name)
        location = obj.get_location(i, res_name)
        out = obj.get_nlabels_labelsize_ncolors_colormap(i, res_name)
        nlabels, unused_labelsize, unused_ncolors, unused_colormap = out

        #if vector_size == 3:
            #print('name_fringe, grid_result, vector_size=3', name_fringe, grid_result)
        self._final_grid_update(icase, name_fringe, grid_result, None, None, None,
                                1, subcase_id, legend_title, location, subtitle, label,
                                revert_displaced=True, show_msg=show_msg)
        self.update_contour_filter(nlabels, location, min_value, max_value)

        if vector_size == 3:
            self._final_grid_update(icase, name_vector, grid_result_vector, obj, i, res_name,
                                    vector_size, subcase_id, legend_title, location, subtitle, label,
                                    revert_displaced=False, show_msg=show_msg)
            #xyz_nominal, vector_data = obj.get_vector_result(i, res_name method)
            #self._update_grid(vector_data)

    def _final_grid_update(self, icase: int,
                           name: tuple[int, int, str, str, float],
                           vtk_array: Optional[vtkTypeFloat32Array],
                           obj, i: int, res_name: str,
                           vector_size: int,
                           subcase_id: int,
                           legend_title: str,
                           location: str,
                           subtitle: str,
                           label: str,
                           revert_displaced: bool=True,
                           show_msg: bool=True):
        if name is None: # pragma: no cover
            return
        if vtk_array is None:
            raise TypeError(vtk_array)

        assert icase >= 0
        assert location in {'node', 'centroid'}, location
        # the result type being currently shown
        # for a Nastran NodeID/displacement, this is 'node'
        # for a Nastran ElementID/PropertyID, this is 'element'
        self.result_location = location
        #  apply the vtk_result to the node/centroid
        grid: vtkUnstructuredGrid = self.grid
        cell_data: vtkCellData = grid.GetCellData()
        point_data: vtkPointData = grid.GetPointData()
        name_str = self._names_storage.get_name_string(name)
        if not self._names_storage.has_exact_name(name):
            vtk_array.SetName(name_str)
            if self._names_storage.has_close_name(name):
                self._names_storage.remove(name)
            self._names_storage.add(name)

            if self._is_displaced and revert_displaced:
                self._is_displaced = False
                self._update_grid(self._xyz_nominal)

            if self._is_forces:
                self.arrow_actor.SetVisibility(False)

            if location == 'centroid':
                if self._names_storage.has_close_name(name):
                    cell_data.RemoveArray(name_str)
                    self._names_storage.remove(name)

                cell_data.AddArray(vtk_array)
                if show_msg:
                    self.log_info(
                        f'centroidal plotting vector={vector_size} - subcase_id={subcase_id} '
                        f'legend_title={legend_title!r} subtitle={subtitle} label={label!r}')
            elif location == 'node':
                if self._names_storage.has_close_name(name):
                    point_data.RemoveArray(name_str)
                    self._names_storage.remove(name)

                if vector_size == 1:
                    if show_msg:
                        self.log_info(
                            f'node plotting vector={vector_size} - subcase_id={subcase_id} '
                            f'legend_title={legend_title!r} subtitle={subtitle!r} label={label!r}"')
                    point_data.AddArray(vtk_array)
                elif vector_size == 3:
                    #print('vector_size3; get, update')
                    unused_method = obj.get_methods(i, res_name)[0]
                    xyz_nominal, vector_data = obj.get_vector_result(i, res_name)
                    if obj.deflects(i, res_name):
                        #grid_result1 = self.numpy_array_to_vtk_array(
                            #name, case, 1, min_value, max_value, norm_value)
                        #point_data.AddArray(grid_result1)

                        self._is_displaced = True
                        self._is_forces = False
                        self._xyz_nominal = xyz_nominal
                        self._update_grid(vector_data)
                        self.icase_disp = icase
                    else:
                        self._is_displaced = False
                        self._is_forces = True
                        scale = obj.get_scale(i, res_name)
                        xyz_nominal, vector_data = obj.get_vector_result(i, res_name)

                        self._update_forces(vector_data, scale)
                        self.icase_vector = icase

                    if show_msg:
                        self.log_info('node plotting vector=%s - subcase_id=%s '
                                      'legend_title=%s subtitle=%s label=%s'
                                      % (vector_size, subcase_id, legend_title, subtitle, label))
                    #point_data.AddVector(grid_result) # old
                    #point_data.AddArray(grid_result)
                else:  # pragma: no cover
                    raise RuntimeError(vector_size)
            else:  # pragma: no cover
                raise RuntimeError(location)
        # clear previous results
        if location == 'centroid':
            self.icase_fringe = icase
            cell_data.SetActiveScalars(name_str)
            point_data.SetActiveScalars(None)
            if vector_size == 1:
                #point_data.SetActiveVectors(None)   # I don't think I need this
                pass
            else:  # pragma: no cover
                raise RuntimeError(vector_size)
        elif location == 'node':
            cell_data.SetActiveScalars(None)

            #point_data: vtkPointData = grid.GetPointData()
            if vector_size == 1:
                self.icase_fringe = icase
                point_data.SetActiveScalars(name_str)  # TODO: None???
            elif vector_size == 3:
                pass
                #point_data.SetActiveVectors(name_str)
            else:  # pragma: no cover
                raise RuntimeError(vector_size)
            #print('name_str=%r' % name_str)
        else:  # pragma: no cover
            raise RuntimeError(location)

        # a translucent NaN color makes the whole model translucent, so only
        # use it when this fringe has a NaN (see ScalarBar.model_lookup_table)
        active_scalars = point_data.GetScalars()
        if active_scalars is None:
            active_scalars = cell_data.GetScalars()
        self.scalar_bar.apply_to_mapper(self.grid_mapper, active_scalars)

        grid.Modified()
        self.grid_selected.Modified()
        #self.contour_filter.Modified()

        self.vtk_interactor.Render()

        self.hide_labels(show_msg=False)
        self.show_labels(case_keys=[self.icase], show_msg=False)

    def _update_forces(self, forces_array: np.ndarray,
                       set_scalars: bool=True, scale=None) -> None:
        """changes the glyphs"""
        grid: vtkUnstructuredGrid = self.grid
        if scale is not None:
            self.glyphs.SetScaleFactor(self.glyph_scale_factor * scale)
        new_forces, mag = normalize_forces(forces_array)

        vtk_vectors = numpy_to_vtk(new_forces, deep=1)
        point_data: vtkPointData = grid.GetPointData()
        point_data.SetVectors(vtk_vectors)
        if set_scalars:
            cell_data: vtkCellData = grid.GetCellData()
            vtk_mag = numpy_to_vtk(mag, deep=1)
            point_data.SetScalars(vtk_mag)
            cell_data.SetScalars(None)
        self.arrow_actor.SetVisibility(True)
        grid.Modified()
        self.grid_selected.Modified()

    def _update_elemental_vectors(self, forces_array: np.ndarray,
                                  set_scalars: bool=True,
                                  scale=None) -> None:
        """changes the glyphs"""
        grid: vtkUnstructuredGrid = self.grid
        if scale is not None:
            # TODO: glyhs_centroid?
            self.glyphs_centroid.SetScaleFactor(self.glyph_scale_factor * scale)
        new_forces, mag = normalize_forces(forces_array)

        vtk_vectors = numpy_to_vtk(new_forces, deep=1)

        #print('_update_elemental_vectors; shape=%s' % (str(new_forces.shape)))
        point_data: vtkPointData = grid.GetPointData()
        cell_data: vtkCellData = grid.GetCellData()

        point_data.SetVectors(None)
        cell_data.SetVectors(vtk_vectors)
        if set_scalars:
            vtk_mag = numpy_to_vtk(mag, deep=1)
            point_data.SetScalars(None)
            cell_data.SetScalars(vtk_mag)
        self.arrow_actor_centroid.SetVisibility(True)
        grid.Modified()
        self.grid_selected.Modified()

    def _update_grid(self, nodes: np.ndarray) -> None:
        """deflects the geometry"""
        grid = self.grid
        points = grid.GetPoints()
        #inan = np.where(nodes.ravel() == np.nan)[0]
        #if len(inan) > 0:
            #raise RuntimeError('nan in nodes...')
        numpy_to_vtk_points(nodes, points=points, dtype='<f', deep=1)
        grid.Modified()
        active_split = getattr(self, '_active_split_mesh', None)
        if active_split is not None:
            from pyNastran.gui.utils.vtk.split_mesh import update_split_mesh_points
            update_split_mesh_points(active_split, nodes)
        self.grid_selected.Modified()
        self._update_follower_grids(nodes)
        self._update_follower_grids_complex(nodes)

    def _get_or_build_split_mesh(self, obj, averaging_domain: str):
        """Gets or builds a cached SplitMesh for (self.grid, averaging_domain)."""
        from pyNastran.gui.utils.vtk.split_mesh import split_ugrid_by_domain
        if not hasattr(self, '_split_meshes'):
            self._split_meshes = {}
        grid_id = id(self.grid)
        # drop stale entries if a new model/grid was loaded
        stale = [k for k in self._split_meshes if k[0] != grid_id]
        for k in stale:
            self._split_meshes.pop(k, None)

        cache_key = (grid_id, averaging_domain)
        if cache_key in self._split_meshes:
            return self._split_meshes[cache_key]

        if averaging_domain == 'None':
            cell_domain = np.asarray(self.element_ids, dtype='int64')
        else:
            geometry = getattr(obj, 'geometry', None)
            if geometry is None:
                raise RuntimeError(
                    f'ResultGeometry is required to split mesh for averaging_domain={averaging_domain!r}')
            cell_domain = geometry.get_element_domain_id(self.element_ids, averaging_domain)

        split_mesh = split_ugrid_by_domain(
            self.grid, cell_domain, domain_name=averaging_domain)
        self._split_meshes[cache_key] = split_mesh
        return split_mesh

    def _set_display_grid(self, display_grid: vtkUnstructuredGrid) -> None:
        """Routes display_grid (self.grid or a SplitMesh.ugrid) to grid_mapper."""
        mask_ids = getattr(self, '_mask_ids', None)
        is_all = mask_ids is None or len(np.unique(mask_ids)) == self.nelements
        if is_all:
            self.grid_selected = display_grid
            self.grid_mapper.SetInputData(display_grid)
        else:
            self.extract_selection.SetInputData(0, display_grid)
            self.extract_selection.Update()
            self.grid_selected = self.extract_selection.GetOutput()
            self.grid_mapper.SetInputConnection(self.extract_selection.GetOutputPort())
        if hasattr(self, '_connect_edges'):
            self._connect_edges(is_all)
        if hasattr(self, 'clipping_obj'):
            self.clipping_obj.on_mapper_inputs_changed()

    def _apply_split_mesh_fringe(self, icase: int, split_mesh,
                                 name_fringe: tuple[int, int, str, str, float],
                                 vtk_fringe: Optional[vtkTypeFloat32Array],
                                 subcase_id: int, legend_title: str,
                                 subtitle: str, label: str,
                                 show_msg: bool) -> None:
        """Applies a discontinuous nodal fringe to split_mesh and routes it to grid_mapper."""
        self.result_location = 'node'
        self.icase_fringe = icase
        self._active_split_mesh = split_mesh
        ugrid = split_mesh.ugrid
        cell_data = ugrid.GetCellData()
        point_data = ugrid.GetPointData()

        name_str = self._names_storage.get_name_string(name_fringe)
        if vtk_fringe is not None:
            vtk_fringe.SetName(name_str)
            if point_data.GetArray(name_str) is not None:
                point_data.RemoveArray(name_str)
            point_data.AddArray(vtk_fringe)
            if not self._names_storage.has_exact_name(name_fringe):
                if self._names_storage.has_close_name(name_fringe):
                    self._names_storage.remove(name_fringe)
                self._names_storage.add(name_fringe)
            if show_msg:
                self.log_info(
                    f'split-node plotting ({split_mesh.domain_name}) - '
                    f'subcase_id={subcase_id} legend_title={legend_title!r} '
                    f'subtitle={subtitle!r} label={label!r}')

        if self._is_displaced:
            self._is_displaced = False
            self._update_grid(self._xyz_nominal)
        if self._is_forces:
            self.arrow_actor.SetVisibility(False)

        cell_data.SetActiveScalars(None)
        point_data.SetActiveScalars(name_str)
        active_scalars = point_data.GetScalars()
        self.scalar_bar.apply_to_mapper(self.grid_mapper, active_scalars)
        self._set_display_grid(ugrid)
        ugrid.Modified()
        self.grid_selected.Modified()
        self.vtk_interactor.Render()
        self.hide_labels(show_msg=False)
        self.show_labels(case_keys=[self.icase], show_msg=False)

    def _update_follower_grids(self, nodes: np.ndarray) -> None:
        """updates grids that use the same ids as the parent model"""
        for name, nids in self.follower_nodes.items():
            if name not in self.alt_grids:
                continue
            grid: vtkUnstructuredGrid = self.alt_grids[name]
            points: vtkPoints = grid.GetPoints()
            for j, nid in enumerate(nids):
                i = self.nid_map[nid]
                points.SetPoint(j, *nodes[i, :])
            grid.Modified()

    def _update_follower_grids_complex(self, nodes: np.ndarray) -> None:
        """updates grids that use a complicated update method"""
        for name, follower_function in self.follower_functions.items():
            if name not in self.alt_grids:
                continue
            grid: vtkUnstructuredGrid = self.alt_grids[name]
            points: vtkPoints = grid.GetPoints()
            follower_function(self.nid_map, grid, points, nodes)
            grid.Modified()

    def _get_icase(self, result_name) -> int:
        if not self.result_cases:
            raise IndexError('result_name=%r not in self.result_cases' % result_name)

        #print('result_cases.keys() =', self.result_cases.keys())
        i = 0
        icase = None
        for icase in sorted(self.result_cases.keys()):
            #cases = self.result_cases[icase]
            if result_name == icase[1]:
                unused_found_case = True
                icase = i
                break
            i += 1
        return icase

    def increment_cycle(self, icase: Optional[int]=None) -> bool:
        #print('1-icase=%r self.icase=%s ncases=%r' % (icase, self.icase, self.ncases))
        #print(type(icase))
        if isinstance(icase, integer_types):
            self.icase = icase
            if self.icase >= self.ncases:
                self.icase = 0
        else:
            self.icase += 1
            if self.icase == self.ncases:
                self.icase = 0
        #print('2-icase=%r self.icase=%s ncases=%r' % (icase, self.icase, self.ncases))

        if self.ncases > 0:
            #key = self.case_keys[self.icase]
            #try:
                #key = self.case_keys[self.icase]
            #except IndexError:
                #found_cases = False
                #return found_cases
            #except TypeError:
                #msg = 'type(case_keys)=%s\n' % type(self.case_keys)
                #msg += 'icase=%r\n' % str(self.icase)
                #msg += 'case_keys=%r' % str(self.case_keys)
                #print(msg)
                #raise TypeError(msg)
            msg = 'icase=%r\n' % str(self.icase)
            msg += 'case_keys=%r' % str(self.case_keys)
            #print(msg)
            found_cases = True
        else:
            # key = self.case_keys[self.icase]
            # location = self.get_case_location(key)
            self.log_error('No results found.')
            self.scalar_bar_actor.SetVisibility(False)
            found_cases = False
        #print("next icase=%s key=%s" % (self.icase, key))
        return found_cases

    def get_result_name(self, icase: int) -> str:
        assert isinstance(icase, integer_types), icase
        (unused_obj, (unused_i, res_name)) = self.result_cases[icase]
        return res_name

    def get_case_location(self, icase: int) -> str:
        assert isinstance(icase, integer_types), icase
        (obj, (i, res_name)) = self.result_cases[icase]
        return obj.get_location(i, res_name)

    #---------------------------------------------------------------------------
    def hide_labels(self, case_keys: Optional[list[int]]=None,
                    show_msg: bool=True) -> None:
        if case_keys is None:
            names = 'None)  # None -> all'
            case_keys = sorted(self.label_actors.keys())
        else:
            mid = '%s,' * len(case_keys)
            names = '[' + mid[:-1] + '])'

        count = 0
        for icase in case_keys:
            actors = self.label_actors[icase]
            for actor in actors:
                actor.VisibilityOff()
                #prop = actor.GetProperty()
                count += 1
        if count and show_msg:
            self.log_command('self.hide_labels(%s)' % names)

    def show_labels(self, case_keys: Optional[list[int]]=None,
                    show_msg: bool=True) -> None:
        if case_keys is None:
            names = 'None)  # None -> all'
            # -1 is the (unused) no-result slot
            case_keys = sorted(icase for icase in self.label_actors if icase >= 0)
        else:
            mid = '%s,' * len(case_keys)
            names = mid[:-1] % case_keys + ')'

        count = 0
        for icase in case_keys:
            assert icase >= 0, case_keys
            try:
                actors = self.label_actors[icase]
            except KeyError:
                keys = list(self.label_actors.keys())
                msg = 'Cant find label_actors for icase=%r; keys=%s' % (
                    icase, keys)
                self.log.error(msg)
                continue
            for actor in actors:
                actor.VisibilityOn()
                count += 1
        if count and show_msg:
            # yes the ) is intentionally left off because it's already been added
            self.log_command('self.show_labels(%s)' % names)

    def remove_alt_grid(self, name: str,
                        remove_geometry_property: bool=False) -> None:
        if name in self.alt_grids:
            del self.alt_grids[name]
        if remove_geometry_property and name in self.geometry_properties:
            slot = self.geometry_properties[name].label_actors
            for sloti in slot:
                self.rend.RemoveActor(sloti)
            del self.geometry_properties[name]

    def reset_label_actors(self, name: str) -> list[vtkActor]:
        slot = self.geometry_properties[name].label_actors
        for sloti in slot:
            self.rend.RemoveActor(sloti)
        return slot

    def create_alternate_vtk_grid(self, name: str,
                                  color: ColorInt=None,
                                  line_width: int=5,
                                  opacity: float=1.0,
                                  point_size: int=1,
                                  bar_scale: float=0.0,
                                  representation: Optional[str]=None,
                                  display: Optional[str]=None,
                                  is_visible: bool=True,
                                  follower_nodes=None,
                                  follower_function: Optional[Callable]=None,
                                  is_pickable: bool=False,
                                  ugrid: vtkUnstructuredGrid=None,
                                  visible_in_geometry_properties: bool=True,
                                  point_value: str='',
                                  merge_name: str='',
                                  has_shell_thickness: bool=False,
                                  ) -> None:
        """
        Creates an AltGeometry object

        Parameters
        ----------
        line_width : int
            the width of the line for 'surface' and 'main'
        color : ColorInt
            the RGB colors as ints
        opacity : float
            0.0 -> solid
            1.0 -> transparent
        point_size : int
            the point size for 'point'
        bar_scale : float
            the scale for the CBAR / CBEAM elements
        representation : str
            main - change with main mesh
            wire - always wireframe
            point - always points
            surface - always surface
            bar - can use bar scale
        is_visible : bool; default=True
            is this actor currently visible
        is_pickable : bool; default=False
            can you pick a node/cell on this actor
        follower_nodes : list[int]
            the nodes that are brought along with a deflection
        follower_function : function
            a custom follower_node update function
        ugrid : vtkUnstructuredGrid(); default=None
            the grid object; one will be created that you can fill
            if None is passed in
        visible_in_geometry_properties : bool; default=True
            True: show up in ``Edit Geometry Properties`` menu
            False: don't show up
        point_value : str; default=''
            the name of the per-point ``VALUE_ARRAY`` the points can be
            scaled by (e.g., 'mass'); '' -> not scalable
            (see ``pyNastran.gui.utils.vtk.point_scaling``)
        merge_name : str; default=''
            actors sharing a ``merge_name`` are one row in the
            ``Edit Geometry Properties`` menu

        """
        if ugrid is None:
            ugrid = vtkUnstructuredGrid()
        self.alt_grids[name] = ugrid

        if name not in self.geometry_properties:
            self.geometry_properties[name] = AltGeometry(
                self, name, color=color,
                line_width=line_width, opacity=opacity,
                point_size=point_size, bar_scale=bar_scale,
                representation=representation, display=display,
                is_visible=is_visible, is_pickable=is_pickable,
                visible_in_geometry_properties=visible_in_geometry_properties,
                point_value=point_value, merge_name=merge_name,
                has_shell_thickness=has_shell_thickness,
            )
        if follower_nodes is not None:
            self.follower_nodes[name] = follower_nodes
        if follower_function is not None:
            self.follower_functions[name] = follower_function

    def set_alt_grid_cell_scalars(self, name: str, values: np.ndarray,
                                  min_value: Optional[float]=None,
                                  max_value: Optional[float]=None,
                                  colormap: Optional[str]=None,
                                  ncolors: int=11,
                                  show_legend: bool=False,
                                  legend_title: Optional[str]=None,
                                  legend_format: str='%.3g',
                                  nlabels: int=5,
                                  legend_position: tuple[float, float]=(0.02, 0.15),
                                  ) -> vtkLookupTable:
        """
        Colors an alternate geometry by a value per cell (e.g., cavities,
        arrows or panels of another tool) instead of a single color.

        Parameters
        ----------
        name : str
            the alt grid (``create_alternate_vtk_grid`` + ``add_alt_geometry``)
        values : (ncells, ) float ndarray
            one value per cell of ``gui.alt_grids[name]``; NaN takes the
            settings' NaN color / opacity
        min_value / max_value : float; default=None -> nanmin / nanmax
            the color range
        colormap : str; default=None -> settings.colormap
            a pyNastran colormap name
        ncolors : int; default=11
            colormap points
        show_legend : bool; default=False
            when True (or when ``legend_title`` is given), attaches a secondary
            vertical ``vtkScalarBarActor`` for this alt grid on the left side
        legend_title : str; default=None
            title for the secondary scalar bar (implies ``show_legend=True``
            when non-empty)
        legend_format : str; default='%.3g'
            printf format for the secondary scalar bar labels
        nlabels : int; default=5
            number of labels on the secondary scalar bar
        legend_position : (x, y) float; default=(0.02, 0.15)
            normalized viewport position of the secondary scalar bar

        Returns
        -------
        lookup_table : vtkLookupTable
            the colors (e.g., for your own legend)

        Notes
        -----
        ``clear_alt_grid_cell_scalars`` goes back to the single color and
        removes any secondary legend attached to ``name``.
        """
        grid = self.alt_grids[name]
        actor = self.geometry_actors[name]
        values = np.asarray(values)
        if not np.issubdtype(values.dtype, np.floating):
            values = values.astype(np.float32)
        ncells = grid.GetNumberOfCells()
        if values.shape != (ncells,):
            raise ValueError(f'values.shape={values.shape}; expected ({ncells},) for the '
                             f'cells of {name!r}')
        finite = values[np.isfinite(values)]
        if min_value is None:
            min_value = float(finite.min()) if finite.size else 0.0
        if max_value is None:
            max_value = float(finite.max()) if finite.size else 1.0
        if max_value <= min_value:
            max_value = min_value + 1.0
        colormap = self.settings.colormap if colormap is None else colormap

        array = numpy_to_vtk(values, deep=1)
        array.SetName('alt_grid_scalars')
        grid.GetCellData().SetScalars(array)
        grid.Modified()
        if name in self.shell_thickness_grids:
            grid_3d = self.shell_thickness_grids[name]
            grid_3d.GetCellData().SetScalars(array)
            grid_3d.Modified()

        color_function = fill_color_function(
            vtkColorTransferFunction(), min_value, max_value, ncolors, colormap=colormap)
        lookup_table = self.alt_grid_lookup_tables.get(name)
        if lookup_table is None:
            lookup_table = vtkLookupTable()
            self.alt_grid_lookup_tables[name] = lookup_table
        color_function_to_lookup_table(
            color_function, min_value, max_value, lookup_table,
            nan_color=self.settings.nan_color, nan_opacity=self.settings.nan_opacity)

        mapper = actor.GetMapper()
        mapper.SetLookupTable(lookup_table)
        mapper.SetScalarModeToUseCellData()
        mapper.SetScalarRange(min_value, max_value)
        mapper.ScalarVisibilityOn()

        if show_legend or legend_title:
            self.set_actor_legend(
                name, lookup_table, title=legend_title or name,
                data_format=legend_format, nlabels=nlabels,
                position=legend_position)
        return lookup_table

    def set_actor_legend(self, name: str, lookup_table: Any,
                         title: str='',
                         data_format: str='%.3g',
                         nlabels: int=5,
                         position: tuple[float, float]=(0.02, 0.15),
                         width: float=0.08,
                         height: float=0.6,
                         horizontal: bool=False) -> vtkScalarBarActor:
        """Creates or updates a secondary ``vtkScalarBarActor`` for actor ``name``."""
        legends = getattr(self, '_actor_legends', None)
        if legends is None:
            legends = {}
            self._actor_legends = legends
        legend = legends.get(name)
        if legend is None:
            from vtkmodules.vtkRenderingAnnotation import vtkScalarBarActor
            legend = vtkScalarBarActor()
            self.rend.AddActor(legend)
            legends[name] = legend
        legend.SetLookupTable(lookup_table)
        legend.SetTitle(str(title))
        if horizontal:
            legend.SetOrientationToHorizontal()
        else:
            legend.SetOrientationToVertical()
        legend.SetNumberOfLabels(int(nlabels))
        legend.SetLabelFormat(str(data_format))
        legend.SetPosition(float(position[0]), float(position[1]))
        legend.SetWidth(float(width))
        legend.SetHeight(float(height))
        color = tuple(self.settings.corner_text_color)
        for text_prop in (legend.GetTitleTextProperty(), legend.GetLabelTextProperty()):
            text_prop.SetColor(*color)
            text_prop.ItalicOff()
            text_prop.ShadowOff()
        legend.VisibilityOn()
        legend.Modified()
        return legend

    def clear_actor_legend(self, name: Optional[str]=None) -> None:
        """Removes the secondary scalar bar for ``name`` (or all if ``name is None``)."""
        legends = getattr(self, '_actor_legends', None)
        if not legends:
            return
        names = list(legends) if name is None else [name]
        for key in names:
            legend = legends.pop(key, None)
            if legend is not None:
                self.rend.RemoveActor(legend)

    def clear_alt_grid_cell_scalars(self, name: str) -> None:
        """goes back to the single color of an alt grid"""
        actor = self.geometry_actors[name]
        actor.GetMapper().ScalarVisibilityOff()
        self.alt_grid_lookup_tables.pop(name, None)
        self.clear_actor_legend(name)

    def update_fringe_scalars(self, values: np.ndarray,
                              location: Optional[str]=None,
                              min_value: Optional[float]=None,
                              max_value: Optional[float]=None,
                              render: bool=True) -> None:
        """
        Fast in-place update of the main grid's fringe scalars without
        rebuilding VTK pipelines or resetting the camera.  Intended for
        interactive band / phase / time / velocity sliders.
        """
        arr = np.asarray(values, dtype='float64')
        if location is None:
            if len(arr) == self.grid.GetNumberOfCells():
                location = 'centroid'
            elif len(arr) == self.grid.GetNumberOfPoints():
                location = 'node'
            else:
                raise ValueError(
                    f'len(values)={len(arr)} matches neither ncells='
                    f'{self.grid.GetNumberOfCells()} nor npoints={self.grid.GetNumberOfPoints()}')
        vtk_arr = numpy_to_vtk(arr, deep=1)
        vtk_arr.SetName('fast_fringe')
        if location == 'centroid':
            self.grid.GetCellData().SetScalars(vtk_arr)
            self.grid_mapper.SetScalarModeToUseCellData()
        elif location == 'node':
            self.grid.GetPointData().SetScalars(vtk_arr)
            self.grid_mapper.SetScalarModeToUsePointData()
        else:
            raise ValueError(f"location={location!r}; use 'node' or 'centroid'")
        self.grid.Modified()
        if min_value is not None and max_value is not None:
            self.grid_mapper.SetScalarRange(float(min_value), float(max_value))
        self.grid_mapper.ScalarVisibilityOn()
        self.grid_mapper.Modified()
        if render and hasattr(self, 'vtk_interactor') and self.vtk_interactor is not None:
            self.vtk_interactor.Render()

    def register_shell_thickness(self, name: str,
                                 thickness: Optional[np.ndarray]=None,
                                 offset: Optional[np.ndarray]=None,
                                 normals: Optional[np.ndarray]=None,
                                 cell_indices: Optional[np.ndarray]=None,
                                 provider: Optional[Callable]=None):
        """Register shell thickness and optional normal offset for an actor."""
        from pyNastran.gui.utils.vtk.shell_thickness import register_shell_thickness
        return register_shell_thickness(
            self, name, thickness=thickness, offset=offset, normals=normals,
            cell_indices=cell_indices, provider=provider)

    def set_shell_thickness(self, name: str,
                            show: bool=True,
                            scale: Optional[float]=None,
                            use_offset: bool=True,
                            render: bool=True):
        """Toggle 3D shell extrusion on or off for a registered actor."""
        from pyNastran.gui.utils.vtk.shell_thickness import set_shell_thickness
        return set_shell_thickness(
            self, name, show=show, scale=scale,
            use_offset=use_offset, render=render)

    def duplicate_alternate_vtk_grid(self, name: str, name_duplicate_from: str,
                                     color: Optional[ColorInt]=None,
                                     line_width: int=5,
                                     opacity: float=1.0,
                                     point_size: int=1,
                                     bar_scale: float=0.0,
                                     is_visible: bool=True,
                                     follower_nodes=None,
                                     is_pickable: bool=False) -> None:
        """
        Copies the VTK actor

        Parameters
        ----------
        line_width : int
            the width of the line for 'surface' and 'main'
        color : ColorInt
            the RGB colors as ints
        opacity : float
            0.0 -> solid
            1.0 -> transparent
        point_size : int
            the point size for 'point'
        bar_scale : float
            the scale for the CBAR / CBEAM elements
        is_visible : bool; default=True
            is this actor currently visible
        is_pickable : bool; default=False
            can you pick a node/cell on this actor
        follower_nodes : list[int]
            the nodes that are brought along with a deflection

        """
        copied_grid = vtkUnstructuredGrid()
        if name_duplicate_from == 'main':
            grid_copy_from = self.grid
            representation = 'toggle'
        else:
            grid_copy_from = self.alt_grids[name_duplicate_from]
            props = self.geometry_properties[name_duplicate_from]
            representation = props.representation
        copied_grid.DeepCopy(grid_copy_from)
        self.alt_grids[name] = copied_grid

        #representation : str
            #main - change with main mesh
            #wire - always wireframe
            #point - always points
            #surface - always surface
            #bar - can use bar scale
        self.geometry_properties[name] = AltGeometry(
            self, name, color=color, line_width=line_width,
            opacity=opacity, point_size=point_size,
            bar_scale=bar_scale, representation=representation,
            is_visible=is_visible, is_pickable=is_pickable)

        if follower_nodes is not None:
            self.follower_nodes[name] = follower_nodes

    def _create_point_actor_from_points(self, points: np.ndarray,
                                        point_size: int=8,
                                        actor_name: str='plane_points'):  # pragma: no cover
        """
        This is used by the shear/moment/torque tool.

            p1------p2

        """
        points = np.asarray(points)

        if actor_name in self.alt_grids:
            point_actor = self.point_actor
            #alt_grid =
            #plane_source = vtkPlaneSource()
            #self.rend.AddActor(point_actor)
            #self.point_actor = point_actor
        else:
            alt_grid = vtkUnstructuredGrid()
            self.alt_grids[actor_name] = alt_grid

            mapper = vtkDataSetMapper()
            mapper.SetInputData(alt_grid)
            point_actor = vtkActor()
            point_actor.SetMapper(mapper)

            #plane_source = self.plane_source
            #point_actor = self.point_actor
            self.point_actor = point_actor
            self.rend.AddActor(point_actor)

        ## TODO: not done...
        #nodes, elements = points_elements_from_quad_points(n1, n2, n3, n4, x, y)
        #color = RED
        #self.set_quad_grid(actor_name, nodes, elements, color,
                           #line_width=1, opacity=1., add=False)
        return point_actor

    def _make_contour_filter(self):  # pragma: no cover
        """trying to make model lines...doesn't work"""
        if not self.make_contour_filter:
            return
        self.contour_filter = vtkContourFilter()

        #if 0:
            # doesn't work...in progress
            #geometry_filter = vtkGeometryFilter()
            #geometry_filter.SetInputData(self.grid_selected)
            #geometry_filter.Update()
            #poly_data = geometry_filter.GetOutput()

            #self.contour_filter.SetInputData(poly_data)
        #elif 0:  # pragma: no cover
            # doesn't work
            #self.contour_filter.SetInputData(self.grid_selected)
        if 1:
            # https://blog.kitware.com/cell-set-as-unstructured-grid/
            self.contour_filter.SetInputData(self.grid)
        else:
            raise RuntimeError('invalid contour_filter option')
        #self.contour_filter.GenerateValues(1, 10, 10)
        #self.contour_filter.SetComputeScalars(1)
        #contour_filter.SetInputConnection(self.grid_selected.GetOutputPort())
        #self.contour_filter.SetInputData(None)
        self.contour_filter.ComputeScalarsOff()
        self.contour_filter.ComputeNormalsOff()


        # Connect the segments of the conours into polylines
        contour_stripper = vtkStripper()
        contour_stripper.SetInputConnection(self.contour_filter.GetOutputPort())
        contour_stripper.Update()

        number_of_contour_lines = contour_stripper.GetOutput().GetNumberOfLines()
        print('There are %s contours lines.' % number_of_contour_lines)

        include_labels = False
        if include_labels:
            label_points = contour_stripper.GetOutput().GetPoints()
            unused_cells = contour_stripper.GetOutput().GetLines()
            label_scalars = contour_stripper.GetOutput().GetPointData().GetScalars()

            label_poly_data.SetPoints(label_points)
            point_data: vtkPointData = label_poly_data.GetPointData()
            point_data.SetScalars(label_scalars)

            # The labeled data mapper will place labels at the points
            label_mapper = vtkLabeledDataMapper()
            label_mapper.SetFieldDataName('Isovalues')
            label_mapper.SetInputData(label_poly_data)

            label_mapper.SetLabelModeToLabelScalars()
            label_mapper.SetLabelFormat("%6.2f")

            label_mapper.SetLabelModeToLabelScalars()
            label_mapper.SetLabelFormat("%6.2f")

            isolabels_actor = vtkActor2D()
            isolabels_actor.SetMapper(label_mapper)

        contour_mapper = vtkPolyDataMapper()
        contour_mapper.SetInputConnection(contour_stripper.GetOutputPort())
        contour_mapper.ScalarVisibilityOff()

        isolines_actor = vtkActor()
        isolines_actor.SetMapper(contour_mapper)
        isolines_actor.GetProperty().SetColor(0., 0., 0.)

        # Add the actors to the scene
        self.rend.AddActor(isolines_actor)
        if include_labels:
            self.rend.AddActor(isolabels_actor)

        self.contour_mapper = contour_mapper
        self.contour_stripper = contour_stripper
        self.contour_lines_actor = isolines_actor
        self.contour_lines_actor.VisibilityOff()

    def update_contour_filter(self, nlabels: int, location: str,
                              min_value=None, max_value=None) -> None:
        """update the contour lines"""
        if not self.make_contour_filter: # pragma: no cover
            return
        if nlabels is None:
            nlabels = 11

        if location == 'centroid': # node/centroid
            self.contour_lines_actor.VisibilityOff()
            #self.contour_mapper.SetScalarModeToUseCellData()
            #cell_data: vtkCellData = self.grid.GetCellData()
            #res_data = cell_data.GetScalars()
            return
        elif location == 'node':
            point_data: vtkPointData = self.grid.GetPointData()
            #self.contour_mapper.SetScalarModeToUsePointData()
            res_data = point_data.GetScalars()
        else:  # pragma: no cover
            raise RuntimeError('location=%r' % location)

        self.contour_lines_actor.VisibilityOn()
        number_of_cuts = nlabels - 1
        if min_value is None or max_value is None:
            data_range = res_data.GetRange()
            if min_value is None:
                min_value = data_range[0]
            if max_value is None:
                max_value = data_range[1]

        self.contour_filter.GenerateValues(
            number_of_cuts,
            0.99 * min_value,
            0.99 * max_value)

        self.contour_filter.Modified()
        #self.contour_stripper.Modified()
        self.contour_mapper.Modified()
        #self.contour_filter.Update()
        #self.contour_stripper.Update()
        #self.contour_mapper.Update()

        number_of_contour_lines = self.contour_stripper.GetOutput().GetNumberOfLines()
        self.log.info(f'There are {number_of_contour_lines} contours lines.')


def _get_normalized_data(case: np.ndarray) -> np.ndarray:
    """helper method for ``_get_fringe_data``"""
#def _get_normalized_data(result_case):
    #(obj, (i, name)) = result_case
    #fringe, case = obj.get_fringe_vector_result(i, name)
    if case is None:
        return None

    if len(case.shape) == 1:
        normi = case
    else:
        assert isinstance(case, np.ndarray), case
        # hypot_norm: no squares, so float32 doesn't underflow
        normi = hypot_norm(case, axis=1)
    return normi

def normalize_forces(forces_array: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """normalizes the forces"""
    mag = hypot_norm(forces_array, axis=1)
    #assert len(forces_array) == len(mag)

    out_dtype = forces_array.dtype if np.issubdtype(forces_array.dtype, np.floating) else np.float32
    mag_max = mag.max()
    if mag_max > 0.:
        new_forces = np.asarray(forces_array / mag_max, dtype=out_dtype)
    else:
        new_forces = np.array(forces_array, dtype=out_dtype, copy=True)
    mag = np.asarray(mag, dtype=out_dtype)
    #mag /= mag_max

    #inonzero = np.where(mag > 0)[0]
    #print('new_forces_max =', new_forces.max())
    #print('new_forces =', new_forces[inonzero])
    #print('mag =', mag[inonzero])
    return new_forces, mag

def remove_keys_from_dict(adict: dict[str, Any], names: list[str]) -> None:
    for name in names:
        if name in adict:
            del adict[name]


def _apply_fringe_threshold(fringe: np.ndarray,
                            threshold_min: Optional[float],
                            threshold_max: Optional[float]) -> np.ndarray:
    """
    Masks fringe values outside [threshold_min, threshold_max] to NaN.

    Integer arrays are converted to float32 (or float64 for 64-bit ints)
    so NaN can be represented in VTK.
    """
    if threshold_min is None and threshold_max is None:
        return fringe
    if np.issubdtype(fringe.dtype, np.floating):
        out = np.array(fringe, copy=True)
    elif np.issubdtype(fringe.dtype, np.complexfloating):
        out = np.array(fringe.real, copy=True)
    elif fringe.dtype.itemsize >= 8:
        out = fringe.astype(np.float64, copy=True)
    else:
        out = fringe.astype(np.float32, copy=True)
    if threshold_min is not None:
        out[out < threshold_min] = np.nan
    if threshold_max is not None:
        out[out > threshold_max] = np.nan
    return out


def _scale_fringe(fringe: np.ndarray, scale: float) -> np.ndarray:
    """
    Scales a fringe for an Animate Scale frame

    Notes
    -----
    A linear result goes through zero with the scale (e.g., -1 to 1), but a
    result that's never negative (e.g., von Mises, a magnitude) can't change
    sign, so it uses abs(scale).
    """
    if fringe.size > 0 and np.all(np.isnan(fringe)):
        return fringe
    if np.nanmin(fringe) >= 0.:
        scale = abs(scale)
    return fringe * scale
