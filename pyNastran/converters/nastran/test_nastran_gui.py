"""tests the NastranIO class"""
# encoding: utf8
import os
import sys
from pathlib import Path
from copy import deepcopy
import getpass
import tempfile
import types
from collections import defaultdict
from typing import Any
import unittest

import numpy as np
from pyNastran.converters.neu.neu import read_neu

try:
    import matplotlib
    matplotlib.use('Agg')
    IS_MATPLOTLIB = True
except ModuleNotFoundError:  # pyparsing is missing
    IS_MATPLOTLIB = False

import vtkmodules
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkFiltersHybrid import vtkRenderLargeImage
from vtkmodules.vtkRenderingAnnotation import vtkAxesActor
from vtkmodules.vtkInteractionWidgets import vtkOrientationMarkerWidget

from cpylog import SimpleLogger

import pyNastran
from pyNastran.utils import PathLike, set_log_level
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.op2.op2 import OP2, read_op2
from pyNastran.bdf.cards.test.test_zaero import get_zaero_model
from pyNastran.bdf.mesh_utils.test.test_sum_loads import get_pressure_faces_model
from pyNastran.bdf.errors import DuplicateIDsError

from pyNastran.gui import (
    USE_NEW_TERMS_ as USE_NEW_TERMS)

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

USE_OLD_TERMS = not USE_NEW_TERMS
from pyNastran.gui.testing_methods import FakeGUIMethods
from pyNastran.gui.gui_common import GuiCommon

from pyNastran.converters.nastran.gui.nastran_io import NastranIO
from pyNastran.converters.nastran.nastran_to_vtk import nastran_to_vtk
from pyNastran.gui.utils.vtk.vtk_export import get_results_ugrid
from pyNastran.converters.nastran.gui.stress import get_composite_sort
from pyNastran.converters.nastran.gui.beams3d import BEAM_SETUP_MAP
from pyNastran.converters.nastran.gui.acoustic_results import get_acoustic_reference_pressure
from pyNastran.converters.nastran.gui.geometry_groups import NASTRAN_GROUP_RULES
from pyNastran.gui.menus.edit_geometry_properties.group_names import group_of
from pyNastran.bdf.case_control_deck import CaseControlDeck

from pyNastran.gui.qt_files.gui_attributes import IS_CUTTING_PLANE

from pyNastran.gui.gui_objects.face_result import FaceResult
from pyNastran.gui.gui_objects.gui_result import GuiResult, NormalResult, GridPointForceResult
from pyNastran.gui.gui_objects.displacements import (
    #DisplacementResults,
    ForceTableResults, ElementalTableResults)

from pyNastran.gui.gui_objects.force_results import ForceResults2
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults2

from pyNastran.converters.nastran.gui.result_objects.simple_table_results import (
    SimpleTableResults, PlateForceTableResults)
from pyNastran.converters.nastran.gui.result_objects.layered_table_results import LayeredTableResults
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import CompositeStrainStressResults2
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import PlateStrainStressResults2
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import SolidStrainStressResults2

RED_FLOAT = (1., 0., 0.)


def _check_coord_transforms(bdf_filename: str, op2_filename: str) -> tuple[int, int]:
    """helper for test_solid_shell_bar_coord_transforms"""
    test = NastranGUI()
    test.load_nastran_geometry(bdf_filename)
    test.load_nastran_results(op2_filename)
    coord_names = [f'Coord {cid}' for cid in sorted(test.model.coords) if cid != 0]
    ntransformed = 0
    ncomposite = 0
    ninvariant = 0
    for res, (itime, res_name) in test.result_cases.values():
        unused_is_coord, transforms = res.has_coord_transform(itime, res_name)
        if isinstance(res, (DisplacementResults2, ForceResults2)):
            assert transforms == ['Global'] + coord_names, transforms
            res.set_sidebar_args(itime, res_name, transform='Global')
            fringe0, vector0 = res.get_fringe_vector_result(itime, res_name)
            for transform in transforms[1:]:
                res.set_sidebar_args(itime, res_name, transform=transform)
                fringe, vector = res.get_fringe_vector_result(itime, res_name)
                assert np.allclose(fringe, fringe0, rtol=1e-5, equal_nan=True)
                assert np.allclose(vector, vector0, rtol=1e-5, equal_nan=True)
                res.get_annotation(itime, res_name)
                ntransformed += 1
            res.set_sidebar_args(itime, res_name, transform='Material')
            assert res.transform == 'Global', res.transform
        elif isinstance(res, (PlateStrainStressResults2, SolidStrainStressResults2,
                              PlateForceTableResults, CompositeStrainStressResults2)):
            ncomposite += isinstance(res, CompositeStrainStressResults2)
            if isinstance(res, (PlateStrainStressResults2, PlateForceTableResults)):
                native = 'Element'
                expected = ['Element', 'Material', 'Global'] + coord_names
            elif isinstance(res, SolidStrainStressResults2):
                native = 'Material'
                expected = ['Material', 'Element', 'Global'] + coord_names
            else:
                native = 'Ply'
                expected = ['Ply', 'Material', 'Element', 'Global'] + coord_names
            if transforms == [native]:
                # principal/von Mises/max shear are invariant
                ninvariant += 1
                assert not isinstance(res, PlateForceTableResults)
                continue
            assert transforms == expected, (type(res).__name__, transforms, expected)
            for transform in transforms:
                res.set_sidebar_args(itime, res_name, transform=transform)
                fringe = res.get_fringe_result(itime, res_name)
                assert np.isfinite(fringe).any()
                res.get_annotation(itime, res_name)
                ntransformed += 1
    assert ninvariant > 0
    return ntransformed, ncomposite


class NastranGUI(FakeGUIMethods):
    def __init__(self, inputs=None):
        FakeGUIMethods.__init__(self, inputs=inputs)
        self.nastran_io = NastranIO(self)
        if not hasattr(self, 'load_actions'):
            class _LoadActions:
                def __init__(self, model_obj):
                    self.model_objs = {'main': model_obj}
            self.load_actions = _LoadActions(self.nastran_io)
        else:
            self.load_actions.model_objs['main'] = self.nastran_io
        self.build_fmts(['nastran', 'nastran_aero'], stop_on_failure=True)
        self.nastran_io.stop_on_failure = True
        self.stop_on_failure = True

    def load_nastran_aero_geometry(self, bdf_filename: PathLike | BDF,
                                   name: str='main',
                                   plot: bool=True,
                                   is_aero: bool=True,
                                   stop_on_failure: bool=False):
        return self.load_nastran_geometry(
            bdf_filename, name=name, plot=plot,
            is_aero=is_aero, stop_on_failure=stop_on_failure)

    def load_nastran_geometry(self, bdf_filename: PathLike | BDF,
                              name: str='main',
                              plot: bool=True,
                              is_aero: bool=False,
                              stop_on_failure: bool=False):
        self.nastran_io.load_nastran_geometry(
            bdf_filename, name=name,
            plot=plot, is_aero=is_aero, stop_on_failure=stop_on_failure)
        self.validate_result_object_methods()

    def load_nastran_results(self, op2_filename: PathLike | OP2):
        self.nastran_io.stop_on_failure = True
        self.nastran_io.load_nastran_results(op2_filename)
        self.validate_result_object_methods()
        get_results_ugrid(self)

    def toggle_conms(self):
        self.nastran_io.toggle_conms()

    def add_user_coord(self, *args, **kwargs):
        return self.nastran_io.add_user_coord(*args, **kwargs)

    def _create_coord_from_text(self, *args, **kwargs):
        return self.nastran_io._create_coord_from_text(*args, **kwargs)

    def write_result_cases(self):  # pramga: no cover
        case_id0 = 0
        for case_id, (result_case, flag) in self.result_cases.items():

            if result_case.class_name == 'SimpleTableResults':
                aflag, bflag = flag
                bflag2 = list(bflag)
                imethod = bflag2[1]
                #flag2 = [aflag, bflag2]
                bflag2.append(result_case.methods[imethod])
                print(f"{case_id}, {str(bflag2)}, '{result_case.uname}'", result_case.class_name)
            elif hasattr(result_case, 'headers'):
                if result_case.headers:
                    print(case_id, flag, result_case.headers, result_case.class_name)
                else:
                    print(case_id, flag, result_case.__class__.__name__, result_case.methods)
            elif hasattr(result_case, 'header'):
                print(case_id, flag, result_case.header, result_case.class_name)
            else:
                raise RuntimeError(result_case)
            assert case_id == case_id0, (case_id, case_id0)
            case_id0 += 1

    def validate_result_object_methods(self):
        scale = 10.
        checks = defaultdict(bool)
            #'GuiResult': True,
            #'NormalResult': True,
            #'GridPointForceResult': True,
            #'CompositeStrainStressResults2': False,
            #'PlateStrainStressResults2': False,
            #'CompositeStrainStressResults2': False,
            #'SolidStrainStressResults2': False,
            #'PlateStrainStressResults2': False,
            #'PlateStrainStressResults2': False,
        #}
        for icase, (res, (itime, res_name)) in self.result_cases.items():
            # make one check per result type.
            # We check each term (e.g., for SolidStress, check oxx, oyy, von Mises, ...)
            is_complex = res.is_complex
            legend_title = res.get_legend_title(itime, res_name)
            key = (res.class_name, is_complex, legend_title)

            is_analyzed = checks[key]
            if is_analyzed:  # don't analyze the same object type twice
                continue

            res.get_data_format(itime, res_name)
            is_min = 'Min' in legend_title
            is_max = 'Max' in legend_title
            if isinstance(res, (GuiResult, SimpleTableResults, LayeredTableResults)):
                res.get_fringe_result(itime, res_name)
                res.get_fringe_vector_result(itime, res_name)
                res.get_annotation(itime, res_name)
                res.get_default_min_max(itime, res_name)
                res.get_imin_imax(itime, res_name)
            elif isinstance(res, NormalResult):
                res.get_annotation(itime, res_name)
            elif isinstance(res, GridPointForceResult):
                pass
            elif isinstance(res, ForceTableResults):
                # DisplacementResults, , ElementalTableResults
                res.get_annotation(itime, res_name)
                res.get_arrow_scale(itime, res_name)
                #res.get_case_flag(itime, res_name)

                #res.get_data_type(itime, res_name)
                res.get_fringe_result(itime, res_name)
                res.get_fringe_vector_result(itime, res_name)
                res.get_vector_result(itime, res_name)
                deflects = res.deflects(itime, res_name)
                if is_complex and deflects:
                    res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                res.get_default_arrow_scale(itime, res_name)
                res.get_default_min_max(itime, res_name)
                res.get_imin_imax(itime, res_name)

            elif isinstance(res, (ForceResults2, DisplacementResults2)):
                force_disp_flags = [
                    # transform, method_keys, nodal_combine
                    ('Global', None, ''),
                    ('Global', [0], ''),
                    ('Global', [0, 1], ''),
                    ('Global', [1, 2], ''),
                    ('Global', [0, 1, 2], ''),
                ]
                res.get_annotation(itime, res_name)
                res.get_arrow_scale(itime, res_name)
                res.get_case_flag(itime, res_name)

                for transform, method_keys, nodal_combine in force_disp_flags:
                    res.set_sidebar_args(itime, res_name,
                                         #min_max_method=min_max_method,
                                         transform=transform,
                                         #methods_keys=method_keys,
                                         nodal_combine='')
                    #res.get_data_type(itime, res_name)
                    res.get_fringe_result(itime, res_name)
                    res.get_fringe_vector_result(itime, res_name)
                    res.get_vector_result(itime, res_name)
                    deflects = res.deflects(itime, res_name)
                    if is_complex and deflects:
                        res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                    res.get_default_arrow_scale(itime, res_name)
                    res.get_default_min_max(itime, res_name)
                    res.get_imin_imax(itime, res_name)

            elif isinstance(res, CompositeStrainStressResults2):
                composite_flags = [
                    # min_max_method, transform, method_keys, nodal_combine
                    ('Absolute Max', 'Material', None, ''),
                    ('Mean', 'Material', None, ''),
                    ('Std. Dev.', 'Material', None, ''),
                    ('Difference', 'Material', None, ''),
                    ('Max', 'Material', [1, 2], ''),
                    ('Min', 'Material', [1, 2], ''),
                ]
                res.get_arrow_scale(itime, res_name)
                res.get_case_flag(itime, res_name)
                #res.get_data_type(itime, res_name)
                for min_max_method, transform, method_keys, nodal_combine in composite_flags:
                    if (is_min, min_max_method) == (True, 'Max') or (is_max, min_max_method) == (True, 'Min'):
                        continue
                    res.set_sidebar_args(itime, res_name,
                                         min_max_method=min_max_method,
                                         transform=transform,
                                         methods_keys=method_keys,
                                         nodal_combine='')
                    res.get_annotation(itime, res_name)
                    res.get_fringe_result(itime, res_name)
                    res.get_fringe_vector_result(itime, res_name)
                    #res.get_vector_result(itime, res_name)
                    if is_complex:
                        res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                    res.get_default_arrow_scale(itime, res_name)
                    res.get_default_min_max(itime, res_name)
                    res.get_imin_imax(itime, res_name)

            elif isinstance(res, PlateStrainStressResults2):
                plate_flags = [
                    # min_max_method, transform, method_keys, nodal_combine
                    ('Absolute Max', 'Material', None, 'Absolute Max'),
                    ('Mean', 'Material', None, 'Mean'),
                    ('Min', 'Material', None, 'Min'),
                    ('Max', 'Material', None, 'Max'),
                    ('Std. Dev.', 'Material', None, 'Std. Dev.'),
                    ('Difference', 'Material', None, 'Difference'),
                    ('Max', 'Material', [0], 'Max'),
                    ('Max', 'Material', [1], 'Max'),
                    ('Max', 'Material', [2], 'Max'),
                ]
                res.get_arrow_scale(itime, res_name)
                res.get_case_flag(itime, res_name)
                #res.get_data_type(itime, res_name)
                for min_max_method, transform, method_keys, nodal_combine in plate_flags:
                    if (is_min, min_max_method) == (True, 'Max') or (is_max, min_max_method) == (True, 'Min'):
                        continue
                    res.set_sidebar_args(itime, res_name,
                                         min_max_method=min_max_method,
                                         transform=transform,
                                         methods_keys=method_keys,
                                         nodal_combine='')
                    res.get_annotation(itime, res_name)
                    res.get_fringe_result(itime, res_name)
                    res.get_fringe_vector_result(itime, res_name)
                    #res.get_vector_result(itime, res_name)
                    if is_complex:
                        res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                    res.get_default_arrow_scale(itime, res_name)
                    res.get_default_min_max(itime, res_name)
                    res.get_imin_imax(itime, res_name)

            elif isinstance(res, SolidStrainStressResults2):
                solid_flags = [
                    # min_max_method, transform, method_keys, nodal_combine
                    ('Absolute Max', 'Material', None, 'Absolute Max'),
                    ('Mean', 'Material', None, 'Mean'),
                    ('Min', 'Material', None, 'Min'),
                    ('Max', 'Material', None, 'Max'),
                    ('Std. Dev.', 'Material', None, 'Std. Dev.'),
                    ('Difference', 'Material', None, 'Difference'),
                    ('Max', 'Material', [0], 'Max'),
                    ('Max', 'Material', [1], 'Max'),
                ]
                res.get_arrow_scale(itime, res_name)
                res.get_case_flag(itime, res_name)
                #res.get_data_type(itime, res_name)
                for min_max_method, transform, method_keys, nodal_combine in solid_flags:
                    if (is_min, min_max_method) == (True, 'Max') or (is_max, min_max_method) == (True, 'Min'):
                        continue
                    res.set_sidebar_args(itime, res_name,
                                         min_max_method=min_max_method,
                                         transform=transform,
                                         methods_keys=method_keys,
                                         nodal_combine='')
                    res.get_annotation(itime, res_name)
                    res.get_fringe_result(itime, res_name)
                    res.get_fringe_vector_result(itime, res_name)
                    #res.get_vector_result(itime, res_name)
                    if is_complex:
                        res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                    res.get_default_arrow_scale(itime, res_name)
                    res.get_default_min_max(itime, res_name)
                    res.get_imin_imax(itime, res_name)
            else:
                raise NotImplementedError(res)
            checks[key] = True
        return

    def get_results_by_type(self) -> dict[str, tuple]:
        results_by_type = defaultdict(list)
        for icase, (res, (itime, res_name)) in self.result_cases.items():
            #print(res.class_name)
            #class_name = res.__class__.__name__

            # make one check per result type.
            # We check each term (e.g., for SolidStress, check oxx, oyy, von Mises, ...)
            is_complex = res.is_complex
            legend_title = ''
            #key = (res.class_name, is_complex, legend_title)

            # legend_title = res.get_legend_title(itime, res_name)
            # res.get_data_format(itime, res_name)
            # is_min = 'Min' in legend_title
            # is_max = 'Max' in legend_title
            results_by_type[res.class_name].append((icase, (itime, res_name), res))

            if isinstance(res, (GuiResult, SimpleTableResults, LayeredTableResults)):
                res.get_fringe_result(itime, res_name)
                res.get_fringe_vector_result(itime, res_name)
                res.get_annotation(itime, res_name)
                res.get_default_min_max(itime, res_name)
                res.get_imin_imax(itime, res_name)
            elif isinstance(res, NormalResult):
                res.get_annotation(itime, res_name)
            elif isinstance(res, GridPointForceResult):
                pass
            elif isinstance(res, ForceTableResults):
                # DisplacementResults, , ElementalTableResults
                res.get_annotation(itime, res_name)
                res.get_arrow_scale(itime, res_name)
                #res.get_case_flag(itime, res_name)

                #res.get_data_type(itime, res_name)
                res.get_fringe_result(itime, res_name)
                res.get_fringe_vector_result(itime, res_name)
                res.get_vector_result(itime, res_name)
                deflects = res.deflects(itime, res_name)
                if is_complex and deflects:
                    scale = 1.0
                    res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                res.get_default_arrow_scale(itime, res_name)
                res.get_default_min_max(itime, res_name)
                res.get_imin_imax(itime, res_name)

            elif isinstance(res, (ForceResults2, DisplacementResults2)):
                continue
            elif isinstance(res, CompositeStrainStressResults2):
                composite_flags = [
                    # min_max_method, transform, method_keys, nodal_combine
                    ('Absolute Max', 'Material', None, ''),
                    ('Mean', 'Material', None, ''),
                    ('Std. Dev.', 'Material', None, ''),
                    ('Difference', 'Material', None, ''),
                    ('Max', 'Material', [1, 2], ''),
                    ('Min', 'Material', [1, 2], ''),
                ]
                res.get_arrow_scale(itime, res_name)
                res.get_case_flag(itime, res_name)
                # res.get_data_type(itime, res_name)
                for min_max_method, transform, method_keys, nodal_combine in composite_flags:
                    if (is_min, min_max_method) == (True, 'Max') or (is_max, min_max_method) == (True, 'Min'):
                        continue
                    res.set_sidebar_args(itime, res_name,
                                         min_max_method=min_max_method,
                                         transform=transform,
                                         methods_keys=method_keys,
                                         nodal_combine='')
                    res.get_annotation(itime, res_name)
                    # res.get_fringe_result(itime, res_name)
                    # res.get_fringe_vector_result(itime, res_name)
                    # res.get_vector_result(itime, res_name)
                    # if is_complex:
                    #     res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                    # res.get_default_arrow_scale(itime, res_name)
                    # res.get_default_min_max(itime, res_name)
                    # res.get_imin_imax(itime, res_name)

            elif isinstance(res, PlateStrainStressResults2):
                plate_flags = [
                    # min_max_method, transform, method_keys, nodal_combine
                    ('Absolute Max', 'Material', None, 'Absolute Max'),
                    ('Mean', 'Material', None, 'Mean'),
                    ('Min', 'Material', None, 'Min'),
                    ('Max', 'Material', None, 'Max'),
                    ('Std. Dev.', 'Material', None, 'Std. Dev.'),
                    ('Difference', 'Material', None, 'Difference'),
                    ('Max', 'Material', [0], 'Max'),
                    ('Max', 'Material', [1], 'Max'),
                    ('Max', 'Material', [2], 'Max'),
                ]
                # res.get_arrow_scale(itime, res_name)
                res.get_case_flag(itime, res_name)
                # res.get_data_type(itime, res_name)
                for min_max_method, transform, method_keys, nodal_combine in plate_flags:
                    if (is_min, min_max_method) == (True, 'Max') or (is_max, min_max_method) == (True, 'Min'):
                        continue
                    res.set_sidebar_args(itime, res_name,
                                         min_max_method=min_max_method,
                                         transform=transform,
                                         methods_keys=method_keys,
                                         nodal_combine='')
                    an = res.get_annotation(itime, res_name)
                    print(an)
                    asdf
                    # res.get_fringe_result(itime, res_name)
                    # res.get_fringe_vector_result(itime, res_name)
                    # res.get_vector_result(itime, res_name)
                    # if is_complex:
                    #     res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                    # res.get_default_arrow_scale(itime, res_name)
                    # res.get_default_min_max(itime, res_name)
                    # res.get_imin_imax(itime, res_name)

            elif isinstance(res, SolidStrainStressResults2):
                solid_flags = [
                    # min_max_method, transform, method_keys, nodal_combine
                    ('Absolute Max', 'Material', None, 'Absolute Max'),
                    ('Mean', 'Material', None, 'Mean'),
                    ('Min', 'Material', None, 'Min'),
                    ('Max', 'Material', None, 'Max'),
                    ('Std. Dev.', 'Material', None, 'Std. Dev.'),
                    ('Difference', 'Material', None, 'Difference'),
                    ('Max', 'Material', [0], 'Max'),
                    ('Max', 'Material', [1], 'Max'),
                ]
                # res.get_arrow_scale(itime, res_name)
                res.get_case_flag(itime, res_name)
                # res.get_data_type(itime, res_name)
                for min_max_method, transform, method_keys, nodal_combine in solid_flags:
                    # if (is_min, min_max_method) == (True, 'Max') or (is_max, min_max_method) == (True, 'Min'):
                    #     continue
                    res.set_sidebar_args(itime, res_name,
                                         min_max_method=min_max_method,
                                         transform=transform,
                                         methods_keys=method_keys,
                                         nodal_combine='')
                    an = res.get_annotation(itime, res_name)

                    # res.get_fringe_result(itime, res_name)
                    # res.get_fringe_vector_result(itime, res_name)
                    # res.get_vector_result(itime, res_name)
                    # if is_complex:
                    #     res.get_vector_result_by_scale_phase(itime, res_name, scale, phase=45.)
                    # res.get_default_arrow_scale(itime, res_name)
                    # res.get_default_min_max(itime, res_name)
                    # res.get_imin_imax(itime, res_name)
            else:
                raise NotImplementedError(res)
        return dict(results_by_type)


PKG_PATH = Path(pyNastran.__path__[0])
STL_PATH = PKG_PATH / 'converters' / 'stl'
MODEL_PATH = PKG_PATH / '..' / 'models'
FLUTTER_PATH = PKG_PATH / 'bdf' / 'cards' / 'aero' / 'examples' / 'flutter'


class TestNastranGUI(unittest.TestCase):

    def test_settings(self):
        from qtpy import QtCore
        settings = QtCore.QSettings()
        test = NastranGUI()
        is_loaded = test.settings.load(settings)
        assert is_loaded is True
        test.settings.save(settings, is_testing=True)
        is_loaded = test.settings.load(settings)
        assert is_loaded is True

        test.settings.set_annotation_size_color(size=10, color=None)
        #test.settings.set_annotation_size_color(size=10, color=RED)

        test.settings.set_coord_scale(2.0, render=True)
        test.settings.set_coord_text_scale(10, render=True)

        test.settings.update_coord_scale(coord_scale=None, render=True)
        test.settings.set_background_color_to_white(render=True)

        color = RED_FLOAT
        opacity = 0.4
        test.settings.set_background_color(color, render=True)
        test.settings.set_background_color2(color, render=True)
        test.settings.set_highlight_color(color)
        test.settings.set_highlight_opacity(opacity)
        test.settings.set_corner_text_color(color, render=True)
        test.settings.set_corner_text_size(10)
        test.settings.set_magnify(magnify=4)
        #self.settings.s

    def test_nastran_f16_aero(self):
        dirname = FLUTTER_PATH / 'case5'
        neu_filename = dirname / 'f16-aero.neu'
        test = NastranGUI()
        test.load_nastran_geometry(neu_filename)
        test.load_nastran_results(neu_filename)

    def test_nastran_flut_anti(self):
        dirname = FLUTTER_PATH / 'case5'
        neu_filename = dirname / 'flut_anti.neu'
        test = NastranGUI()
        test.load_nastran_geometry(neu_filename)
        test.load_nastran_results(neu_filename)

    def test_nastran_cp_anti(self):
        dirname = FLUTTER_PATH / 'case5'
        neu_filename = dirname / 'cp2anti.neu'
        test = NastranGUI()
        test.load_nastran_geometry(neu_filename)
        test.load_nastran_results(neu_filename)

    def test_solid_shell_bar_obj(self):
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        model = BDF()
        model.read_bdf(bdf_filename)

        # written to a temp dir: a shared .obj next to the .bdf is
        # deleted/rewritten by other tests (test order dependence)
        with tempfile.TemporaryDirectory() as dirname:
            obj_filename = os.path.join(dirname, 'tmp_static_solid_shell_bar.obj')
            model.save(obj_filename, unxref=True)

            test = NastranGUI()
            test.load_nastran_geometry(obj_filename)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 56, len(test.result_cases)
        else:
            assert len(test.result_cases) == 56, len(test.result_cases)

    def test_solid_shell_bar_coord_transforms(self):
        """
        Cycles every 'Transform' option of every result.

        Tests:
         - nodal vectors: ['Global', 'Coord ...'], magnitude is invariant
           (rtol=1e-5) and the deflection vector stays in the basic frame
         - plates/solids/plate forces/composites: ['Material', 'Global', 'Coord ...'];
           the fringe and annotation work for every transform
         - principal/von Mises/max shear are invariant: ['Material'] only
         - an unavailable transform name falls back to the first option
        """
        for folder, base in [('sol_101_elements', 'static_solid_shell_bar'),
                             ('elements', 'static_elements')]:
            bdf_filename = os.path.join(MODEL_PATH, folder, f'{base}.bdf')
            op2_filename = os.path.join(MODEL_PATH, folder, f'{base}.op2')
            ntransformed, ncomposite = _check_coord_transforms(bdf_filename, op2_filename)
            assert ntransformed > 0, base
        assert ncomposite > 0

    def test_normal_arrows(self) -> None:
        """
        The 'Normal' case draws an arrow at each shell centroid.

        Tests (mixed solid/shell/bar model):
         - one arrow per shell (solids/bars have NaN normals -> no arrow)
         - arrow directions equal the NormalX/Y/Z normals (atol=1e-6)
         - arrow length is dim_mean, the mean edge length (exact)
         - arrows are removed on a case change and on clear results
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        icase = [key for key, (obj, unused_name) in test.result_cases.items()
                 if isinstance(obj, NormalResult)][0]
        normals = test.result_cases[icase][0].normals
        ishell = np.isfinite(normals).all(axis=1)
        assert 0 < ishell.sum() < len(normals), ishell

        test.cycle_results(icase)
        glyphs = test.normal_arrow_actor.GetMapper().GetInputConnection(0, 0).GetProducer()
        arrows = glyphs.GetInput()
        assert arrows.GetNumberOfPoints() == ishell.sum()
        vectors = vtk_to_numpy(arrows.GetPointData().GetVectors())
        assert np.allclose(vectors, normals[ishell], atol=1e-6)
        # mean element edge length; the force arrows are 2.5x this
        assert glyphs.GetScaleFactor() == test.dim_mean
        assert np.isclose(test.glyph_scale_factor, 2.5 * test.dim_mean)

        test.cycle_results(icase - 1)
        assert test.normal_arrow_actor is None
        test.cycle_results(icase)
        assert test.normal_arrow_actor is not None
        test.on_clear_results()
        assert test.normal_arrow_actor is None

    def test_pressure_faces(self) -> None:
        """
        The 'Pressure' case draws the loaded faces (Fringe) and an arrow on
        each face (Vector).

        Tests (CHEXA/CTETRA/CPENTA/CQUAD4 PLOAD4 model):
         - the case is a FaceResult; Fringe and Vector are enabled and checked
         - one polygon per loaded face colored by the face pressure (exact)
         - the drawn model fringe is all NaN (the elements aren't colored);
           get_fringe_result is the element pressure (last face wins)
         - min/max are the face pressures (exact)
         - one arrow per face; the largest is dim_mean long (rtol=1e-6) and
           points into a solid face
         - unchecking Fringe gives arrows only; unchecking Vector gives faces only
         - the faces/arrows are removed on a case change and on clear results
        """
        model = get_pressure_faces_model()
        model.sol = 101
        model.case_control_deck = CaseControlDeck(['SUBCASE 1', '  LOAD = 10'])
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_pressure_faces.bdf')
            model.write_bdf(bdf_filename)
            test = NastranGUI()
            test.load_nastran_geometry(bdf_filename)

        icase = [key for key, (obj, unused_name) in test.result_cases.items()
                 if isinstance(obj, FaceResult)][0]
        obj, (i, name) = test.result_cases[icase]
        checks = obj.has_output_checks(i, name)
        assert checks == (True, True, False, False, True, True), checks
        pressures = np.array([5., 2., 3., 4., 6., 7.])
        assert np.allclose(obj.face_value, pressures)
        assert obj.get_min_max(i, name) == (2., 7.)

        test.cycle_results(icase)
        # the model is drawn in the NaN color; probing gives the element pressure
        assert np.isnan(vtk_to_numpy(test.grid.GetCellData().GetScalars())).all()
        element_pressure = obj.get_fringe_result(i, name)
        assert np.array_equal(element_pressure, [2., 3., 6., 7.]), element_pressure
        faces = test.face_fringe_actor.GetMapper().GetInput()
        assert faces.GetNumberOfCells() == 6
        assert np.array_equal(vtk_to_numpy(faces.GetCellData().GetScalars()), pressures)

        glyphs = test.face_vector_actor.GetMapper().GetInputConnection(0, 0).GetProducer()
        arrows = glyphs.GetInput()
        assert arrows.GetNumberOfPoints() == 6
        vectors = vtk_to_numpy(arrows.GetPointData().GetVectors())
        lengths = np.linalg.norm(vectors, axis=1)
        assert np.isclose(lengths.max(), test.dim_mean, rtol=1e-6)
        # hexa top (p=5): points down, into the hexa
        assert vectors[0, 2] < 0. and np.allclose(vectors[0, :2], 0.)

        test._set_case(None, icase, explicit=True, skip_click_check=True,
                       sidebar_kwargs={'is_checked_fringe': False, 'is_checked_vector': True})
        assert test.face_fringe_actor is None
        assert test.face_vector_actor is not None
        test._set_case(None, icase, explicit=True, skip_click_check=True,
                       sidebar_kwargs={'is_checked_fringe': True, 'is_checked_vector': False})
        assert test.face_fringe_actor is not None
        assert test.face_vector_actor is None

        test.cycle_results(icase - 1)
        assert test.face_fringe_actor is None
        assert test.face_vector_actor is None
        test.cycle_results(icase)
        assert test.face_fringe_actor is not None
        test.on_clear_results()
        assert test.face_fringe_actor is None
        assert test.face_vector_actor is None

    def test_create_user_coord(self):
        """
        Creates coordinate systems in the GUI for the result 'Transform' pulldown.

        Tests:
         - a user coord (points or nodes) shows up as 'Coord N' for the
           existing nodal and element results
         - a user coord equal to the basic frame gives the 'Global' result
           (rtol=1e-6; 'Global' may be the as-read float32 data)
         - invalid input (duplicate cid, colinear points, missing node,
           bad text) is an error message, not an exception
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)

        coord = test.add_user_coord(100, 'R', [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        assert coord.rid == 0 and 100 in test.model.coords
        nid1, nid2, nid3 = test.node_ids[:3]
        error = test._create_coord_from_text(101, 'C', 'Nodes', 0, [str(nid1), str(nid2), str(nid3)])
        assert error is None, error
        assert np.allclose(test.model.coords[101].origin, test.xyz_cid0[0])

        errors = [
            test._create_coord_from_text(100, 'R', 'Points', 0, ['0 0 0', '0 0 1', '1 0 0']),
            test._create_coord_from_text(102, 'R', 'Points', 0, ['0 0 0', '0 0 1', '0 0 2']),
            test._create_coord_from_text(102, 'R', 'Nodes', 0, ['1', '2', '-5']),
            test._create_coord_from_text(102, 'R', 'Points', 0, ['0 0', '0 0 1', '1 0 0']),
        ]
        for error in errors:
            assert isinstance(error, str) and error, errors
        assert 102 not in test.model.coords

        nchecked = 0
        for res, (itime, res_name) in test.result_cases.values():
            unused_is_coord, transforms = res.has_coord_transform(itime, res_name)
            if 'Global' not in transforms:
                continue
            assert 'Coord 100' in transforms and 'Coord 101' in transforms, transforms
            if isinstance(res, (DisplacementResults2, ForceResults2)):
                res.set_sidebar_args(itime, res_name, transform='Global')
                fringe0, vector0 = res.get_fringe_vector_result(itime, res_name)
                res.set_sidebar_args(itime, res_name, transform='Coord 100')
                fringe, vector = res.get_fringe_vector_result(itime, res_name)
                assert np.allclose(vector, vector0, rtol=1e-6, equal_nan=True)
            else:
                res.set_sidebar_args(itime, res_name, transform='Global')
                fringe0 = res.get_fringe_result(itime, res_name)
                res.set_sidebar_args(itime, res_name, transform='Coord 100')
                fringe = res.get_fringe_result(itime, res_name)
            atol = 1e-6 * np.nanmax(np.abs(fringe0), initial=0.)
            assert np.allclose(fringe, fringe0, rtol=1e-6, atol=atol, equal_nan=True)
            nchecked += 1
        assert nchecked > 0

    @unittest.skipIf(IS_MATPLOTLIB is False, 'No matplotlib')
    def test_solid_shell_bar_01(self):

        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')

        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 56, len(test.result_cases)
        else:
            assert len(test.result_cases) == 56, len(test.result_cases)

        test.load_nastran_results(op2_filename)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 219, len(test.result_cases)  # +beam/rod stress/strain/force
            #assert len(test.result_cases) == 206, len(test.result_cases)  # new? faked
        else:
            assert USE_OLD_TERMS
            # assert len(test.result_cases) == 278, len(test.result_cases)
        test.load_nastran_results(op2_filename)

        test.cycle_results()
        test.on_rcycle_results()

        #print('test.result_cases', test.result_cases)
        #gpforce = test.model.grid_point_forces[1]

        icase_gpforce = None
        for icase, (case, dummy) in test.result_cases.items():
            if hasattr(case, 'gpforce_array'):
                icase_gpforce = icase
                break
        else:
            raise RuntimeError('missing gpforce')

        case, (unused_i, unused_name) = test.result_cases[icase_gpforce]
        str(case)
        gpforce = case.gpforce_array
        model_name = 'main'

        p1 = [0, 0, 0]
        p3 = [1, 0, 0]

        p2 = [0, 1, 0]
        zaxis = [0, 0, 1]

        test.shear_moment_torque_obj.setup_model_data(model_name)
        force_sum, moment_sum = test.shear_moment_torque_obj.plot_shear_moment_torque(
            icase_gpforce,
            p1, p2, p3, zaxis,
            method='Z-Axis Projection',
            cid_p1=0, cid_p2=0, cid_p3=0, cid_zaxis=0,
            nplanes=5,
            #plane_color=None, plane_opacity=0.5,
            csv_filename=None, show=False, stop_on_failure=True)
        assert np.allclose(np.abs(force_sum).max(), 0.000732421875), np.abs(force_sum).max()
        assert np.allclose(np.abs(moment_sum).max(), 0.000244140625), np.abs(moment_sum).max()

        p1 = np.array([0, 0, 0])  # origin
        p2 = np.array([1, 0, 0])  # xaxis
        p3 = np.array([1, 0, 0])  # end
        zaxis = np.array([0, 0, 1])
        test.shear_moment_torque_obj.plot_shear_moment_torque(
            icase_gpforce,
            p1, p2, p3, zaxis,
            method='Z-Axis Projection',
            cid_p1=0, cid_p2=0, cid_p3=0, cid_zaxis=0,
            nplanes=5,
            #plane_color=None, plane_opacity=0.5,
            csv_filename=None, show=False, stop_on_failure=True)

        if IS_CUTTING_PLANE:
            # we need to set the case to a grid point force result
            test.cutting_plane_obj.make_cutting_plane(
                model_name,
                p1, p2, zaxis,
                method='Z-Axis Projection',
                cid_p1=0, cid_p2=0, cid_zaxis=0,
                ytol=1., plane_atol=1e-5,
                plane_color=None, plane_opacity=0.5,
                csv_filename=None, show=False, stop_on_failure=True)

        # setting the case to a grid point force result
        test.icase_fringe = icase_gpforce
        test._cycle_results(icase_gpforce)
        if IS_CUTTING_PLANE:
            test.cutting_plane_obj.make_cutting_plane(
                model_name,
                p1, p2, zaxis,
                method='Z-Axis Projection',
                cid_p1=0, cid_p2=0, cid_zaxis=0,
                ytol=1., plane_atol=1e-5,
                plane_color=None, plane_opacity=0.5,
                csv_filename=None, show=False, stop_on_failure=True)

        test.icase_fringe = 0
        #with self.assertRaises(RuntimeError):
        if IS_CUTTING_PLANE:
            test.cutting_plane_obj.make_cutting_plane(
                model_name,
                p1, p2, zaxis,
                method='Z-Axis Projection',
                cid_p1=0, cid_p2=0, cid_zaxis=0,
                ytol=1., plane_atol=1e-5,
                plane_color=None, plane_opacity=0.5,
                csv_filename=None, show=False, stop_on_failure=True)

    def test_solid_shell_bar_02(self):
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.op2')

        test = NastranGUI()
        test.legend_obj.set_legend_menu()
        test.load_nastran_geometry(bdf_filename)
        assert len(test.result_cases) == 55, len(test.result_cases)
        test.load_nastran_results(op2_filename)
        assert len(test.models['main'].elements) > 0
        #test.write_result_cases()

        if USE_OLD_TERMS:
            assert len(test.result_cases) == 517, len(test.result_cases)  # +beam/rod stress/strain/force
        else:
            assert USE_OLD_TERMS
            # assert len(test.result_cases) == 694, len(test.result_cases)

        #assert_result_cases(test, ncases=694)

        test.on_rcycle_results()
        test.on_update_legend(
            title='Title', min_value=0., max_value=1.,
            filter_value=1.,
            scale=0.0, phase=0.0,
            arrow_scale=1.,
            data_format='%.0f',
            is_low_to_high=True, is_discrete=True, is_horizontal=True,
            nlabels=None, labelsize=None, ncolors=None, colormap=None,
            is_shown=True, render=True)
        test.on_update_legend(
            title='Title', min_value=0., max_value=1.,
            filter_value=None,
            scale=0.0, phase=0.0,
            arrow_scale=1.,
            data_format='%.0f',
            is_low_to_high=True, is_discrete=True, is_horizontal=False,
            nlabels=None, labelsize=None, ncolors=None, colormap='viridis',
            is_shown=True, render=True)
        test.legend_obj.set_legend_menu()
        test.on_set_camera_data(
            {'distance': 15.23729238729831,
             'prallel_proj': None,
             'view_angle': 30.0,
             'parallel_scale': 3.9437014656284517,
             'position': (-8.279127062822164, 4.306812025814127, 11.191236382055052),
             'view_up': (0.14388395111701072, 0.9587296714789404, -0.245224031523912),
             'clip_range': (7.44295814719721, 25.085506595796954),
             'focal_point': (0.49249999999999994, 0.0, -0.5)}
        )
        test.settings.reset_settings()
        test.on_set_font_size(8)
        test.on_increase_font_size()
        test.on_decrease_font_size()

        labels_list = []
        text = 'text'
        x, y, z = 0., 0., 0.
        labels_list.append(test.create_annotation(text, x, y, z))

        cell_id = 1
        world_position = [0., 0., 1.]
        res_name, result_values, xyz = test.get_result_by_cell_id(
            cell_id, world_position,
            icase=0)
        assert res_name == 'NodeID', 'res_name=%r' % res_name
        assert result_values == 2, 'result_values=%r' % result_values
        assert isinstance(xyz, list), xyz

        #node_xyz = None
        cell_id = 5
        #out = test.mark_actions.get_result_by_xyz_cell_id(node_xyz, cell_id)
        #result_name, result_values, node_id, xyz = out

        eids = [1, 2]
        icase_result = 2
        icase_to_apply = 3
        test.label_actors[2] = []
        test.label_actors[3] = []
        test.mark_actions.mark_elements_by_different_case(
            eids, icase_result, icase_to_apply, stop_on_failure=True, )

        #eids = [1, 2]
        test.mark_actions.highlight_elements(eids, model_name='main')

        nids = [1, 2]
        icase = 1
        test.label_actors[1] = []
        text = 'cat'
        test.mark_actions.mark_nodes(nids, icase, text)

        test.icase = 999999
        with self.assertRaises(RuntimeError):  # icase_to_apply=999999 doesn't exist
            test.mark_elements(eids, stop_on_failure=True, show_command=True)
        #test.mark_elements_by_case(eids, stop_on_failure=True, show_command=True)

        test.icase = 2  # PropertyID
        test.mark_elements(eids, stop_on_failure=True, show_command=True)
        test.mark_elements_by_case(eids, stop_on_failure=True, show_command=True)

        #for key, obj in test.result_cases.items():
            #print(key)
            #print(obj)

        # fail mapping strain energy because we're on NodeID
        test.icase = 0  # NodeID
        test.icase_fringe = 0  # NodeID
        is_passed = test.map_element_centroid_to_node_fringe_result(
            update_limits=True, show_msg=True)

        obj, (itime, name) = test.result_cases[test.icase]
        str(obj)
        assert is_passed is False, f'map_element_centroid_to_node_fringe_result should fail for NodeID\n{obj}'

        # map strain energy
        keys = list(test.result_cases.keys())
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 517, len(test.result_cases)  # +beam/rod stress/strain/force
            #assert len(test.result_cases) == 478, len(test.result_cases)  # new?; faked
        else:
            assert USE_OLD_TERMS
            # assert len(test.result_cases) == 694, len(test.result_cases)

        #assert_result_cases(test, ncases=694)
        icase = keys[-1]
        obj, (itime, name) = test.result_cases[icase]
        test.icase_fringe = icase
        str(obj)

        # on_rcycle_results (no active case -> last case) + on_update_legend
        # above renamed this case's legend to 'Title'; check the default
        title = obj.get_default_legend_title(itime, name)
        assert title == 'Strain Energy Density', str(obj)
        is_passed = test.map_element_centroid_to_node_fringe_result(update_limits=True, show_msg=False)
        assert is_passed == True, 'map_element_centroid_to_node_fringe_result failed'

    def test_solid_shell_bar_02b(self):
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.bdf')

        test = NastranGUI()
        test.on_load_geometry(infile_name=bdf_filename, geometry_format='nastran', name='main',
                              plot=True, stop_on_failure=True)

    def test_aero_02(self):
        """checks 0012_flutter.op2"""
        bdf_filename = os.path.join(MODEL_PATH, 'aero', '2_mode_flutter', '0012_flutter.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'aero', '2_mode_flutter', '0012_flutter.op2')
        #log = SimpleLogger(level='error', encoding='utf-8')
        test = NastranGUI()
        test.on_load_geometry(infile_name=bdf_filename, geometry_format='nastran', name='main',
                              plot=True, stop_on_failure=True)
        test.on_load_results(op2_filename)
        test.validate_result_object_methods()

    def test_stack_composites(self):
        e1 = np.array([
            [18,  1],
            [18,  2],
            [18,  3],
            [18,  4],
            [19,  1],
            [19,  2],
            [19,  3],
            [19,  4],
            [20,  1],
            [20,  2],
            [20,  3],
            [20,  4],
            [20,  5],
            [21,  1],
            [21,  2],
            [21,  3],
            [21,  4],
            [21,  5],
        ])

        e2 = np.array([
            [16,  1],
            [16,  2],
            [16,  3],
            [16,  4],
            [17,  1],
            [17,  2],
            [17,  3],
            [17,  4],
            [17,  5],
        ])
        e1_e2 = np.vstack([e1, e2])
        out, isort = get_composite_sort(e1_e2)
        assert out.shape == e1_e2.shape

    def test_solid_shell_bar_03(self):
        bdf_filename = MODEL_PATH / 'sol_101_elements' / 'buckling_solid_shell_bar.bdf'
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'buckling_solid_shell_bar.op2'

        test = NastranGUI()
        test.stop_on_failure = True
        test.load_nastran_geometry(bdf_filename)
        if USE_OLD_TERMS:
            # we lost 3 cases for SPCD
            assert len(test.result_cases) == 57, len(test.result_cases)
        else:
            assert len(test.result_cases) == 57, len(test.result_cases)

        test.load_nastran_results(op2_filename)
        if USE_OLD_TERMS:
            # we lost 3 cases for SPCD
            assert len(test.result_cases) == 781, len(test.result_cases)  # +beam/rod stress/strain/force
            #assert len(test.result_cases) == 684, len(test.result_cases)  # new terms?
        else:
            assert len(test.result_cases) == 640, len(test.result_cases)
            assert USE_OLD_TERMS

    def test_solid_bending(self):
        dirname = MODEL_PATH / 'solid_bending'
        bdf_filename = dirname / 'solid_bending.bdf'
        op2_filename = dirname / 'solid_bending.op2'
        #op2_filename = os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending_ogs.op2')
        deflection_filename1 = dirname / 'solid_bending_multi_deflection_node.txt'
        deflection_filename2 = dirname / 'solid_bending_multi_deflection_node_short.txt'

        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 10, len(test.result_cases)
        else:
            assert len(test.result_cases) == 10, len(test.result_cases)

        test.load_nastran_results(op2_filename)
        #results_by_type = test.get_results_by_type()
        #for res_type, results in results_by_type.items():
            #for icase, (itime, res_name), obj in results:
                #an = obj.get_annotation(itime, res_name)
                #print(f'{icase}: {res_type} {repr(res_name)} {an!r}')

        nresults = get_nreal_nresults(
            test,
            ndisplacement=1,
            nspc_force=1, nmpc_force=0,
            nload_vectors=0,
            #neigenvectors=0, nspring_stress=0, nspring_strain=0, nspring_force=0,
            nsolid_stress=1, nsolid_strain=0,
            nabs_stress=1, nabs_strain=0,
            nstrain_energy=0, ngrid_point_forces=0)
        if USE_OLD_TERMS:
            assert nresults == 24, nresults
            assert len(test.result_cases) == 34, len(test.result_cases)
        else:
            assert USE_OLD_TERMS
            # assert nresults == 24, nresults # 49-10; ???
            # assert len(test.result_cases) == 39, len(test.result_cases)

        nresult_cases = len(test.result_cases)
        icase = max(test.result_cases)

        # these are the two cases we're checking were added
        test.on_load_custom_results(out_filename=deflection_filename1, restype='Deflection')
        test.on_load_custom_results(out_filename=deflection_filename1, restype='Force')
        dresult_cases = len(test.result_cases) - nresult_cases
        icase_final = max(test.result_cases)
        dcase = icase_final - icase
        assert dresult_cases == 2, dresult_cases
        assert dcase == 2, dcase
        assert (icase_final - 1) in test.label_actors
        assert icase_final in test.label_actors
        assert len(test.label_actors[icase_final]) == 0

        nids = [1, 2, 3, 5]
        icase = icase_final
        text = 'word'
        test.mark_nodes(nids, icase, text)
        assert len(test.label_actors[icase_final]) == 4, len(test.label_actors[icase_final])

        # test nodal results
        #'node', 'element', 'deflection', 'force', 'patran_nod',
        csv_filename1 = dirname / 'solid_bending_multi_node.csv'
        csv_filename2 = dirname / 'solid_bending_multi_node_extra.txt'
        csv_filename3 = dirname / 'solid_bending_multi_node_short.txt'

        # missing/extra nodes
        test.on_load_custom_results(out_filename=csv_filename1, restype='node', stop_on_failure=True)
        test.on_load_custom_results(out_filename=csv_filename2, restype='node', stop_on_failure=True)
        test.on_load_custom_results(out_filename=csv_filename3, restype='node', stop_on_failure=True)

        # missing nodes
        test.on_load_custom_results(out_filename=deflection_filename2, restype='Deflection')

    def test_animation_hidden_legend(self) -> None:
        """
        A hidden legend must stay hidden while animating (#598).

        Tests:
         - fringe-only, disp-only, and fringe+disp animation steps
         - legend hidden -> scalar_bar.is_shown and the vtk actor stay off
         - legend shown -> stays on (no regression)
        Tolerances: exact (boolean visibility)
        """
        dirname = MODEL_PATH / 'solid_bending'
        test = NastranGUI()
        test.load_nastran_geometry(dirname / 'solid_bending.bdf')
        test.load_nastran_results(dirname / 'solid_bending.op2')

        # animation_update lives on GuiCommon (QMainWindow), not the fake GUI
        test.animation_update = types.MethodType(GuiCommon.animation_update, test)
        test.animation_update_fringe = types.MethodType(
            GuiCommon.animation_update_fringe, test)

        icase_disp = 10   # Displacement T_XYZ
        icase_fringe = 23  # vonMises
        test.cycle_results_explicit(icase_fringe, explicit=True)
        actor = test.scalar_bar.scalar_bar
        for is_shown in [False, True]:
            if is_shown:
                test.show_legend()
            else:
                test.hide_legend()
            assert test.scalar_bar.is_shown is is_shown
            #                (fringe0,      disp0,      fringe,       disp)
            steps = [
                (None,         None,       icase_fringe, None),
                (None,         None,       icase_fringe, icase_disp),
                (icase_fringe, None,       icase_fringe, icase_disp),
                (None,         icase_disp, 14,           icase_disp),
            ]
            for icase_fringe0, icase_disp0, icase_fringei, icase_dispi in steps:
                is_valid = test.animation_update(
                    icase_fringe0, icase_disp0, None,
                    icase_fringei, icase_dispi, None,
                    scale=1.0, phase=0.0,
                    animate_fringe=True, unused_animate_vector=False,
                    normalized_fringe_scale=None,
                    min_value=None, max_value=None)
                assert is_valid
                assert test.scalar_bar.is_shown is is_shown, (is_shown, icase_fringei, icase_dispi)
                assert bool(actor.GetVisibility()) is is_shown, (is_shown, icase_fringei, icase_dispi)

    def test_animation_keeps_sidebar_args(self) -> None:
        """
        Making a gif must keep the sidebar options the user picked (#810).

        Tests:
         - displacement result set to a single component (not Magnitude)
           and a non-default derivation
         - make_gif_helper (no file written) for fringe=disp and
           fringe=vonMises
         - component_indices/min_max_method/transform are unchanged after
        Tolerances: exact
        """
        dirname = MODEL_PATH / 'solid_bending'
        test = NastranGUI()
        test.load_nastran_geometry(dirname / 'solid_bending.bdf')
        test.load_nastran_results(dirname / 'solid_bending.op2')

        # animation methods live on GuiCommon (QMainWindow), not the fake GUI
        for name in ['animation_update', 'animation_update_fringe', 'make_gif_helper']:
            setattr(test, name, types.MethodType(getattr(GuiCommon, name), test))

        icase_disp = 10   # Displacement T_XYZ
        obj, (itime, res_name) = test.result_cases[icase_disp]
        assert isinstance(obj, DisplacementResults2), obj
        derivations = obj.has_derivation_transform(itime, res_name)[1]['derivation']
        min_max_method = derivations[-1]
        obj.set_sidebar_args(itime, res_name, methods_keys=[1],
                             min_max_method=min_max_method)
        expected = (obj.component_indices, obj.min_max_method, obj.transform)
        assert expected[1] != derivations[0], derivations

        scales = np.linspace(-1., 1., num=5)
        for icase_fringe in [icase_disp, 23]:
            is_failed = test.make_gif_helper(
                None, icase_fringe, icase_disp, None, scales,
                animate_fringe=True, analysis_time=1.0, fps=5)
            assert not is_failed
            actual = (obj.component_indices, obj.min_max_method, obj.transform)
            assert actual == expected, (icase_fringe, actual, expected)

    def test_solid_bending_missing_eids(self):
        """
        same as the nominal version, but:
         - remove a solid element
        """
        bdf_filename = os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.op2')
        model = read_bdf(bdf_filename)

        # make the problem a little harder
        del model.elements[1]

        test = NastranGUI()
        test.load_nastran_geometry(model)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 10, len(test.result_cases)
        else:
            assert len(test.result_cases) == 10, len(test.result_cases)

        test.load_nastran_results(op2_filename)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 34, len(test.result_cases)
        else:
            assert USE_NEW_TERMS
            assert len(test.result_cases) == 39, len(test.result_cases)

    @unittest.skipIf(getpass.getuser() != 'sdoyle', 'local test')
    def test_solid_bending_missing_nodes(self):
        bdf_filename = os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.bdf')
        op2_filename1 = os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.op2')
        op2_filename2 = os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending_extra_nodes.op2')

        model = read_op2(op2_filename=op2_filename1, debug=False, combine=False)
        disp = model.displacements[(1, 1, 1, 0, 0, '', '')]
        # print(disp.object_attributes())

        # ['acoustic_flag', 'analysis_code', 'analysis_fmt', 'approach_code', 'class_name', 'data', 'data_code',
        #  'data_frame', 'data_names', 'dataframe', 'device_code', 'dt', 'format_code', 'gridtype_str', 'h5_file',
        #  'headers', 'is_built', 'is_cid', 'is_complex', 'is_msc', 'is_real', 'is_sort1', 'is_sort2',
        #  'isubcase', 'itime', 'itotal', 'label', 'load_as_h5', 'lsdvmn', 'lsdvmns', 'name', 'node_gridtype',
        #  'nonlinear_factor', 'ntimes', 'ntotal', 'num_wide', 'ogs', 'pval_step', 'random_code', 'result_name', 'size',
        #  'sort_bits', 'sort_code', 'sort_method', 'subtitle', 'subtitle_original', 'superelement_adaptivity_index',
        #  'tCode', 'table_code', 'table_name', 'table_name_str', 'thermal', 'thermal_bits', 'title', 'words']

        nids = disp.node_gridtype[:, 0]
        gridtype = disp.node_gridtype[:, 1]
        nnids = len(nids)
        nid = nids[-1] + 1
        nids2 = np.arange(nid, nid+nnids, dtype=nids.dtype)
        node_gridtype2 = disp.node_gridtype.copy()
        node_gridtype2[:, 0] = nids2

        datai = disp.data[0, :, :]
        data = np.vstack([datai, datai])
        disp.node_gridtype = np.vstack([disp.node_gridtype, node_gridtype2])
        #print(disp.node_gridtype)
        disp.data = data.reshape(1, 2*nnids, 6)

        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 10, len(test.result_cases)
        else:
            assert len(test.result_cases) == 10, len(test.result_cases)

        test.load_nastran_results(model)

    def test_beam_modes_01(self):
        """CBAR/CBEAM - PARAM,POST,-1"""
        bdf_filename = MODEL_PATH / 'beam_modes' / 'beam_modes.dat'
        op2_filename = MODEL_PATH / 'beam_modes' / 'beam_modes_m1.op2'

        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        assert len(test.result_cases) == 7, len(test.result_cases)
        test.load_nastran_results(op2_filename)
        nmodes = 10
        nresults = get_nreal_nresults(
            test,
            neigenvectors=nmodes,
            nbar_stress=nmodes,
            nbeam_stress=nmodes,  # beam stress is dropped
            nbar_force=nmodes,
            nbeam_force=nmodes)  # beam force is dropped
        #assert nresults == 231, nresults  # 238-7
        #test.write_result_cases()
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 388, len(test.result_cases)  # +beam stress/force
        else:
            assert len(test.result_cases) == 388, len(test.result_cases)  # +beam stress/force

    @unittest.skipIf(getpass.getuser() != 'sdoyle', 'local test')
    def test_beam_modes_01_missing_eids(self):
        """
        same as test_beam_modes_01 except:
         - missing CBAR eid=1
         - missing GRID nid=1
        """
        bdf_filename = os.path.join(MODEL_PATH, 'beam_modes', 'beam_modes.dat')
        op2_filename = os.path.join(MODEL_PATH, 'beam_modes', 'beam_modes_m1.op2')
        model = read_bdf(bdf_filename)
        del model.elements[1]
        del model.nodes[1]
        model._type_to_id_map['CBAR'].remove(1)

        test = NastranGUI()
        test.stop_on_failure = False
        test.load_nastran_geometry(model)
        assert len(test.result_cases) == 7, len(test.result_cases)
        test.load_nastran_results(op2_filename)
        #test.write_result_cases()
        assert len(test.result_cases) == 388, len(test.result_cases)  # +beam stress/force

    def test_beam_modes_02(self):
        """CBAR/CBEAM - PARAM,POST,-2"""
        bdf_filename = os.path.join(MODEL_PATH, 'beam_modes', 'beam_modes.dat')
        op2_filename = os.path.join(MODEL_PATH, 'beam_modes', 'beam_modes_m2.op2')

        test = NastranGUI()
        test.log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)

        nmodes = 10
        nresults = get_nreal_nresults(
            test,
            neigenvectors=nmodes,
            nbar_stress=nmodes,
            nbeam_stress=nmodes,  # beam stress is dropped
            nbar_force=nmodes,
            nbeam_force=nmodes)  # beam force is dropped
        #assert nresults == 231, nresults  # 238-7
        assert len(test.result_cases) == 388, len(test.result_cases)  # +beam stress/force

    def test_beam_modes_03(self):
        dirname = os.path.join(MODEL_PATH, 'beam_modes')
        bdf_filename = os.path.join(dirname, 'beam_modes.dat')
        op2_filename = os.path.join(dirname, 'beam_modes_m1.op2')

        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        #test.load_nastran_results(op2_filename)

        test.load_nastran_geometry(bdf_filename)
        #test.load_nastran_results(op2_filename)

        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)
        nmodes = 10
        nresults = get_nreal_nresults(
            test,
            neigenvectors=nmodes,
            nbar_stress=nmodes,
            nbeam_stress=nmodes,  # beam stress is dropped
            nbar_force=nmodes,
            nbeam_force=nmodes)  # beam force is dropped
        #assert nresults == 231, nresults  # 238-7
        assert len(test.result_cases) == 388, len(test.result_cases)  # +beam stress/force

    def test_beam_modes_04(self):
        dirname = os.path.join(MODEL_PATH, 'beam_modes')
        bdf_filename = os.path.join(dirname, 'beam_modes.dat')
        op2_filename = os.path.join(dirname, 'beam_modes_m2.op2')

        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        assert len(test.result_cases) == 7, len(test.result_cases)
        test.load_nastran_results(op2_filename)
        nmodes = 10
        nresults = get_nreal_nresults(
            test,
            neigenvectors=nmodes,
            nbar_stress=nmodes,
            nbeam_stress=nmodes,  # beam stress is dropped
            nbar_force=nmodes,
            nbeam_force=nmodes)  # beam force is dropped
        #assert nresults == 231, nresults  # 238-7
        assert len(test.result_cases) == 388, len(test.result_cases)  # +beam stress/force

        test.load_nastran_geometry(bdf_filename)
        assert len(test.result_cases) == 7, len(test.result_cases)
        test.load_nastran_results(op2_filename)
        assert len(test.result_cases) == 388, len(test.result_cases)  # +beam stress/force

        test.load_nastran_geometry(bdf_filename)
        assert len(test.result_cases) == 7, len(test.result_cases)

    #@unittest.expectedFailure
    #def test_contact(self):
        #"""this test fails because of a misparsed card"""
        #bdf_filename = os.path.join(MODEL_PATH, 'contact', 'contact.bdf')
        #op2_filename = os.path.join(MODEL_PATH, 'contact', 'contact.op2')

        #test = NastranGUI()
        #test.load_nastran_geometry(bdf_filename)
        #test.load_nastran_results(op2_filename)

    def test_fsi(self):
        """tests -1 coordinate systems (flag for a fluid contact face)"""
        bdf_filename = os.path.join(MODEL_PATH, 'fsi', 'fsi.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'fsi', 'fsi.op2')

        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        assert len(test.result_cases) == 33, len(test.result_cases)
        test.load_nastran_results(op2_filename)
        assert len(test.result_cases) == 53, len(test.result_cases)

    def test_thermal_01(self):
        """runs models/thermal/thermal_test_153"""
        dirname = os.path.join(MODEL_PATH, 'thermal')
        bdf_filename = os.path.join(dirname, 'thermal_test_153.bdf')
        op2_filename = os.path.join(dirname, 'thermal_test_153.op2')

        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        assert len(test.result_cases) == 9, len(test.result_cases)
        test.load_nastran_results(op2_filename)
        assert len(test.result_cases) == 10, len(test.result_cases)

    def test_bwb_gui(self):
        bdf_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.op2')
        if os.path.exists(op2_filename):
            return
        test = NastranGUI()

        model = read_bdf(bdf_filename, debug=None)
        #CTRIA3      8043  901512    7571    7569    7572
        #CQUAD4      8044  901512    7569    7570    7573    7572
        if 8043 in model.elements:
            del model.elements[8043]
            del model.elements[8044]
        #model._type_to_id_map['CTRIA3'].remove(8043)
        #model._type_to_id_map['CQUAD4'].remove(8044)

        test.load_nastran_geometry(model)
        assert len(test.result_cases) == 95, len(test.result_cases)
        check_all_spline_boxes(test, model)
        if os.path.exists(op2_filename) and 0:  # pragma: no cover
            nresults = get_nreal_nresults(
                test,
                nspc_force=1,
                nmpc_force=1,
                ndisplacement=1,
                #nspring_stress=0, nspring_strain=0,
                #nrod_stress=0, ctube_stress=0, nconrod_stress=0,
                #nrod_strain=0, ctube_strain=0, nconrod_strain=0,
                nbar_stress=1, nbar_strain=1,
                #nbeam_stress=0,
                #nplate_stress=0,
                #nshear_stress=0,
                ncomposite_layers=10, ncomposite_plate_stress=1, ncomposite_plate_strain=1,
                #nsolid_stress=0,
                #nbar_force=0,
                #nplate_force=0
            )
            assert nresults == 85, (len(test.result_cases), nresults) #  -95
            raise RuntimeError(nresults)

        test.group_actions.create_groups_by_property_id()
        test.group_actions.create_groups_by_visible_result(nlimit=50)
        test.toggle_conms()

    def test_auto_groups_wingbox(self):
        """
        Tests the groups created when a Femap deck is loaded (BDF loader);
        see ``check_wingbox_groups``.  Also: loading again doesn't duplicate
        them and the menu action still works.
        """
        test = NastranGUI()
        test.load_nastran_geometry(WINGBOX_BDF_FILENAME)
        model = check_wingbox_groups(test.groups)

        ngroups = len(test.groups)
        test.load_nastran_geometry(WINGBOX_BDF_FILENAME)
        assert len(test.groups) == ngroups, (len(test.groups), ngroups)
        assert test.create_groups_by_model_group() == len(model.model_groups)
        test.post_group_by_name('PID 2 PSHELL: skin')

        # a missing file fails before resetting the old model, so groups
        # and the active group stay intact
        bdf_filename = MODEL_PATH / 'wingbox' / 'tmp_missing.bdf'
        assert test.on_load_geometry(bdf_filename, geometry_format='nastran') is True
        assert len(test.groups) == ngroups, (len(test.groups), ngroups)
        assert test.group_active == 'PID 2 PSHELL: skin', test.group_active

        # loading a different (existing) file through the menu path wipes the
        # old model's groups (their ids aren't in the new model) and resets the
        # active group, even if the new load fails mid-load
        with tempfile.TemporaryDirectory() as tmpdir:
            bad_bdf = Path(tmpdir) / 'corrupt.bdf'
            bad_bdf.write_text('BEGIN BULK\nGRID,NOT_AN_INT,0,bad,bad,bad\nENDDATA\n',
                               encoding='utf-8')
            assert test.on_load_geometry(bad_bdf, geometry_format='nastran') is True
        assert test.groups == {}, list(test.groups)
        assert test.group_active == 'main', test.group_active

        # a good load rebuilds 'main' for the new model
        bdf_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.bdf'
        test.on_load_geometry(bdf_filename, geometry_format='nastran', stop_on_failure=True)
        assert 'PID 2 PSHELL: skin' not in test.groups, list(test.groups)
        assert np.array_equal(test.groups['main'].element_ids, test.element_ids)

    def test_auto_groups_conrod_ungrouped(self):
        """
        Tests the automatic groups of static_elements (BDF loader; exact ids)

         - a CONROD (no property) is in its material's group, from the
           element's MID
         - the elements with no property/material ('Ungrouped Elements')
           are exactly the CELASx/CDAMPx with no property card
        """
        bdf_filename = MODEL_PATH / 'elements' / 'static_elements.bdf'
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        model = read_bdf(bdf_filename, debug=None)

        for eid, elem in model.elements.items():
            if elem.type != 'CONROD':
                continue
            names = [name for name in test.groups if name.startswith(f'MID {elem.Mid()} ')]
            assert len(names) == 1, names
            assert eid in test.groups[names[0]].element_ids, (eid, names[0])

        expected = sorted(eid for eid, elem in model.elements.items()
                          if elem.type in {'CELAS2', 'CELAS4', 'CDAMP2', 'CDAMP4'})
        assert len(expected) > 0
        ungrouped = test.groups['Ungrouped Elements'].element_ids
        assert np.array_equal(ungrouped, expected), (ungrouped, expected)

    def test_femap_rougv1_01(self):
        """tests the exhaust manifold and it's funny eigenvectors"""
        dirname = os.path.join(MODEL_PATH, 'femap_exhaust')
        #bdf_filename = os.path.join(dirname, 'modal_example.bdf')
        op2_filename = os.path.join(dirname, 'modal_example.op2')

        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        assert len(test.result_cases) == 36, len(test.result_cases)
        test.load_nastran_results(op2_filename)

        assert len(test.result_cases) == 56, len(test.result_cases)

    def test_aero_op2(self):
        """tests the freedlm model (OP2 with aero)"""
        #bdf_filename = os.path.join(MODEL_PATH, 'aero', 'freedlm', 'freedlm.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'aero', 'freedlm', 'freedlm.op2')
        test = NastranGUI()
        #test.log.level = 'debug'
        #test.load_nastran_geometry(bdf_filename)
        test.load_nastran_geometry(op2_filename)
        #assert_result_cases(test, ncases=150)
        assert len(test.result_cases) == 150, len(test.result_cases)

        test.load_nastran_results(op2_filename)
        #test.write_result_cases()

        #print(test.result_cases[154])
        #print(test.result_cases[160])
        #assert_result_cases(test, ncases=236)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 222, len(test.result_cases)  # old terms
        else:
            assert len(test.result_cases) == 224, len(test.result_cases)  # new terms
        #print(test.result_cases)

    def test_vba1(self):
        """vibroacoustics"""
        test = NastranGUI()

        bdf_filename = MODEL_PATH / 'nx' / 'test_vba' / 'test_vba.bdf'
        test.load_nastran_geometry(bdf_filename)

        bdf_filename = MODEL_PATH / 'nx' / 'test_vba' / 'ac108vatv5tc.bdf'
        test.load_nastran_geometry(bdf_filename)

        bdf_filename = MODEL_PATH / 'nx' / 'test_vba' / 'acssn108presvar.bdf'
        test.load_nastran_geometry(bdf_filename)

    def test_nx_acoustic(self):
        """
        NX acoustic models (models/nx/acoustic): geometry + OP2 results

        Tests (exact counts; values rtol=1e-5 vs the OP2, float32 data):
         - geometry loads (MAT10/PFLUID fluid, CAABSF, ACMODL, AML/IPLANE)
         - every element is drawn (CAABSF absorbers included)
         - number of geometry and total result cases
         - the acoustic result titles of each model; complex results have
           Real/Imaginary/Magnitude/Phase
         - outputs108 (first frequency): pressure real/imag/magnitude/phase
           (phase atol=1e-3 deg), SPL (dB) with pref = 2e-5 Pa (atol=1e-4
           dB), velocity magnitude and ERP match the OP2
         - random111: RMS pressure matches the OP2

        Notes
        -----
        Acoustic power, incident/transmitted power, transmission loss,
        power PSD and fluid modal contributions aren't plotted (one value
        per frequency).
        """
        acoustic_path = MODEL_PATH / 'nx' / 'acoustic'

        def cplx(name: str) -> set[str]:
            return {f'{name} {word}' for word in ('Real', 'Imaginary', 'Magnitude', 'Phase')}

        pressure = cplx('Pressure') | {'SPL (dB)'}
        vectors = set()
        for word in ('Velocity', 'Intensity'):
            vectors |= {f'Acoustic {word} Magnitude'}
            for comp in 'XYZ':
                vectors |= cplx(f'Acoustic {word} {comp}')
        erp = {'ERP', 'ERP Density', 'Panel ERP', 'Panel ERP Fraction'}

        def contributions(dof: int, grid: bool) -> set[str]:
            out = cplx(f'Panel Contribution {dof} (abs)') | cplx(f'Panel Contribution {dof} (norm)')
            if grid:
                out |= cplx(f'Grid Contribution {dof} (abs)') | cplx(f'Grid Contribution {dof} (norm)')
            return out

        # base name: (ngeometry_cases, ntotal_cases, acoustic titles)
        expected = {
            'acoustic_box_aml_femao108': (9, 195, pressure | vectors),
            'acoustic_box_aml_iplane108': (9, 195, pressure | vectors),
            'acoustic_capsule_femao108': (33, 188, pressure | vectors),
            'acoustic_capsule_modes': (33, 49, set()),
            'acoustic_capsule_outputs108': (
                33, 493, pressure | vectors | erp | contributions(350, True)),
            'acoustic_capsule_random111': (
                33, 96, erp | contributions(350, False) |
                {'RMS Pressure', 'RMS SPL (dB)', 'NO Pressure'}),
            'acoustic_duct_loads108': (
                33, 497, pressure | vectors | erp | contributions(390, True)),
        }
        structural_titles = {'Displacement T_XYZ', 'Displacement R_XYZ',
                             'Eigenvectors T_XYZ', 'Eigenvectors R_XYZ'}
        for base, (ngeometry, ntotal, titles) in expected.items():
            bdf_filename = acoustic_path / f'{base}.bdf'
            op2_filename = acoustic_path / f'{base}.op2'
            test = NastranGUI()
            test.load_nastran_geometry(bdf_filename)
            assert len(test.result_cases) == ngeometry, (base, len(test.result_cases))
            assert test.grid.GetNumberOfCells() == len(test.model.elements), base
            test.load_nastran_results(op2_filename)
            assert len(test.result_cases) == ntotal, (base, len(test.result_cases))

            first_case = {}
            for icase, (res, (unused_i, title)) in test.result_cases.items():
                if icase >= ngeometry:
                    first_case.setdefault(title, res)
            actual_titles = set(first_case) - structural_titles
            assert actual_titles == titles, (base, actual_titles ^ titles)

            model = read_op2(op2_filename, debug=None)
            acoustic = model.op2_results.acoustic
            node_ids = test.node_ids
            if base == 'acoustic_capsule_outputs108':
                key = (1, 5, 1, 0, 0, '', '')
                case = acoustic.displacements[key]
                inid = np.searchsorted(node_ids, case.node_gridtype[:, 0])
                pressure0 = case.data[0, :, 0]
                for name, expected_values in [('Real', pressure0.real),
                                              ('Imaginary', pressure0.imag),
                                              ('Magnitude', np.abs(pressure0))]:
                    actual = first_case[f'Pressure {name}'].scalar[inid]
                    assert np.allclose(actual, expected_values, rtol=1e-5), name
                phase = np.degrees(np.angle(pressure0)) % 360.
                dphase = (first_case['Pressure Phase'].scalar[inid] - phase + 180.) % 360. - 180.
                assert np.abs(dphase).max() < 1e-3, dphase
                spl = 20. * np.log10(np.abs(pressure0) / 2e-5)
                assert np.allclose(first_case['SPL (dB)'].scalar[inid], spl, atol=1e-4)

                case = acoustic.velocity[key]
                inid = np.searchsorted(node_ids, case.ids)
                expected_mag = np.sqrt((np.abs(case.data[0]) ** 2).sum(axis=1))
                actual = first_case['Acoustic Velocity Magnitude'].scalar[inid]
                assert np.allclose(actual, expected_mag, rtol=1e-5)

                case = acoustic.erp_element[key]
                ieid = np.searchsorted(test.element_ids, case.ids)
                actual = first_case['ERP'].scalar[ieid]
                assert np.allclose(actual, case.data[0, :, 0], rtol=1e-5)
            elif base == 'acoustic_capsule_random111':
                case = model.op2_results.rms.pressures[(1, 5, 1, 0, 0, '', 'RANDOM  20')]
                inid = np.searchsorted(node_ids, case.node_gridtype[:, 0])
                actual = first_case['RMS Pressure'].scalar[inid]
                assert np.allclose(actual, case.data[0, :, 0], rtol=1e-5)

    def test_acoustic_reference_pressure(self):
        """
        SPL reference pressure: deck PREFDB vs the GUI preference

        Tests (rtol=1e-12):
         - FLSTCNT PREFDB (alone, with other keywords, Nastran 2.-5 format)
         - FLSTCNT ACOUT=RMS
         - PARAM,PREFDB / PARAM,ACOUT; FLSTCNT wins over PARAM
         - no PREFDB: preference (Pa) converted to psi/MPa; unitless = Pa
        """
        log = SimpleLogger(level='warning')
        cases = [
            # case control lines, params, units, (pref, is_rms)
            (['FLSTCNT PREFDB=2.9E-9'], {}, 'psi', (2.9e-9, False)),
            (['FLSTCNT ACSYM=YES, ACOUT=RMS, PREFDB=2.-5'], {}, 'Pa', (2e-5, True)),
            ([], {'PREFDB': 1e-6, 'ACOUT': 'RMS'}, 'Pa', (1e-6, True)),
            (['FLSTCNT PREFDB=3.0E-5'], {'PREFDB': 1e-6, 'ACOUT': 'RMS'}, 'Pa', (3e-5, True)),
            (['FLSTCNT ACOUT=PEAK ACSYM=NO'], {'PREFDB': 1e-6, 'ACOUT': 'RMS'}, 'Pa', (1e-6, False)),
            ([], {}, 'Pa', (2e-5, False)),
            ([], {}, 'unitless', (2e-5, False)),
            ([], {}, 'MPa', (2e-11, False)),
            ([], {}, 'psi', (2e-5 / 6894.757293168361, False)),
        ]
        for lines, params, units, (pref_expected, is_rms_expected) in cases:
            model = BDF(debug=None)
            model.case_control_deck = CaseControlDeck(
                ['SOL 108', 'CEND'] + lines + ['SUBCASE 1', '  DISP=ALL', 'BEGIN BULK'], log=log)
            for name, value in params.items():
                model.add_param(name, [value])
            pref, is_rms = get_acoustic_reference_pressure(model, 2e-5, units, log)
            assert np.isclose(pref, pref_expected, rtol=1e-12), (lines, params, units, pref)
            assert is_rms == is_rms_expected, (lines, params, units)

    def test_aero_scaled_node_actors(self):
        """
        bah_plane with model units = m and display units = in

        Tests (rtol=1e-5; float32 vtk points):
         - SPLINE structure points and rigid lines/nodes are scaled to the
           display units like the main mesh (they used to stay unscaled, so
           they were drawn 39x too close to the origin and looked hidden)
         - (exact) follower_nodes hold one nid_map id per drawn point, so
           _update_follower_grids doesn't raise a KeyError on deflection
        """
        bdf_filename = os.path.join(MODEL_PATH, 'aero', 'bah_plane', 'bah_plane.bdf')
        m_to_in = 1.0 / 0.0254
        test = NastranGUI()
        other_settings = test.settings.other_settings
        other_settings.units_model_in = ('m', 'N', 's', 'Pa')
        other_settings.units_length = 'in'
        test.load_nastran_geometry(bdf_filename)

        model = read_bdf(bdf_filename, debug=None)
        names = ['all_spline_points', 'spline2_801_structure_points',
                 'rigid_dependent', 'rigid_independent', 'rigid_lines']
        for name in names:
            grid = test.alt_grids[name]
            nids = np.unique(test.follower_nodes[name])
            xyz_expected = np.array([model.nodes[nid].get_position() for nid in nids]) * m_to_in
            npoints = grid.GetNumberOfPoints()
            xyz_actual = np.array([grid.GetPoint(i) for i in range(npoints)])
            assert np.allclose(xyz_actual.min(axis=0), xyz_expected.min(axis=0), rtol=1e-5), name
            assert np.allclose(xyz_actual.max(axis=0), xyz_expected.max(axis=0), rtol=1e-5), name

        # every follower id must be a drawn point (one per point, in point
        # order) or deflecting the model (e.g., a flutter mode) raises a KeyError
        for name, nids in test.follower_nodes.items():
            grid = test.alt_grids[name]
            assert len(nids) == grid.GetNumberOfPoints(), name
            missing = [nid for nid in nids if nid not in test.nid_map]
            assert len(missing) == 0, (name, missing)
        main_points = test.grid.GetPoints()
        nodes = np.array([main_points.GetPoint(i)
                          for i in range(main_points.GetNumberOfPoints())])
        test._update_follower_grids(nodes)

    def test_aero_caero2_interference(self):
        """
        CAERO2 interference tube actor (fsw_eng: 3 ZY bodies, 8/4/4
        interference elements, 4 theta points each).

        Tests (exact):
        - 'caero_interference' alt grid: (8 + 4 + 4) elements x 4 theta
          cells = 64 cells; each 90 deg cell is 4 quads (22.5 deg max
          arc) -> 256 quads, the sum of get_interference_points_elements_3d
        - the slender body skin is still in 'caero'
        """
        bdf_filename = MODEL_PATH / 'aero' / 'aeparm' / 'fsw_eng.bdf'
        test = NastranGUI()
        test.load_nastran_aero_geometry(bdf_filename)
        assert 'caero_interference' in test.alt_grids
        model = read_bdf(bdf_filename, debug=None)
        nquad = sum(caero.get_interference_points_elements_3d()[1].shape[0]
                    for caero in model.caeros.values() if caero.type == 'CAERO2')
        assert nquad == 256, nquad
        assert test.alt_grids['caero_interference'].GetNumberOfCells() == nquad
        assert test.alt_grids['caero'].GetNumberOfCells() > 0

    def test_aero(self):
        """tests the bah_plane"""
        bdf_filename = os.path.join(MODEL_PATH, 'aero', 'bah_plane', 'bah_plane.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'aero', 'bah_plane', 'bah_plane.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        assert_result_cases(test, ncases=7)
        test.load_nastran_results(op2_filename)
        assert_result_cases(test, ncases=7)

        out_datai = deepcopy(test.geometry_properties)
        test.on_update_geometry_properties_override_dialog(out_datai)

        out_data = {
            'clicked_ok': True,
            'Global XYZ': out_datai['Global XYZ'],
            'conm2': out_datai['conm2'],
            'bar_z': out_datai['bar_z'],
            'caero': out_datai['caero'],
        }

        #print(test.geometry_properties)
        coord = out_data['Global XYZ']
        coord.is_visible = False
        str(coord)
        #print('coord = %r' % coord)

        conm2 = out_data['conm2']
        conm2.point_size = 10

        barz = out_data['bar_z']
        barz.bar_scale = 0.5
        barz.is_visible = True
        #print(barz)

        caero = test.geometry_properties['caero']
        str(caero)
        caero.color = (255, 0, 0)
        caero.line_width = 10
        caero.opacity = 0.8
        caero.is_visible = False
        #print(caero)
        #print(out_data)
        test.on_update_geometry_properties(out_data, name='caero',
                                           write_log=True)

    def test_gui_elements_01(self):
        """tests forces/pressure in SOL 101"""
        bdf_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        ngeometry = 62
        assert len(test.result_cases) == 62, len(test.result_cases)

        test.load_nastran_results(op2_filename)

        #nastran_settings = test.settings.nastran_settings
        #nastran_settings.displacement = False
        #nastran_settings.spc_force = False
        #nastran_settings.mpc_force = False
        #nastran_settings.grid_point_force = False
        #nastran_settings.strain_energy = False
        #nastran_settings.applied_load = False
        # 12-base good
        # ----------------------------------------------
        # 18-force good
        #nastran_settings.force = False
        # ----------------------------------------------
        # 10-abs
        # 4-rod
        # 13-bar
        # 8-plate** shold be 10, but for now, it's 8 (we added two parameters)
        # 9-comp
        # 10-solid
        # 1-spring
        # =55
        #nastran_settings.stress = True
        # ----------------------------------------------
        # 10-abs
        # 9-comp
        # 4-rod
        # 13-bar
        # 10-solid
        # 1-spring
        # =47 good
        #nastran_settings.strain = False
        # ----------------------------------------------
        nresults = get_nreal_nresults(
            test,
            nspc_force=1, nmpc_force=1, ndisplacement=1,
            nload_vectors=1,
            #neigenvectors=0,
            nspring_stress=1, nspring_strain=1, nspring_force=1,
            ncrod_stress=1,  # ctube_stress=0, nconrod_stress=0,
            ncrod_strain=1,  # ctube_strain=0, nconrod_strain=0,
            nbar_stress=1, nbar_strain=1, nbar_force=1,
            #nbeam_stress=0, nbeam_strain=0, nbeam_force=0,
            nplate_stress=1, nplate_strain=1, nplate_force=1,
            #nshear_stress=0, nshear_strain=0, nshear_force=0,
            ncomposite_layers=5, ncomposite_plate_stress=1, ncomposite_plate_strain=1,
            nsolid_stress=1, nsolid_strain=1,
            nabs_stress=1, nabs_strain=1,
            #----------------------
            nstrain_energy=1, ngrid_point_forces=1,
        )
        test.write_result_cases()
        #assert nresults == 139, nresults  # 202-139; alt is 196-63=133
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 251, len(test.result_cases)  # +beam/rod/shear stress/strain/force
        else:
            assert USE_OLD_TERMS
            assert len(test.result_cases) == -1, len(test.result_cases) # new terms; ???

        idisp = None
        iforce_xyz = None
        for key, case_data in test.result_cases.items():
            case, data = case_data
            #print(key, case)
            if idisp is None and case.uname == 'Displacement':
                idisp = key
            elif idisp is not None and iforce_xyz is None and case.uname == 'LoadVectors':
                iforce_xyz = key
                break
            elif key > 69:
                break

        ifringe = len(test.result_cases) - 1  # Strain Energy Density
        test.on_fringe(icase=ifringe, stop_on_failure=True)
        with self.assertRaises(ValueError):
            test.on_vector(icase=ifringe, stop_on_failure=True)
        with self.assertRaises(ValueError):
            test.on_disp(icase=ifringe, stop_on_failure=True)  # disp

        test.on_fringe(icase=iforce_xyz, stop_on_failure=True)
        test.on_vector(icase=iforce_xyz, stop_on_failure=True)
        test.on_disp(icase=idisp, stop_on_failure=True)  # disp
        test.on_clear_results()

        test.on_fringe(icase=iforce_xyz, stop_on_failure=True)
        test.on_vector(icase=iforce_xyz, stop_on_failure=True)  # force_xyz
        test.on_disp(icase=idisp, stop_on_failure=True)  # disp
        test.on_fringe(icase=37, update_legend_window=True, show_msg=True)  # normal

        #op2_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.op2')
        vtu_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.vtu')
        nastran_to_vtk(op2_filename, op2_filename, vtu_filename, log_level='error')

        assert os.path.exists(vtu_filename), vtu_filename

    def _test_gui_vtk(self):  # pragma: no cover
        dirname = r'pyNastran\pyNastran\converters\nastran\models'
        bdf_filename = os.path.join(dirname, 'demo.bdf')
        op2_filename = os.path.join(dirname, 'demo.op2')
        vtu_filename = os.path.join(dirname, 'demo.vtu')
        nastran_to_vtk(bdf_filename, op2_filename, vtu_filename, log_level='error')

    def test_gui_vtk1_elements_01(self):
        """tests forces/pressure in SOL 101 using an op2 model object"""
        op2_filename = MODEL_PATH / 'elements' / 'static_elements.op2'
        vtu_filename = MODEL_PATH / 'elements' / 'static_elements0.vtu'
        vtk_filename = MODEL_PATH / 'elements' / 'static_elements.vtk'
        model = read_op2(op2_filename, load_geometry=True, combine=False, debug=False)
        nastran_to_vtk(model, model, vtu_filename, log_level='error')
        nastran_to_vtk(model, model, vtk_filename, log_level='error')

    def test_gui_vtk2_elements_01(self):
        """tests forces/pressure in SOL 101 using a Path object"""
        op2_filename = MODEL_PATH / 'elements' / 'static_elements.op2'
        vtu_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements9.vtu')
        nastran_to_vtk(op2_filename, op2_filename, vtu_filename, compression_level=9)

        vtu_filename = MODEL_PATH / 'elements' / 'static_elements0.vtu'
        nastran_to_vtk(op2_filename, op2_filename, vtu_filename, compression_level=0)

    def test_gui_vtk_complex_legacy(self):
        """
        tests vtu/vtk export of a SOL 111 model (complex results)

        Tests:
         - complex cases are split into '_real'/'_imag' arrays
         - the vtu file matches the in-memory grid
         - the first displacement matches the OP2 exactly (tol=0.0)
         - the legacy *.vtk writes to the requested filename
         - the source GUI grid is not modified by the export
        """
        from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'freq_solid_shell_bar.op2'
        with tempfile.TemporaryDirectory() as dirname:
            vtu_filename = os.path.join(dirname, 'freq.vtu')
            vtk_filename = os.path.join(dirname, 'freq.vtk')
            vtk_ugrid = nastran_to_vtk(op2_filename, op2_filename, vtu_filename, log_level='error')
            nastran_to_vtk(op2_filename, op2_filename, vtk_filename, log_level='error')
            assert os.path.exists(vtk_filename), os.listdir(dirname)

            reader = vtkXMLUnstructuredGridReader()
            reader.SetFileName(vtu_filename)
            reader.Update()
            out = reader.GetOutput()
            point_data = out.GetPointData()
            cell_data = out.GetCellData()
            assert point_data.GetNumberOfArrays() == vtk_ugrid.GetPointData().GetNumberOfArrays()
            assert cell_data.GetNumberOfArrays() == vtk_ugrid.GetCellData().GetNumberOfArrays()

            names = [point_data.GetArrayName(i) for i in range(point_data.GetNumberOfArrays())]
            real_names = [name for name in names
                          if 'Displacement' in name and name.endswith('_real')]
            assert len(real_names) > 0, names
            real = vtk_to_numpy(point_data.GetArray(real_names[0]))
            imag = vtk_to_numpy(point_data.GetArray(real_names[0][:-5] + '_imag'))

        model = read_op2(op2_filename, debug=None)
        disp = model.displacements[1].data[0, :, :3]
        assert np.array_equal(real, disp.real)
        assert np.array_equal(imag, disp.imag)

        gui = NastranGUI()
        set_log_level(gui.log, 'ERROR')
        gui.load_nastran_geometry(op2_filename)
        gui.load_nastran_results(op2_filename)
        narrays0 = gui.grid.GetPointData().GetNumberOfArrays() + gui.grid.GetCellData().GetNumberOfArrays()
        vtk_ugrid = get_results_ugrid(gui)
        assert vtk_ugrid.GetCellData().GetNumberOfArrays() > 0
        narrays = gui.grid.GetPointData().GetNumberOfArrays() + gui.grid.GetCellData().GetNumberOfArrays()
        assert narrays == narrays0, (narrays, narrays0)

    def test_bdf_op2_64_bit(self):
        """
        checks d173.bdf, which tests MSC Nastran 64-bit without the
        op2.is_interlaced flag
        """
        dirname = MODEL_PATH / 'msc' / '64_bit'
        bdf_filename = os.path.join(dirname, 'd173.bdf')
        op2_filename = os.path.join(dirname, 'd173.op2')
        vtk_filename = os.path.join(dirname, 'd173.vtu')
        nastran_to_vtk(bdf_filename, op2_filename, vtk_filename)

    def test_gui_elements_01_missing_eids(self):
        """
        same as test_gui_elements_01 except missing a single:
         -
        """
        bdf_filename = MODEL_PATH / 'elements' / 'static_elements.bdf'
        op2_filename = MODEL_PATH / 'elements' / 'static_elements.op2'
        model = read_bdf(bdf_filename)
        test = NastranGUI()
        test.load_nastran_geometry(model)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 62, len(test.result_cases)
        else:
            assert len(test.result_cases) == 62, len(test.result_cases)

        test.load_nastran_results(op2_filename)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 251, len(test.result_cases)  # +beam/rod/shear stress/strain/force
        else:
            assert USE_OLD_TERMS
            assert len(test.result_cases) == -1, len(test.result_cases)  # new terms; ???

    def _test_gui_elements_01b(self):  # pragma: no cover
        bdf_filename = MODEL_PATH / 'elements' / 'static_elements.bdf'
        op2_filename = MODEL_PATH / 'elements' / 'static_elements.op2'
        #model = read_bdf(bdf_filename)
        model = BDF()
        model.disable_cards(['CHEXA', 'CTETRA', 'CPENTA',
                             'CROD', 'PLOTEL', 'CBAR', 'CBEAM', 'CTRIA3', 'CQUAD4', 'CQUADR', 'CTRIAR',
                             'CQUAD8', 'CTRIA6', 'CSHEAR', 'CTUBE',
                             'CONM2', 'CVISC',  # 'CONROD',
                             'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4', 'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4',

                             'PLOAD1', 'PLOAD2', 'PLOAD4',
                             ])
        model.read_bdf(bdf_filename)
        #print(model.elements)
        test2 = NastranGUI()
        test2.stop_on_failure = False
        test2.load_nastran_geometry(model)
        assert len(test2.result_cases) == 5, len(test2.result_cases)
        test2.load_nastran_results(op2_filename)
        #print(test2.result_cases[27])
        #print(test2.write_result_cases())

        nresults = get_nreal_nresults(
            test2,
            nspc_force=1, nmpc_force=1, nload_vectors=1,
            ndisplacement=1, neigenvectors=0,
            #nspring_stress=0, nspring_strain=0, nspring_force=0,
            #ncrod_stress=0, ctube_stress=0, nconrod_stress=0,
            ncrod_strain=0, ctube_strain=1, nconrod_strain=1,
            nbar_stress=0, nbar_strain=1, nbar_force=0,
            #nbeam_stress=1, nbeam_strain=1, nbeam_force=0,
            nplate_stress=1, nplate_strain=1, nplate_force=0,
            nshear_stress=1, nshear_strain=0, nshear_force=0,
            #ncomposite_layers=0, ncomposite_plate_stress=1, ncomposite_plate_strain=1,
            nsolid_stress=0, nsolid_strain=1,
            nabs_stress=1, nabs_strain=1,
            nstrain_energy=1, ngrid_point_forces=1)

        if USE_OLD_TERMS:
            assert len(test2.result_cases) == 105, len(test2.result_cases)
        else:
            assert len(test2.result_cases) == 125, len(test2.result_cases)  # wrong

    def test_gui_elements_02(self):
        """tests a large number of elements and results in SOL 101"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)

        assert len(test.result_cases) == 57, len(test.result_cases)

        test.load_nastran_results(op2_filename)
        assert len(test.result_cases) == 246, len(test.result_cases)  # +beam/rod/shear stress/strain/force

        #test = NastranGUI()
        test.settings.nastran_settings.create_coords = False
        test.settings.nastran_settings.is_bar_axes = False
        test.settings.nastran_settings.is_3d_bars = False
        test.settings.nastran_settings.is_3d_bars_update = False
        test.settings.nastran_settings.is_element_quality = False
        test.settings.nastran_settings.is_properties = False
        test.load_nastran_geometry(op2_filename)

    def test_gui_elements_missing_pcomp_subcase(self):
        dirname = MODEL_PATH / 'bugs' / 'flat_plate_pcomp_test'
        op2_filename = dirname / 'flat_plate_tip_loads_mixed_2cases.op2'
        test = NastranGUI()
        #test.stop_on_failure = False
        test.load_nastran_geometry(op2_filename)
        assert len(test.result_cases) == 58, len(test.result_cases)

        test.load_nastran_results(op2_filename)
        if USE_OLD_TERMS:
            assert len(test.result_cases) == 120, len(test.result_cases)  # old terms
        else:
            assert len(test.result_cases) == 120, len(test.result_cases)  # new terms

    def test_gui_elements_03(self):
        """tests a large number of elements and results in SOL 103-modes"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'modes_elements.bdf')
        op2_filename = MODEL_PATH / 'elements' / 'modes_elements.op2'
        test = NastranGUI()
        #test.stop_on_failure = False
        test.load_nastran_geometry(op2_filename)
        assert len(test.result_cases) == 56, len(test.result_cases)

        test.load_nastran_results(op2_filename)

        #junk_filename = r'C:\NASA\m4\formats\git\pyNastran\models\bwb\old.txt'
        #junk_filename = r'C:\NASA\m4\formats\git\pyNastran\models\bwb\new.txt'
        #with open(junk_filename, 'w') as fobj:
            #for key, value in test.result_cases.items():
                #fobj.write(f'{key}: {value}\n')

        if USE_OLD_TERMS:
            # 503 before ONRGY2 (PARAM,OUMU unit kinetic energy) was read as
            # unit_kinetic_energy; it was a second strain energy subcase,
            # which added 3 fake modes (21 cases each).  Now it's 3 modes x
            # (Unit Kinetic Energy, Percent of Total Unit Kinetic, Density)
            assert len(test.result_cases) == 593, len(test.result_cases)  # +beam/rod/shear stress/strain/force
            names = [name for unused_obj, (unused_i, name) in test.result_cases.values()]
            assert names.count('Unit Kinetic Energy') == 3, names.count('Unit Kinetic Energy')
            assert names.count('Strain Energy') == 3, names.count('Strain Energy')
        else:
            assert USE_OLD_TERMS

        #test.create_groups_by_property_id()
        # no active result after loading (icase=-1) -> no groups
        assert test.create_groups_by_visible_result() == 0

        # an integer ('%i') centroidal result -> one group per value
        # (PropertyID is '%.0f', so it's rejected)
        test.icase = [icase for icase, (unused_obj, (unused_i, name)) in test.result_cases.items()
                      if name == 'ElementID'][0]
        assert test.create_groups_by_visible_result() > 0

    def test_gui_kinetic_energy(self):
        """
        Tests the kinetic energy results (OEKE1, ONRGY2/PARAM,OUMU) in the GUI

        Exact (float32) checks on modes_elements_ese_sort2:
         - 'Kinetic Energy' and 'Unit Kinetic Energy' (+ percent, density)
           are made next to 'Strain Energy' in an 'Energy' folder
         - the shown element values are the OP2's (by element id)
        """
        op2_filename = MODEL_PATH / 'elements' / 'modes_elements_ese_sort2.op2'
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)
        model = read_op2(op2_filename, debug=None)

        titles = {name: obj for obj, (unused_i, name) in test.result_cases.values()}
        for name in ['Strain Energy', 'Kinetic Energy', 'Percent of Total Kinetic',
                     'Kinetic Energy Density', 'Unit Kinetic Energy',
                     'Percent of Total Unit Kinetic', 'Unit Kinetic Energy Density']:
            assert name in titles, (name, sorted(str(key) for key in titles))

        def walk(nodes):
            for name, icase, children in nodes:
                yield name, icase, children
                yield from walk(children)
        folders = {name: children for name, icase, children in walk(test.get_form())
                   if icase is None}
        assert 'Energy' in folders, list(folders)
        sub_folders = [name for name, icase, unused_children in folders['Energy']
                       if icase is None]
        assert sub_folders == ['Kinetic Energy', 'Unit Kinetic Energy'], sub_folders

        # the first 'Kinetic Energy' case is the first time step
        for name, results in [('Kinetic Energy', model.op2_results.kinetic_energy),
                              ('Unit Kinetic Energy', model.op2_results.unit_kinetic_energy)]:
            icase = [icasei for icasei, (unused_obj, (unused_i, namei))
                     in test.result_cases.items() if namei == name][0]
            obj, (i, unused_name) = test.result_cases[icase]
            fringe = obj.get_fringe_result(i, name)
            nchecked = 0
            for table in results.get_table_types(include_class=False):
                for case in getattr(results, table).values():
                    itotal = np.where(case.element[0, :] == 100000000)[0][0]
                    eids = case.element[0, :itotal]
                    ieids = np.searchsorted(test.element_ids, eids)
                    np.testing.assert_array_equal(fringe[ieids], case.data[0, :itotal, 0])
                    nchecked += len(eids)
            assert nchecked > 0, name

    def test_gui_elements_04(self):
        """tests a large number of elements and results in SOL 108-freq"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'freq_elements.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'elements', 'freq_elements.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)
        icase = 33
        name = 'Normal'
        subcase_id = -1
        test.set_normal_result(icase, name, subcase_id)

        test.setup_fake_text_actors()
        icase = 0
        icase2 = icase + 1
        while icase2 < len(test.result_cases):
            #test.on_cycle_results(case=icase2, show_msg=True)
            unused_result_name = 'dummy'
            test._set_case(unused_result_name, icase2, explicit=False, cycle=False,
                           skip_click_check=False, min_value=None, max_value=None,
                           is_legend_shown=None, show_msg=True)
            icase2 += 1

    def test_gui_elements_05(self):
        """tests a large number of elements and results in SOL 108-freq"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'freq_elements2.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'elements', 'freq_elements2.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_elements_06(self):
        """tests a large number of elements and results in SOL 106-loadstep"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'loadstep_elements.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'elements', 'loadstep_elements.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_elements_07(self):
        """tests a large number of elements and results in SOL 107-complex modes"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'modes_elements.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'elements', 'modes_complex_elements.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_elements_08(self):
        """tests a large number of elements and results in SOL 109-linear time"""
        bdf_filename = os.path.join(MODEL_PATH, 'elements', 'modes_elements.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'elements', 'time_elements.op2')
        test = NastranGUI()
        test.stop_on_failure = False
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_pload_01(self):
        """tests a PLOAD4/CTETRA"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'ctetra.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'unit', 'pload4', 'ctetra.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_pload_02(self):
        """tests a PLOAD4/CHEXA"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'chexa.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'unit', 'pload4', 'chexa.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_pload_03(self):
        """tests a PLOAD4/CPENTA"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'cpenta.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'unit', 'pload4', 'cpenta.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_pload_04(self):
        """tests a PLOAD4/CQUAD4"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'cquad4.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'unit', 'pload4', 'cquad4.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_pload_05(self):
        """tests a PLOAD4/CTRIA3"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'ctria3.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'unit', 'pload4', 'ctria3.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    #def test_gui_pload_06(self):
        #"""tests a PLOAD1/CBAR"""
        #bdf_filename = os.path.join(MODEL_PATH, 'elements', 'pload1.bdf')
        #op2_filename = os.path.join(MODEL_PATH, 'unit', 'pload4', 'pload1.op2')
        #test = NastranGUI()
        #test.load_nastran_geometry(op2_filename)
        #test.load_nastran_results(op2_filename)

    #def test_gui_bar_rod(self):
        #"""tests a PBARL/ROD"""
        #bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_rod.bdf')
        #test = NastranGUI()
        #test.load_nastran_geometry(bdf_filename)

    #def test_gui_bar_tube2(self):
    def test_gui_bar_tube(self):
        """tests a PBARL/TUBE"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_tube.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_chan(self):
        """tests a PBARL/CHAN"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_chan.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        test.on_pan_left(None)
        test.on_pan_right(None)
        test.on_pan_up(None)
        test.on_pan_down(None)
        test.on_increase_magnification()
        test.on_decrease_magnification()
        test.zoom(1.2)
        test.on_rotate_clockwise()
        test.on_rotate_cclockwise()
        test.rotate(15.0)
        test.set_focal_point([0., 1., 2.])
        test.export_case_data(icases=[0, 1])

        test.update_camera('+x')
        test.update_camera('-x')
        test.update_camera('+y')
        test.update_camera('-y')
        test.update_camera('+z')
        test.update_camera('-z')
        test._update_camera()
        camera_data = test.get_camera_data()
        test.on_set_camera_data(camera_data, show_log=True)

        csv_filename = os.path.join(MODEL_PATH, 'custom_geom.csv')
        test.on_load_user_geom(csv_filename=csv_filename, name=None, color=None)

        stl_filename = os.path.join(STL_PATH, 'sphere.stl')
        test.on_load_user_geom(csv_filename=stl_filename, name=None, color=None)
        test.clear_labels()
        test.reset_labels()

        with open('xyz1.csv', 'w') as xyz_file:
            xyz_file.write('1., 2., 3.\n')
            xyz_file.write('4., 5., 6.\n')
        csv_filename = 'xyz1.csv' # os.path.join(MODEL_PATH, 'xyz1.csv')
        test.on_load_csv_points(csv_filename=csv_filename, name=None, color=None)
        os.remove(csv_filename)

        with open('xyz2.csv', 'w') as xyz_file:
            xyz_file.write('10., 20., 30.')
        csv_filename = 'xyz2.csv' # os.path.join(MODEL_PATH, 'xyz2.csv')
        test.on_load_csv_points(csv_filename=csv_filename, name=None, color=None)
        os.remove(csv_filename)

        #test.on_wireframe()
        #test.on_surface()

        os.remove('0_NodeID.csv')
        os.remove('1_ElementID.csv')

        with open('rotate.py', 'w') as pyfile:
            pyfile.write('self.rotate(20.)\n')
        test.on_run_script('rotate.py')
        os.remove('rotate.py')

    def test_gui_screenshot(self):
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_chan.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

        magnify = None

        render_large = vtkRenderLargeImage()
        test.run_vtk = True
        #test.create_corner_axis()

        # faking coordinate system
        axes_actor = vtkAxesActor()
        test.corner_axis = vtkOrientationMarkerWidget()
        test.corner_axis.SetOrientationMarker(axes_actor)

        #test.on_take_screenshot(fname='chan.png', magnify=None, show_msg=True)
        out = test.tool_actions._screenshot_setup(magnify, render_large)
        line_widths0, point_sizes0, coord_scale0, coord_text_scale0, linewidth0, fake_axes_actor, magnify = out
        test.tool_actions._screenshot_teardown(
            line_widths0, point_sizes0, coord_scale0, coord_text_scale0, linewidth0, axes_actor)

    def test_gui_bar_chan1(self):
        """tests a PBARL/CHAN1"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_chan1.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
    #def test_gui_bar_chan2(self):

    def test_gui_bar_bar(self):
        """tests a PBARL/BAR"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_bar.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_box(self):
        """tests a PBARL/BOX"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_box.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_z(self):
        """tests a PBARL/Z"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_z.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_t(self):
        """tests a PBARL/T"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_t.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_t1(self):
        """tests a PBARL/T1"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_t1.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        str(test.geometry_properties)

        T1z = deepcopy(test.geometry_properties['T1_z'])
        T1z.line_width = 4
        T1z.color = (255, 0, 0)
        T1z.opacity = 0.6
        T1z.bar_scale = 0.20
        test.edit_geometry_properties_obj.on_update_geometry_properties({'T1_z': T1z}, name=None, write_log=True)
        test.edit_geometry_properties_obj.on_update_geometry_properties({'T1_z': T1z}, name='T1_z', write_log=True)

    def test_gui_bar_t2(self):
        """tests a PBARL/T2"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_t2.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_hexa(self):
        """tests a PBARL/HEXA"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_hexa.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_hat(self):
        """tests a PBARL/HAT"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_hat.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_i(self):
        """tests a PBARL/I"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_i.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_i1(self):
        """tests a PBARL/I1"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_i1.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_bar_h(self):
        """tests a PBARL/H"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbarl_h.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_beam_l(self):
        """tests a PBEAML/L"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'pbeaml_l.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        total_length = test.model.get_length_breakdown()[100]
        # eid 10: 50 between the grids; eid 11: between the offset ends
        # (0, 0, 0) + (-5, 0, 20) and (50, 0, 0) + (0, 0, 30)
        assert np.allclose(total_length, 50. + np.hypot(55., 10.)), total_length

    def test_gui_thermal_01(self):
        """tests thermal"""
        #bdf_filename = os.path.join(MODEL_PATH, 'thermal', 'thermal_test_153.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'thermal', 'thermal_test_153.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_thermal_02(self):
        """tests thermal"""
        bdf_filename = os.path.join(MODEL_PATH, 'thermal', 'hd15901.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'thermal', 'hd15901.op2')
        test = NastranGUI()
        with self.assertRaises(DuplicateIDsError):
            test.load_nastran_geometry(op2_filename)
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_thermal_03(self):
        """tests thermal"""
        #bdf_filename = os.path.join(MODEL_PATH, 'other', 'hd15306.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'other', 'hd15306.op2')
        test = NastranGUI()
        test.load_nastran_geometry(op2_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_pcomp_01(self):
        """tests composite von mises cquad4"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'pcomp', 'pcomp_cquad4.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'unit', 'pcomp', 'pcomp_cquad4.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_pcomp_02(self):
        """tests composite von mises ctria3"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'pcomp', 'pcomp_ctria3.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'unit', 'pcomp', 'pcomp_ctria3.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_superelement_1(self):
        """tests flyswatter"""
        dirname = MODEL_PATH / 'superelements' / 'flyswatter'
        bdf_filename = dirname / 'flyswatter_renumber.bdf'
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        #test.load_nastran_results(op2_filename)

    def test_gui_superelement_2(self):
        """tests superelement mirror/shift/renumber"""
        bdf_filename = os.path.join(MODEL_PATH, 'superelements', 'see103q4.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        os.remove('spike.bdf')
        os.remove('super_12.bdf')
        os.remove('super_13.bdf')
        os.remove('super_15.bdf')

    def test_gui_superelement_code_generated(self):
        """Code-generated GUI superelement tests: parent-defined entities & overlapping-ID PARTs."""
        import tempfile
        from pyNastran.bdf.field_writer_8 import print_card_8
        cord_str = print_card_8(['CORD2R', 10, 0, 0., 0., 0., 0., 0., 1., 1., 0., 0.])
        deck_parent = f'''SOL 101
CEND
SUPER = ALL
BEGIN BULK
GRID, 1, 0, 0., 0., 0.
GRID, 2, 0, 1., 0., 0.
GRID, 5, 0, 99., 99., 99.
{cord_str}PSHELL, 1, 1, 0.1
MAT1, 1, 3.e7, , 0.3, 0.2
BEGIN SUPER=10
GRID, 3, 10, 1., 1., 0.
GRID, 4, 10, 0., 1., 0.
GRID, 5, 10, 0., 2., 0.
GRID, 6, 10, 1., 2., 0.
CQUAD4, 100, 1, 1, 2, 3, 4
CQUAD4, 101, 1, 4, 3, 6, 5
ENDDATA
'''
        deck_overlap = '''SOL 101
CEND
SUPER = ALL
BEGIN BULK
GRID, 1, 0, 0., 0., 0.
GRID, 2, 0, 1., 0., 0.
GRID, 3, 0, 1., 1., 0.
GRID, 4, 0, 0., 1., 0.
CQUAD4, 1, 1, 1, 2, 3, 4
PSHELL, 1, 1, 0.1
MAT1, 1, 3.e7, , 0.3, 0.1
SECONCT, 0, 10, 1e-4, YES
, 2, 1, 3, 4
SETREE, 0, 10
BEGIN SUPER=10 LABEL=WING_IN
GRID, 1, 0, 1., 0., 0.
GRID, 2, 0, 2., 0., 0.
GRID, 3, 0, 2., 1., 0.
GRID, 4, 0, 1., 1., 0.
CQUAD4, 1, 10, 1, 2, 3, 4
PSHELL, 10, 10, 0.2
MAT1, 10, 3.e7, , 0.3, 0.1
ENDDATA
'''
        with tempfile.TemporaryDirectory() as tmp:
            try:
                p1 = os.path.join(tmp, 'se_parent.bdf')
                with open(p1, 'w') as f:
                    f.write(deck_parent)
                gui1 = NastranGUI()
                gui1.load_nastran_geometry(p1)
                self.assertEqual(gui1.nnodes, 7)
                self.assertEqual(gui1.nelements, 2)

                p2 = os.path.join(tmp, 'se_overlap.bdf')
                with open(p2, 'w') as f:
                    f.write(deck_overlap)
                gui2 = NastranGUI()
                gui2.load_nastran_geometry(p2)
                self.assertEqual(gui2.nnodes, 8)
                self.assertEqual(gui2.nelements, 2)
            finally:
                if os.path.exists('spike.bdf'):
                    os.remove('spike.bdf')

    def test_gui_dvprel(self):
        """tests dvprel"""
        bdf_filename = os.path.join(MODEL_PATH, 'other', 'dofm12.bdf')
        #op2_filename = os.path.join(MODEL_PATH, 'other', 'dofm12.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        #test.load_nastran_results(op2_filename)

    def test_gui_optimization_mcpads4(self):
        """tests mcpads4.bdf, which tests *.des and convergence"""
        bdf_filename = os.path.join(MODEL_PATH, 'other', 'mcpads4.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'other', 'mcpads4.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_patran(self):
        """tests patran format"""
        bdf_filename = os.path.join(MODEL_PATH, 'patran_fmt', '0012_20.bdf')
        nod_filename = os.path.join(MODEL_PATH, 'patran_fmt', 'normals.nod')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(nod_filename)

    def test_gui_patran2(self):
        """tests patran format"""
        bdf_filename = os.path.join(MODEL_PATH, 'patran_fmt', '0012_20.bdf')
        nod_filename = os.path.join(MODEL_PATH, 'patran_fmt', 'normals.nod')
        test = NastranGUI()
        test.on_load_geometry(bdf_filename, geometry_format='nastran', stop_on_failure=True)
        test.on_load_custom_results(out_filename=nod_filename, restype='Patran_nod')

    def test_gui_axi(self):
        """tests axisymmetric elements"""
        bdf_filename = os.path.join(MODEL_PATH, 'axisymmetric', 'model.bdf')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)

    def test_gui_ogs(self):
        """
        tests ogs.op2:
         - GridPointSurfaceStressesArray
        """
        bdf_filename = os.path.join(MODEL_PATH, 'ogs', 'ogs.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'ogs', 'ogs.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)

    def test_gui_bdf_op2_other_23(self):
        """
        tests ehbus69.op2:
         - RealBush1DStressArray
         - GridPointStressesVolumeDirectArray
         - GridPointStressesVolumePrincipalArray
         - GridPointStressesSurfaceDiscontinutiesArray
        """
        # TODO: support these results...
        bdf_filename = os.path.join(MODEL_PATH, 'other', 'ehbus69.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'other', 'ehbus69.op2')
        test = NastranGUI()
        test.load_nastran_geometry(bdf_filename)
        test.load_nastran_results(op2_filename)


class TestBeams3dGui(unittest.TestCase):
    """3D PBARL/PBEAML sections (beams3d imports vtk, so this lives in a gui test)"""
    def test_3d_section_axis_placement(self):
        """
        The 3D PBARL/PBEAML sections (pyNastranGUI, *_faces) put the element
        axis where Nastran does: the centroid for a CBAR (origin='centroid')
        and the shear center for a CBEAM (origin='shear_center').  Also: an
        in-memory model (add_* cards) reports its CBEAMs from
        get_card_ids_by_card_types (card_count is only set by read_bdf).

        Tolerances
        ----------
        - outline area vs PBARL.Area(): rel 1e-12 (ROD/TUBE are 17-gons: 3%)
        - every solid rectangle of the shear-center model is inside the
          outline (orientation of the drawn section vs the solved one)
        - centroid/shear center at the origin: 1e-12 of the largest DIM
        - CHAN: textbook e = 3 b^2 tf / (6 b tf + h tw) from the web
          midline (tw != tf), abs 1e-12
        """
        from pyNastran.bdf.cards.elements.beam_connectivity import (
            move_section_origins, _polygon_centroid, chan_faces)
        from pyNastran.bdf.cards.properties.bars import (
            _section_rectangles_walls, section_shear_center)

        def polygon_area(yz: np.ndarray) -> float:
            y = yz[:, 0]
            z = yz[:, 1]
            return abs((y * np.roll(z, -1) - np.roll(y, -1) * z).sum()) / 2.

        def is_inside(yz: np.ndarray, point: np.ndarray) -> bool:
            """even-odd ray casting"""
            y, z = point
            inside = False
            for (y1, z1), (y2, z2) in zip(yz, np.roll(yz, -1, axis=0)):
                if (z1 > z) != (z2 > z):
                    if y < y1 + (z - z1) * (y2 - y1) / (z2 - z1):
                        inside = not inside
            return inside

        sections = {
            'ROD': [0.05], 'TUBE': [0.05, 0.04], 'BAR': [0.05, 0.1],
            'BOX': [0.1, 0.2, 0.01, 0.01],
            'I': [0.2, 0.1, 0.12, 0.01, 0.015, 0.02],
            'I1': [0.045, 0.01, 0.17, 0.2],
            'H': [0.1, 0.02, 0.2, 0.03],
            'CHAN': [0.08, 0.15, 0.012, 0.006],
            'CHAN1': [0.05, 0.004, 0.12, 0.14],
            'T': [0.1, 0.2, 0.015, 0.01],
            'T1': [0.2, 0.1, 0.01, 0.015],
            'T2': [0.05, 0.03, 0.01, 0.008],
            'L': [0.15, 0.08, 0.006, 0.01],
            'Z': [0.045, 0.01, 0.17, 0.2],
            'HEXA': [0.02, 0.1, 0.06],
            'HAT': [0.06, 0.004, 0.08, 0.02],
        }
        assert set(sections) == set(BEAM_SETUP_MAP), set(BEAM_SETUP_MAP) - set(sections)
        model = BDF(debug=None)
        model.add_mat1(1, 7e10, 2.7e10, None)
        for pid, (beam_type, dim) in enumerate(sections.items(), start=1):
            atol = 1e-12 * max(dim)
            unused_faces, points1, points2 = BEAM_SETUP_MAP[beam_type](dim, dim)
            area = model.add_pbarl(pid, 1, beam_type, dim).Area()
            if beam_type not in ('ROD', 'TUBE', 'BOX'):  # single perimeter
                outline = points1[:, 1:] - _polygon_centroid(points1[:, 1:])
                assert np.allclose(polygon_area(outline), area, rtol=1e-12), beam_type
            if beam_type not in ('ROD', 'TUBE', 'BAR', 'BOX', 'H', 'I1', 'Z', 'HEXA'):
                rects = np.array(_section_rectangles_walls(beam_type, dim)[0])
                rect_area = (rects[:, 1] - rects[:, 0]) * (rects[:, 3] - rects[:, 2])
                yc = (rect_area * (rects[:, 0] + rects[:, 1])).sum() / (2. * area)
                zc = (rect_area * (rects[:, 2] + rects[:, 3])).sum() / (2. * area)
                for y0, y1, z0, z1 in rects:
                    for fy, fz in ((0.5, 0.5), (0.1, 0.1), (0.9, 0.9), (0.1, 0.9), (0.9, 0.1)):
                        point = [y0 + fy * (y1 - y0) - yc, z0 + fz * (z1 - z0) - zc]
                        assert is_inside(outline, point), (beam_type, point)

            for origin in ('centroid', 'shear_center'):
                p1, p2 = move_section_origins(beam_type, points1, points2, dim, dim, origin=origin)
                expected = [0., 0.]
                if origin == 'shear_center':
                    # centroid relative to the shear center
                    expected = -section_shear_center(beam_type, dim)
                for points in (p1, p2):
                    if beam_type in ('ROD', 'TUBE', 'BAR', 'BOX'):
                        # doubly symmetric; the circles repeat their first point
                        centroid = (points[:, 1:].min(axis=0) + points[:, 1:].max(axis=0)) / 2.
                    else:
                        centroid = _polygon_centroid(points[:, 1:])
                    assert np.allclose(centroid, expected, rtol=0., atol=atol), (
                        beam_type, origin, centroid, expected)

        # CHAN on a CBEAM: the shear center is e behind the web midline
        bflange, hall, tweb, tflange = dim = [0.08, 0.15, 0.012, 0.006]
        b = bflange - tweb / 2.
        h = hall - tflange
        e = 3. * b**2 * tflange / (6. * b * tflange + h * tweb)
        xform = np.eye(3)
        zero = np.zeros(3)
        unused_faces, points = chan_faces(zero, np.array([1., 0., 0.]), xform, dim, dim,
                                          origin='shear_center')
        np.testing.assert_allclose(points[:, 2].min(), e - tweb / 2., atol=1e-12)
        np.testing.assert_allclose(points[:, 2].max(), e - tweb / 2. + bflange, atol=1e-12)
        np.testing.assert_allclose([points[:, 1].min(), points[:, 1].max()],
                                   [-hall / 2., hall / 2.], atol=1e-12)
        with self.assertRaises(ValueError):
            chan_faces(zero, zero, xform, dim, dim, origin='bad')

        model = BDF(debug=None)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_cbeam(10, 1, [1, 2], [0., 1., 0.], None)
        out = model.get_card_ids_by_card_types(['CBAR', 'CBEAM'])
        self.assertEqual(out, {'CBAR': [], 'CBEAM': [10]})

    def test_3d_cbend_faces(self):
        """tests bend_faces for hollow (t > 0) and solid (t == 0) curved pipes"""
        from pyNastran.bdf.cards.elements.beam_connectivity import bend_faces

        center = np.array([0., 0., 0.])
        r_a = np.array([1., 0., 0.])
        z_axis = np.array([0., 0., 1.])
        radius_centroid = 10.0
        theta_b = np.pi / 2.
        rm = 1.0
        t = 0.2
        zc = 0.5

        # hollow pipe (FSI=1-6, t > 0)
        faces, points, npoints = bend_faces(
            center, r_a, z_axis, radius_centroid, theta_b, rm, t, zc=zc,
            narc=17, ntheta=17)
        self.assertEqual(npoints, 2 * 17 * 17)
        self.assertEqual(points.shape, (npoints, 3))
        self.assertEqual(faces.min(), 0)
        self.assertEqual(faces.max(), npoints - 1)
        # outer and inner radii from the centroid arc
        nouter = 17 * 17
        outer = points[:nouter].reshape(17, 17, 3)
        inner = points[nouter:].reshape(17, 17, 3)
        phi = np.linspace(0., theta_b, 17)
        arc_centers = np.column_stack([
            radius_centroid * np.cos(phi),
            radius_centroid * np.sin(phi),
            np.full(17, zc),
        ])
        dist_out = np.linalg.norm(outer - arc_centers[:, None, :], axis=2)
        dist_in = np.linalg.norm(inner - arc_centers[:, None, :], axis=2)
        np.testing.assert_allclose(dist_out, rm + t / 2., atol=1e-12)
        np.testing.assert_allclose(dist_in, rm - t / 2., atol=1e-12)

        # solid circular bend (FSI=1, t == 0)
        faces_s, points_s, npoints_s = bend_faces(
            center, r_a, z_axis, radius_centroid, theta_b, rm, 0.0, zc=zc,
            narc=17, ntheta=17)
        self.assertEqual(npoints_s, 17 * 17)
        self.assertEqual(points_s.shape, (npoints_s, 3))
        max_idx = max(max(face) for face in faces_s)
        min_idx = min(min(face) for face in faces_s)
        self.assertEqual(min_idx, 0)
        self.assertEqual(max_idx, npoints_s - 1)
        dist_solid = np.linalg.norm(
            points_s.reshape(17, 17, 3) - arc_centers[:, None, :], axis=2)
        np.testing.assert_allclose(dist_solid, rm, atol=1e-12)

    def test_3d_cbend_gui(self):
        """
        Tests 3D CBEND/PBEND visualization in the GUI for all pipe FSI=1-6
        (hollow and solid t=0), GEOM=1-4 (both G0 and X vector), RC/ZC offsets,
        general-section PBEND (axes only), beams3d helpers, and deformed updates.
        """
        from pyNastran.bdf.cards.properties.bars import PBEND
        from pyNastran.converters.nastran.gui.beams3d import (
            get_beam_sections_map, create_3d_beams, update_3d_beams)

        model = BDF(debug=None)
        model.add_mat1(1, 3.0e7, None, 0.3, rho=0.283)

        # 90-degree arc of radius 10 in XY plane: GA=(10,0,0), GB=(0,10,0), center=(0,0,0)
        model.add_grid(1, [10., 0., 0.])
        model.add_grid(2, [0., 10., 0.])
        model.add_grid(3, [0., 0., 0.])    # G0 = center of curvature (GEOM=1)
        model.add_grid(4, [10., 10., 0.])  # G0 = tangent point / outside chord (GEOM=2/3/4)

        # FSI=1..6 hollow pipes + FSI=1 solid pipe (t=0), covering GEOM=1..4 and G0/X
        pbend_specs = [
            # (eid, pid, fsi, rm, t, rb, theta_b, rc, zc, g0, x, geom)
            (101, 101, 1, 1.0, 0.2, None, None, 0.0, 0.0, 3, None, 1),          # FSI=1, GEOM=1, G0
            (102, 102, 2, 1.0, 0.2, None, None, 0.5, 0.2, None, [0., 1., 0.], 2),  # FSI=2, GEOM=2, X, RC/ZC
            (103, 103, 3, 1.0, 0.2, 10.0, None, 0.0, 0.0, 4, None, 3),          # FSI=3, GEOM=3, G0
            (104, 104, 4, 1.0, 0.2, None, 90.0, 0.0, 0.0, None, [1., 1., 0.], 4),  # FSI=4, GEOM=4, X
            (105, 105, 5, 1.0, 0.2, None, None, 0.0, 0.0, None, [-1., 0., 0.], 1),  # FSI=5, GEOM=1, X
            (106, 106, 6, 1.0, 0.2, None, 90.0, 0.0, 0.0, 4, None, 4),          # FSI=6, GEOM=4, G0
            (107, 107, 1, 0.8, 0.0, None, None, 0.0, 0.0, 3, None, 1),          # FSI=1, solid t=0
        ]
        for eid, pid, fsi, rm, t, rb, theta_b, rc, zc, g0, x, geom in pbend_specs:
            prop = PBEND.add_beam_type_2(pid, 1, fsi=fsi, rm=rm, t=t,
                                         rb=rb, theta_b=theta_b, rc=rc, zc=zc)
            model._add_methods.add_property_object(prop)
            model.add_cbend(eid, pid, [1, 2], g0, x, geom)

        # general-section PBEND (is_pipe=False): gets orientation axes, no 3D pipe cell
        prop_gen = PBEND.add_beam_type_1(201, 1, A=1.5, i1=0.5, i2=0.5, j=1.0)
        model._add_methods.add_property_object(prop_gen)
        model.add_cbend(201, 201, [1, 2], 3, None, 1)
        model.cross_reference()

        test = NastranGUI()
        test.log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        test.load_nastran_geometry(model)

        # all 8 CBENDs loaded into the main mesh (including X-vector CBENDs)
        self.assertEqual(len(test.eid_map), 8)
        self.assertIn('3d_bars', test.alt_grids)
        self.assertIn('BEND_y', test.alt_grids)
        self.assertIn('BEND_z', test.alt_grids)
        self.assertIn('bend_y', test.alt_grids)
        self.assertIn('bend_z', test.alt_grids)
        self.assertEqual(group_of('BEND_y', rules=NASTRAN_GROUP_RULES), 'Bar Axes')

        ugrid = test.alt_grids['3d_bars']
        # 6 hollow pipes (2*17*17 pts each) + 1 solid pipe (17*17 pts)
        expected_ncells = 7
        expected_npoints = 6 * (2 * 17 * 17) + 1 * (17 * 17)
        self.assertEqual(ugrid.GetNumberOfCells(), expected_ncells)
        self.assertEqual(ugrid.GetNumberOfPoints(), expected_npoints)

        # deformed update via follower_function (small shift + extreme deformation fallback)
        pts0 = vtk_to_numpy(ugrid.GetPoints().GetData()).copy()
        follower = test.follower_functions['3d_bars']
        nodes_shifted = test.xyz_cid0.copy() + np.array([1.0, 2.0, 3.0], dtype='float32')
        follower(test.nid_map, ugrid, ugrid.GetPoints(), nodes_shifted)
        pts_shifted = vtk_to_numpy(ugrid.GetPoints().GetData())
        np.testing.assert_allclose(pts_shifted, pts0 + np.array([1.0, 2.0, 3.0]), atol=1e-4)

        # extreme chord stretch breaks GEOM=3 (|AB|/2 > RB-RC); fallback must not crash
        nodes_stretched = test.xyz_cid0.copy()
        nodes_stretched[0, 0] += 100.0
        follower(test.nid_map, ugrid, ugrid.GetPoints(), nodes_stretched)
        self.assertEqual(ugrid.GetNumberOfPoints(), expected_npoints)

        # beams3d helpers also support CBEND/PBEND
        all_eids = [spec[0] for spec in pbend_specs] + [201]
        pid_map = get_beam_sections_map(model, all_eids)
        self.assertEqual(sorted(pid_map.keys()), [spec[1] for spec in pbend_specs])
        ugrid2 = create_3d_beams(model, pid_map)
        self.assertIsNotNone(ugrid2)
        self.assertEqual(ugrid2.GetNumberOfCells(), expected_ncells)
        self.assertEqual(ugrid2.GetNumberOfPoints(), expected_npoints)
        update_3d_beams(ugrid2, model, pid_map)
        self.assertEqual(ugrid2.GetNumberOfPoints(), expected_npoints)

class TestZaeroGui(unittest.TestCase):
    def test_gui_zaero_model_1(self):
        bdf_filename = MODEL_PATH / 'aero' / 'zona' / 'f16_ma41.bdf'
        warnings: list[str] = []
        test = NastranGUI()
        test.log = SimpleLogger(
            level='warning', encoding='utf-8',
            log_func=lambda typ, filename, lineno, msg: warnings.append(f'{typ}: {msg}'))
        test.load_nastran_geometry(bdf_filename)
        all_spline_warnings = [w for w in warnings if 'all_spline_points' in w]
        self.assertEqual(len(all_spline_warnings), 1, all_spline_warnings)
        self.assertIn('unmirrored nids=[', all_spline_warnings[0])
        self.assertIn('mirrored nids=[', all_spline_warnings[0])
        self.assertIn('ZAERO model: negative NIDs are mirrored half-span nodes', all_spline_warnings[0])

    def test_gui_zona_model_2(self):
        bdf_file = get_zaero_model()
        test = NastranGUI()
        test.log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        test.load_nastran_geometry(bdf_file)

#def test_bottle():  # pragma: no cover
    #"""
    #Tests Nastran GUI loading
    #"""
    #test = NastranGUI()
    #test.load_nastran_geometry('bottle_shell_w_holes_pmc.bdf', '')
    #test.load_nastran_results('bottle_shell_w_holes_pmc.op2', '')

    #keys = test.result_cases.keys()
    #assert (1, 'Stress1', 1, 'centroid', '%.3f') in keys, keys


WINGBOX_BDF_FILENAME = MODEL_PATH / 'wingbox' / 'wingbox_stitched_together-000.bdf'


def check_all_spline_boxes(test: NastranGUI, model: BDF) -> None:
    """
    Checks the combined 'all_spline_boxes' actor (exact):
     - one cell per box that is on a SPLINE and exists on a CAERO
       (union over all splines, so boxes shared by 2 splines count once)
     - it's in the 'Splines' Edit Geometry Properties group
     - each spline's boxes + structure points (and the all_spline_* pair)
       share a merge_name, so they're one row in that menu
    """
    caero_box_ids = np.hstack([caero.box_ids.ravel()
                               for caero in model.caeros.values()])
    spline_box_ids = np.unique(np.hstack([spline.aero_element_ids
                                          for spline in model.splines.values()]))
    nboxes_expected = len(np.intersect1d(spline_box_ids, caero_box_ids))
    grid = test.alt_grids['all_spline_boxes']
    assert grid.GetNumberOfCells() == nboxes_expected, (grid.GetNumberOfCells(), nboxes_expected)
    assert group_of('all_spline_boxes', rules=NASTRAN_GROUP_RULES) == 'Splines'

    props = test.geometry_properties
    assert props['all_spline_boxes'].merge_name == 'all_splines'
    assert props['all_spline_points'].merge_name == 'all_splines'
    for spline_id, spline in model.splines.items():
        merge_name = f"{spline.type.lower().split('_')[0]}_{spline_id}"
        for suffix in ('_boxes', '_structure_points'):
            assert props[merge_name + suffix].merge_name == merge_name, merge_name + suffix


def check_wingbox_groups(groups: dict[str, Any]) -> BDF:
    """
    Checks the groups the GUI made for the wingbox (shared with the
    vectorized BDF loader test):
     - one per property with its Femap title ('PID 2 PSHELL: skin')
     - one per material with its Femap title ('MID 1 MAT1: Al_7075_T73')
     - one per ``$ group:`` comment (elements and nodes)

    Exact: group names, element ids and node ids vs. the BDF

    Returns
    -------
    model : BDF
        the reference model
    """
    model = read_bdf(WINGBOX_BDF_FILENAME, debug=None)
    for name in ['PID 2 PSHELL: skin', 'PID 5 PBUSH: grounding_bush',
                 'MID 1 MAT1: Al_7075_T73', 'MID 2 MAT1: Al_7050',
                 'Skin, pid=2', 'spar1', 'test', 'CBUSH-gnd,pid=5']:
        assert name in groups, (name, list(groups))

    pid_to_eids = model.get_property_id_to_element_ids_map()
    for pid, eids in pid_to_eids.items():
        name = [namei for namei in groups if namei.startswith(f'PID {pid} ')]
        assert len(name) == 1, (pid, name)
        assert np.array_equal(groups[name[0]].element_ids, np.sort(eids)), pid

    skin = groups['Skin, pid=2']
    assert np.array_equal(skin.element_ids, np.arange(1, 1633)), skin.element_ids
    assert np.array_equal(skin.node_ids, model.get_node_ids_with_elements(
        skin.element_ids, return_array=True))
    assert np.array_equal(groups['test'].element_ids, [1633])

    # the PSHELL group matches the comment group for the same elements
    assert np.array_equal(groups['PID 2 PSHELL: skin'].element_ids, skin.element_ids)

    # each material group holds all elements of its properties
    mid_to_pids = model.get_material_id_to_property_ids_map()
    for mid, pids in mid_to_pids.items():
        name = [namei for namei in groups if namei.startswith(f'MID {mid} ')]
        assert len(name) == 1, (mid, name)
        expected = np.unique(np.hstack([pid_to_eids[pid] for pid in pids]))
        assert np.array_equal(groups[name[0]].element_ids, expected), mid
    return model


def assert_result_cases(test: NastranGUI, ncases: int,
                        debug: bool=False) -> None:  # pragma: no cover
    msg = ''
    for i, (obj, name) in test.result_cases.items():
        #if i > 328:
            #break
        msg += f'{i}: {str(obj)}'
    assert isinstance(msg, str)
    ncases_actual = len(test.result_cases)
    if ncases_actual != ncases:
        #print(msg)
        print(f'ncases_actual={ncases_actual}; ncases={ncases}')
        raise RuntimeError(msg)
    if debug:
        assert isinstance(msg, str)
        if hasattr(sys.stdin, 'reconfigure'):
            sys.stdin.reconfigure(encoding='utf-8')
        if hasattr(sys.stdout, 'reconfigure'):
            sys.stdout.reconfigure(encoding='utf-8')
        print(msg)


def get_nreal_nresults_from_model(
        model: BDF,
        ntimes: int=1,
        ndisplacement=0, neigenvectors=0, nspc=0, nmpc=0,
        nstress=0, nstrain=0, nforce=0):  # pragma: no cover
    #cc = model.case_control_deck
    nspring = sum([model.card_count[card] for card in ['CELAS1', 'CELAS2', 'CELAS3', 'CELAS4']])
    nshear = model.card_count['CSHEAR']
    ncrod = model.card_count['CROD']
    ntube = model.card_count['CTUBE']
    nconrod = model.card_count['CONROD']
    #ntri = model.card_count['CTRIA3'] + model.card_count['CTRIA6'] + model.card_count['CTRIAR']
    #nquad = model.card_count['CQUAD4'] + model.card_count['CQUAD8'] + model.card_count['CQUADR']
    nbar = model.card_count['CBAR']
    nbeam = model.card_count['CBEAM']
    ncomposite_layers = 0
    ncomposite_plates = 0
    nplate = 0
    nsolid = 0
    for prop in model.properties.items():
        if prop.type in {'PCOMP', 'PCOMPG'}:
            ncomposite_layers = max(ncomposite_layers, prop.nlayers)
            ncomposite_plates = 1
        elif prop.type == 'PSHELL':
            nplate = 1
        elif prop.type == 'PSOLID':
            nsolid = 1

    test = False
    nresults = get_nreal_nresults(
        test,
        nspc_force=nspc, nmpc_force=nmpc, ndisplacement=ndisplacement,
        neigenvectors=neigenvectors,
        nspring_stress=nspring*nstress, nspring_strain=nspring*nstrain,
        ncrod_stress=ncrod*nstress, ctube_stress=ntube*nstress, nconrod_stress=nconrod*nstress,
        ncrod_strain=ncrod*nstrain, ctube_strain=ntube*nstrain, nconrod_strain=nconrod*nstrain,
        nbar_stress=nbar*nstress, nbar_strain=nbar*nstrain,
        nbeam_stress=nbeam*nstress, nbeam_strain=nbeam*nstrain,
        nplate_stress=nplate*nstress, nplate_strain=nplate*nstrain,
        nshear_stress=nstrain*nstress, nshear_strain=nstrain*nstrain,
        ncomposite_layers=ncomposite_layers,
        ncomposite_plate_stress=ncomposite_plates*nstress,
        ncomposite_plate_strain=ncomposite_plates*nstrain,
        nsolid_stress=nsolid*nstress, nsolid_strain=nsolid*nstrain,
        nbar_force=nbar*nforce, nbeam_force=nbeam*nforce,
        nplate_force=nplate*nforce, nshear_force=nshear*nforce)
    return nresults


def get_nreal_nresults(
        test,
        nspc_force=0,
        nmpc_force=0,
        nload_vectors=0,
        ndisplacement=0,
        neigenvectors=0,
        nspring_stress=0, nspring_strain=0, nspring_force=0,
        ncrod_stress=0, ctube_stress=0, nconrod_stress=0,
        ncrod_strain=0, ctube_strain=0, nconrod_strain=0,
        nbar_stress=0, nbar_strain=0, nbar_force=0,
        nbeam_stress=0, nbeam_strain=0, nbeam_force=0,
        nplate_stress=0, nplate_strain=0, nplate_force=0,
        nshear_stress=0, nshear_strain=0, nshear_force=0,
        ncomposite_layers=0, ncomposite_plate_stress=0, ncomposite_plate_strain=0,
        nsolid_stress=0, nsolid_strain=0,
        nabs_stress=0, nabs_strain=0,
        #-------------------------
        nstrain_energy=0, ngrid_point_forces=0) -> int:
    """the beginnings of trying to calculate the number of results vs. guessing"""
    # txyz, rxyz
    nastran_settings = test.settings.nastran_settings
    if not nastran_settings.displacement:
        ndisplacement = 0
    if not nastran_settings.eigenvector:
        neigenvectors = 0
    if not nastran_settings.applied_load:
        nload_vectors = 0
    if not nastran_settings.spc_force:
        nspc_force = 0
    if not nastran_settings.mpc_force:
        nmpc_force = 0
    if not nastran_settings.grid_point_force:
        ngrid_point_forces = 0
    if not nastran_settings.strain_energy:
        nstrain_energy = 0
    ntables = (
        # *2 is for translation/rotation
        nspc_force + nmpc_force + nload_vectors +
        ndisplacement + neigenvectors) * 2

    if not nastran_settings.force:
        nspring_force = 0
        nbar_force = 0
        nbeam_force = 0
        nplate_force = 0
        nshear_force = 0
    if not nastran_settings.strain:
        nspring_strain = 0
        ncrod_strain = 0
        ctube_strain = 0
        nconrod_strain = 0
        nbar_strain = 0
        nbeam_strain = 0
        nplate_strain = 0
        nshear_strain = 0
        ncomposite_plate_strain = 0
        nsolid_strain = 0
        nabs_strain = 0
    if not nastran_settings.stress:
        nspring_stress = 0
        nconrod_stress = 0
        ncrod_stress = 0
        ctube_stress = 0
        nbar_stress = 0
        nbeam_stress = 0
        nplate_stress = 0
        nshear_stress = 0
        ncomposite_plate_stress = 0
        nsolid_stress = 0
        nabs_stress = 0

    nplate_stress_strain = nplate_stress + nplate_strain
    ncomposite_stress_strain = ncomposite_plate_stress + ncomposite_plate_strain
    nstress_strain = (
        # oxx
        (nspring_stress + nspring_strain) +

        # [oxx, MS_axial, txy, MS_torsion]
        (ncrod_stress + ctube_stress + nconrod_stress +
         ncrod_strain + ctube_strain + nconrod_strain) * 4 +

        #[s1a, s2a, s3a, s4a, axial, smaxa, smina, MS_tension,
        # s1b, s2b, s3b, s4b,        smaxb, sminb, MS_compression]
        # no MS_tension/compression
        (nbar_stress + nbar_strain) * 13 +
        (nbeam_stress + nbeam_strain) * 0 +  # sxc, sxd, sxe, sxf, smax, smin

        # [max_shear, avg_shear, margin]; no margin
        (nshear_stress + nshear_strain) * 2 +

        #[fiber_distance, oxx, oyy, txy, angle, omax, omin, von_mises, oabs]; # 9; old
        nplate_stress_strain * 9 * 1 * USE_OLD_TERMS +  # 1 layer

        #[fiber_distance, oxx, oyy, txy, angle, omax, omin, von_mises, oabs, max_shear]  # 10; new
        nplate_stress_strain * 10 * 1 * USE_NEW_TERMS +  # 1 layer
        #added abs_princpal and von_mises/max_shear, so +2 results; disabld for now for testing

        # [o11, o22, t12, t1z, t2z, angle, major, minor, max_shear, abs_principal]
        ncomposite_stress_strain * 10 +

        # [oxx, oyy, ozz, txy, tyz, txz, omax, omid, omin, von_mises]
        (nsolid_stress + nsolid_strain) * 10  # OLD
    )

    nforce = (
        #[Fspring]
        nspring_force +
        # order is different, but close enough
        # [bending_moment_a1, bending_moment_a2, shear1,
        #  bending_moment_b1, bending_moment_b2, shear2,
        #  axial, torque]
        nbar_force * 8 +
        nbeam_force * 0 +

        # [Fx, Fy, Fxy, Mx, My, Mxy, Vx, Vy]
        nplate_force * 8
    )
    nresults = (
        ntables +
        nstress_strain + nforce +
        #[Strain Energy, Percent, Strain Energy Density]
        nstrain_energy*3 +
        ngrid_point_forces
    )
    if nbar_force:
        # isBarOn flag
        nresults += 1

    if nbeam_stress:
        # is_stress_off
        nresults += 1
    if nbeam_strain:
        # is_strain_off
        nresults += 1
    if nbeam_force:
        # is_force_off
        nresults += 1

    nplate_stress_strain = nplate_stress + nplate_strain
    nabs = nabs_stress + nabs_strain
    if nabs > 0:
        # absolute max corner stress
        nresults += nabs * 10
    assert nresults > 0, nresults
    return nresults


if __name__ == '__main__':  # pragma: no cover
    unittest.main(verbosity=2) # don't edit this
