# pylint: disable=E1101,C1801,C0103
"""Defines the GUI IO file for Nastran."""
from __future__ import annotations
from copy import deepcopy
import os
import sys
from pathlib import PurePath
import traceback
from io import StringIO
from itertools import chain
from functools import partial
from collections import defaultdict
from typing import cast, Optional, Any, TYPE_CHECKING

#VTK_TRIANGLE = 5
#VTK_QUADRATIC_TRIANGLE = 22

#VTK_QUAD = 9
#VTK_QUADRATIC_QUAD = 23

#VTK_TETRA = 10
#VTK_QUADRATIC_TETRA = 24

#VTK_WEDGE = 13
#VTK_QUADRATIC_WEDGE = 26

#VTK_HEXAHEDRON = 12
#VTK_QUADRATIC_HEXAHEDRON = 25

import numpy as np
from numpy.linalg import norm  # type: ignore

#: makes vtk work on certain builds of vtk
#: we have to call this before vtk; you can't just try-except it
#: unused_import
from pyNastran.gui.qt_version import qt_version

if qt_version == 'pyqt5':
    import PyQt5
elif qt_version == 'pyside2':
    import PySide2
elif qt_version == 'pyside6':
    import PySide6
elif qt_version == 'pyqt6':
    import PyQt6
else:  # pragma: no cover
    raise NotImplementedError(qt_version)

from qtpy import QtCore
from qtpy.QtWidgets import QDockWidget, QAction

from pyNastran.gui.vtk_common_core import vtkPoints, vtkFloatArray, vtkIdTypeArray
from pyNastran.gui.vtk_interface import (
    vtkVertex, vtkLine, vtkQuad,
    vtkUnstructuredGrid,
)
from pyNastran.utils import PathLike
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.femutils.nan import (
    isfinite, isfinite_and_greater_than, isfinite_and_nonzero,
)
from pyNastran.femutils.utils import duplicates, is_monotonic

from pyNastran.converters.neu.neu import read_neu
from pyNastran.bdf.patran_utils.colon_syntax import _apply_colon_set
from pyNastran.bdf.bdf import (BDF,
                               CAERO1, CAERO2, CAERO3, CAERO4, CAERO5,
                               #CTRSHL,
                               #CTRAX3, CTRIAX6, CTRIAX, #CTRAX6,
                               #CQUADX4, CQUADX8, CQUADX,
                               CONM2,
                               #PCOMP, PCOMPG, PCOMPS, PCOMPLS,
                               # nastran95
                               #CQUAD1,
                               )
from pyNastran.bdf.cards.aero.aero import get_caero_box_grid, build_caero_paneling
from pyNastran.bdf.cards.aero.zaero import CAERO7, BODY7
# from pyNastran.bdf.cards.elements.shell import (
#     CQUAD4, CQUAD8, CQUAD, CQUADR, CSHEAR,
#     CTRIA3, CTRIA6, CTRIAR,
#     CTRIA3, CTRIA6, CTRIAR,
#     CPLSTN3, CPLSTN4, CPLSTN6, CPLSTN8,
#     CPLSTS3, CPLSTS4, CPLSTS6, CPLSTS8,
# )
# from pyNastran.bdf.cards.elements.solid import (
#     CTETRA4, CTETRA10, CPENTA6, CPENTA15,
#     CHEXA8, CHEXA20,
#     CPYRAM5, CPYRAM13,
# )
from pyNastran.bdf.mesh_utils.export_mcids import export_mcids_all
from pyNastran.bdf.mesh_utils.forces_moments import get_load_arrays, get_pressure_faces
from pyNastran.bdf.mesh_utils.mpc_dependency import get_mpc_node_ids
from pyNastran.bdf.mesh_utils.bdf_renumber import superelement_renumber

from pyNastran.op2.op2 import OP2
#from pyNastran.f06.f06_formatting import get_key0
from pyNastran.op2.result_objects.stress_object import StressObject
from pyNastran.op2.tools.result_transforms import (
    ResultGeometry, create_coord)


from pyNastran.gui.utils.vtk.point_scaling import (
    ID_ARRAY, SCALE_NAMES, VALUE_ARRAY, is_point_scaled, set_point_scaling, validate_scale)
from pyNastran.gui.utils.vtk.vtk_utils import (
    numpy_to_vtk_points,
    create_vtk_cells_of_constant_element_type,
    create_vtk_cells_of_constant_element_types,
)
from pyNastran.gui.qt_files.colors import (
    RED_FLOAT, BLUE_FLOAT, GREEN_FLOAT, PINK_FLOAT, PURPLE_FLOAT,
    YELLOW_FLOAT, ORANGE_FLOAT)  # LIGHT_GREEN_FLOAT,
from pyNastran.gui.errors import NoGeometry, NoSuperelements
from pyNastran.gui.gui_objects.gui_result import GuiResult  # NormalResult
#from pyNastran.gui.gui_objects.displacements import ElementalTableResults
from pyNastran.gui.gui_objects.force_results import ForceResults2
from pyNastran.gui.gui_objects.face_result import FaceResult


from pyNastran.converters.nastran.gui.types import CasesDict
from pyNastran.converters.nastran.gui.geometry_groups import NastranGeometryGroups
from pyNastran.converters.nastran.gui.element_groups import (
    get_bdf_property_names, get_bdf_material_names,
    get_bdf_element_type_groups, get_bdf_include_file_groups, get_bdf_include_file_children)
from .wildcards import IS_TABLES, GEOM_METHODS_BDF
from .beams3d import get_bar_nids, get_beam_sections_map  # create_3d_beams
from .geometry_helper import (
    NastranGeometryHelper, get_material_arrays, get_suport_node_ids, get_model_check_data,
    get_contact_data)
from .results_helper import NastranGuiResults, fill_responses, _get_times
from .acoustic_results import (
    fill_nastran_acoustic, get_acoustic_times, get_acoustic_reference_pressure,
    get_panel_element_ids)
from .utils import (
    #build_offset_normals_dims,
    build_map_centroidal_result,
    get_nastran_gui_layer_word, check_for_missing_control_surface_boxes,
    get_elements_nelements_unvectorized,  # get_shell_material_coord,
    make_nid_map, store_warning)
from .menus.setup_model_sidebar import ModelSidebar
from .menus.create_coord import CreateCoordDialog, parse_coord_point, NODES
from .nastran_io_utils import (
    get_pcomp_nplies, get_results_to_exclude, build_superelement_model,
    build_normals_quality, create_monpnt,
    map_elements1_quality_helper,
    map_elements1_no_quality_helper,
    get_caero_control_surface_grid,
    get_model_unvectorized,
    create_ugrid_from_elements,
)
from .aero_results import is_early_return_aero, load_nastran_results_aero, Case2D
if TYPE_CHECKING:  # pragma: no cover
    import numpy.typing as npt
    from cpylog import SimpleLogger
    from pyNastran.gui.gui_objects.settings import Settings, NastranSettings
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.bdf.cards.coordinate_systems import Coord
    from pyNastran.converters.nastran.gui.types import KeysMap, NastranKey, HeaderDict
    #from pyNastran.bdf.bdf import MONPNT1, CORD2R, AECOMP, SET1

DESIRED_RESULTS = [
    # nodal
    # ---------
    'displacements', 'velocities', 'accelerations', 'temperatures',
    'constraint_forces', 'spc_forces', 'mpc_forces', 'eigenvectors',
    'contact_forces', 'glue_forces',

    #'gridPointForces',
    #'stress',

    # untested
    'load_vectors',
    #'applied_loads',
    'force_vectors',

    # ---------
    # centroidal
    'stress',
    'chexa_stress', 'cpenta_stress', 'ctetra_stress',

    'ctria3_stress', 'ctria3_stress',
    'cquad8_stress''cquad4_stress',

    'ctria3_composite_stress', 'ctria3_composite_stress',
    'cquad8_composite_stress', 'cquad4_composite_stress',

    'cbar_stress', 'cbeam_stress',
    'crod_stress', 'conrod_stress', 'ctube_stress',
    'celas1_stress', 'celas2_stress', 'celas3_stress', 'celas4_stress',
    #=================================================
    'strain',
    'chexa_strain', 'cpenta_strain', 'ctetra_strein',

    'ctria3_strain', 'ctria3_strain',
    'cquad8_strain', 'cquad4_strain',

    'ctria3_composite_strain', 'ctria3_composite_strain',
    'cquad8_composite_strain', 'cquad4_composite_strain',

    'cbar_strain', 'cbeam_strain',
    'crod_strain', 'conrod_strain', 'ctube_strain',
    'celas1_strain', 'celas2_strain', 'celas3_strain', 'celas4_strain',
]

IS_TESTING = 'test' in sys.argv[0]


class NastranIO_(NastranGuiResults, NastranGeometryHelper):
    """helper class that doesn't have any pyqt requirements"""
    def __init__(self):
        super().__init__()
        # the non-modal 'Create Coordinate System' dialog (None -> closed)
        self._create_coord_dialog: Optional[CreateCoordDialog] = None
        self.clear_nastran()
        self.create_secondary_actors = True
        self.stop_on_failure = False

    def clear_nastran(self):
        """cleans up variables specific to Nastran"""
        self.eid_map = {}
        self.nid_map = {}
        self.eid_to_nid_map = {}
        self.element_ids = None
        self.node_ids = None
        self.model = None
        self.nid_release_map = {}
        self.normals = None
        self.icd_transform = {}
        # geometry for the result 'Transform' pulldown; set when loading results
        self.result_geometry: Optional[ResultGeometry] = None

        self.dependents_nodes: set[int] = set([])
        #unused_node_ids = np.zeros((0, 2), dtype='int32')
        self.nid_release_map = {}
        self.xyz_cid0 = np.zeros((0, 3), dtype='float64')
        self.nnodes = 0
        self.nelements = 0
        self.bar_eids = {}
        self.bar_lines = {}
        self.gui.isubcase_name_map = {}

    def get_nastran_wildcard_geometry_results_functions(self):
        """gets the Nastran wildcard loader used in the file load menu"""
        return self._get_nastran_wildcard_geometry_results_functions('nastran', '')

    def get_nastran_aero_wildcard_geometry_results_functions(self):
        """gets the Nastran wildcard loader used in the file load menu"""
        return self._get_nastran_wildcard_geometry_results_functions('nastran_aero', ' Aero')

    def _get_nastran_wildcard_geometry_results_functions(self, fmt: str, tag: str):
        geom_methods_pch = f'Nastran{tag} Geometry - Punch (*.bdf; *.dat; *.nas; *.ecd; *.pch)'
        combined_methods_op2 = f'Nastran{tag} Geometry + Results - OP2 (*.bdf; *.dat; *.nas; *.ecd; *.pch; *.op2)'
        results_fmts = [f'Nastran{tag} OP2 (*.op2)']
        if fmt == 'nastran':
            is_aero = False
            if IS_TABLES:
                results_fmts.append('pyNastran H5 (*.h5)')
            results_fmts.append('Patran nod (*.nod)')
        else:
            is_aero = True
        results_fmt = ';;'.join(results_fmts)
        #results_fmt = 'Nastran OP2 (*.op2)'

        geom_func = partial(self.load_nastran_geometry, is_aero=is_aero)
        data_geom = (
            fmt,
            GEOM_METHODS_BDF, geom_func,
            results_fmt, self.load_nastran_results)

        data_geom_pch = (
            fmt,
            geom_methods_pch, geom_func,
            results_fmt, self.load_nastran_results)

        unused_data_geom_results = (
            fmt,
            combined_methods_op2, self.load_nastran_geometry_and_results,
            results_fmt, self.load_nastran_results)

        return [data_geom, data_geom_pch]
        #return [data_geom, data_geom_pch, data_geom_results]

    def load_nastran_geometry_and_results(self, op2_filename: PathLike,
                                          name: str='main', plot: bool=True, is_aero: bool=False):
        """
        loads geometry and results, so you don't have to
        double define the same BDF/OP2
        """
        base, ext = os.path.splitext(op2_filename)
        if ext.lower() == '.op2':
            self.load_nastran_geometry(op2_filename, name='main', plot=False, is_aero=is_aero)
            self.load_nastran_results(self.model)  # name='main', plot=True
        else:
            bdf_filename = op2_filename
            op2_filename = bdf_filename + '.op2'
            self.load_nastran_geometry(bdf_filename, name='main', plot=False, is_aero=is_aero)
            self.load_nastran_results(op2_filename)

    def _get_transform_coords(self) -> Optional[dict[int, Coord]]:
        """the coords shared by the result 'Transform' pulldowns"""
        if self.model is not None:
            return self.model.coords
        if self.result_geometry is not None:
            return self.result_geometry.coords
        return None

    def on_create_coord(self) -> None:
        """opens the 'Create Coordinate System' dialog"""
        gui: MainWindow = self.gui
        coords = self._get_transform_coords()
        if coords is None:
            gui.log_error('Load a Nastran model before creating a coordinate system.')
            return
        dialog = self._create_coord_dialog
        if dialog is not None:
            # already open; it's non-modal, so just bring it to the front
            dialog.set_coord_ids(list(coords))
            dialog.raise_()
            dialog.activateWindow()
            return
        # non-modal, so the model can be rotated and the results changed
        # while it's open
        dialog = CreateCoordDialog(list(coords), self._create_coord_from_text,
                                   win_parent=gui)
        dialog.setModal(False)
        dialog.finished.connect(self._on_create_coord_closed)
        self._create_coord_dialog = dialog
        dialog.show()

    def _on_create_coord_closed(self, unused_result: int) -> None:
        """the 'Create Coordinate System' dialog was closed"""
        self._create_coord_dialog = None

    def _create_coord_from_text(self, cid: int, coord_type: str, method: str,
                                rid: int, texts: list[str]) -> Optional[str]:
        """
        Callback for the 'Create Coordinate System' dialog.

        Returns
        -------
        error : str or None
            the error message; None -> the coord was created
        """
        try:
            values = [parse_coord_point(text, method) for text in texts]
            if method == NODES:
                node_ids = np.array(values)
                inode = np.searchsorted(self.node_ids, node_ids)
                inode[inode == len(self.node_ids)] = 0
                is_missing = self.node_ids[inode] != node_ids
                if is_missing.any():
                    raise ValueError(f'missing node_ids={node_ids[is_missing].tolist()}')
                values = list(self.xyz_cid0[inode, :])
            origin, zaxis, xzplane = values
            self.add_user_coord(cid, coord_type, origin, zaxis, xzplane, rid=rid)
        except ValueError as error:
            # bad user input; shown in the dialog
            return str(error)
        return None

    def add_user_coord(self, cid: int, coord_type: str,
                       origin: np.ndarray, zaxis: np.ndarray, xzplane: np.ndarray,
                       rid: int=0) -> Coord:
        """
        Creates a CORD2R/CORD2C/CORD2S, draws it, and adds it to the result
        'Transform' pulldowns as 'Coord {cid}'.

        Parameters
        ----------
        cid : int
            the new coordinate system id (must not exist)
        coord_type : str
            'R', 'C', 'S'
        origin, zaxis, xzplane : (3, ) float ndarray
            the CORD2x points in the rid frame
        rid : int; default=0
            the reference frame of the points

        Returns
        -------
        coord : CORD2R/CORD2C/CORD2S
            the coord (rid=0)

        Raises
        ------
        ValueError
            no model is loaded or the coord is invalid (see create_coord)

        Notes
        -----
        The results reference the model's coords dict, so the new coord is
        available to every existing result.  Redefining a coord isn't
        allowed because the transformed results are cached by name.
        """
        gui: MainWindow = self.gui
        coords = self._get_transform_coords()
        if coords is None:
            raise ValueError('Load a Nastran model before creating a coordinate system.')
        coord = create_coord(cid, coord_type, origin, zaxis, xzplane, coords, rid=rid)
        coords[cid] = coord
        if self.result_geometry is not None and self.result_geometry.coords is not coords:
            self.result_geometry.coords[cid] = coord

        cid_types = {'R': 'xyz', 'C': 'Rtz', 'S': 'Rtp'}
        self._create_coord(gui.settings.dim_max, cid, coord, cid_types[coord_type])
        gui.log_info(f'created {coord.type} cid={cid}: origin={coord.origin}; '
                     f'z={coord.k}; x={coord.i}')

        # refresh the 'Transform' pulldown of the active result
        if gui.result_cases and gui.icase in gui.result_cases:
            obj, (i, resname) = gui.result_cases[gui.icase]
            is_coord_visible, transforms = obj.has_coord_transform(i, resname)
            gui.res_widget.set_coord_transform_visible(is_coord_visible, transforms)
        return coord

    def on_update_geometry_properties_window(self, geometry_properties):
        """updates the 'Edit Geometry Properties' window"""
        gui: MainWindow = self.gui
        gui.on_update_geometry_properties_window(geometry_properties)

    def toggle_caero_boxes(self) -> None:
        """
        Toggle the visibility of the CAERO sub panels
        """
        if not self.has_caero:
            return

        gui: MainWindow = self.gui
        settings = gui.settings.nastran_settings
        names = ['caero', 'caero_boxes']
        geometry_properties = _get_geometry_properties_by_name(gui, names)

        settings.show_caero_boxes = not settings.show_caero_boxes
        if settings.show_caero_actor:
            if settings.show_caero_boxes:
                geometry_properties['caero'].is_visible = False
                geometry_properties['caero_boxes'].is_visible = True
            else:
                geometry_properties['caero'].is_visible = True
                geometry_properties['caero_boxes'].is_visible = False
        gui.on_update_geometry_properties_override_dialog(geometry_properties)

    def toggle_mass_scaling(self) -> None:
        """
        Toggles the masses (the 'conm2' actor) between fixed-size points and
        spheres sized by the mass (``set_point_scaling``; the saved
        ``nastran_settings.mass_scale``, else 'linear')
        """
        name = 'conm2'
        gui: MainWindow = self.gui
        if name not in gui.alt_grids:
            return
        # the saved scale (e.g. 'cbrt', 'power:0.5') if there is one
        saved = gui.settings.nastran_settings.mass_scale or 'linear'
        try:
            validate_scale(saved)
        except ValueError:
            saved = 'linear'
        scale = None if is_point_scaled(gui, name) else saved
        set_point_scaling(gui, name, scale=scale)
        # saved, so the next model (and session) opens the same way
        gui.settings.nastran_settings.mass_scale = scale or ''
        # an open Edit Geometry Properties must see the new scale, or its
        # stale copy would undo this on its next apply.  A copy, like the
        # dialog's own: an alias would make the dialog's edits look applied
        gui.on_update_geometry_properties_override_dialog(
            {name: deepcopy(gui.geometry_properties[name])})

    def on_point_scale_changed(self, name: str, scale: str) -> None:
        """
        Edit Geometry Properties changed how a point actor is scaled; the
        masses ('conm2') save it, so the next model opens the same way
        (same as ``toggle_mass_scaling``)
        """
        if name == 'conm2':
            self.gui.settings.nastran_settings.mass_scale = scale

    def _apply_mass_scaling(self) -> None:
        """draws the masses as spheres if the saved setting says so"""
        gui: MainWindow = self.gui
        scale = gui.settings.nastran_settings.mass_scale
        if not scale or 'conm2' not in gui.geometry_actors:
            return
        try:
            validate_scale(scale)
        except ValueError:
            gui.log_warning(f'mass_scale={scale!r} not in {SCALE_NAMES}; drawing points')
            gui.settings.nastran_settings.mass_scale = ''
            return
        set_point_scaling(gui, 'conm2', scale=scale, render=False)

    def toggle_conms(self) -> None:
        """Toggle the visibility of the CONMs"""
        name = 'conm2'
        gui: MainWindow = self.gui
        if name in gui.alt_grids:
            geometry_properties_change = {name: gui.geometry_properties[name]}
            visibility_prev = geometry_properties_change[name].is_visible
            geometry_properties_change[name].is_visible = not visibility_prev

            gui.on_update_geometry_properties_override_dialog(geometry_properties_change)

    def _create_coord(self, dim_max: float, cid: int, coord, coord_type: str) -> None:
        """
        Create a coordinate system

        Parameters
        ----------
        dim_max : float
            the max model dimension; 10% of the max will be used for the
            coord length
        cid : int
           the coordinate system id
        coord : Coord()
           the Nastran coord object
        coord_type : str
            a string of 'xyz', 'Rtz', 'Rtp' (xyz, cylindrical, spherical)
            that changes the axis names

        """
        origin = coord.origin
        beta = coord.beta().T
        ## TODO: support FEMAP syntax which is????
        gui: MainWindow = self.gui
        gui.tool_actions.create_coordinate_system(
            cid, dim_max, label='%s' % cid, origin=origin,
            matrix_3x3=beta, coord_type=coord_type)

    def _create_nastran_coords(self, model: BDF, dim_max: float) -> None:
        """
        Creates the Nastran coordinate systems.

        Parameters
        ----------
        model : BDF()
            the BDF object
        dim_max : float
            the max model dimension; 10% of the max will be used for the
            coord length

        """
        cid_types = {
            'R': 'xyz',
            'C': 'Rtz',
            'S': 'Rtp',
        }
        gui: MainWindow = self.gui
        gui.create_global_axes(dim_max)
        if not gui.settings.nastran_settings.create_coords:  # pragma: no cover
            return
        for cid, coord in sorted(model.coords.items()):
            if cid in [0, -1]:
                continue
            cid_type = cid_types[coord.Type]
            gui._create_coord(dim_max, cid, coord, cid_type)

    def _remove_old_nastran_geometry(self, bdf_filename: str) -> bool:
        """cleans up the nastran model"""
        #return self._remove_old_geometry(bdf_filename)

        # skip_reading = self.removeOldGeometry(bdf_filename)
        skip_reading = False

        # bdf_filename can be a BDF/OP2Geom object, so we check if it's a str first
        if bdf_filename is None or (isinstance(bdf_filename, str) and bdf_filename == ''):
            #self.grid = vtkUnstructuredGrid()
            #self.scalar_bar_actor.VisibilityOff()
            skip_reading = True
            return skip_reading
        else:
            gui: MainWindow = self.gui
            gui.turn_corner_text_off()
            gui.grid.Reset()

            #self.gui.eid_map = {}
            #self.gui.nid_map = {}
            gui.result_cases = {}
            gui.ncases = 0

        # TODO: is this doing anything?
        for name in ('case_keys', 'icase', 'isubcase_name_map'):
            if hasattr(self, name):
                del name
        return skip_reading

    def get_xyz_in_coord(self, model: BDF,
                         cid: int=0,
                         fdtype: str='float32',
                         check_mirror: bool=True) -> tuple[np.ndarray, np.ndarray]:
        """
        Creates the grid points efficiently

        Used by ``load_nastran_geometry_unvectorized``
        """
        xyz_cid0, nid_cp_cd, icd_transform = build_superelement_model(
            model, cid=cid, fdtype=fdtype)

        if len(xyz_cid0) == 1:
            super_id = 0
            nid_mapi = self.gui.nid_map
            make_nid_map(nid_mapi, nid_cp_cd[super_id][:, 0])
            self._add_nastran_spoints_to_grid(model.spoints, nid_mapi)

            self.icd_transform = icd_transform[super_id]
            return xyz_cid0[super_id], nid_cp_cd[super_id]

        # superelements
        self.icd_transform = icd_transform
        xyz_cid0_full = []
        nid_cp_cd_full = []
        for super_id, xyz_cid0i in sorted(xyz_cid0.items()):
            xyz_cid0_full.append(xyz_cid0[super_id])
            nid_cp_cd_full.append(nid_cp_cd[super_id])

        xyz_cid0_out = np.vstack(xyz_cid0_full)
        nid_cp_cd_out = np.vstack(nid_cp_cd_full)

        all_nids = nid_cp_cd_out[:, 0]
        unids = np.unique(all_nids)

        log = self.log
        if not len(all_nids) == len(unids):
            if model.sebulk and check_mirror:
                _prepare_superelement_model(model, log)
                return self.get_xyz_in_coord(model, cid=0, fdtype=fdtype, check_mirror=False)

            msg = ('superelement nodes are not unique; use superelement_renumber\n'
                   'renumbering; duplicate nids=\n%s' % duplicates(all_nids))
            raise NotImplementedError(msg)

        if not is_monotonic(all_nids, is_strict=True):
            # msg = ('superelement nodes are not monotonic; use superelement_renumber\n'
            #        'renumbering; nids=\n%s' % all_nids)
            # self.log.warning(msg)
            isort = np.argsort(all_nids)
            xyz_cid0_out = xyz_cid0_out[isort, :]
            nid_cp_cd_out = nid_cp_cd_out[isort, :]

        make_nid_map(self.gui.nid_map, nid_cp_cd_out[:, 0])
        return xyz_cid0_out, nid_cp_cd_out

    def _get_model_unvectorized(self,
                                bdf_filename: str | BDF,
                                xref_loads: bool=True) -> tuple[BDF, bool]:
        """Loads the BDF/OP2 geometry"""
        log = self.gui.log
        model, xref_nodes = get_model_unvectorized(
            log, bdf_filename, xref_loads=xref_loads, is_tables=IS_TABLES)
        self.model_type = 'nastran'
        return model, xref_nodes

    def load_nastran_aero_geometry(self, bdf_filename: PathLike | BDF,
                                   name: str='main',
                                   plot: bool=True,
                                   is_aero: bool=True,
                                   stop_on_failure: bool=False):
        return self.load_nastran_geometry(
            bdf_filename, name=name, plot=plot,
            is_aero=is_aero, stop_on_failure=stop_on_failure)

    def load_nastran_geometry(self, bdf_filename: str | BDF,
                              name: str='main',
                              plot: bool=True, is_aero: bool=False, **kwargs):
        """
        The entry point for Nastran geometry loading.

        Parameters
        ----------
        bdf_filename : varies
            str: the Nastran filename to load
            model : the BDF object
        name : str
            the name of the "main" actor for the GUI
        plot : bool; default=True
            should the model be generated or should we wait until
            after the results are loaded

        kwargs:
        -------
        is_geometry_results : bool; default=True
            code is being called from load_nastran_geometry_and_results
            not used...
        """
        if isinstance(bdf_filename, PurePath):
            bdf_filename = str(bdf_filename)
        gui: MainWindow = self.gui
        gui.eid_maps[name] = {}
        gui.nid_maps[name] = {}

        self.clear_nastran()
        #self.transforms = {}
        #print('bdf_filename=%r' % bdf_filename)
        #key = self.case_keys[self.icase]
        #case = self.result_cases[key]

        skip_reading = self._remove_old_nastran_geometry(bdf_filename)
        # if 0:
        #     line_width = 3
        #     opacity = 1
        #     alt_grids = [
        #         ['caero', yellow, line_width, opacity],
        #         ['caero_boxes', yellow, line_width, opacity],
        #     ]
        #     skip_reading = self._remove_old_geometry2(bdf_filename, alt_grids=alt_grids)
        if skip_reading:
            return

        # if isinstance(bdf_filename, str) and bdf_filename.lower().endswith(('.bdf', '.dat', '.pch',)): # '.op2'
        #     # if we're running test_pynastrangui or we have the --test flag on the command line
        #     # this has (technically) nothing to do with if we're running the tests or not
        self.load_nastran_geometry_unvectorized(bdf_filename, is_aero, plot=plot)
        gui.format = 'nastran'

    def _points_to_vtkpoints_coords(self, model: BDF, xyz_cid0: np.ndarray) -> float:
        """
        helper method for:
         - load_nastran_geometry_unvectorized
        """
        gui: MainWindow = self.gui
        points = numpy_to_vtk_points(xyz_cid0)
        gui.grid.SetPoints(points)

        self.xyz_cid0 = xyz_cid0

        maxi = xyz_cid0.max(axis=0)
        mini = xyz_cid0.min(axis=0)
        assert len(maxi) == 3, len(maxi)
        xmax, ymax, zmax = maxi
        xmin, ymin, zmin = mini
        dim_max = max(xmax-xmin, ymax-ymin, zmax-zmin)
        self._create_nastran_coords(model, dim_max)

        gui.log_info(model.get_bdf_stats())
        gui.log_info("xmin=%s xmax=%s dx=%s" % (xmin, xmax, xmax-xmin))
        gui.log_info("ymin=%s ymax=%s dy=%s" % (ymin, ymax, ymax-ymin))
        gui.log_info("zmin=%s zmax=%s dz=%s" % (zmin, zmax, zmax-zmin))
        return dim_max

    def load_nastran_geometry_unvectorized(self, bdf_filename: str,
                                           is_aero: bool,
                                           plot: bool=True) -> None:
        """
        The entry point for Nastran geometry loading.

        Parameters
        ----------
        bdf_filename : str
            the Nastran filename to load
        plot : bool; default=True
            should the model be generated or should we wait until
            after the results are loaded
        """
        model_name = 'main'
        reset_labels = True
        gui: MainWindow = self.gui
        settings: Settings = gui.settings
        nastran_settings: NastranSettings = settings.nastran_settings
        if plot:
            gui.scalar_bar_actor.VisibilityOff()
            gui.scalar_bar_actor.Modified()

        xref_loads = True  # should be True
        model, xref_nodes = self._get_model_unvectorized(
            bdf_filename, xref_loads=xref_loads)

        nnodes = len(model.nodes)
        nspoints = len(model.spoints)
        nepoints = len(model.epoints)
        ncaero_cards = len(model.caeros)

        for superelement in model.superelement_models.values():
            nnodes += len(superelement.nodes)
            nspoints += len(superelement.spoints)
            nepoints += len(superelement.epoints)
            ncaero_cards += len(superelement.caeros)

        ngui_nodes = nnodes + nspoints + nepoints
        if ngui_nodes + ncaero_cards == 0:
            msg = 'nnodes + nspoints + nepoints = 0\n'
            msg += 'card_count = %r' % str(model.card_count)
            raise NoGeometry(msg)

        nelements = len(model.elements)
        nmasses = len(model.masses)
        nplotels = len(model.plotels)
        nrigid = len(model.rigid_elements)
        for superelement in model.superelement_models.values():
            nelements += len(superelement.elements)
            nmasses += len(superelement.masses)
            nplotels += len(superelement.plotels)
            nrigid += len(superelement.rigid_elements)

        #nmpc = len(model.mpcs)  # really should only be allowed if we have it in a subcase
        if nelements + nmasses + ncaero_cards + nplotels + nrigid == 0:
            msg = 'nelements + nmasses + ncaero_cards + nplotels + nrigid = 0\n'
            msg += 'card_count = %r' % str(model.card_count)
            raise NoGeometry(msg)

        self.nnodes = ngui_nodes
        self.nelements = nelements  # approximate...

        out_dict = self.make_caeros(model)
        has_caero = out_dict['has_caero']
        ncaeros = out_dict['ncaeros']
        ncaeros_sub = out_dict['ncaeros_sub']
        ncaeros_cs = out_dict['ncaeros_cs']
        has_control_surface = out_dict['has_control_surface']
        box_id_to_caero_element_map = out_dict['box_id_to_caero_element_map']
        cs_box_ids = out_dict['cs_box_ids']
        caero_points = out_dict['caero_points']

        self.has_caero = has_caero
        self.aero_is_quad_mesh = is_aero
        # for card_name in model.card_count:
        #     if card_name not in {'GRID', 'CQUAD4', 'PSHELL', 'MAT1'}:
        #         self.aero_is_quad_mesh = False
        #         break

        #-----------------------------------------------------------------------
        gui.log_info(f'nnodes={self.nnodes:d} nelements={self.nelements:d}')
        msg = model.get_bdf_stats(return_type='string')
        gui.log_debug(msg)
        msg = model.get_bdf_stats(return_type='list')

        # this call will break the GUI if there are a lot of lines and
        # by a lot I mean 37641.  It's fine for a single call.
        # for msgi in msg:
        #     model.log.debug(msgi)
        #-----------------------------------------------------------------------
        # nodes/coords

        # print('get_xyz_in_coord')
        dim_max = 1.0
        xyz_cid0 = None
        nid_cp_cd = None
        if gui.nnodes:
            xyz_cid0, nid_cp_cd = self.get_xyz_in_coord(model, cid=0, fdtype='float32')
            xyz_cid0 = gui.scale_length(xyz_cid0)
            dim_max = self._points_to_vtkpoints_coords(model, xyz_cid0)
            self.node_ids = nid_cp_cd[:, 0]
        else:
            self.node_ids = np.zeros(0, dtype='int32')

        #-----------------------------------------------------------------------
        nconm2 = _create_masses(
            gui, model, gui.node_ids,
            create_secondary_actors=self.create_secondary_actors)

        # Allocate grids
        gui.grid.Allocate(self.nelements, 1000)
        _create_caero_actors(gui, ncaeros, ncaeros_sub, ncaeros_cs,
                             has_control_surface, self.has_caero)
        if nconm2 > 0:
            gui.alt_grids['conm2'].Allocate(nconm2, 1000)

        if self.save_data:
            self.model = model

        #-----------------------------------------------------------------------
        j = 0
        nid_map = gui.nid_map
        idtype = self.node_ids.dtype
        self.element_ids = np.zeros(0, dtype='int32')
        nid_to_pid_map, icase, cases, form = self.map_elements(
            xyz_cid0, nid_cp_cd, nid_map, model, j, dim_max,
            plot=plot, xref_loads=xref_loads)

        if xyz_cid0 is not None:
            create_monpnt(self, model, xyz_cid0, nid_cp_cd)
        self._create_aero(model, box_id_to_caero_element_map, cs_box_ids,
                          caero_points, has_control_surface)

        if nconm2 > 0 and xref_nodes:
            _set_conm_grid(gui, nconm2, model,
                           self.create_secondary_actors)

        geometry_names = []
        make_spc_mpc_supports = nastran_settings.is_constraints
        make_acoustic = True
        if self.create_secondary_actors:
            if make_spc_mpc_supports and xref_nodes:
                geometry_names = self.set_spc_mpc_suport_grid(
                    model, nid_to_pid_map, idtype)
            if make_acoustic:
                set_acoustic_grid(gui, model, xyz_cid0, nid_cp_cd, nid_map)

            if xref_nodes and nastran_settings.is_bar_axes:
                icase = self._fill_bar_yz(dim_max, model, icase, cases, form)
        assert icase is not None

        #------------------------------------------------------------
        #print('dependent_nodes =', self.dependents_nodes)
        icase = self._set_subcases_unvectorized(model, form, cases, icase,
                                                xref_nodes, xref_loads)

        name = 'main_copy'
        gui.duplicate_alternate_vtk_grid(
            name, 'main', color=(0., 0., 0.), line_width=5,
            opacity=0.1, is_visible=False)

        #------------------------------------------------------------
        # add alternate actors
        gui._add_alt_actors(gui.alt_grids)

        # set default representation
        self._set_caero_representation(has_control_surface)
        self._apply_mass_scaling()
        self._register_shell_thickness(model)

        for grid_name in geometry_names:
            if grid_name in gui.geometry_actors:
                gui.geometry_actors[grid_name].Modified()

        #self.grid_mapper.SetResolveCoincidentTopologyToPolygonOffset()
        stop_on_failure = IS_TESTING
        build_map_centroidal_result(
            model, nid_map, stop_on_failure=stop_on_failure)

        # if self.create_secondary_actors and not IS_TESTING and 'dev' in __version__:
        #     self.sidebar_nastran = ModelSidebar(self.gui, nastran_io=self)
        #     self.sidebar_nastran.set_model(model)
        #
        #     self.res_dock_nastran = QDockWidget("Nastran Model", self)
        #     self.res_dock_nastran.setObjectName("nastran_model")
        #     self.res_dock_nastran.setWidget(self.sidebar_nastran)
        #     self.addDockWidget(QtCore.Qt.RightDockWidgetArea, self.res_dock_nastran)

        #self.res_dock.setWidget(self.res_widget)
        if plot:
            gui._finish_results_io2(model_name, [form], cases, reset_labels=reset_labels)
            try:
                gui.group_actions.create_groups_by_nastran_model(
                    get_bdf_property_names(model), get_bdf_material_names(model),
                    model.model_groups)
                element_ids = np.asarray(gui.element_ids)
                model_browser_obj = gui.model_browser_obj
                model_browser_obj.add_category(
                    'Element Type', get_bdf_element_type_groups(model, element_ids))
                model_browser_obj.add_category(
                    'Include File', get_bdf_include_file_groups(model, element_ids))
                model_browser_obj.include_file_children = get_bdf_include_file_children(model)
                constrained_node_ids, node_links = get_model_check_data(model)
                gui.model_check_obj.set_model(np.asarray(gui.node_ids), self.xyz_cid0,
                                              constrained_node_ids, node_links)
                if gui.contact_display_obj is not None:
                    gui.contact_display_obj.set_contact(*get_contact_data(model))
            except Exception as error:
                # the groups are a convenience; a bad group must not stop the model from loading
                gui.log_error(f'cannot create the property/material/model groups, '
                              f'Model Browser categories, Model Check, or contact data: {error}')
                if IS_TESTING:
                    raise
        else:
            gui._set_results([form], cases)

    def _register_shell_thickness(self, model: BDF) -> None:
        """Lazily register 2D structural shell thickness + ZOFFS on 'main'."""
        gui = self.gui
        gui.shell_thickness_data.pop('main', None)
        gui.shell_thickness_grids.pop('main', None)
        main_prop = gui.geometry_properties.get('main')
        if main_prop is not None:
            main_prop.has_shell_thickness = False
            main_prop.show_shell_thickness = False

        shell_types = ('CQUAD4', 'CTRIA3', 'CQUAD8', 'CTRIA6', 'CQUADR', 'CTRIAR')
        if not any(model.card_count.get(t, 0) > 0 for t in shell_types):
            return

        def _extract():
            from pyNastran.gui.utils.vtk.shell_thickness import ShellThicknessData
            eids = np.asarray(gui.element_ids, dtype=np.int64)
            cell_indices: list[int] = []
            thickness_rows: list[list[float]] = []
            offset_rows: list[float] = []
            shell_set = set(shell_types)
            for icell, eid in enumerate(eids):
                elem = model.elements.get(int(eid))
                if elem is None or elem.type not in shell_set:
                    continue
                try:
                    t_nom = float(elem.Thickness())
                except Exception:
                    continue
                if not np.isfinite(t_nom) or t_nom <= 0.0:
                    continue
                # Per-corner thickness overrides (T1..T4) if present
                tflag = getattr(elem, 'Tflag', 0) or 0
                raw_ts = [getattr(elem, f'T{k}', None) for k in (1, 2, 3, 4)]
                if any(v is not None for v in raw_ts):
                    corners = []
                    for v in raw_ts:
                        if v is None:
                            corners.append(t_nom)
                        elif tflag == 1:
                            corners.append(float(v) * t_nom)
                        else:
                            corners.append(float(v))
                else:
                    corners = [t_nom, t_nom, t_nom, t_nom]
                zoff = float(getattr(elem, 'zoffset', 0.0) or 0.0)
                pid_ref = getattr(elem, 'pid_ref', None)
                if pid_ref is not None and getattr(pid_ref, 'type', '') in ('PCOMP', 'PCOMPG'):
                    z0 = getattr(pid_ref, 'z0', None)
                    if z0 is not None and np.isfinite(z0):
                        zoff += float(z0) + 0.5 * t_nom
                cell_indices.append(icell)
                thickness_rows.append(corners)
                offset_rows.append(zoff)
            if not cell_indices:
                return None
            return ShellThicknessData(
                thickness=np.asarray(thickness_rows, dtype=np.float64),
                offset=np.asarray(offset_rows, dtype=np.float64),
                cell_indices=np.asarray(cell_indices, dtype=np.int64),
            )

        gui.register_shell_thickness('main', provider=_extract)

    def update_caeros(self, obj: BDF) -> None:
        """the update call for the ModifyMenu"""
        model: BDF = self.model
        model._uncross_reference_aero()
        model._cross_reference_aero(check_caero_element_ids=False)
        obj.uncross_reference()
        obj.safe_cross_reference()

        out_dict = self.make_caeros(model)
        box_id_to_caero_element_map = out_dict['box_id_to_caero_element_map']
        cs_box_ids = out_dict['cs_box_ids']
        caero_points = out_dict['caero_points']
        has_control_surface = out_dict['has_control_surface']

        self.has_caero = out_dict['has_caero']
        self._create_aero(model, box_id_to_caero_element_map, cs_box_ids,
                          caero_points, has_control_surface)
        self.Render()

    def _create_aero(self, model: BDF,
                     box_id_to_caero_element_map: dict[int, Any],
                     cs_box_ids: dict[str, np.ndarray],
                     caero_points: np.ndarray,
                     has_control_surface: bool):
        # fill grids
        zfighting_offset0 = 0.001
        zfighting_offset = zfighting_offset0
        self._create_splines(model, box_id_to_caero_element_map, caero_points)
        gui: MainWindow = self.gui
        if 'caero' in gui.alt_grids:
            self.set_caero_grid(model)
            self.set_caero_box_grid(model)
            if 'caero_interference' in gui.alt_grids:
                self.set_caero_interference_grid(model)
            if has_control_surface:
                cs_name = 'caero_control_surfaces'
                self.set_caero_control_surface_grid(
                    cs_name, cs_box_ids[cs_name],
                    box_id_to_caero_element_map, caero_points,
                    zfighting_offset=zfighting_offset)
                zfighting_offset += zfighting_offset0

                # sort the control surfaces
                labels_to_aesurfs = {aesurf.label: aesurf for aesurf in model.aesurf.values()}
                if len(labels_to_aesurfs) != len(model.aesurf):
                    msg = (
                        'Expected same number of label->aesurf as aid->aesurf\n'
                        'labels_to_aesurfs = %r\n'
                        'model.aesurf = %r\n' % (labels_to_aesurfs, model.aesurf))
                    raise RuntimeError(msg)

                for unused_label, aesurf in sorted(labels_to_aesurfs.items()):
                    #reset_labels = False
                    cs_name = f'{aesurf.label}_control_surface'
                    self.set_caero_control_surface_grid(
                        cs_name, cs_box_ids[cs_name],
                        box_id_to_caero_element_map, caero_points, note=aesurf.label,
                        zfighting_offset=zfighting_offset)
                    zfighting_offset += zfighting_offset0

    def _set_subcases_unvectorized(self, model: BDF,
                                   form,
                                   cases: dict[int, Any],
                                   icase: int,
                                   xref_nodes: bool,
                                   xref_loads: bool) -> int:
        """helper for ``load_nastran_geometry_unvectorized``"""
        gui: MainWindow = self.gui
        settings: Settings = gui.settings
        colormap = settings.colormap
        form0 = form[2]
        assert icase is not None
        nsubcases = len(model.subcases)
        log = gui.log
        for subcase_idi, subcase in sorted(model.subcases.items()):
            if not xref_nodes:
                continue

            subcase_id = subcase_idi
            if subcase_id == 0 and nsubcases == 1:
                subcase_id = 1
            elif subcase_id == 0:
                continue
            gui.log_debug('NastranIOv subcase_id = %s' % subcase_id)

            subtitle = ''
            if 'SUBTITLE' in subcase:
                subtitle, options = subcase.get_parameter('SUBTITLE')
                del options

            load_str = f'Load Case={subcase_id:d}' if subtitle == '' else 'Load Case=%i; %s' % (
                subcase_id, subtitle)
            formi = (load_str, None, [])
            formii = formi[2]

            assert icase is not None
            if self.normals is not None and self.plot_applied_loads:
                icase = self._plot_applied_loads(
                    model, cases, formii, icase, subcase_idi, xref_loads=xref_loads,
                    colormap=colormap,
                )
                # we already plotted the pressure
                plot_pressures = False
            else:
                plot_pressures = True

            if plot_pressures:  # and self._plot_pressures:
                try:
                    icase = self._plot_pressures(
                        model, cases, formii, icase, subcase_idi)
                except KeyError:
                    s = StringIO()
                    traceback.print_exc(file=s)
                    sout = s.getvalue()
                    gui.log_error(sout)
                    print(sout)

            if len(formii):
                form0.append(formi)
        return icase

    def _set_caero_representation(self, has_control_surface: bool) -> None:
        """
        Parameters
        ----------
        has_control_surface : bool
            is there a control surface

        """
        gui: MainWindow = self.gui
        geometry_actors = gui.geometry_actors
        if 'caero_control_surfaces' in geometry_actors:
            gui.geometry_properties['caero_control_surfaces'].opacity = 0.5
            geometry_actors['caero_control_surfaces'].Modified()

        if 'caero' not in geometry_actors:
            return
        geometry_actors['caero'].Modified()
        geometry_actors['caero_boxes'].Modified()

    def _create_splines(self, model: BDF,
                        box_id_to_caero_element_map: dict[int, int],
                        caero_points: np.ndarray) -> None:
        """
        Sets the following actors:
          - spline_%s_structure_points % spline_id
          - spline_%s_boxes % spline_id
          - all_spline_points / all_spline_boxes (only for 2+ splines)

        Parameters
        ----------
        model : BDF()
            the bdf model
        box_id_to_caero_element_map : dict[key] : value
            ???
        caero_points : ???
            ???
        """
        stored_msg = []
        if not len(model.splines):
            return

        gui: MainWindow = self.gui
        log = self.log
        # 0 - caero / caero_boxes
        # 1 - control surface
        # 3/5/7/... - spline points
        # 2/4/6/... - spline panels
        iaero = 2
        nsplines = 0
        all_structure_points_list = []
        all_aero_box_ids_list = []
        for spline_id, spline in sorted(model.splines.items()):
            # SPLINE2 -> spline2
            # SPLINE3_ZONEA -> spline3
            spline_type = spline.type.lower().split('_')[0]

            setg_ref = spline.setg_ref
            if setg_ref is None:
                msg = 'error cross referencing SPLINE:\n%s' % spline.rstrip()
                #n, filename = log_properties(1)
                #print(filename, n)
                #stored_msg.append(msg)
                log.error(msg)
                #raise RuntimeError(msg)
                continue
            else:
                structure_points = setg_ref.get_ids()

            all_structure_points_list.extend(structure_points)
            nsplines += 1
            try:
                aero_box_ids = spline.aero_element_ids
            except Exception:
                print(spline.object_attributes())
                print(spline.object_methods())
                raise
            if spline.type != 'SPLINE3_ZAERO':
                assert len(aero_box_ids) > 0, spline
            all_aero_box_ids_list.extend(aero_box_ids)
            # the control surfaces all lie perfectly on top of each other
            # such that we have z fighting, so based on the aero index,
            # we calculate a z offset.
            zfighting_offset = 0.0001 * (iaero + 1)
            # the boxes + structure points are one row in Edit Geometry Properties
            merge_name = f'{spline_type}_{spline_id:d}'
            grid_name = f'{merge_name}_structure_points'
            gui.create_alternate_vtk_grid(
                grid_name, color=BLUE_FLOAT, opacity=1.0, point_size=5,
                representation='point', is_visible=False, merge_name=merge_name)
            msg = f', which is required by {grid_name!r}'
            stored_msgi = self._add_nastran_nodes_to_grid(
                grid_name, structure_points, model, msg, store_msg=True)

            zfighting_offset = 0.0001 * (iaero + 2)
            grid_name = f'{merge_name}_boxes'
            gui.create_alternate_vtk_grid(
                grid_name, color=BLUE_FLOAT, opacity=0.3,
                line_width=4,
                representation='toggle', is_visible=False, merge_name=merge_name)
            stored_msgi2 = self.set_caero_control_surface_grid(
                grid_name, aero_box_ids,
                box_id_to_caero_element_map, caero_points,
                zfighting_offset=zfighting_offset, store_msg=True)
            iaero += 2
            if stored_msgi:
                stored_msg.append(stored_msgi)
            if stored_msgi2:
                stored_msg.append(stored_msgi2)

        all_structure_points = np.unique(all_structure_points_list)
        if nsplines > 1:
            grid_name = 'all_spline_points'
            gui.create_alternate_vtk_grid(
                grid_name, color=BLUE_FLOAT, opacity=1.0, point_size=5,
                representation='point', is_visible=False, merge_name='all_splines')
            msg = f', which is required by {grid_name!r}'
            stored_msgi = self._add_nastran_nodes_to_grid(
                grid_name, all_structure_points, model, msg, store_msg=True)
            if stored_msgi:
                stored_msg.append(stored_msgi)

            # union of the splined boxes; boxes in caero_boxes but not here
            # are unsplined (they carry aero load that never reaches the FEM)
            all_aero_box_ids = np.unique(all_aero_box_ids_list)
            if len(all_aero_box_ids):
                grid_name = 'all_spline_boxes'
                gui.create_alternate_vtk_grid(
                    grid_name, color=BLUE_FLOAT, opacity=0.3,
                    line_width=4,
                    representation='toggle', is_visible=False,
                    merge_name='all_splines')
                zfighting_offset = 0.0001 * (iaero + 1)
                # missing boxes were already reported per spline above, so
                # the duplicate message is dropped
                self.set_caero_control_surface_grid(
                    grid_name, all_aero_box_ids,
                    box_id_to_caero_element_map, caero_points,
                    zfighting_offset=zfighting_offset, store_msg=True)

        if stored_msg:
            # Warnings can be created here for missing spline nodes/boxes
            # (including ZAERO negative mirrored half-span NIDs).
            log.warning('\n' + '\n'.join(stored_msg))

    def make_caeros(self, model: BDF) -> dict[str, Any]:
        """
        Creates the CAERO panel inputs including:
         - caero
         - caero_boxes
         - caero_control_surfaces
         - N control surfaces

        Parameters
        ----------
        model : BDF()
            the bdf model

        Returns
        -------
        caero_points : (N_aero_points, 3) float ndarray
            the xyz points for the aero panels
            N_aero_points can be 0
        ncaeros : int
            the number of aero sub-panels?
        ncaeros_sub : int
            ???
        ncaeros_cs : int
            ???
        ncaeros_points : int
            number of points for the caero coarse grid
        ncaero_sub_points : int
            number of points for the caero fine/aerobox grid
        has_control_surface : bool
            is there a control surface
        box_id_to_caero_element_map : dict[box_id] = box_index
            used to map the CAEROx box id to index in the ???
            (aero panel elements) array, which will be used with
            cs_box_ids
        cs_box_ids : dict[control_surface_name] : list[panel ids]
            list of panels used by each aero panel

        """
        gui: MainWindow = self.gui
        nastran_settings: NastranSettings = gui.settings.nastran_settings
        is_aero = nastran_settings.is_aero

        # when caeros is empty, SPLINEx/AESURF cannot be defined
        if not is_aero or len(model.caeros) == 0:
            caero_points = np.empty((0, 3))
            has_caero = False
            ncaeros = 0
            ncaeros_sub = 0
            ncaeros_cs = 0
            ncaeros_points = 0
            ncaero_sub_points = 0
            has_control_surface = False
            box_id_to_caero_element_map = {}
            cs_box_ids = defaultdict(list)
            all_control_surface_name = ''
            #caero_control_surface_names = []
            out_dict = {
                'has_caero': has_caero,
                'caero_points': caero_points,
                'ncaeros': ncaeros,
                'ncaeros_sub': ncaeros_sub,
                'ncaeros_cs': ncaeros_cs,
                'ncaeros_points': ncaeros_points,
                'ncaero_sub_points': ncaero_sub_points,
                'has_control_surface': has_control_surface,
                'box_id_to_caero_element_map': box_id_to_caero_element_map,
                'cs_box_ids': cs_box_ids,
            }
            return out_dict

        all_control_surface_name, caero_control_surfaces, out, out_dict = build_caero_paneling(model)
        if any(caero.type == 'CAERO2' for caero in model.caeros.values()):
            gui.create_alternate_vtk_grid(
                'caero_interference', color=PURPLE_FLOAT, line_width=1, opacity=0.3,
                representation='toggle', is_visible=True, is_pickable=False)
        if all_control_surface_name:
            gui.create_alternate_vtk_grid(
                'caero_control_surfaces', color=PINK_FLOAT, line_width=5, opacity=1.0,
                representation='surface', is_visible=False)

        for cs_name in caero_control_surfaces:
            gui.create_alternate_vtk_grid(
                cs_name, color=PINK_FLOAT, line_width=5, opacity=0.5,
                representation='surface')
        return out_dict

    def set_caero_grid(self, model: BDF) -> None:
        """
        Sets the CAERO panel geometry.

        Parameters
        ----------
        model : BDF()
            the bdf model

        """
        gui: MainWindow = self.gui
        xyzs = []
        max_cpoints = []
        min_cpoints = []

        zfighting_offset = 0.0001
        caero_grid = gui.alt_grids['caero']
        quad_type = 9
        j = 0
        for unused_eid, element in sorted(model.caeros.items()):
            if isinstance(element, (CAERO1, CAERO3, CAERO4, CAERO5, CAERO7)):
                # wing panel
                cpoints = element.get_points()
                cpoints[0][2] += zfighting_offset
                cpoints[1][2] += zfighting_offset
                max_cpoints.append(np.array(cpoints).max(axis=0))
                min_cpoints.append(np.array(cpoints).min(axis=0))

                elem = vtkQuad()
                point_ids = elem.GetPointIds()
                point_ids.SetId(0, j)
                point_ids.SetId(1, j + 1)
                point_ids.SetId(2, j + 2)
                point_ids.SetId(3, j + 3)
                xyzs.append(cpoints[0])
                xyzs.append(cpoints[1])
                xyzs.append(cpoints[2])
                xyzs.append(cpoints[3])
                caero_grid.InsertNextCell(quad_type, point_ids)
                j += 4
            elif isinstance(element, (CAERO2, BODY7)):
                # slender body

                #if 0:  # pragma: no cover
                # 1D version
                #cpoints = element.get_points()
                #cpoints[:, 2] += zfighting_offset
                #max_cpoints.append(np.array(cpoints).max(axis=0))
                #min_cpoints.append(np.array(cpoints).min(axis=0))

                #elem = vtkLine()
                #point_ids = elem.GetPointIds()
                #point_ids.SetId(0, j)
                #point_ids.SetId(1, j + 1)
                #xyzs.append(cpoints[0])
                #xyzs.append(cpoints[1])
                #j += 2
                #caero_grid.InsertNextCell(elem.GetCellType(), point_ids)

                #else:
                # 3D version
                # no z-fighting offset: a body doesn't overlap a CAERO1 panel
                xyz, elems = element.get_points_elements_3d()
                assert xyz is not None, element
                for elemi in elems:
                    elem = vtkQuad()
                    point_ids = elem.GetPointIds()
                    point_ids.SetId(0, j)
                    point_ids.SetId(1, j + 1)
                    point_ids.SetId(2, j + 2)
                    point_ids.SetId(3, j + 3)
                    n1, n2, n3, n4 = elemi

                    xyzs.append(xyz[n1, :])
                    xyzs.append(xyz[n2, :])
                    xyzs.append(xyz[n3, :])
                    xyzs.append(xyz[n4, :])

                    #cpoints = element.get_points()
                    #cpoints[0][2] += zfighting_offset
                    #cpoints[1][2] += zfighting_offset
                    #max_cpoints.append(np.array(cpoints).max(axis=0))
                    #min_cpoints.append(np.array(cpoints).min(axis=0))
                    caero_grid.InsertNextCell(quad_type, point_ids)
                    j += 4
            else:
                gui.log_info(f'skipping {element.type}')

        if len(xyzs) and len(max_cpoints):
            amax = np.vstack(max_cpoints).max(axis=0)
            amin = np.vstack(min_cpoints).min(axis=0)
            dxyz = amin - amax
            gui.log_info(
                f'CAERO.max  = {amax}\n'
                f'CAERO.min  = {amin}\n'
                f'CAERO.dxyz = {dxyz}'
            )

        xyz = np.array(xyzs)
        xyz = gui.scale_length(xyz)
        vtk_points = numpy_to_vtk_points(xyz, points=None, dtype='<f', deep=1)
        caero_grid.SetPoints(vtk_points)
        #gui.alt_grids['caero']
        #edge_mapper.SetResolveCoincidentTopologyToPolygonOffset()

    def set_caero_interference_grid(self, model: BDF) -> None:
        """
        Sets the CAERO2 interference tube geometry (translucent shell).

        One quad cell per interference element and PAERO2 theta point
        (wide theta cells are split into several quads); see
        ``CAERO2.get_interference_points_elements_3d``.

        Parameters
        ----------
        model : BDF()
            the bdf model

        """
        gui: MainWindow = self.gui
        xyzs = []
        elements = []
        npoints = 0
        for unused_eid, caero in sorted(model.caeros.items()):
            if caero.type != 'CAERO2':
                continue
            xyz, elems, unused_ielement, unused_theta = caero.get_interference_points_elements_3d()
            xyzs.append(xyz)
            elements.append(elems + npoints)
            npoints += xyz.shape[0]
        if len(xyzs) == 0:  # pragma: no cover
            return
        grid = gui.alt_grids['caero_interference']
        quad_etype = 9
        create_vtk_cells_of_constant_element_type(grid, np.vstack(elements), quad_etype)
        nodes = gui.scale_length(np.vstack(xyzs))
        vtk_points = numpy_to_vtk_points(nodes, points=None, dtype='<f', deep=1)
        grid.SetPoints(vtk_points)

    def set_caero_box_grid(self, model: BDF) -> None:
        """
        Sets the CAERO sub-panel geometry.

        Parameters
        ----------
        model : BDF()
            the bdf model

        """
        nodes, elements = get_caero_box_grid(model)
        if elements.shape[0] == 0:  # pragma: no cover
            return
        gui: MainWindow = self.gui
        grid = gui.alt_grids['caero_boxes']
        quad_etype = 9
        create_vtk_cells_of_constant_element_type(grid, elements, quad_etype)

        nodes = gui.scale_length(nodes)
        vtk_points = numpy_to_vtk_points(nodes, points=None, dtype='<f', deep=1)
        grid.SetPoints(vtk_points)
        return

    def set_caero_control_surface_grid(self, name: str,
                                       cs_box_ids: list[int] | npt.NDArray[np.int32],
                                       box_id_to_caero_element_map: dict[int, Any],
                                       caero_points: np.ndarray,
                                       note: Optional[str]=None,
                                       zfighting_offset: float=0.001,
                                       store_msg: bool=False) -> str:
        """
        Creates a single CAERO control surface?

        Parameters
        ----------
        name : str
            ???
        aero_box_ids : list[int]
            the ids of the box as seen on the AESURF? SET card?
        box_id_to_caero_element_map : dict[key]=value
            key : ???
                ???
            value : ???
                ???
        caero_points : (ncaero_points, 3)
            the xyz coordinates used by the CAEROx actor
        label : str / None
            None : no label will be used
            str : the name of the control surface card will be placed
            at the centroid of the panel
        zfighting_offset : float
            z-fighting is when two elements "fight" for who is in front
            leading.  The standard way to fix this is to bump the
            element.

        Returns
        -------
        stored_msg : str
            ???

        """
        gui: MainWindow = self.gui
        log: SimpleLogger = gui.log
        boxes_to_show, stored_msg = check_for_missing_control_surface_boxes(
            name, cs_box_ids, box_id_to_caero_element_map, log,
            store_msg=store_msg)
        # if not boxes_to_show:
        #     print('*%s' % name)
        #     print('*%s' % boxes_to_show)
        #     return
        #
        # if name not in gui.alt_grids:
        #     print('**%s' % name)
        #     return

        grid = gui.alt_grids[name]
        grid.Reset()

        # print(f'control surface: {name!r}')
        # print(f'  boxes_to_show = {boxes_to_show}')
        all_points, elements, centroids, areas = get_caero_control_surface_grid(
            grid, name,
            box_id_to_caero_element_map,
            caero_points, boxes_to_show, log)

        if len(all_points) == 0:
            log.error('deleting %r' % name)

            # name = spline_1000_boxes
            sname = name.split('_')
            sname[-1] = 'structure_points'

            # points_name = spline_1000_structure_points
            points_name = '_'.join(sname)
            log.error(f'deleting {points_name!r}')

            gui.remove_alt_grid(name, remove_geometry_property=True)
            gui.remove_alt_grid(points_name, remove_geometry_property=True)
            return stored_msg

        # combine all the points
        all_points_array = np.vstack(all_points)
        all_points_array = gui.scale_length(all_points_array)

        #vtk_etype = 9 # vtkQuad
        #create_vtk_cells_of_constant_element_type(grid, elements, vtk_etype)

        # shift z to remove z-fighting with caero in surface representation
        all_points_array[:, [1, 2]] += zfighting_offset

        # get the vtk object
        vtk_points = numpy_to_vtk_points(all_points_array, deep=0)
        grid.SetPoints(vtk_points)

        # if missing_boxes:
        #     msg = 'Missing CAERO AELIST boxes: ' + str(missing_boxes)
        #     gui.log_error(msg)
        if note:
            # points_list (15, 4, 3) = (elements, nodes, 3)
            xyz_centroid = np.average(centroids, weights=areas, axis=0)
            x, y, z = gui.scale_length(xyz_centroid)

            text = str(note)
            # slot = gui.label_actors[-1]

            slot = gui.reset_label_actors(name)
            annotation = gui.create_annotation(text, x, y, z)
            slot.append(annotation)
        return stored_msg

    def set_spc_mpc_suport_grid(self, model: BDF,
                                nid_to_pid_map: dict[int, list[int]],
                                idtype: npt.DTypeLike):
        """
        for each subcase, make secondary actors including:
         - spc_id=spc_id
         - mpc_id=mpc_id              (includes rigid elements)
         - mpc_dependent_id=mpc_id    (includes rigid elements)
         - mpc_independent_id=mpc_id  (includes rigid elements)
         - suport_id=suport1_id       (includes SUPORT/SUPORT1)

        TODO: consider changing the varying ids to huh???
        """
        gui: MainWindow = self.gui
        nastran_settings: NastranSettings = gui.settings.nastran_settings
        spc_names = []
        mpc_names = []
        suport_names = []

        #print('getting rigid')
        rigid_lines = model._get_rigid()

        spc_ids_used = set()
        mpc_ids_used = set()
        suport1_ids_used = set()

        spc_to_subcase = defaultdict(list)
        mpc_to_subcase = defaultdict(list)
        #suport1_to_subcase = defaultdict(list)
        for subcase_id, subcase in sorted(model.subcases.items()):
            if 'SPC' in subcase:
                spc_id = subcase.get_int_parameter('SPC')
                if spc_id is not None:
                    nspcs = model.card_count['SPC'] if 'SPC' in model.card_count else 0
                    nspc1s = model.card_count['SPC1'] if 'SPC1' in model.card_count else 0
                    nspcds = model.card_count['SPCD'] if 'SPCD' in model.card_count else 0

                    # TODO: this line seems too loose...
                    # TODO: why aren't SPCDs included?
                    if nspcs + nspc1s + nspcds:
                        spc_to_subcase[spc_id].append(subcase_id)

            if 'MPC' in subcase:
                mpc_id = subcase.get_int_parameter('MPC')
                if mpc_id is not None:
                    # TODO: this line seems too loose
                    nmpcs = model.card_count['MPC'] if 'MPC' in model.card_count else 0
                    if nmpcs:
                        mpc_to_subcase[mpc_id].append(subcase_id)

        for spc_id in chain(model.spcs, model.spcadds):
            spc_name = f'SPC={spc_id:d}'
            if spc_id in mpc_to_subcase:
                subcases = spc_to_subcase[spc_id]
                spc_name += ': Subcases='
                spc_name += ', '.join(str(subcase_id) for subcase_id in subcases)
            spc_names += self._fill_spc(spc_id, spc_name, model, nid_to_pid_map)

        if nastran_settings.is_rbe:
            for mpc_id in chain(model.mpcs, model.mpcadds):
                depname = f'MPC={mpc_id:d}_dependent'
                indname = f'MPC={mpc_id:d}_independent'
                linename = f'MPC={mpc_id:d}_lines'
                if mpc_id in mpc_to_subcase:
                    subcases = mpc_to_subcase[mpc_id]
                    mpc_name = ': Subcases='
                    mpc_name += ', '.join(str(subcase_id) for subcase_id in subcases)
                    depname += mpc_name
                    indname += mpc_name
                    linename += mpc_name

                lines = get_mpc_node_ids(model, mpc_id, stop_on_failure=False)
                lines2 = list(lines)
                mpc_names += self._fill_dependent_independent(
                    mpc_id, model, lines2,
                    depname, indname, linename, idtype)

        if 0:  # pragma: no cover
            for subcase_id, subcase in sorted(model.subcases.items()):
                if 'SPC' in subcase:
                    spc_id = subcase.get_int_parameter('SPC')
                    if spc_id is not None and spc_id not in spc_ids_used:
                        spc_ids_used.add(spc_id)
                        nspcs = model.card_count['SPC'] if 'SPC' in model.card_count else 0
                        nspc1s = model.card_count['SPC1'] if 'SPC1' in model.card_count else 0
                        nspcds = model.card_count['SPCD'] if 'SPCD' in model.card_count else 0

                        # TODO: this line seems too loose...
                        # TODO: why aren't SPCDs included?
                        if nspcs + nspc1s + nspcds:
                            spc_name = 'spc_id=%i' % spc_id
                            spc_names += self._fill_spc(spc_id, spc_name, model, nid_to_pid_map)

                # rigid body elements and MPCs
                if 'MPC' in subcase:
                    mpc_id = subcase.get_int_parameter('MPC')
                    if mpc_id is not None and mpc_id not in mpc_ids_used:
                        mpc_ids_used.add(mpc_id)

                        # TODO: this line seems too loose
                        nmpcs = model.card_count['MPC'] if 'MPC' in model.card_count else 0
                        if nmpcs:
                            lines = get_mpc_node_ids(model, mpc_id, stop_on_failure=False)
                            lines2 = list(lines)
                            depname = 'mpc_id=%i_dependent' % mpc_id
                            indname = 'mpc_id=%i_independent' % mpc_id
                            linename = 'mpc_id=%i_lines' % mpc_id
                            mpc_names += self._fill_dependent_independent(
                                mpc_id, model, lines2,
                                depname, indname, linename, idtype)

                # SUPORTs are node/dofs that deconstrained to allow rigid body motion
                # SUPORT1s are subcase-specific SUPORT cards
                if 'SUPORT1' in subcase.params:  # TODO: should this be SUPORT?
                    suport_id = subcase.get_int_parameter('SUPORT1')

                    # TODO: is this line correct???
                    if 'SUPORT' in model.card_count or 'SUPORT1' in model.card_count:

                        # TODO: this "if block" seems unnecessary
                        if suport_id is not None and suport_id not in suport1_ids_used:
                            # SUPORT1 / SUPORT
                            suport1_ids_used.add(suport_id)
                            suport_name = self._fill_suport(suport_id, subcase_id, model)
                            suport_names.append(suport_name)

        # create a SUPORT actor if there are no SUPORT1s
        # otherwise, we already included it in suport_id=suport_id
        if len(suport_names) == 0 and model.suport:
            # handle SUPORT without SUPORT1
            ids = []
            for suport in model.suport:
                idsi = suport.node_ids
                ids += idsi
            grid_name = 'SUPORT'
            gui.create_alternate_vtk_grid(
                grid_name, color=RED_FLOAT, opacity=1.0, point_size=4,
                representation='point', is_visible=True)

        if nastran_settings.is_rbe and len(rigid_lines):
            # handle RBEs without MPCs
            mpc_id = 0
            depname = 'rigid_dependent'
            indname = 'rigid_independent'
            linename = 'rigid_lines'
            mpc_names += self._fill_dependent_independent(
                mpc_id, model, rigid_lines,
                depname, indname, linename, idtype)

        for grid_name, group in model.model_groups.items():
            if group.nodes is None or not len(group.nodes):
                continue
            nids_colon = []
            for groupi in group.nodes:
                colon_groupi = '%d:%d:%d' % groupi
                expanded_nids = _apply_colon_set(colon_groupi)
                nids_colon.extend(expanded_nids)
            nids = np.unique(np.hstack(nids_colon))
            msg = f', which is required by {grid_name!r}'
            gui.create_alternate_vtk_grid(
                grid_name, color=RED_FLOAT, opacity=1.0, point_size=4,
                representation='point', is_visible=group.is_visible)
            self._add_nastran_nodes_to_grid(grid_name, nids, model, msg)
            del nids, nids_colon

        geometry_names = spc_names + mpc_names + suport_names
        return geometry_names

    def _fill_spc(self, spc_id: int, spc_name: str, model: BDF,
                  nid_to_pid_map: dict[int, list[int]]) -> list[str]:
        """creates the spc secondary actors"""
        spc_names = [spc_name]
        gui: MainWindow = self.gui
        gui.create_alternate_vtk_grid(
            spc_name, color=PURPLE_FLOAT, line_width=5, opacity=1.,
            point_size=5, representation='point', is_visible=False)

        # node_ids = model.get_SPCx_node_ids(spc_id)
        node_ids_c1 = model.get_SPCx_node_ids_c1(
            spc_id, stop_on_failure=False)

        node_ids = []
        for nid, c1 in node_ids_c1.items():
            assert isinstance(nid, int), nid
            nid = cast(int, nid)
            if nid_to_pid_map is not None:
                plot_node = False
                try:
                    pids = nid_to_pid_map[nid]
                except KeyError:
                    pids = []
                for pid in pids:
                    if pid == 0:
                        # CONROD
                        continue
                    if pid is None:
                        print('pid is None in _fill_spc...')
                        continue
                    if pid < 0:
                        print('pid=%s in _fill_spc...' % pid)
                        continue
                    prop = model.properties[pid]
                    if prop.type not in ['PSOLID', 'PLSOLID']:
                        plot_node = True
                if not plot_node:
                    # don't include 456 constraints if they're ONLY on solid elements
                    # if we had any bar/plate/etc. elements that use this node, we'll plot the node
                    if not('1' in c1 or '2' in c1 or '3' in c1):
                        continue
            node_ids.append(nid)

        node_ids = np.unique(node_ids)
        msg = ', which is required by %r' % spc_name
        self._add_nastran_nodes_to_grid(spc_name, node_ids, model, msg)
        return spc_names

    def create_bar_pin_flag_text(self, unused_pin_flag=None):
        """
        Lists the pin flag for each element (that has a pin flag)
        self.nid_release_map is set by ``_fill_bar_yz``

        TODO: needs a better interface in the gui
        """
        gui: MainWindow = self.gui
        nids = []
        text = []
        #result_name = self.icase
        result_name = 'ElementID'
        for nid, data in sorted(self.nid_release_map.items()):
            sub_release_map = defaultdict(str)
            for (eid, pin_flagi) in data:
                sub_release_map[pin_flagi] += (str(eid) + ', ')
            texti = '\n'.join(['%s-%s' % (pin_flagi, msg.rstrip(', '))
                               for (pin_flagi, msg) in sorted(sub_release_map.items())])

            # super messy
            #texti = ', '.join(['%s-%s'  % (pin_flagi, eid) for (eid, pin_flagi) in data])
            nids.append(nid)
            text.append(texti)
        gui.mark_nodes(nids, result_name, text)

    def _fill_bar_yz(self, unused_dim_max: float,
                     model: BDF, icase: int,
                     cases, form,
                     debug: bool=False) -> int:
        """
        plots the y, z vectors for CBAR & CBEAM elements
        """
        gui: MainWindow = self.gui
        include_rod = False
        card_types = ['CBAR', 'CBEAM', 'CBEND']
        if include_rod:
            card_types.append('CROD')
        out = model.get_card_ids_by_card_types(card_types=card_types)
        bar_beam_eids = out['CBAR'] + out['CBEAM'] + out['CBEND']
        if include_rod:
            bar_beam_eids += out['CROD']

        bar_pid_to_eids = get_beam_sections_map(model, bar_beam_eids)
        bar_nids = get_bar_nids(model, bar_beam_eids)
        #ugrid_temp = create_3d_beams(model, bar_pid_to_eids)

        self.bar_eids = {}
        self.bar_lines = {}
        if len(bar_beam_eids) == 0:
            return icase
        scale = 0.15

        # TODO: this should be reworked
        bar_nids, bar_types, nid_release_map = self._get_bar_yz_arrays(
            model, bar_beam_eids, bar_pid_to_eids,
            scale, debug)
        self.nid_release_map = nid_release_map

        bar_nids = list(bar_nids)
        gui.create_alternate_vtk_grid(
            'Bar Nodes', color=RED_FLOAT, line_width=1, opacity=1.,
            point_size=5, representation='point', bar_scale=0., is_visible=False)
        msg = ", which is required by 'Bar Nodes'"
        self._add_nastran_nodes_to_grid('Bar Nodes', bar_nids, model, msg)

        geo_form = form[2]
        bar_form = ('CBAR / CBEAM', None, [])
        #print('geo_form =', geo_form)
        #bar_types2 = {}
        bar_eids = []
        for bar_type, data in sorted(bar_types.items()):
            eids, lines_bar_y, lines_bar_z = data
            if len(eids):
                bar_eids.append(eids)
        ibars = 0
        if bar_eids:
            bar_eids = np.hstack(bar_eids)
            ibars = np.searchsorted(self.element_ids, bar_eids)

        for bar_type, data in sorted(bar_types.items()):
            eids, lines_bar_y, lines_bar_z = data
            if len(eids):
                if debug:  # pragma: no cover
                    print('bar_type = %r' % bar_type)
                    print('eids     = %r' % eids)
                    print('all_eids = %r' % self.element_ids.tolist())
                # if bar_type not in ['ROD', 'TUBE']:
                # y + z are one row in Edit Geometry Properties (own colors)
                bar_y = bar_type + '_y'
                bar_z = bar_type + '_z'

                gui.create_alternate_vtk_grid(
                    bar_y, color=GREEN_FLOAT, line_width=5, opacity=1.,
                    point_size=5, representation='bar', bar_scale=scale, is_visible=False,
                    merge_name=bar_type)
                gui.create_alternate_vtk_grid(
                    bar_z, color=BLUE_FLOAT, line_width=5, opacity=1.,
                    point_size=5, representation='bar', bar_scale=scale, is_visible=False,
                    merge_name=bar_type)

                self._add_nastran_lines_xyz_to_grid(bar_y, lines_bar_y, eids, scale)
                self._add_nastran_lines_xyz_to_grid(bar_z, lines_bar_z, eids, scale)

                # form = ['Geometry', None, []]
                i = np.searchsorted(self.element_ids, eids)
                is_type = np.full(self.element_ids.shape, -1, dtype='int32')
                is_type[ibars] = 0
                try:
                    is_type[i] = 1
                except Exception:
                    #print('self.element_ids =', self.element_ids)
                    #print('eids =', eids)
                    ii = np.where(i == len(self.element_ids))[0]
                    print('ii = %s' % ii)
                    print('failed eids =', eids[ii])
                    #assert self.element_ids[i] == eids
                    raise
                bar_form[2].append(['is_%s' % bar_type, icase, []])

                msg = 'is_%s' % bar_type
                type_res = GuiResult(0, header=msg, title=msg,
                                     location='centroid', scalar=is_type, mask_value=-1)
                cases[icase] = (type_res, (0, msg))
                icase += 1

        # print(geo_form)
        if len(bar_form[2]):
            geo_form.append(bar_form)
        return icase

    def _add_nastran_lines_xyz_to_grid(self, name: str, lines, eids,
                                       bar_scale: float) -> None:
        """
        creates the bar orientation vector lines

        Parameters
        ----------
        lines : (nlines, 6) float
            [centroid, centroid + axis * L * bar_scale] per element
        bar_scale : float
            the scale the lines were built with; ``gui.bar_lines`` stores
            them at a scale of 1.0 (axis length = L), which is what
            ``set_bar_scale`` scales from
        """
        nlines = len(lines)
        nnodes = nlines * 2
        if nlines == 0:  # pragma: no cover
            return

        assert name != 'Bar Nodes', name
        gui: MainWindow = self.gui
        grid = gui.alt_grids[name]

        bar_eids = np.asarray(eids, dtype='int32')
        bar_lines = np.asarray(lines, dtype='float32').reshape(nlines, 6)
        self.bar_eids[name] = bar_eids
        unit_lines = bar_lines.copy()
        unit_lines[:, 3:] = bar_lines[:, :3] + (bar_lines[:, 3:] - bar_lines[:, :3]) / bar_scale
        self.bar_lines[name] = unit_lines

        nodes = bar_lines.reshape(nlines * 2, 3)
        points = numpy_to_vtk_points(nodes)
        elements = np.arange(0, nnodes, dtype='int32').reshape(nlines, 2)

        etype = 3  # vtkLine().GetCellType()
        create_vtk_cells_of_constant_element_type(grid, elements, etype)
        grid.SetPoints(points)

    def _fill_dependent_independent(self, unused_mpc_id: int,
                                    model: BDF, lines,
                                    depname: str, indname: str, linename: str,
                                    idtype: str) -> list[str]:
        """creates the mpc actors"""
        if not lines:
            return []
        gui: MainWindow = self.gui
        settings: NastranSettings = gui.settings.nastran_settings
        gui.create_alternate_vtk_grid(
            depname, color=RED_FLOAT, line_width=5, opacity=1.,
            point_size=5, representation='point', is_visible=False)
        gui.create_alternate_vtk_grid(
            indname, color=BLUE_FLOAT, line_width=5, opacity=1.,
            point_size=5, representation='point', is_visible=False)
        gui.create_alternate_vtk_grid(
            linename, color=settings.rbe_line_color, line_width=5, opacity=1.,
            point_size=5, representation='wire', is_visible=False)

        lines2 = []
        for line in lines:
            if line not in lines2:
                lines2.append(line)
        lines = np.array(lines2, dtype=idtype)
        dependent = lines[:, 0]
        independent = np.unique(lines[:, 1])
        self.dependents_nodes.update(dependent)
        unused_node_ids = np.unique(lines.ravel())

        msg = ', which is required by %r' % depname
        self._add_nastran_nodes_to_grid(depname, dependent, model, msg)

        msg = ', which is required by %r' % indname
        self._add_nastran_nodes_to_grid(indname, independent, model, msg)

        msg = ', which is required by %r' % linename
        self._add_nastran_lines_to_grid(linename, lines, model)

        mpc_names = [depname, indname, linename]
        return mpc_names

    def _add_nastran_nodes_to_grid(self, name: str,
                                   node_ids: list[int] | npt.NDArray[np.int_],
                                   model: BDF,
                                   msg: str, store_msg: bool=False):
        """used to create MPC independent/dependent nodes"""
        nnodes = len(node_ids)
        stored_msg = []
        if nnodes == 0:
            msg = f'0 nodes added for {name!r}'
            out_msg = store_warning(model.log, store_msg, msg)
            return out_msg
        gui: MainWindow = self.gui

        j = 0
        nid_map = gui.nid_map
        alt_grid = gui.alt_grids[name]
        missing_nodes = []
        xyzs = []
        # only the nodes actually added (in point order) may follow the
        # deflected model; a skipped node (not in nid_map) would raise a
        # KeyError in _update_follower_grids
        follower_nids = []
        for nid in sorted(node_ids):
            try:
                unused_i = nid_map[nid]
            except KeyError:
                missing_nodes.append(nid)
                continue

            if nid not in model.nodes:
                # I think this hits for SPOINTs
                missing_nodes.append(nid)
                continue
            # point = self.grid.GetPoint(i)
            # points.InsertPoint(j, *point)

            node = model.nodes[nid]
            xyzs.append(node.get_position())
            follower_nids.append(nid)

            #if 1:
            elem = vtkVertex()
            point_ids = elem.GetPointIds()
            point_ids.SetId(0, j)
            # else:
            #     elem = vtkSphere()
            #     dim_max = 1.0
            #     sphere_size = self._get_sphere_size(dim_max)
            #     elem.SetRadius(sphere_size)
            #     elem.SetCenter(points.GetPoint(j))

            alt_grid.InsertNextCell(elem.GetCellType(), point_ids)
            j += 1

        gui.follower_nodes[name] = follower_nids
        out_msg = ''
        if missing_nodes:
            # Warning can be created here when referenced nodes are missing
            # from the GUI mesh. In ZAERO models, negative NIDs (-nid) reference
            # X-Z mirrored half-span structural grids on a full-span aero model,
            # so split missing nodes into unmirrored (>0) and mirrored (<0).
            if model.is_zaero:
                missing_unmirrored = [str(nid) for nid in missing_nodes if nid >= 0]
                missing_mirrored = [str(nid) for nid in missing_nodes if nid < 0]
                parts = []
                if missing_unmirrored:
                    parts.append('unmirrored nids=[%s]' % ', '.join(missing_unmirrored))
                if missing_mirrored:
                    parts.append('mirrored nids=[%s]' % ', '.join(missing_mirrored))
                stored_msg = (
                    '%s do not exist%s '
                    '(ZAERO model: negative NIDs are mirrored half-span nodes; '
                    'positive NIDs are unmirrored nodes)' % (
                        '; '.join(parts), msg)
                )
            else:
                stored_msg = 'nids=[%s] do not exist%s' % (
                    ', '.join(str(nid) for nid in missing_nodes), msg)

        # the main mesh is drawn in the display units (Preferences units), so
        # the raw model xyz must be scaled the same way or the points land in
        # the wrong spot (e.g., in -> m makes them 39x too close to the origin)
        xyz = np.zeros((0, 3)) if len(xyzs) == 0 else np.array(xyzs, dtype='float64')
        xyz = gui.scale_length(xyz)
        points = numpy_to_vtk_points(xyz, deep=1)
        alt_grid.SetPoints(points)

        if stored_msg:
            # Emits or stores the missing-node warning constructed above.
            out_msg = store_warning(model.log, store_msg, stored_msg)
        return out_msg

    def _add_nastran_spoints_to_grid(self, spoints: list[int],
                                     nid_map: dict[int, int]) -> None:
        """used to create SPOINTs"""
        if not spoints:  # pragma: no cover
            return
        spoint_ids = list(spoints.keys())
        assert isinstance(spoint_ids, list), type(spoint_ids)

        nspoints = len(spoint_ids)
        name = 'SPoints'
        if nspoints == 0:
            self.log.warning(f'0 spoints added for {name!r}')
            return
        gui: MainWindow = self.gui
        gui.create_alternate_vtk_grid(
            name, color=BLUE_FLOAT, line_width=1, opacity=1.,
            point_size=5, representation='point', bar_scale=0., is_visible=True)

        follower_nids = []
        points = vtkPoints()
        points.SetNumberOfPoints(nspoints)

        j = 0
        alt_grid = gui.alt_grids[name]
        for spointi in sorted(spoint_ids):
            try:
                unused_i = nid_map[spointi]
            except KeyError:
                self.log.warning('spointi=%s does not exist' % spointi)
                continue

            if spointi not in spoints:
                self.log.warning('spointi=%s doesnt exist' % spointi)
                continue
            # point = self.grid.GetPoint(i)
            # points.InsertPoint(j, *point)

            points.InsertPoint(j, 0., 0., 0.)
            follower_nids.append(spointi)

            elem = vtkVertex()
            point_ids = elem.GetPointIds()
            point_ids.SetId(0, j)
            alt_grid.InsertNextCell(elem.GetCellType(), point_ids)
            j += 1
        alt_grid.SetPoints(points)
        gui.follower_nodes[name] = follower_nids

    def _add_nastran_lines_to_grid(self, name: str,
                                   lines: np.ndarray,
                                   model: BDF,
                                   nid_to_pid_map=None):
        """used to create MPC lines"""
        nlines = lines.shape[0]
        #nids = np.unique(lines)
        #nnodes = len(nids)
        nnodes = nlines * 2
        if nnodes == 0:  # pragma: no cover
            return
        gui: MainWindow = self.gui
        j = 0
        xyzs = []
        follower_nids = []
        etype = 3 # vtkLine
        nid_map = gui.nid_map
        alt_grid = gui.alt_grids[name]
        for nid1, nid2 in lines:
            try:
                unused_i1 = nid_map[nid1]
            except KeyError:
                model.log.warning('nid=%s does not exist' % nid1)
                continue
            try:
                unused_i2 = nid_map[nid2]
            except KeyError:
                model.log.warning('nid=%s does not exist' % nid2)
                continue

            if nid1 not in model.nodes or nid2 not in model.nodes:
                continue
            xyzs.append(model.nodes[nid1].get_position())
            xyzs.append(model.nodes[nid2].get_position())
            follower_nids.extend([nid1, nid2])

            elem = vtkLine()
            point_ids = elem.GetPointIds()
            point_ids.SetId(0, j)
            point_ids.SetId(1, j + 1)
            alt_grid.InsertNextCell(etype, point_ids)
            j += 2

        # scale to the display units like the main mesh
        xyz = np.zeros((0, 3)) if len(xyzs) == 0 else np.array(xyzs, dtype='float64')
        xyz = gui.scale_length(xyz)
        points = numpy_to_vtk_points(xyz, deep=1)
        alt_grid.SetPoints(points)
        gui.follower_nodes[name] = follower_nids

    def _fill_suport(self, suport_id: int,
                     unused_subcase_id: int,
                     model: BDF) -> str:
        """creates SUPORT and SUPORT1 nodes"""
        suport_name = f'suport1_id={suport_id:d}'
        gui: MainWindow = self.gui
        gui.create_alternate_vtk_grid(
            suport_name, color=RED_FLOAT, line_width=5, opacity=1., point_size=4,
            representation='point', is_visible=False)
        suport_nids = get_suport_node_ids(model, suport_id)
        msg = ', which is required by %r' % suport_name
        self._add_nastran_nodes_to_grid(suport_name, suport_nids, model, msg)
        return suport_name

    def _get_sphere_size(self, dim_max: float) -> float:
        return 0.01 * dim_max

    def map_elements(self, xyz_cid0: np.ndarray, nid_cp_cd: np.ndarray,
                     nid_map: dict[int, int],
                     model: BDF, j: int, dim_max: float,
                     plot: bool=True, xref_loads: bool=True):
        """
        Creates the elements

        nid_cp_cd : (nnodes, 3) int ndarray
            the node_id and coordinate systems corresponding to xyz_cid0
            used for setting the NodeID and CD coordinate results
        xyz_cid0 : (nnodes, 3) float ndarray
            the global xyz locations
        nid_map : dict[nid] : nid_index
            nid : int
                the GRID/SPOINT/EPOINT id
            nid_index : int
                the index for the GRID/SPOINT/EPOINT in xyz_cid0
        model : BDF()
            the model object
        j : int
            ???
        dim_max : float
            the max(dx, dy, dz) dimension
            use for ???
        """
        gui: MainWindow = self.gui
        grid = gui.grid
        settings: Settings = gui.settings
        nastran_settings: NastranSettings = settings.nastran_settings

        if nastran_settings.is_element_quality:
            out = self._map_elements1_quality(model, xyz_cid0, nid_cp_cd, dim_max, nid_map, j)
        else:
            out = self._map_elements1_no_quality(model, xyz_cid0, nid_cp_cd, dim_max, nid_map, j)
        (nid_to_pid_map, xyz_cid0, superelements, pids, nelements,
         material_coord, material_theta,
         area, min_interior_angle, max_interior_angle, max_aspect_ratio,
         max_skew_angle, taper_ratio, dideal_theta,
         area_ratio, min_edge_length, max_warp_angle) = out

        #self.grid_mapper.SetResolveCoincidentTopologyToPolygonOffset()
        grid.Modified()

        cases = {}

        self.gui.isubcase_name_map = {1: ['Nastran', '']}
        icase = 0
        form = ['Geometry', None, []]
        form0 = form[2]

        #new_cases = True
        # set to True to enable node_ids as an result
        nids_set = True
        if nids_set and self.gui.nnodes > 0:
            # this intentionally makes a deepcopy
            nids = np.array(nid_cp_cd[:, 0])
            cds = np.array(nid_cp_cd[:, 2])

            nid_res = GuiResult(0, header='NodeID', title='NodeID',
                                location='node', scalar=nids)
            cases[icase] = (nid_res, (0, 'NodeID'))
            form0.append(('NodeID', icase, []))
            icase += 1

            if len(np.unique(cds)) > 1:
                cd_res = GuiResult(0, header='NodeCd', title='NodeCd',
                                   location='node', scalar=cds)
                cases[icase] = (cd_res, (0, 'NodeCd'))
                form0.append(('NodeCd', icase, []))
                icase += 1
            self.node_ids = nids

        # set to True to enable elementIDs as a result
        eids_set = True
        eids = np.array([])
        if eids_set and nelements:
            eids = np.zeros(nelements, dtype=nid_cp_cd.dtype)
            eid_map = self.gui.eid_map
            for (eid, eid2) in eid_map.items():
                eids[eid2] = eid

            eid_res = GuiResult(0, header='ElementID', title='ElementID',
                                location='centroid', scalar=eids, mask_value=0)
            cases[icase] = (eid_res, (0, 'ElementID'))
            form0.append(('ElementID', icase, []))
            icase += 1
            self.element_ids = eids

        if len(superelements):
            nid_res = GuiResult(0, header='SuperelementID', title='SuperelementID',
                                location='centroid', scalar=superelements)
            cases[icase] = (nid_res, (0, 'SuperelementID'))
            form0.append(('SuperelementID', icase, []))
            icase += 1

        # subcase_id, resultType, vector_size, location, dataFormat
        if len(model.properties) and nelements and nastran_settings.is_properties:
            icase, upids, pcomp, pshell, is_pshell_pcomp = self._build_properties(
                model, nelements, eids, pids, cases, form0, icase)
            icase = _build_materials(model, pcomp, pshell, is_pshell_pcomp,
                                     cases, form0, icase)

            try:
                icase = _build_optimization(model, pids, upids, nelements,
                                            cases, form0, icase)
            except Exception:
                if IS_TESTING or self.is_testing_flag:
                    raise
                s = StringIO()
                traceback.print_exc(file=s)
                sout = s.getvalue()
                self.gui.log_error(sout)
                print(sout)
                #traceback.print_exc(file=sys.stdout)
                #etype, value, tb = sys.exc_info
                #print(etype, value, tb)
                #raise RuntimeError('Optimization Parsing Error') from e
                #traceback.print_tb(e)
                #print(e)

        #print('nelements=%s eid_map=%s' % (nelements, self.eid_map))
        if nelements and isfinite(min_edge_length):
            # min_edge_length is the only per-element edge length we have
            dim_mean = np.nanmean(min_edge_length)
            self.gui.dim_mean = dim_mean
            self.gui.set_glyph_scale_factor(dim_mean * 2.5)  # was 1.5

        if (self.make_offset_normals_dim or nastran_settings.is_element_quality) and nelements:
            icase, normals = build_normals_quality(
                settings, model, self.gui.eid_map, nelements, cases, form0, icase,
                xyz_cid0,
                material_coord, material_theta,
                min_interior_angle, max_interior_angle, dideal_theta,
                area, max_skew_angle, taper_ratio,
                max_warp_angle, area_ratio, min_edge_length, max_aspect_ratio,
                make_offset_normals_dim=self.make_offset_normals_dim,
                is_testing=IS_TESTING,
                nid_map=self.gui.nid_map)
            self.normals = normals
        return nid_to_pid_map, icase, cases, form

    def _build_mcid_vectors(self, model: BDF, nplies: int) -> None:
        """creates the shell material coordinate vectors"""
        etype = 3  # vtkLine

        gui: MainWindow = self.gui
        nodes, bars = export_mcids_all(model, eids=None, log=None, debug=False)
        for iply, nodesi in nodes.items():
            barsi = bars[iply]
            if iply == -2:
                name = 'element coord'
            elif iply == -1:
                name = 'material coord'
            else:
                name = f'mcid ply={iply+1}'

            nbars = len(barsi)
            if nbars == 0:
                # isotropic
                continue
            assert nbars > 0, model.card_count

            is_visible = False
            gui.create_alternate_vtk_grid(
                name, color=RED_FLOAT, line_width=3, opacity=1.0,
                representation='surface', is_visible=is_visible,
                is_pickable=False)
            grid = gui.alt_grids[name]
            grid.Allocate(nbars, 1000)

            nodes_array = np.array(nodesi, dtype='float32')
            elements = np.array(barsi, dtype='int32')
            assert elements.min() == 0, elements.min()
            points = numpy_to_vtk_points(nodes_array, points=None,
                                         dtype='<f', deep=1)
            grid.SetPoints(points)
            create_vtk_cells_of_constant_element_type(grid, elements, etype)
        return

    def _build_plotels(self, model: BDF) -> None:
        """creates the plotel actor"""
        nplotels = len(model.plotels)
        if not nplotels:  # pragma: no cover
            return

        gui: MainWindow = self.gui
        nastran_settings: NastranSettings = gui.settings.nastran_settings
        if not nastran_settings.is_plotel:
            return

        lines, tris, quads = plotels_to_groups(model)
        color = nastran_settings.plotel_color

        elements_list = []
        etypes_list = []
        if len(lines):
            etypes_list.append('line')
            elements_list.append(np.array(lines))
        if len(tris):
            etypes_list.append('tri3')
            elements_list.append(np.array(tris))
        if len(quads):
            etypes_list.append('quad4')
            elements_list.append(np.array(quads))

        if len(lines) and (len(tris) or len(quads)):
            representation = 'wire+surf'
        elif len(lines):
            representation = 'wire'
        else:
            representation = 'surface'

        name = 'plotel'
        gui.create_alternate_vtk_grid(
            name, color=color, line_width=2, opacity=0.8,
            point_size=5, representation=representation,
            is_visible=False)
        alt_grid: vtkUnstructuredGrid = gui.alt_grids[name]
        vtk_points: vtkPoints = alt_grid.GetPoints()

        stacked_nids = np.hstack([
            nids.ravel() for nids in elements_list])
        unids = np.unique(stacked_nids)

        nnodes = len(unids)
        xyz_cid0 = np.zeros((nnodes, 3))
        for inid, nid in enumerate(unids):
            node = model.nodes[nid]
            xyz_cid0[inid, :] = node.get_position()

        elements_list2 = [np.searchsorted(unids, nids)
                          for nids in elements_list]
        create_vtk_cells_of_constant_element_types(
            alt_grid, elements_list2, etypes_list)
        #gui.follower_nodes[name] = unids

        xyz_cid0 = gui.scale_length(xyz_cid0)
        vtk_points = numpy_to_vtk_points(xyz_cid0, points=vtk_points)
        alt_grid.SetPoints(vtk_points)

    def _map_elements1_no_quality(self,
                                  model: BDF,
                                  xyz_cid0: Optional[np.ndarray],
                                  nid_cp_cd: np.ndarray,
                                  unused_dim_max,
                                  nid_map: dict[int, int],
                                  j: int) -> tuple:
        """
        Helper for map_elements

        No element quality
        """
        print('_map_elements1_no_quality')
        assert nid_map is not None

        area = None
        min_interior_angle = None
        max_interior_angle = None
        max_aspect_ratio = None
        max_skew_angle = None
        taper_ratio = None
        dideal_theta = None
        area_ratio = None
        min_edge_length = None
        max_warp_angle = None

        if xyz_cid0 is None:
            superelements = None
            nid_to_pid_map = None
            pids = None
            nelements = None
            material_coord = None
            material_theta = None
        else:
            xyz_cid0 = self.xyz_cid0
            (nid_to_pid_map, xyz_cid0, superelements,
             pids, nelements, material_coord,
             material_theta) = map_elements1_no_quality_helper(
                 self, xyz_cid0, nid_cp_cd, model, nid_map, j)
            self._build_plotels(model)
            self.gui.nelements = nelements
        out = (
            nid_to_pid_map, xyz_cid0, superelements, pids, nelements,
            material_coord, material_theta,
            area, min_interior_angle, max_interior_angle, max_aspect_ratio,
            max_skew_angle, taper_ratio, dideal_theta,
            area_ratio, min_edge_length, max_warp_angle,
        )
        return out

    def _map_elements1_quality(self,
                               model: BDF,
                               xyz_cid0: np.ndarray,
                               nid_cp_cd: np.ndarray,
                               unused_dim_max,
                               nid_map: dict[int, int],
                               j: int):
        """
        Helper for map_elements

        element checks
        http://www.altairuniversity.com/wp-content/uploads/2012/04/Student_Guide_211-233.pdf

        Skew:
          Skew in trias is calculated by finding the minimum angle
          between the vector from each node to the opposing mid-side
          and the vector between the two adjacent mid-sides at each
          node of the element.  Ninety degrees minus the minimum angle
          found is reported.

          Skew in quads is calculated by finding the minimum angle
          between two lines joining opposite midsides of the element.
          Ninety degrees minus the minimum angle found is reported.

        Aspect Ratio:
          Aspect ratio in two-dimensional elements is calculated by
          dividing the maximum length side of an element by the minimum
          length side of the element. The aspect ratio check is
          performed in the same fashion on all faces of 3D elements.

        Warpage:
          Warpage in two-dimensional elements is calculated by splitting
          a quad into two trias and finding the angle between the two
          planes which the trias form. The quad is then split again,
          this time using the opposite corners and forming the second
          set of trias. The angle between the two planes which the trias
          form is then found. The maximum angle found between the planes
          is the warpage of the element.

          Warpage in three-dimensional elements is performed in the same
          fashion on all faces of the element.

        Jacobian:
          determinant of Jacobian matrix (-1.0 to 1.0; 1.0 is ideal)

        2D Checks:

        Warp angle:
          Warp angle is the out of plane angle
          Ideal value = 0 degrees (Acceptable < 100).
          Warp angle is not applicable for triangular elements.
          It is defined as the angle between the normals to two planes
          formed by splitting the quad element along the diagonals.
          The maximum angle of the two possible angles is reported as
          the warp angle.

        Aspect Ratio:
          Aspect = maximum element edge length / minimum element edge length
          Ideal value = 1 (Acceptable < 5).

        Skew:
          Ideal value = 0 degrees (Acceptable < 45)
          Skew for quadrilateral element = 90
          minus the minimum angle between the two lines joining the
          opposite mid-sides of the element (alpha).

          Skew for triangular element = 90
          minus the minimum angle between the lines from each node to
          the opposing mid-side and between the two adjacent mid-sides
          at each node of the element

        Jacobian:
          Ideal value = 1.0 (Acceptable > 0.6)
          In simple terms, the jacobian is a scale factor arising
          because of the transformation of the coordinate system.
          Elements are tansformed from the global coordinates to
          local coordinates (defined at the centroid of every
          element), for faster analysis times.

        Distortion:
          Ideal value = 1.0 (Acceptable > 0.6)
          Distortion is defined as:
             d = |Jacobian| * AreaLCS / AreaGCS
          LCS - Local Coordinate system
          GCS - Global Coordinate system

        Stretch:
          Ideal value: 1.0 (Acceptable > 0.2)
          For quadrilateral elements stretch = Lmin * sqrt(2) / dmax
          Stretch for triangular element = R * sqrt(12) / Lmax

        Included angles:
          Skew is based on the overall shape of the element and it does
          not take into account the individual angles of a quadrilateral
          or triangular element.  Included or interior angle check is
          applied for individual angles.
          Quad: Ideal value = 90 (Acceptable = 45 < theta <135)
          Tria: Ideal value = 60 (Acceptable = 20 < theta < 120)

        Taper:
          Ideal value = 0 (Acceptable < 0.5)
          Taper = sum( | (Ai - Aavg) / Aavg |)
          Aavg = (A1 + A2 + A3 + A4) / 4
          A1,A2 are one split form of the CQUAD4 and A3,A4 are the quad
          split in the other direction.
        """
        assert nid_map is not None

        if xyz_cid0 is None:
            nid_to_pid_map = None
            superelements = None
            pids = None
            nelements = None
            material_coord = None
            material_theta = None
            area = None
            min_interior_angle = None
            max_interior_angle = None
            max_aspect_ratio = None
            max_skew_angle = None
            taper_ratio = None
            dideal_theta = None
            area_ratio = None
            min_edge_length = None
            max_warp_angle = None
            out = (
                nid_to_pid_map, xyz_cid0, superelements, pids, nelements,
                material_coord, material_theta,
                area, min_interior_angle, max_interior_angle, max_aspect_ratio,
                max_skew_angle, taper_ratio, dideal_theta,
                area_ratio, min_edge_length, max_warp_angle,
            )
        else:
            xyz_cid0 = self.xyz_cid0
            out = map_elements1_quality_helper(
                self, model, xyz_cid0, nid_cp_cd, nid_map, j)
        return out

    def _build_properties(self, model: BDF, nelements: int,
                          eids: np.ndarray, pids: np.ndarray,
                          cases, form0,
                          icase: int) -> tuple[int, np.ndarray,
                                               dict[str, Any],
                                               dict[str, Any],
                                               tuple[bool, bool]]:
        """
        creates:
          - PropertyID

        Returns
        -------
        icase : int
            ???
        upids : np.ndarray
            the property ids
        pcomp : dict[str, Any]
        pshell : dict[str, Any]
        flags : tuple[is_pshell, is_pcomp]
            do these exist

        Notes
        -----
        A CONROD has no property (pid=0), so its material comes from the
        element.

        TODO: a model with only CONRODs (no pid > 0) gets no MaterialID
        """
        settings: Settings = self.gui.settings
        nastran_settings: NastranSettings = settings.nastran_settings
        upids = None
        pcomp = None
        pshell = None
        is_pcomp = False
        is_pshell = False

        mids_pcomp = None
        thickness_pcomp = None
        theta_pcomp = None
        nplies_pcomp = None
        pcomp = {
            'mids': mids_pcomp,
            'thickness': thickness_pcomp,
            'theta': theta_pcomp,
            'nplies': nplies_pcomp,
        }

        mids = None
        thickness = None
        pshell = {
            'mids': mids,
            'thickness': thickness,
        }
        if not isfinite_and_greater_than(pids, 0):
            return icase, upids, pcomp, pshell, (is_pshell, is_pcomp)

        prop_types_with_mid = (
            'PSOLID',
            'PROD', 'PTUBE', 'PBAR', 'PBARL', 'PBEAM', 'PBEAML',
            'PBEND',
        )
        prop_types_without_mid = ('PVISC', 'PELAS', 'PBUSH', 'PDAMP', 'PDAMPT', 'PGAP')

        pid_res = GuiResult(0, header='PropertyID', title='PropertyID',
                            location='centroid', scalar=pids, mask_value=0)
        cases[icase] = (pid_res, (0, 'PropertyID'))
        form0.append(('PropertyID', icase, []))
        icase += 1
        upids = np.unique(pids)

        mid_eids_skip = []

        #mids_pshell = None
        #thickness_pshell = None
        if 'PSHELL' in model.card_count:
            is_pshell = True

        composite_properties = ['PCOMP', 'PCOMPG', 'PCOMPS', 'PCOMPLS']
        pids_pcomp = model.get_card_ids_by_card_types(composite_properties, combine=True)
        properties = model.properties
        for superelement in model.superelement_models.values():
            properties.update(superelement.properties)

        if pids_pcomp:
            npliesi = get_pcomp_nplies(properties, pids_pcomp)

            nplies_pcomp = np.zeros(nelements, dtype='int32')
            thickness_pcomp = np.full((nelements, npliesi), np.nan, dtype='float32')
            theta_pcomp = np.full((nelements, npliesi), np.nan, dtype='float32')
            mids_pcomp = np.zeros((nelements, npliesi), dtype='int32')
            is_pcomp = True

        #rho = np.full((nelements, nplies), np.nan, dtype='float32')
        mids = np.zeros((nelements, 4), dtype='int32')
        thickness = np.full((nelements, 4), np.nan, dtype='float32')
        for pid in upids:
            if pid == 0:
                print('skipping pid=0')
                continue
            elif pid < 0:
                continue

            try:
                prop = properties[pid]
            except KeyError:
                print('skipping pid=%i' % pid)
                continue

            if prop.type in prop_types_with_mid:
                # simple types
                i = np.where(pids == pid)[0]
                mid = prop.mid_ref.mid
                mids[i, 0] = mid
            elif prop.type == 'PSHEAR':
                i = np.where(pids == pid)[0]
                mid = prop.mid_ref.mid
                mids[i, 0] = mid
                thickness[i, 0] = prop.Thickness()
            elif prop.type == 'PSHELL':
                i = np.where(pids == pid)[0]
                mid1 = prop.Mid1()
                mid2 = prop.Mid2()
                mid3 = prop.Mid3()
                mid4 = prop.Mid4()
                mids[i, 0] = mid1 if mid1 is not None else 0
                mids[i, 1] = mid2 if mid2 is not None else 0
                mids[i, 2] = mid3 if mid3 is not None else 0
                mids[i, 3] = mid4 if mid4 is not None else 0
                thickness[i, 0] = prop.Thickness()
                thickness[i, 1] = prop.twelveIt3
                thickness[i, 2] = prop.tst

            elif prop.type in ['PCOMP', 'PCOMPG', 'PCOMPS', 'PCOMPLS']:
                i = np.where(pids == pid)[0]
                npliesi = prop.nplies
                nplies_pcomp[i] = npliesi
                total_pcomp_thickness = 0.
                for iply in range(npliesi):
                    thickniess_ply = prop.Thickness(iply)
                    total_pcomp_thickness += thickniess_ply

                    mids_pcomp[i, iply+1] = prop.Mid(iply)
                    theta_pcomp[i, iply+1] = prop.Theta(iply)
                    thickness_pcomp[i, iply+1] = thickniess_ply
                thickness_pcomp[i, 0] = total_pcomp_thickness
                del total_pcomp_thickness
                #mids[i, 0] = mids[i, 1]

            #elif prop.type == 'PSHEAR':  # element has the thickness
                #i = np.where(pids == pid)[0]
                #mids[i, 0] = prop.Mid()
                #thickness[i, 0] = elem.Thickness()
            elif prop.type in prop_types_without_mid:
                i = np.where(pids == pid)[0]
                mid_eids_skip.append(i)
            else:
                print('material for pid=%s type=%s not considered' % (pid, prop.type))

        # the CONROD material is on the element
        conrod_eids = [eid for eid, elem in model.elements.items() if elem.type == 'CONROD']
        if conrod_eids:
            conrod_mids = np.array([model.elements[eid].Mid() for eid in conrod_eids])
            # eids isn't sorted, so match each CONROD to its element index
            isort = np.argsort(eids)
            jeids = np.searchsorted(eids, conrod_eids, sorter=isort)
            ieids = isort[np.minimum(jeids, len(eids) - 1)]
            is_found = eids[ieids] == conrod_eids
            mids[ieids[is_found], 0] = conrod_mids[is_found]

        #print('mids =', mids)
        if len(mid_eids_skip):
            mid_eids_skip = np.hstack(mid_eids_skip)
            if mids.min() == 0:
                i = np.where(mids == 0)[0]
                diff_ids = np.setdiff1d(i, mid_eids_skip)
                #eids_missing_material_id = eids[i]
                not_skipped_eids_missing_material_id = eids[diff_ids]
                if len(not_skipped_eids_missing_material_id):
                    print('eids=%s dont have materials' %
                          not_skipped_eids_missing_material_id)

        pcomp = {
            'mids': mids_pcomp,
            'thickness': thickness_pcomp,
            'theta': theta_pcomp,
            'nplies': nplies_pcomp,
        }
        pshell = {
            'mids': mids,
            'thickness': thickness,
        }
        nplies = None
        if is_pshell:
            nplies = 1
        if is_pcomp:
            nplies = nplies_pcomp.max()

        if nastran_settings.is_shell_mcids and nplies is not None:
            try:
                self._build_mcid_vectors(model, nplies)
            except Exception as exception:
                model.log.error(str(exception))
                if self.stop_on_failure:
                    raise

        return icase, upids, pcomp, pshell, (is_pshell, is_pcomp)

    def _plot_pressures(self, model: BDF,
                        cases: CasesDict,
                        form0,
                        icase: int, subcase_id: int) -> int:
        """
        Makes the 'Pressure' case: the loaded shell/solid faces colored by
        pressure (Fringe) with a pressure arrow on each face (Vector).

        A positive pressure acts along a shell normal and into a solid face.
        """
        # quit out if we don't have pressures
        if not any(['PLOAD2' in model.card_count, 'PLOAD4' in model.card_count]):
            return icase

        subcase = model.subcases[subcase_id]
        try:
            load_case_id = subcase.get_int_parameter('LOAD')
        except KeyError:
            #self.gui.log.warning('LOAD not found in subcase_id=%s' % (subcase_id))
            return icase

        if load_case_id not in model.loads and load_case_id not in model.load_combinations:
            self.gui.log.warning(f'LOAD={load_case_id:d} not found')
            return icase

        faces = get_pressure_faces(model, load_case_id, stop_on_failure=False)
        # if there is no applied pressure, don't make a plot
        if faces is None or np.abs(faces.pressure).max() == 0.:
            return icase

        eid_map = self.eid_map
        is_shown = np.array([eid in eid_map for eid in faces.eids])
        if not is_shown.all():
            missing_eids = faces.eids[~is_shown]
            self.gui.log.warning(f'skipping pressure on elements not in the model '
                                 f'grid; eids={missing_eids.tolist()}')
        if not is_shown.any():
            return icase
        element_index = np.array([eid_map[eid] for eid in faces.eids[is_shown]])

        nelements = len(self.element_ids)
        pressure_res = FaceResult(
            subcase_id, header='Pressure', title='Pressure', nelements=nelements,
            element_index=element_index,
            face_xyz=faces.xyz[is_shown],
            face_nnodes=faces.nnodes[is_shown],
            face_centroid=faces.centroid[is_shown],
            face_value=faces.pressure[is_shown],
            face_vector=faces.load_direction[is_shown],
            face_outward=faces.outward[is_shown],
            data_format='%g', uname='NastranGeometry-Pressure')
        cases[icase] = (pressure_res, (0, 'Pressure'))
        form0.append(('Pressure', icase, []))
        icase += 1
        return icase

    def _plot_applied_loads(self, model,
                            cases: CasesDict,
                            form0, icase: int,
                            subcase_id: int,
                            xref_loads: bool=True,
                            colormap: str='') -> int:
        """
        Applied loads include:
        ----------------------
         - Centroidal Pressure
         - Fx, Fy, Fz
         - SPCDx, SPCDy, SPCDz, SPCDxyz
         - Temperature(MATERIAL)
         - Temperature(INITIAL)
         - Temperature(LOAD)
         - Temperature(BOTH)

        """
        gui: MainWindow = self.gui
        settings: Settings = gui.settings
        # if not self.plot_applied_loads:
        #     model.log.debug('self.plot_applied_loads=False')
        #     return icase

        log = model.log
        if not xref_loads:
            log.debug('returning from plot_applied_loads_early')
            return icase

        try:
            # form = []
            out = get_load_arrays(
                model, subcase_id,
                eid_map=self.eid_map, node_ids=self.node_ids,
                normals=self.normals, nid_map=self.nid_map,
                dependents_nodes=self.dependents_nodes)
            is_loads, is_temperatures, temperature_data, load_data = out

            #log.info('subcase_id=%s is_loads=%s is_temperatures=%s' % (
                #subcase_id, is_loads, is_temperatures))
            if is_loads:
                unused_centroidal_pressures, forces, moments, spcd = load_data
                # the loaded faces, not the whole element
                icase = self._plot_pressures(model, cases, form0, icase, subcase_id)

                if np.abs(forces.max() - forces.min()) > 0.0:
                    fxyz = forces[:, :3]
                    fscalar = np.linalg.norm(fxyz, axis=1)
                    if fscalar.max() > 0:
                        title = 'Force'
                        titles = [title + ' XYZ']
                        headers = titles
                        assert fxyz.shape[1] == 3, fxyz.shape
                        assert fxyz.shape[0] == len(fscalar)
                        scales = [1.0]

                        methods_txyz_rxyz = ['Fx', 'Fy', 'Fz']
                        index_to_base_title_annotation = {
                            0: {'title': 'F_', 'corner': 'F_'},
                        }
                        force_case = Case2D(self.node_ids, fxyz)
                        force_case.node_gridtype[:, 0] = self.node_ids
                        force_xyz_res2 = ForceResults2(
                            subcase_id,
                            self.node_ids, self.xyz_cid0,
                            force_case, title,
                            index_to_base_title_annotation=index_to_base_title_annotation,
                            t123_offset=0, methods_txyz_rxyz=methods_txyz_rxyz,
                            dim_max=1.0, data_format='%g',
                            is_variable_data_format=False,
                            nlabels=None, labelsize=None, ncolors=None, colormap='',
                            set_max_min=False, uname='NastranGeometry-ForceResults2',
                            coords=model.coords)
                        cases[icase] = (force_xyz_res2, (0, 'Force XYZ'))
                        form0.append(('Force XYZ', icase, []))
                        icase += 1

                if np.abs(moments.max() - moments.min()) > 0.0:
                    mxyz = moments[:, :3]
                    mscalar = np.linalg.norm(mxyz, axis=1)
                    if mscalar.max() > 0:
                        title = 'Moment'
                        titles = [title + ' XYZ']
                        headers = titles
                        assert mxyz.shape[1] == 3, mxyz.shape
                        assert mxyz.shape[0] == len(mscalar)
                        scales = [1.0]

                        index_to_base_title_annotation = {
                            0: {'title': 'M_', 'corner': 'M_'},
                        }
                        methods_txyz_rxyz = ['Mx', 'My', 'Mz']
                        moment_case = Case2D(self.node_ids, mxyz)
                        moment_case.node_gridtype[:, 0] = self.node_ids
                        moment_xyz_res2 = ForceResults2(
                            subcase_id,
                            self.node_ids, self.xyz_cid0,
                            moment_case, title,
                            index_to_base_title_annotation=index_to_base_title_annotation,
                            t123_offset=0, methods_txyz_rxyz=methods_txyz_rxyz,
                            dim_max=1.0, data_format='%g',
                            is_variable_data_format=False,
                            nlabels=None, labelsize=None, ncolors=None, colormap='',
                            set_max_min=False, uname='NastranGeometry-MomentResults2',
                            coords=model.coords)
                        cases[icase] = (moment_xyz_res2, (0, 'Moment XYZ'))
                        form0.append(('Moment XYZ', icase, []))
                        icase += 1

                if np.abs(spcd.max() - spcd.min()) > 0.0:
                    # SPCD has displacements only
                    t123 = spcd[:, :3]
                    tnorm = norm(t123, axis=1)
                    assert len(tnorm) == len(spcd[:, 2]), len(spcd[:, 2])
                    assert len(tnorm) == len(self.nid_map)

                    force_case = Case2D(self.node_ids, spcd)
                    force_case.node_gridtype[:, 0] = self.node_ids
                    title = 'SPCD'
                    index_to_base_title_annotation = {
                        0: {'title': 'T_', 'corner': 'T_'},
                        #3: {'title': 'R_', 'corner': 'R_'},
                    }
                    methods_txyz_rxyz = ['Tx', 'Ty', 'Tz', 'Rx', 'Ry', 'Rz']
                    enforced_txyz_res2 = ForceResults2(
                        subcase_id,
                        self.node_ids, self.xyz_cid0,
                        force_case, title,
                        methods_txyz_rxyz=methods_txyz_rxyz,
                        index_to_base_title_annotation=index_to_base_title_annotation,
                        t123_offset=0, dim_max=1.0, data_format='%g',
                        is_variable_data_format=False,
                        nlabels=None, labelsize=None, ncolors=None, colormap='',
                        set_max_min=False, uname='NastranGeometry-SPCD-TXYZ_ForceResults2',
                            coords=model.coords)

                    # enforced_rxyz_res2 = ForceResults2(
                    #     subcase_id,
                    #     self.node_ids, self.xyz_cid0,
                    #     force_case, title,
                    #     methods_txyz_rxyz=methods_txyz_rxyz,
                    #     index_to_base_title_annotation=index_to_base_title_annotation,
                    #     t123_offset=3, dim_max=1.0, data_format='%g',
                    #     is_variable_data_format=False,
                    #     nlabels=None, labelsize=None, ncolors=None, colormap='',
                    #     set_max_min=False, uname='NastranGeometry-SPCD-RXYZ_Results2')

                    cases[icase] = (enforced_txyz_res2, (0, 'SPCD T'))
                    form0.append(('SPCD Translation', icase, []))
                    icase += 1
                    # cases[icase] = (enforced_rxyz_res2, (0, 'SPCD R'))
                    # form0.append(('SPCD Rotation', icase, []))
                    # icase += 1

            if is_temperatures:
                temperature_key, temperatures = temperature_data
                assert len(temperatures) == len(self.nid_map)
                temperature_res = GuiResult(
                    subcase_id, header=temperature_key, title=temperature_key,
                    location='node', scalar=temperatures)
                cases[icase] = (temperature_res, (0, temperature_key))
                form0.append((temperature_key, icase, []))
                icase += 1
        except KeyError:
            stringio = StringIO()
            traceback.print_exc(file=stringio)
            sout = stringio.getvalue()
            self.gui.log_error(sout)
            print(sout)
        return icase

    def load_nastran_results(self, results_filename: str) -> None:
        """
        Loads the Nastran results into the GUI
        """
        gui: MainWindow = self.gui
        model_name = 'main'
        self.scalar_bar_actor.VisibilityOn()
        self.scalar_bar_actor.Modified()

        log = gui.log
        if isinstance(results_filename, (str, PurePath)):
            model = self._load_nastran_results_str(results_filename, log)
            if model is None:
                return
        elif isinstance(results_filename, OP2):  # OP2Geom is included here
            model = results_filename
            results_filename = results_filename.op2_filename
        else:  # pragma: no cover
            # can this happen?
            raise TypeError(type(results_filename))
            #model = results_filename
            #op2_filename = results_filename.filename

        if self.save_data:
            self.model_results = model
        cases = gui.result_cases
        form = gui.get_form()
        # deleted cases leave holes in the keys, so len(cases) could reuse a live id
        icase = max(cases, default=-1) + 1

        if is_early_return_aero(self, model):
            load_nastran_results_aero(
                results_filename, self.model, model, self.xyz_cid0,
                cases, form, icase)
            gui._finish_results_io2(model_name, form, cases)
            return
        # if nnode
        #print(model.print_results())
        #self.isubcase_name_map[self.isubcase] = [Subtitle, Label]

        # tansform displacements into global coordinates
        try:
            icd_transform = self.icd_transform
            #transforms = self.transforms
        except AttributeError:
            log.error('Skipping displacment transformation')
        else:
            model.transform_displacements_to_global(
                icd_transform, self.model.coords, xyz_cid0=self.xyz_cid0)

        #if 0:
            #cases = {}
            #self.isubcase_name_map = {}
            #form = []
            #icase = 0
        #else:
        # form = self.res_widget.get_form()

        #subcase_ids = model.isubcase_name_map.keys()
        #self.isubcase_name_map = model.isubcase_name_map
        # self.isubcase_name_map = model.subcase_key
        #print(self.isubcase_name_map)
        for isubcase, values in model.isubcase_name_map.items():
            if not isinstance(isubcase, integer_types):
                print('isubcase type =', type(isubcase))
                continue
            if isinstance(values, str):
                # eigenvalue???
                label = values
                log.debug('label_str = %r' % label)
            elif isinstance(values, list):
                log.debug(str(values))
                subtitle, superelement_adaptivity, analysis_code, label = values
                del analysis_code
            else:
                log.debug(str(values))
                log.debug(str(type(values)))
                raise RuntimeError(values)

            if superelement_adaptivity:
                subcase_name = '%s: %s' % (subtitle, superelement_adaptivity)
            else:
                subcase_name = subtitle
            self.isubcase_name_map[isubcase] = [subcase_name, label]
            del subtitle, label
        # self.isubcase_name_map = {subcase_id : label for
        #                         in model.isubcase_name_map.items()}

        form = self._fill_op2_output(results_filename, cases, model, form, icase, log)
        gui._finish_results_io2(model_name, form, cases)

        # name = 'spike'
        # eids = np.arange(10, 40)
        # self.create_group_with_name(name, eids)
        # self.post_group_by_name(name)

    def _load_nastran_results_str(self, results_filename: str,
                                  log: SimpleLogger) -> Optional[OP2]:
        log.info("trying to read...%s" % results_filename)
        ext = os.path.splitext(results_filename)[1].lower()

        gui: MainWindow = self.gui
        settings: Settings = gui.settings
        nastran_settings: NastranSettings = settings.nastran_settings

        mode = get_nastran_format(self.model, nastran_settings)
        if ext == '.op2':
            op2_filename = results_filename
            model = OP2(log=log, mode=mode, debug=True)
            model.IS_TESTING = False
            model.read_matpool = False

            # if 0:  # pragma: no cover
            #     model._results.saved = set()
            #     all_results = model.get_all_results()
            #     for result in DESIRED_RESULTS:
            #         if result in all_results:
            #             model._results.saved.add(result)

            nastran_settings: NastranSettings = gui.settings.nastran_settings
            flag_dict, exclude_results = get_results_to_exclude(nastran_settings)
            model.include_exclude_results(
                flag_dict=flag_dict,
                exclude_results=exclude_results,
                # include_results=include_results,
            )
            model.read_op2(op2_filename, combine=False)

            if not IS_TESTING or self.is_testing_flag:
                log.info(model.get_op2_stats())
            # print(model.get_op2_stats())
        elif ext == '.neu':
            neu_model = read_neu(results_filename, is_geom=False, log=log)
            model = neu_model.results_model
        elif ext == '.nod':
            gui.load_patran_nod(results_filename)
            gui.cycle_results_explicit()  # start at icase=0
            return None
        elif ext == '.h5' and IS_TABLES:
            model = OP2(log=log, mode=mode, debug=True)
            model.read_matpool = False
            hdf5_filename = results_filename
            model.load_hdf5_filename(hdf5_filename, combine=False)
        # elif ext == '.pch':
        #     raise NotImplementedError('*.pch is not implemented; filename=%r' % op2_filename)
        # elif ext == '.f06':
        #     model = F06(log=log, debug=True)
        #     model.set_vectorization(True)
        #     model.read_f06(op2_filename)
        else:
            #print("error...")
            msg = f'extension={ext!r} is not supported; filename={results_filename!r}'
            raise NotImplementedError(msg)
        return model

    def _fill_op2_output(self, op2_filename: str,
                         cases: CasesDict,
                         model: OP2,
                         form: list,
                         icase: int,
                         log: SimpleLogger) -> list:
        """
        SOL 101 (Static)
        ----------------
        Subcase 1
         - DisplacementXYZ
         - SPCForceX
         - ...
         - Stress
           - oxx
         - Strain

        SOL 103 (modal)
        ---------------
        Subcase 1
         - mode 1; eigr=123.4
          - EigenvectorXYZ
          - Stress
        - mode 2: eigr=156.3
          - EigenvectorXYZ
          - Stress

        SOL 109 (Freq)
        --------------
        Subcase 1
         - freq=123.4
          - DisplacementXYZ
          - Stress

        SOL 105 (Buckling)
        ------------------
        Subcase 1
         - Preload
          - DisplacementXYZ
         - mode 1; eigr=123.4
          - EigenvectorXYZ
          - Stress
        """
        keys = model.get_key_order(filter_keys=False)
        assert keys is not None, keys
        #print('keys_order =', keys)
        #print(model.op2_results.scalars)

        disp_dict = defaultdict(list)
        stress_dict = defaultdict(list)
        strain_dict = defaultdict(list)
        force_dict = defaultdict(list)
        strain_energy_dict = defaultdict(list)
        gpstress_dict = defaultdict(list)

        header_dict = {}
        keys_map = {}
        key_itimes = []

        icase, form_optimization = fill_responses(cases, model, icase)

        self.result_geometry = ResultGeometry.from_bdf(
            self.model, node_id=self.node_ids, xyz_cid0=self.xyz_cid0)

        other_settings = self.gui.settings.other_settings
        reference_pressure, is_rms_db = get_acoustic_reference_pressure(
            self.model, other_settings.acoustic_reference_pressure,
            other_settings.units_model_in[-1], log)
        panel_eids = get_panel_element_ids(self.model)
        for key in keys:
            unused_is_data, unused_is_static, unused_is_real, times = _get_times(model, key)
            if times is None:
                # SOL 111 ERP/PANCON only keys
                times = get_acoustic_times(model, key)
            if times is None:
                # we dynamically created the keys and created extra ones
                continue
            #assert times is not None  # gen22x_modes

            #print('--------------')
            #print('key = %r' % str(key))
            self.stress[key] = StressObject(model, key, self.element_ids, is_stress=True)
            self.strain[key] = StressObject(model, key, self.element_ids, is_stress=False)

            #header_dict[(key, 0)] = '; Static'

            unused_formi = []
            unused_form_time = []

            ncases_old = icase

            stop_on_failure = self.stop_on_failure
            icase = self._fill_op2_oug_oqg(
                cases, model, key, icase,
                disp_dict, header_dict, keys_map,
                log, stop_on_failure=stop_on_failure)

            icase = fill_nastran_acoustic(
                cases, model, key, icase,
                disp_dict, header_dict, keys_map, times,
                self.node_ids, self.element_ids, panel_eids,
                reference_pressure=reference_pressure, is_rms_db=is_rms_db)

            # TODO: why is this disp_dict and does it matter?
            icase = self._fill_grid_point_forces(
                cases, model, key, icase,
                disp_dict, header_dict, keys_map,
                stop_on_failure=stop_on_failure)

            # stress
            icase = self._fill_op2_centroidal_stress(
                cases, model, times, key, icase,
                stress_dict, header_dict, keys_map,
                log, stop_on_failure=stop_on_failure)

            # strain
            icase = self._fill_op2_centroidal_strain(
                cases, model, times, key, icase,
                strain_dict, header_dict, keys_map,
                log, stop_on_failure=stop_on_failure)

            # force
            icase = self._fill_op2_centroidal_force(
                cases, model, times, key, icase,
                force_dict, header_dict, keys_map,
                log, stop_on_failure=stop_on_failure)

            # strain energy
            icase = self._fill_op2_centroidal_strain_energy(
                cases, model, times, key, icase,
                strain_energy_dict, header_dict, keys_map,
                log, stop_on_failure=stop_on_failure)

            # force
            # icase = self._fill_op2_gpstress(
            #     cases, model, times, key, icase,
            #     gpstress_dict, header_dict, keys_map,
            #     log, stop_on_failure=stop_on_failure)

            ncases = icase - ncases_old
            #print('ncases=%s icase=%s' % (ncases, icase))
            #assert ncases > 0, ncases

            if ncases:
                for itime, unused_dt in enumerate(times):
                    new_key = (key, itime)
                    key_itimes.append(new_key)

        # ----------------------------------------------------------------------
        #print('Key,itime:')
        #for key_itimei in key_itimes:
            #print('  %s' % str(key_itimei))

        unused_form_out = []

        form_resultsi = form_optimization
        basename = os.path.basename(op2_filename).rstrip()
        form_results = (basename + '-Results', None, form_optimization)

        if len(key_itimes) == 0:
            #print('header_dict =', header_dict)
            #print('key_itimes =', key_itimes)
            if form_optimization:
                form.append(form_results)
            else:
                log.error('No OP2 results were found')
            return form

        #assert len(keys_map) == 3, keys_map
        form = _build_sort1_table(
            key_itimes, keys_map, header_dict,
            form, form_results, form_resultsi,
            disp_dict, stress_dict, strain_dict, force_dict,
            strain_energy_dict, gpstress_dict,
            log)
        return form


class NastranIO(NastranIO_, NastranGeometryGroups):
    """Defines the GUI class for Nastran."""
    def __init__(self):
        super().__init__()

    #def __init__(self, gui):
        #super(NastranIO, self).__init__()
        #self.gui = gui  # make sure to comment out the property on line 124
        #self.nid_release_map = {}
        #self.stress = {}
        #self.strain = {}

    def _cleanup_nastran_tools_and_menu_items(self) -> None:
        """
        hides the Nastran toolbar when loading another format
        """
        if hasattr(self, 'nastran_tools_menu'):
            self.nastran_tools_menu.setVisible(False)

        #self.menu_help.menuAction().setVisible(True)
        #self.menu_help2.menuAction().setVisible(False)
        if hasattr(self, 'nastran_toolbar'):
            self.nastran_toolbar.setVisible(False)
        self.actions['nastran'].setVisible(False)

    def _create_nastran_tools_and_menu_items(self) -> tuple:
        """
        creates the Nastran toolbar when loading a Nastran file
        """
        tools = [
            #('about_nastran', 'About Nastran GUI', 'tabout.png', 'CTRL+H',
            #'About Nastran GUI and help on shortcuts', self.about_dialog),
            #('about', 'About Orig GUI', 'tabout.png', 'CTRL+H',
            #'About Nastran GUI and help on shortcuts', self.about_dialog),
        ]
        #self.gui.menu_help2 = self.gui.menubar.addMenu('&HelpMenuNew')
        #self.gui.menu_help.menuAction().setVisible(False)
        gui: MainWindow = self.gui
        gui_actions: dict[str, QAction] = gui.actions
        if hasattr(self, 'nastran_toolbar'):
            gui.nastran_tools_menu.setVisible(True)
            gui.nastran_toolbar.setVisible(True)
            gui_actions['nastran'].setVisible(True)
        else:
            #self.menubar.addMenu('&File')
            # the Tools menu items (create_nastran_tools_menu) are added at
            # startup and shown/hidden by format (GuiCommon.update_tools_menu)
            gui.nastran_toolbar = gui.addToolBar('Nastran Toolbar')
            gui.nastran_toolbar.setObjectName('nastran_toolbar')
            #gui.nastran_toolbar.setStatusTip("Show/Hide nastran toolbar")
            gui_actions['nastran'] = gui.nastran_toolbar.toggleViewAction()
            gui_actions['nastran'].setStatusTip("Show/Hide application toolbar")
        #gui.file.menuAction().setVisible(False)
        #gui.menu_help.

        #gui.actions['about'].Disable()
        menu_items = {
            'nastran_toolbar': (gui.nastran_toolbar,
                                ('caero', 'caero_boxes', 'conm2', 'scale_conm2'))
        }
        # menu_items = [
        #     (self.menu_help2, ('about_nastran',)),
        #     (self.gui.nastran_toolbar, ('caero', 'caero_boxes', 'conm2'))
        #     (self.menu_window, tuple(menu_window)),
        #     (self.menu_help, ('load_geometry', 'load_results', 'script', '', 'exit')),
        #     (self.menu_help2, ('load_geometry', 'load_results', 'script', '', 'exit')),

        return tools, menu_items

    def create_nastran_tools_menu(self, gui: MainWindow) -> None:
        # if 'dev' not in __version__:
        #     return
        is_visible = True
        tools = []
        if hasattr(self, 'shear_moment_torque_obj'):
            # grid point forces come from nastran/nastranv models
            tools.append(
                # ('script', 'Run Python Script...', 'python48.png', None, 'Runs pyNastranGUI in batch mode', self.on_run_script),
                ('shear_moment_torque', 'Shear, Moment, Torque...', 'python48.png', 'Ctrl+T',
                 'Creates a Shear, Moment, Torque Plot', self.shear_moment_torque_obj.set_shear_moment_torque_menu, is_visible))
            #('cutting_plane', 'Cutting Plane...', 'python48.png', None,
            #('Creates a Cutting Plane', self.cutting_plane_obj.set_cutting_plane_menu, is_visible),
        tools.append(
            ('create_coord', 'Create Coordinate System...', '', '',
             'Creates a coordinate system for the result Transform pulldown',
             self.on_create_coord, is_visible))
        gui.add_tools_menu_group('nastran', tools,
                                 formats={'create_coord': ('nastran',)},
                                 default_formats=('nastran', 'nastranv'))

    def toggle_caero_panels(self):
        """
        Toggle the visibility of the CAERO panels. The visibility of the
        sub panels or panels will be set according to the current
        show_caero_boxes state.
        """
        if not self.has_caero:
            return
        gui: MainWindow = self.gui
        settings = gui.settings.nastran_settings
        settings.show_caero_actor = not settings.show_caero_actor

        names = ['caero', 'caero_boxes', 'caero_control_surfaces']
        geometry_properties = _get_geometry_properties_by_name(gui, names)

        if settings.show_caero_actor:
            try:
                geometry_properties['caero_control_surfaces'].is_visible = True
            except KeyError:
                pass
            if settings.show_caero_boxes:
                geometry_properties['caero_boxes'].is_visible = True
            else:
                geometry_properties['caero'].is_visible = True
        else:
            try:
                geometry_properties['caero_control_surfaces'].is_visible = False
            except KeyError:
                pass
            geometry_properties['caero'].is_visible = False
            geometry_properties['caero_boxes'].is_visible = False
        gui.on_update_geometry_properties_override_dialog(geometry_properties)


def jsonify(comment_lower: str) -> str:
    """pyNastran: SPOINT={'id':10, 'xyz':[10.,10.,10.]}"""
    sline = comment_lower.split('=')
    rhs = sline[1].rstrip()
    return rhs.replace("'", '"').replace('}', ',}').replace(',,}', ',}')


def _build_sort1_table(key_itimes: list[tuple[NastranKey, int]],
                       keys_map: KeysMap,
                       header_dict: HeaderDict,
                       form, form_results, form_resultsi,
                       disp_dict, stress_dict, strain_dict, force_dict,
                       strain_energy_dict, gpstress_dict,
                       log: SimpleLogger):
    """
    Combines the SORT1-based OP2 results into a SORT1 table.
    Loop over key_items and create a new grouping when there
    are major changes in the structure of the results including:
     - subcase
     - label
     - superelement_adaptivity_index

    Parameters
    ----------
    key_itimes: list[key_itime]
        The order of the results
        key_itime: tuple[NastranKey, value]
          NastranKey:
            isubcase, analysis_code, sort_method, count, ogs,  # int
            superelement_adaptivity_index
          value: int
            ???
    keys_map: KeysMap; dict[key_itime, mapped_key]
        Used to get the subcase grouping
        mapped_key:
           subtitle: str
           label: str
           superelement_adaptivity_index: str
           #label
           #pval_step
     header_dict: HeaderDict; dict[key_itime, header]
        header: str
          the sidebar title of the form

    """
    #print('stress_dict.keys():')
    #for (key, itime), value in stress_dict.items():
        #print(f'  key={key} itime={itime}: {value}')

    is_results = False
    form_resultsi_subcase = []
    #for key, value in header_dict.items():
        #print(key, value)
    # (isubcase, analysis_code, sort_method, count, ogs, # int
    #  superelement_adaptivity_index) = key  # str
    key_itime0 = key_itimes[0]
    key0 = key_itime0[0]
    subcase_id_old = key0[0]
    count_old = key0[3]
    ogs_old = key0[4]
    subtitle_old = key0[5]

    keys_mapi = keys_map[key0]
    subtitle_old = keys_mapi.subtitle
    label_old = keys_mapi.label
    superelement_adaptivity_index_old = keys_mapi.superelement_adaptivity_index
    unused_pval_step_old = keys_mapi.pval_step
    del label_old
    del superelement_adaptivity_index_old

    # now that we have the data built, we put it in the form
    # in sorted order
    #
    # TODO: consider pval_step
    for key_itime in key_itimes:
        key, itime = key_itime
        # (isubcase, analysis_code, sort_method, count, ogs,
        #  superelement_adaptivity_index, pval_step) = key
        #print('key =', key)
        subcase_id = key[0]
        counti = key[3]
        ogs = key[4]
        #print('*ogs =', ogs)
        #subtitle = key[4]

        try:
            mapped_key = keys_map[key]
        except Exception:
            #continue
            subcase_id = subcase_id_old
            subtitle = subtitle_old + '?'
            superelement_adaptivity_index = '?'
            raise

        try:
            subtitle = mapped_key.subtitle
            #unused_label = mapped_key.label
            superelement_adaptivity_index = mapped_key.superelement_adaptivity_index
            #unused_pval_step = mapped_key.pval_step
            #subtitle, unused_label, superelement_adaptivity_index, unused_pval_step = mapped_key
        except Exception:
            subcase_id = subcase_id_old
            subtitle = subtitle_old + '?'
            superelement_adaptivity_index = '?'
            raise

        #print('key =', key)
        if subcase_id != subcase_id_old or subtitle != subtitle_old or ogs != ogs_old:
            count_str = '' if counti == 0 else ' ; opt_count=%s' % count_old
            ogs_str = '' if ogs == 0 else '; OGS=%s' % ogs_old
            subcase_str = 'Subcase %s; %s%s%s%s' % (
                subcase_id_old, subtitle_old, superelement_adaptivity_index, count_str, ogs_str)
            #print(subcase_str)
            res = (
                subcase_str.rstrip('; '),
                None,
                form_resultsi_subcase
            )
            form_resultsi.append(res)
            form_resultsi_subcase = []
            subcase_id_old = subcase_id
            subtitle_old = subtitle
            count_old = counti
            ogs_old = ogs

        try:
            header = header_dict[key_itime]
        except KeyError:  # this hits for strain energy
            msg = 'Missing (key, itime) in header_dict\n'
            msg += '  key=%s\n' % str(key)

            (subcase, analysis_code, sort_method,
             count, ogs, superelement_adaptivity_index, pval_step) = key
            msg += f'    subcase={subcase}\n'
            msg += f'    analysis_code={analysis_code}\n'
            msg += f'    sort_method={sort_method}\n'
            msg += f'    count={counti}\n'
            msg += f'    ogs={ogs}\n'
            msg += f'    superelement_adaptivity_index={superelement_adaptivity_index!r}\n'
            msg += f'    pval_step={pval_step!r}\n'

            msg += '  itime=%s\n' % itime
            msg += '  %s\n' % str((key, itime))
            msg += 'Possible (key, time):\n'
            for keyi in header_dict:
                msg += '  %s\n' % str(keyi)
            #print(msg.rstrip())
            #print('expected = (%s, %r)\n' % (str(key), itime))
            log.error(msg.rstrip() + '\n')
            #self.log.error('expected = (%s, %r)\n' % (str(key), itime))
            continue
            #raise KeyError(msg)
        try:
            header = header.strip()
        except Exception:
            print('header = %r' % header)
            raise

        form_outi = []
        form_out = (header, None, form_outi)
        disp_formi = disp_dict[key_itime]
        stress_formi = stress_dict[key_itime]
        strain_formi = strain_dict[key_itime]
        force_formi = force_dict[key_itime]
        strain_energy_formi = strain_energy_dict[key_itime]
        gpstress_formi = gpstress_dict[key_itime]
        if disp_formi:
            form_outi += disp_formi
            #form_outi.append(('Disp', None, disp_formi))
        if stress_formi:
            form_outi.append(('Stress', None, stress_formi))
            is_results = True
        if strain_formi:
            form_outi.append(('Strain', None, strain_formi))
            is_results = True
        if force_formi:
            form_outi.append(('Force', None, force_formi))
            is_results = True
        if strain_energy_formi:
            # the kinetic energies are sub-folders (icase=None)
            is_kinetic = any(icase is None for unused_name, icase, unused_children
                             in strain_energy_formi)
            energy_folder = 'Energy' if is_kinetic else 'Strain Energy'
            form_outi.append((energy_folder, None, strain_energy_formi))
            is_results = True
        if gpstress_formi:
            form_outi.append(('Grid Point Stresses', None, gpstress_formi))
            is_results = True

        if form_outi:
            is_results = True
            form_resultsi_subcase.append(form_out)
            #break

    #print("subcase_id = ", subcase_id)
    if subcase_id:
        count_str = '' if counti == 0 else ' ; opt_count=%s' % count_old
        ogs_str = '' if ogs == 0 else '; OGS=%s' % ogs_old
        subcase_str = 'Subcase %s; %s%s%s' % (subcase_id, subtitle, count_str, ogs_str)
        #print('*', subcase_str)
        res = (
            subcase_str.strip('; '),
            None,
            form_resultsi_subcase
        )
        form_resultsi.append(res)
        assert len(form_out) > 0, form_out
        form_resultsi_subcase = []

    if is_results:
        form.append(form_results)
        assert len(form_out) > 0, form_out
        #print('formi =', formi)
        #print('form_out =', form_out)
    #print('form_resultsi =', form_resultsi)
    #print('form_results =', form_results)
        #print(form)
    #if len(formi):
        #form.append(form0)
    #print(form)
    #print('form', form)
    #print('form_results =', form_results)
    return form


def _build_materials(model: BDF,
                     pcomp: dict[str, npt.NDArray],
                     pshell: dict[str, npt.NDArray],
                     is_pshell_pcomp: tuple[bool, bool],
                     cases: dict[int, Any],
                     form0, icase: int) -> int:
    """
    creates:
      - Thickness
      - nPlies, Theta (composite only)
      - Material ID
      - E_11 / E_22 / E_33 / E
      - Is Isotropic?
    """
    log = model.log
    for i, pshell_pcompi in enumerate([pshell, pcomp]):
        mids = pshell_pcompi['mids']
        thickness = pshell_pcompi['thickness']

        theta = np.array([])
        if 'nplies' in pshell_pcompi:
            nplies = pshell_pcompi['nplies']
            if nplies is not None and nplies.max() > 0:
                nplies_res = GuiResult(0, header='Number of Plies', title='nPlies',
                                       location='centroid', scalar=nplies, mask_value=0)
                cases[icase] = (nplies_res, (0, 'Number of Plies'))
                form0.append(('Number of Plies', icase, []))
                icase += 1
            theta: npt.NDArray = pshell_pcompi['theta']

        if mids is None:
            continue
        nlayers = mids.shape[1]
        for ilayer in range(nlayers):
            if len(thickness.shape) == 2:
                thicknessi = thickness[:, ilayer]
            else:
                # TODO: I think this is used by a non-PSHELL/PCOMP case
                # print('B-shape...i=%s ilayer=%s' % (i, ilayer))
                thicknessi = thickness

            form_layer = []
            # if i == 1 and ilayer == 0:
            #     print('thicknessi = ', thicknessi)
            if isfinite_and_nonzero(thicknessi):
                if i == 1 and ilayer == 0:
                    tword = 'Total Thickness'  # thickness is nan
                elif i == 0 and ilayer == 1:
                    tword = '12/t^3'
                elif i == 0 and ilayer == 2:
                    tword = 'ts/t'
                elif i == 0 and ilayer == 3:
                    tword = 'mid4'
                else:
                    tword = 'Thickness'
                if tword != 'mid4':
                    t_res = GuiResult(0, header=tword, title=tword,
                                      location='centroid', scalar=thicknessi)
                    cases[icase] = (t_res, (0, tword))
                    form_layer.append((tword, icase, []))
                    icase += 1

            if i == 1 and ilayer > 0 and len(theta):
                # i=1 -> PCOMP
                # ilayer=0 is null
                # theta is None for pshell
                thetai = theta[:, ilayer]
                if isfinite(thetai):
                    t_res = GuiResult(0, header='Theta', title='Theta',
                                      location='centroid', scalar=thetai)
                    cases[icase] = (t_res, (0, 'Theta'))
                    form_layer.append(('Theta', icase, []))
                    icase += 1
                else:
                    log.warning(f'i={i} ilayer={ilayer} and theta=nan')
                    #raise RuntimeError(f'i={i} ilayer={ilayer} and theta=nan')

            midsi = mids[:, ilayer]
            icase = _add_material_mid_e11_e22(model, icase, midsi,
                                              cases, form_layer)

            if form_layer:
                if nlayers == 1:
                    form0 += form_layer
                else:
                    word = get_nastran_gui_layer_word(i, ilayer, is_pshell_pcomp)
                    form0.append((word, None, form_layer))
    return icase


def _add_material_mid_e11_e22(model: BDF, icase: int,
                              midsi: np.ndarray,
                              cases: dict[int, Any],
                              form_layer: Any) -> int:
    """
    Adds material results:
     - MaterialID
     - E11 / E22 / E33 / E
     - IsOrthtropic -> no
     - IsIsotropic
    """
    if midsi.max() == 0:
        pass
        #if not(i == 1 and ilayer == 0):
            #print('cant find anything in ilayer=%s' % ilayer)
        #continue
        return icase

    imids_masked = midsi == 0
    has_mat8, has_mat11, e11, e22, e33 = get_material_arrays(model, midsi)
    mid_res = GuiResult(0, header='MaterialID', title='MaterialID',
                        location='centroid', scalar=midsi, mask_value=0)
    cases[icase] = (mid_res, (0, 'MaterialID'))
    form_layer.append(('MaterialID', icase, []))
    icase += 1

    if has_mat11:  # also implicitly has_mat8
        is_orthotropic = not (np.array_equal(e11, e22) and np.array_equal(e11, e33))
    elif has_mat8:
        is_orthotropic = not np.array_equal(e11, e22)
    else:
        is_orthotropic = False

    # np.nanmax(e11) > 0. can fail if e11=[nan, nan]
    e112 = np.fmax.reduce(e11)
    is_e11 = True
    if np.isnan(e112):
        is_e11 = False
        #
    if is_orthotropic:
        e11_res = GuiResult(0, header='E_11', title='E_11',
                            location='centroid', scalar=e11, data_format='%.3e')
        e22_res = GuiResult(0, header='E_22', title='E_22',
                            location='centroid', scalar=e22, data_format='%.3e')
        cases[icase] = (e11_res, (0, 'E_11'))
        cases[icase + 1] = (e22_res, (0, 'E_22'))
        form_layer.append(('E_11', icase, []))
        form_layer.append(('E_22', icase + 1, []))
        icase += 2

        is_isotropic = np.zeros(len(e11), dtype='int8')
        is_isotropic[imids_masked] = -1
        if has_mat11:
            is_isotropic[(e11 == e22) | (e11 == e33)] = 1
            e33_res = GuiResult(0, header='E_33', title='E_33',
                                location='centroid', scalar=e33, data_format='%.3e')
            cases[icase] = (e33_res, (0, 'E_33'))
            form_layer.append(('E_33', icase, []))
            icase += 1
        else:
            is_isotropic[e11 == e22] = 1

        iso_res = GuiResult(
            0, header='IsIsotropic?', title='IsIsotropic?',
            location='centroid', scalar=is_isotropic, data_format='%i',
            mask_value=-1)
        cases[icase] = (iso_res, (0, 'Is Isotropic?'))
        form_layer.append(('Is Isotropic?', icase, []))
        icase += 1
    elif is_e11:
        # isotropic
        assert np.nanmax(e11) >= 0, np.nanmax(e11)
        e11_res = GuiResult(0, header='E', title='E',
                            location='centroid', scalar=e11, data_format='%.3e')
        cases[icase] = (e11_res, (0, 'E'))
        form_layer.append(('E', icase, []))
        icase += 1

    return icase


def _build_optimization(model: BDF, pids: np.ndarray, upids: np.ndarray,
                        nelements: int,
                        cases: dict[int, Any],
                        form0, icase: int) -> int:
    """
    Creates the optimization visualization.  Supports:
      - DVPREL1/2 shell thickness:
         - DV Region
         - DVPREL Init - t
         - DVPREL Min - t
         - DVPREL Max - t
    """
    if upids is None:
        return icase
    if len(model.properties) and len(model.dvprels):
        # len(model.dvprels) + len(model.dvcrels) + len(model.dvmrels) + len(model.desvars)
        #dvmrel_init = np.zeros(nelements, dtype='int32')
        #dvgrel_init = np.zeros(nelements, dtype='int32')
        out_dict = model._get_dvprel_ndarrays(nelements, pids)

        optimization_cases = []
        for key, dvprel_data in out_dict.items():
            design_region, dvprel_init, dvprel_min, dvprel_max = dvprel_data
            if np.nanmax(design_region) == 0:
                continue

            region_res = GuiResult(
                0, header='DV Region', title='DV Region',
                location='centroid', scalar=design_region, mask_value=0)
            t_init_res = GuiResult(
                0, header='DVPREL Init - %s' % key, title='DVPREL Init - %s' % key,
                location='centroid', scalar=dvprel_init)
            opt_cases = []
            cases[icase] = (region_res, (0, 'DV Region'))
            cases[icase + 1] = (t_init_res, (0, 'DVPREL Init - %s' % key))
            opt_cases.append(('DV Region', icase, []))
            opt_cases.append(('DVPREL Init - %s' % key, icase + 1, []))
            icase += 2

            if np.any(np.isfinite(dvprel_min)):
                t_min_res = GuiResult(
                    0, header='DVPREL Min - %s' % key, title='DVPREL Min - %s' % key,
                    location='centroid', scalar=dvprel_min)
                cases[icase] = (t_min_res, (0, 'DVPREL Min - %s' % key))
                opt_cases.append(('DVPREL Min - %s' % key, icase, []))
                icase += 1
            if np.any(np.isfinite(dvprel_max)):
                t_max_res = GuiResult(
                    0, header='DVPREL Max - %s' % key, title='DVPREL Max - %s' % key,
                    location='centroid', scalar=dvprel_max)
                cases[icase] = (t_max_res, (0, 'DVPREL Max - %s' % key))
                opt_cases.append(('DVPREL Max - %s' % key, icase, []))
                icase += 1
            optimization_cases.append((key, None, opt_cases))
        if optimization_cases:
            form0.append(('Optimization', None, optimization_cases))
    return icase


def _prepare_superelement_model(model: BDF, log: SimpleLogger) -> None:
    bdf_filename_out = 'spike.bdf'
    unused_model = superelement_renumber(
        model, bdf_filename_out=bdf_filename_out,
        size=8, is_double=False, starting_id_dict=None,
        cards_to_skip=None, log=None, debug=False)

    _model2 = BDF(debug=None, log=log, mode='msc')
    #_model2.use_new_deck_parser = True
    _model2.read_bdf(bdf_filename=bdf_filename_out,
                     validate=False, xref=False, punch=False, read_includes=True,
                     save_file_structure=False, encoding=model._encoding)
    model.uncross_reference()
    model.nodes = _model2.nodes
    model.elements = _model2.elements
    model.properties = _model2.properties
    model.materials = _model2.materials
    model.loads = _model2.loads
    model.seloc = _model2.seloc
    model.superelement_models = _model2.superelement_models
    #model.write_bdf('spike2.bdf')
    #os.remove('spike2.bdf')
    xref_nodes = True
    xref_loads = True
    model.safe_cross_reference(
        xref=True,
        xref_nodes=xref_nodes,
        xref_elements=True,
        xref_nodes_with_elements=False,
        xref_properties=True,
        xref_masses=True,
        xref_materials=False,
        xref_loads=xref_loads,
        xref_constraints=False,
        xref_optimization=False,
        xref_aero=True,
        xref_sets=False,
        create_superelement_geometry=False,
    )
    # from pyNastran.bdf.mesh_utils.bdf_renumber import (
    #     bdf_renumber, get_starting_ids_dict_from_mapper)
    # starting_id_dict = { # todo: hardcoded
    #     'nid' : unids.max(),
    #     'eid' : 100000,
    #     'cid' : 100000,
    #     'pid' : 100000,
    # }
    # for seid, sebulk in sorted(model.sebulk.items()):
    #     if sebulk.Type == 'MIRROR':
    #         print('renumbering mirror seid=%s -> %s' % (sebulk.rseid, seid))
    #         superelement = model.superelement_models[seid]
    #         bdf_filename_out = 'super_%i.bdf' % seid
    #         _model, mapper = bdf_renumber(
    #             superelement, bdf_filename_out, size=8, is_double=False,
    #             starting_id_dict=starting_id_dict, round_ids=False,
    #             cards_to_skip=None, log=log, debug=False)
    #         starting_id_dict = get_starting_ids_dict_from_mapper(
    #             _model, mapper)
    #         superelement2 = BDF(debug=True, log=log, mode='msc')
    #         superelement2.read_bdf(bdf_filename_out)
    #         model.superelement_models[seid] = superelement2
    #         #os.remove(bdf_filename_out)
    #     else:  # pragma: no cover
    #         raise NotImplementedError(sebulk)
    # model.write_bdf('spike.bdf')


def _create_masses(gui: MainWindow,
                   model: BDF,
                   node_ids: np.ndarray,
                   create_secondary_actors: bool=True) -> int:
    """
    Count the masses.
    Create an actor (with a follower function) if there are masses.
    """
    assert node_ids is not None, node_ids
    nconm2 = 0
    if 'CONM2' in model.card_count:
        nconm2 += model.card_count['CONM2']
    if 'CMASS1' in model.card_count:
        nconm2 += model.card_count['CMASS1']
    if 'CMASS2' in model.card_count:
        nconm2 += model.card_count['CMASS2']
    # CMASS3, CMASS4 are applied to SPOINTs

    if not create_secondary_actors or nconm2 == 0:
        nconm2 = 0
        return nconm2

    def update_conm2s_function(unused_nid_map: dict[int, int],
                               unused_ugrid: vtkUnstructuredGrid,
                               points: vtkPoints,
                               nodes: np.ndarray) -> None:
        # if not create_secondary_actors:
        #     return
        nastran_settings: NastranSettings = gui.settings.nastran_settings
        if not nastran_settings.is_mass_update:
            return
        mass_grid = gui.alt_grids['conm2']
        update_mass_grid(gui, model, mass_grid, points, node_ids, nodes)
        return

    gui.create_alternate_vtk_grid(
        'conm2', color=ORANGE_FLOAT, line_width=5, opacity=1., point_size=4,
        follower_function=update_conm2s_function,
        representation='point', point_value='mass')
    return nconm2


def update_mass_grid(gui: MainWindow,
                     model: BDF,
                     mass_grid: vtkUnstructuredGrid,
                     points: vtkPoints,
                     node_ids: np.ndarray,
                     nodes: np.ndarray) -> None:
    """
    Moves the mass points (CONM2 offset point, CMASS1/CMASS2 node average)
    to the deflected ``nodes``.

    Notes
    -----
    Only the points change; the vertex cells are built once with the actor
    (inserting them here added a cell per CMASS on every update).
    """
    xyzs = []
    for unused_eid, element in sorted(model.masses.items()):
        if isinstance(element, CONM2):
            nid = element.nid
            inid = np.searchsorted(node_ids, nid)
            xyz_nid = nodes[inid, :]
            centroid = element.offset(xyz_nid)
            xyzs.append(centroid)

        elif element.type in ('CMASS1', 'CMASS2'):
            n1, n2 = element.nodes
            factor = 0.
            centroid = np.zeros(3)
            if element.nodes[0] is not None:
                inid = np.searchsorted(node_ids, n1)
                p1 = nodes[inid, :]
                centroid += p1
                factor += 1.
            if element.nodes[1] is not None:
                inid = np.searchsorted(node_ids, n2)
                p2 = nodes[inid, :]
                centroid += p2
                factor += 1.
            centroid /= factor
            xyzs.append(centroid)
    xyz = np.array(xyzs)
    xyz = gui.scale_length(xyz)
    numpy_to_vtk_points(xyz, points=points)
    return


def _get_geometry_properties_by_name(gui: MainWindow,
                                     names: list[str]) -> dict[str, Any]:
    """
    Get a subset of the gui.geometry_properties dict specified by
    names.  Any names not in the dict will be ignored.

    Parameters
    ----------
    names : list [str, ...]
        list of names.

    Returns
    -------
    geometry_properties : dict {str : AltGeometry or CoordProperties}
        Dictonairy from name to property object.

    """
    geometry_properties = {}
    for name in names:
        try:
            prop = gui.geometry_properties[name]
        except KeyError:
            continue
        geometry_properties[name] = prop
    return geometry_properties


def _set_conm_grid(gui: MainWindow,
                   nconm2: int, model: BDF,
                   create_secondary_actors: bool=True):
    """
    creates the mass secondary actor called:
     - conm2

    which includes:
     - CONM2
     - CMASS1
     - CMASS2

    because it's really a "mass" actor
    """
    if not create_secondary_actors:  # pramga: no cover
        return
    j = 0
    xyzs = []
    masses = []
    mass_ids = []

    #sphere_size = self._get_sphere_size(dim_max)
    alt_grid = gui.alt_grids['conm2']
    for unused_eid, element in sorted(model.masses.items()):
        if isinstance(element, CONM2):
            xyz_nid = element.nid_ref.get_position()
            centroid = element.offset(xyz_nid)
            masses.append(element.Mass())
            mass_ids.append(element.eid)
            #centroid_old = element.Centroid()
            #assert np.all(np.allclose(centroid_old, centroid)), 'centroid_old=%s new=%s' % (centroid_old, centroid)
            #d = norm(xyz - c)
            xyzs.append(centroid)

            #if 1:
            elem = vtkVertex()
            point_ids = elem.GetPointIds()
            point_ids.SetId(0, j)
            #else:
                #elem = vtkSphere()
                #elem.SetRadius(sphere_size)
                #elem.SetCenter(points.GetPoint(j))

            alt_grid.InsertNextCell(elem.GetCellType(), point_ids)
            j += 1
        elif element.type in ('CMASS1', 'CMASS2'):
            centroid = element.Centroid()
            masses.append(element.Mass())
            mass_ids.append(element.eid)
            #n1 = element.G1()
            #n2 = element.G2()
            #print('n1=%s n2=%s centroid=%s' % (n1, n2, centroid))
            xyzs.append(centroid)

            elem = vtkVertex()
            point_ids = elem.GetPointIds()
            point_ids.SetId(0, j)
            alt_grid.InsertNextCell(elem.GetCellType(), point_ids)
            j += 1
        else:
            gui.log_info("skipping %s" % element.type)

    xyz = np.array(xyzs)
    xyz = gui.scale_length(xyz)
    vtk_points = numpy_to_vtk_points(xyz)
    alt_grid.SetPoints(vtk_points)

    # the per-point value that set_point_scaling sizes the masses by
    # (deck mass units; WTMASS isn't applied)
    value_array = vtkFloatArray()
    value_array.SetName(VALUE_ARRAY)
    value_array.SetNumberOfValues(len(masses))
    for imass, mass in enumerate(masses):
        value_array.SetValue(imass, mass)
    alt_grid.GetPointData().AddArray(value_array)

    # the element ids, so values can be given per mass id ({eid: value})
    id_array = vtkIdTypeArray()
    id_array.SetName(ID_ARRAY)
    id_array.SetNumberOfValues(len(mass_ids))
    for imass, mass_id in enumerate(mass_ids):
        id_array.SetValue(imass, mass_id)
    alt_grid.GetPointData().AddArray(id_array)


def _create_caero_actors(gui: MainWindow, ncaeros: int,
                         ncaeros_sub: int,
                         ncaeros_cs: int,
                         has_control_surface: bool,
                         has_caero: bool) -> None:
    """
    This just creates the following actors.  It does not fill them.
    These include:
     - caero
     - caero_boxes
     - caero_control_surfaces
    """
    if not has_caero:
        return
    settings: NastranSettings = gui.settings.nastran_settings
    gui.create_alternate_vtk_grid(
        'caero', color=settings.caero_color, line_width=3, opacity=1.0,
        representation='toggle', is_visible=True, is_pickable=False)
    gui.create_alternate_vtk_grid(
        'caero_boxes', color=settings.caero_color, line_width=3, opacity=1.0,
        representation='toggle', is_visible=False, is_pickable=False)

    gui.alt_grids['caero'].Allocate(ncaeros, 1000)
    gui.alt_grids['caero_boxes'].Allocate(ncaeros_sub, 1000)
    if has_control_surface:
        gui.alt_grids['caero_control_surfaces'].Allocate(ncaeros_cs, 1000)


def set_acoustic_grid(gui: MainWindow,
                      model: BDF,
                      xyz_cid0: np.ndarray, nid_cp_cd: np.ndarray,
                      nid_map: dict[int, int]) -> None:
    if len(model.amlreg) == 0:
        return
    points = gui.grid.GetPoints()

    for mic in model.micpnt.values():
        nids = [mic.nid]
        grid_name = f'MICPNT-{mic.name}'
        msg = f'which is required by {grid_name}'
        gui.create_alternate_vtk_grid(
            grid_name, color=RED_FLOAT, opacity=1.0, point_size=4,
            representation='point', is_visible=False)
        gui._add_nastran_nodes_to_grid(grid_name, nids, model, msg)

    for am in model.amlreg.values():
        name = am.name
        surface_id = am.sid  # BSURFS
        bsurfs = model.bsurfs[surface_id]
        eids = bsurfs.eids
        elements = {eid: model.elements[eid] for eid in eids}

        aml_name = f'AMLREG-{name}'
        gui.create_alternate_vtk_grid(
            aml_name, color=YELLOW_FLOAT, line_width=3, opacity=1.0,
            representation='toggle', is_visible=False, is_pickable=False)

        grid = gui.alt_grids[aml_name]
        grid.SetPoints(points)
        create_ugrid_from_elements(
            gui, grid, elements,
            xyz_cid0, nid_cp_cd, nid_map, gui.log)
        gui.alt_grids[aml_name].Modified()

    #for ac in model.acplnw.values():
        #asdf


def get_nastran_format(model, nastran_settings: NastranSettings) -> str:
    #mode = None
    try:
        mode = model.nastran_format
    except AttributeError:
        nastran_version = nastran_settings.version.lower()
        mode = None if nastran_version == 'guess' else nastran_version
    return mode


def plotels_to_groups(model: BDF) -> tuple[
                                       list[tuple[int, int, int]],
                                       list[tuple[int, int, int]],
                                       list[tuple[int, int, int, int]]]:
    log = model.log
    lines = []
    tris = []
    quads = []
    for eid, element in sorted(model.plotels.items()):
        etype = element.type
        node_ids = element.node_ids
        if etype == 'PLOTEL':
            lines.append(node_ids)
        elif etype == 'PLOTEL3':
            tris.append(node_ids)
        elif etype == 'PLOTEL4':
            quads.append(node_ids)
        else:  # pragma: no cover
            log.warning(f'skipping {etype} eid={eid}')
    return lines, tris, quads
