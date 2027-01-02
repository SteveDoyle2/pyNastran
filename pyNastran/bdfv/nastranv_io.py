# encoding: utf-8
from __future__ import annotations
import os
#from itertools import count
import warnings
from pathlib import PurePath
from typing import Optional, Any, TYPE_CHECKING

import numpy as np
#import vtkmodules

from pyNastran.utils import PathLike
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid
#from pyNastran.gui.utils.vtk.base_utils import numpy_to_vtk, numpy_to_vtkIdTypeArray
from pyNastran.gui.gui_objects.gui_result import GuiResult, NormalResult
from pyNastran.gui.gui_objects.types import Formi, Form, Cases #, FormDict, HeaderDict, Case, Cases, KeysMap
from pyNastran.gui.gui_objects.displacements import (
    ForceTableResults, ElementalTableResults)

from pyNastran.gui.utils.vtk.vtk_utils import (
    #create_vtk_cells_of_constant_element_type,
    numpy_to_vtk_points)
#from pyNastran.gui.qt_files.colors import (
    #RED_FLOAT, BLUE_FLOAT,
    #LIGHT_GREEN_FLOAT, # GREEN_FLOAT, PINK_FLOAT, PURPLE_FLOAT,
    #YELLOW_FLOAT, ORANGE_FLOAT,
#)
from pyNastran.op2.result_objects.utils import (
    real_modes_to_omega_freq, complex_damping_frequency)

from pyNastran.gui.utils.vtk.vectorized_geometry import (
    create_offset_arrays)
from pyNastran.gui.gui_objects.gui_result import GuiResult# , NormalResult
#from pyNastran.gui.gui_objects.displacements import ForceTableResults, ElementalTableResults
from pyNastran.bdfv.bdf import BDF, Subcase
from pyNastran.bdfv.cards.base_card import make_idim
from pyNastran.gui.menus.contact_display.contact_display import (
    ContactRegion, ContactPair, NCORNERS, get_element_faces, merge_regions)
from .alt_actor_builder import (
    build_vtk_geometry,
    create_alt_conm2_grids, create_alt_rbe2_grids, create_alt_rbe3_grids,
    create_alt_spcs, create_alt_axes,
    create_monpnt, create_plotels, create_alt_zaero)
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults
from pyNastran.gui.gui_objects.force_results import ForceResults
from pyNastran.femutils.utils import ElementRowMap
from pyNastran.op2.result_objects.stress_object import _get_nastran_header
from pyNastran.converters.nastran.gui.results_helper import (
    NastranGuiResults, fill_op2_output)
from pyNastran.converters.nastran.gui.aero_results import (
    is_early_return_aero, load_nastran_results_aero)
from pyNastran.converters.nastran.gui.types import KeysMap, KeyMap, NastranKey
from pyNastran.converters.nastran.gui.element_groups import (
    type_title, get_bdfv_card_names,
    get_bdfv_property_names, get_bdfv_material_names)
from pyNastran.bdf.utils import get_femap_title

IS_TABLES = True
if IS_TABLES:
    from pyNastran.op2v.op2_hdf5 import OP2, OP2Geom
    from pyNastran.op2v.op2_hdf5 import Results
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.gui.gui_objects.settings import Settings, NastranSettings
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.bdfv.bdf_interface.bdf_attributes import (
        CTETRA, CPENTA, CHEXA, CPYRAM,
    )
    SolidElement = CTETRA | CPENTA | CHEXA | CPYRAM


#: (group_name, regex) pairs for the Edit Geometry Properties menu in NastranV.
#: Mirrors NASTRAN_GROUP_RULES in pyNastran/converters/nastran/gui/geometry_groups.py;
#: the first matching rule wins, and groups with only 1 actor are dissolved by
#: group_geometry_names(min_group_size=2).
NASTRANV_GROUP_RULES: list[tuple[str, str]] = [
    # tool_actions.py: 'Global XYZ' / 'Coord 1' / 'Coord 10'
    ('Coords', r'^(Coord\s+\S+|Global XYZ)$'),

    # alt_actor_builder.py: 'conm2', 'All CONM2s CG ...', 'All CONM2s mass=...', 'CONM2 100 ...'
    ('CONM2s', r'^(conm2$|All CONM2s\b|CONM2\s+)'),

    # alt_actor_builder.py: 'CBAR y axis', 'CBEAM z axis', 'CBUSH y axis', 'CGAP z axis'
    # plus classic NastranIO 'BAR_y', 'TUBE_z'
    ('Element Vectors', r'^(?:[A-Z][A-Z0-9_]*_[yz]|(?:CBAR|CBEAM|CBUSH|CGAP)\s+[yz]\s+axis)$'),

    # alt_actor_builder.py: 'All SPCs id=1; dof=123456', 'All SPCs id=2', 'SPCs id=2; DOF=123',
    # 'All SPCADD id=1; dof=123456', 'All SPCADD id=2', 'SPCADD id=2; DOF=123'
    # plus classic NastranIO 'SPC=100', 'spc_id=100'
    ('SPCs', r'^(SPC=|spc_id=|(All\s+)?SPC(s|ADD)\s+id=)'),

    # 'MPC=3_lines', 'mpc_id=3_dependent'
    ('MPCs', r'^(MPC=|mpc_id=)'),

    # 'SUPORT', 'suport1_id=5'
    ('SUPORTs', r'^(SUPORT$|suport1_id=)'),

    # alt_actor_builder.py: 'RBE2 independents', 'RBE2 dependents', 'RBE2 lines',
    # 'RBE2 10 independent (dof=123456)', 'RBE2 10 dependent',
    # 'RBE3 independents', 'RBE3 Reference dependents', 'RBE3 UM dependents', 'RBE3_eid=10 ...'
    # plus classic NastranIO 'rigid_dependent', 'rigid_independent', 'rigid_lines'
    ('Rigid Elements', r'^(rigid_(dependent|independent|lines)$|RBE\d+[\s_]|RBAR\d*[\s_]|RROD[\s_])'),

    # 'caero', 'caero_boxes', 'caero_control_surfaces', 'zaero_body7'
    ('CAEROs', r'^(caero|zaero_body7$)'),

    # 'spline1_600000_boxes', 'spline1_600000_structure_points',
    # 'all_spline_points', 'all_spline_boxes', 'SPLINE1 ...'
    ('Splines', r'(?i)^(spline\d*[\s_]|all_spline_(points|boxes)$)'),

    # 'flap_control_surface cid=100', 'ELEV_control_surface', 'aesurfz_FLAP'
    ('Control Surfaces', r'(_control_surface(\s|$)|^aesurfz_)'),

    # 'MONPNT1: WING xyz; cp=0', 'MONPNT1: WING GRIDs', 'MONPNT1: WING AELIST'
    ('MONPNTs', r'^MONPNT\d*\s*:'),

    # 'shell eleement_coord i axis', 'shell material_coord j axis',
    # 'element coord', 'material coord', 'mcid ply=3'
    ('Element Coords', r'^(element coord|material coord|mcid ply=|shell\s+\w+_coord\s+[ij]\s+axis$)'),

    ('Microphones', r'^MICPNT-'),
    ('AML Regions', r'^AMLREG-'),

    # shear-moment-torque / cutting plane: 'smt_plane', 'smt_vector', ...
    ('Cutting Plane', r'^smt_'),
]


class NastranV:
    """doesn't have object bleedover like NastranIO"""
    def __init__(self, gui: MainWindow):
        self.gui = gui
        self.data_map = None
        self.save_results_model = False
        self.stop_on_failure = False

        # filters
        self.etypes_filter = {} # TODO: doesn't work
        # TODO: only affects elements
        self.ifile_filter = np.array([], dtype='int32')
        self.properties_filter = np.array([], dtype='int32')

        # TODO: does nothing
        # TODO: need to consider CONROD as well as traced materials
        # TODO: PSHELLs/PCOMPs have multiple materials...how does FEMAP do it?
        # TODO:  - all vs. any filter
        self.materials_filter = np.array([], dtype='int32')

        self.idtype = 'int32'
        self.fdtype = 'float32'
        self.model = BDF(debug=True, log=None, mode='msc',
                         idtype=self.idtype, fdtype=self.fdtype)
        #self.model.is_strict_card_parser = False

        # the set of element types that are supported
        self.gui_elements: set[str] = set([])
        self.bar_eids = {}
        self.bar_lines = {}
        self.include_mass_in_geometry = True
        self.aero_is_quad_mesh = False

        # dictionary of filename to boolean (???)
        self.card_index = {}

    def on_point_scale_changed(self, name: str, scale: str) -> None:
        """Persists the mass point-scale setting when changed in Edit Geometry Properties."""
        if name == 'conm2':
            self.gui.settings.nastran_settings.mass_scale = scale

    def write_h5(self, h5_group) -> None:
        """Writes the underlying vectorized BDF model to an HDF5 group."""
        self.model.write_h5(h5_group, write_ifile=True, write_comments=True)
        nastran_format = getattr(self.model, '_nastran_format', None)
        if nastran_format:
            h5_group.attrs['nastran_format'] = str(nastran_format)

    def load_h5(self, h5_group) -> None:
        """Loads the underlying vectorized BDF model from an HDF5 group."""
        self.model = BDF(debug=False, log=self.gui.log,
                         idtype=self.idtype, fdtype=self.fdtype)
        self.model.load_h5(h5_group)
        if 'nastran_format' in h5_group.attrs:
            nfmt = h5_group.attrs['nastran_format']
            if isinstance(nfmt, (bytes, np.bytes_)):
                nfmt = bytes(nfmt).decode('utf-8')
            self.model._nastran_format = str(nfmt)

    def get_nastranv_geometry_group_rules(self) -> list[tuple[str, str]]:
        """
        Groups the actors NastranV creates (CONM2s, rigid elements, splines,
        SPCs, element vectors, coords, ...) in the Edit Geometry Properties menu.

        Returns
        -------
        rules : list[(str, str)]
            ``(group_name, regex)`` pairs, first match wins
        """
        return NASTRANV_GROUP_RULES

    def get_nastran_aero_geometry_group_rules(self) -> list[tuple[str, str]]:
        """Grouping rules when NastranV is used for the nastran_aero format."""
        return NASTRANV_GROUP_RULES

    def get_nastranv_wildcard_geometry_results_functions(self) -> tuple:
        """
        gets the Nastran wildcard loader used in the file load menu
        """
        data = (
            'NastranV',
            'NastranV (*.bdf; *.dat; *.ecd; *.inp; *.h5; *.op2)', self.load_nastranv_geometry,
            #'NastranV (*.h5)', self.load_h5_results,
            'NastranV (*.op2)', self.load_op2_results,
        )
        return data

    def get_nastran_aero_wildcard_geometry_results_functions(self) -> tuple:
        """
        gets the Nastran Aero wildcard loader used in the file load menu
        """
        data = (
            'nastran_aero',
            'NastranV Aero (*.bdf; *.dat; *.ecd; *.inp; *.h5; *.op2)', self.load_nastran_aero_geometry,
            'NastranV Aero (*.op2)', self.load_op2_results,
        )
        return data

    def load_op2_results(self, op2_filename: PathLike,
                         plot: bool=True) -> None:
        """loads results from an op2 file"""
        if isinstance(op2_filename, (str, PurePath)):
            model = self.gui.run_in_background(
                self.get_op2_results, op2_filename, log=self.gui.log,
                message=f'Loading {os.path.basename(str(op2_filename))}...',
            )
        else:
            model = self.get_op2_results(op2_filename, log=self.gui.log)
        self._load_op2_results(model, plot)

    def get_op2_results(self, op2_filename: PathLike | OP2, log=None) -> OP2:
        from pyNastran.op2.op2 import OP2
        if isinstance(op2_filename, OP2):
            # an in-memory OP2 (e.g., a load case combination); read with combine=True
            return op2_filename
        assert isinstance(op2_filename, (str, PurePath)), op2_filename
        model = OP2(debug=True, log=self.gui.log, mode='msc')
        model.read_matpool = False
        model.read_op2(op2_filename, combine=False, build_dataframe=False,
                       skip_undefined_matrices=False, encoding=None)
        return model

    def load_h5_results(self, h5_filename: PathLike, plot: bool=True) -> None:
        """loads results from an h5 file"""
        if isinstance(h5_filename, (str, PurePath)):
            model = self.gui.run_in_background(
                self.get_h5_results, h5_filename, log=self.gui.log,
                message=f'Loading {os.path.basename(str(h5_filename))}...',
            )
        else:
            model = self.get_h5_results(h5_filename, log=self.gui.log)
        self._load_op2_results(model, plot)

    def get_h5_results(self, h5_filename: PathLike | Results,
                       log=None) -> Results:
        assert isinstance(h5_filename, (str, PurePath)), h5_filename
        model = Results(debug=True, log=log, mode='msc')
        model.read_matpool = False
        model.read_h5(h5_filename)
        return model

    def _load_op2_results(self, model: OP2, plot: bool) -> None:
        """loads results from a filled OP2 object (for op2/h5)"""
        name = 'main'
        gui: MainWindow = self.gui
        cases: Cases = gui.result_cases
        form: Form = gui.get_form()
        # deleted cases leave holes in the keys, so len(cases) could reuse a live id
        icase = max(cases, default=-1) + 1
        icase = self._load_results_from_model(
            model,
            form, cases, icase,
            name, plot)
        gui._finish_results_io2(name, form, cases)

    def load_nastran_aero_geometry(self, bdf_filename: PathLike,
                                   name: str='main', plot: bool=True,
                                   is_aero: bool=True,
                                   mode: Optional[str]=None):
        """loads aero geometry from a bdf/op2/h5 file"""
        return self.load_nastranv_geometry(
            bdf_filename, name=name, plot=plot, mode=mode, is_aero=is_aero)

    def load_nastranv_geometry(self, bdf_filename: PathLike,
                               name: str='main', plot: bool=True,
                               mode: Optional[str]=None,
                               is_aero: bool=False):
        """loads geometry from a bdf/op2/h5 file"""
        log = self.gui.log
        self.aero_is_quad_mesh = is_aero
        if isinstance(bdf_filename, PathLike):
            bdf_filename_lower = str(bdf_filename).lower()
            if bdf_filename_lower.endswith('.op2'):
                geo = self.load_op2_geometry(bdf_filename)
            elif bdf_filename_lower.endswith('.h5'):
                geo = self.load_h5_geometry(bdf_filename)
            else:  # str
                #log.debug(f'start load_bdf_geometry; type={type(bdf_filename)}')
                geo = self.load_bdf_geometry(bdf_filename, mode=mode)
                #log.error(f'end load_bdf_geometry; type={type(bdf_filename)}')
        elif isinstance(bdf_filename, BDF):
            model = bdf_filename
            geo = self.load_bdf_geometry(model)
        else:
            raise RuntimeError(type(bdf_filename))

        if not hasattr(self, 'xyz_cid0'):
            log.error('cant find xyz_cid0')
        self.xyz_cid0
        self.gui.format = 'nastran_aero' if is_aero else 'nastranv'
        #log.info('xyz_cid0 exists...')
        return geo

    def load_nastranv_results(self, results_filename: PathLike,
                              name: str='main', plot: bool=True) -> vtkUnstructuredGrid:
        """loads geometry from a op2/h5 file"""
        #self.gui.log.info('load_nastranv_results')
        self.xyz_cid0
        results_filename = str(results_filename)
        results_filename_lower = results_filename.lower()
        if results_filename_lower.endswith('.op2'):
            return self.load_op2_results(results_filename)
        elif results_filename_lower.endswith('.h5'):
            return self.load_h5_results(results_filename)
        raise RuntimeError(f'results_filename={results_filename!r} is not supported')

    def load_op2_geometry(self, op2_filename: PathLike,
                          name: str='main', plot: bool=True) -> vtkUnstructuredGrid:
        """loads geometry from an op2 file"""
        assert isinstance(op2_filename, (str, PurePath)), op2_filename
        model = OP2Geom(debug=True, log=None, mode='msc',
                        idtype=self.idtype, fdtype=self.fdtype)
        idtype = model.idtype
        fdtype = model.fdtype
        log = model.log

        if not str(op2_filename).lower().endswith('.op2'):
            log.error(f'op2_filename={op2_filename!r} is not a .op2 file')
            assert op2_filename.endswith('.op2'), op2_filename
        def _read_op2_geom() -> None:
            model.read_op2(op2_filename)
            model.idtype = idtype
            model.fdtype = fdtype
            model.setup(run_geom_check=False)

        self.gui.run_in_background(
            _read_op2_geom,
            message=f'Loading {os.path.basename(str(op2_filename))}...',
        )

        ugrid, form, cases, icase = self._load_geometry_from_model(
            model, name, plot)

        self._load_results_from_model(model,
                                      form, cases, icase,
                                      name, plot)
        if cases:
            self.gui._finish_results_io2(name, form, cases)
        self._create_groups(model)
        return ugrid

    def _load_results_from_model(self, model: OP2,
                                 form: Form, cases: Cases, icase: int,
                                 name: str, plot: bool) -> int:
        log = model.log
        if not hasattr(self, 'node_id'):
            log.error('missing node_id; load the geometry')
            return icase

        gui = self.gui
        settings: Settings = gui.settings
        xyz_cid0 = self.xyz_cid0
        if len(xyz_cid0):
            mmax = xyz_cid0.max(axis=0)
            mmin = xyz_cid0.min(axis=0)
            settings.dim_max = float((mmax - mmin).max())

        # populate subcase titles/labels on the GUI
        for isubcase, values in getattr(model, 'isubcase_name_map', {}).items():
            if not isinstance(isubcase, (int, np.integer)):
                continue
            if isinstance(values, str):
                subtitle, superelement_adaptivity, label = '', '', values
            elif isinstance(values, list) and len(values) == 4:
                subtitle, superelement_adaptivity, _analysis_code, label = values
            else:
                continue
            subcase_name = f'{subtitle}: {superelement_adaptivity}' if superelement_adaptivity else subtitle
            gui.isubcase_name_map[int(isubcase)] = [subcase_name, label]

        res_helper = NastranGuiResults()
        res_helper.gui = gui
        res_helper.settings = settings
        res_helper.model = self.model
        res_helper.node_ids = self.node_id
        res_helper.nnodes = len(self.node_id)
        res_helper.element_ids = self.element_id
        res_helper.nelements = len(self.element_id)
        res_helper.element_rows = ElementRowMap(self.element_id)
        res_helper.xyz_cid0 = xyz_cid0
        res_helper.stop_on_failure = self.stop_on_failure
        res_helper.eid_map = {eid: i for i, eid in enumerate(self.element_id.tolist())}

        op2_filename = getattr(model, 'op2_filename', None) or getattr(model, 'h5_filename', None) or 'results'
        if is_early_return_aero(self, model):
            icase = load_nastran_results_aero(
                op2_filename, self.model, model, xyz_cid0,
                cases, form, icase)
            if self.save_results_model:
                self.model = model
            return icase

        form, icase = fill_op2_output(
            res_helper, op2_filename, cases, model, form, icase, log)
        self.result_geometry = res_helper.result_geometry

        if self.save_results_model:
            self.model = model
        return icase

    def load_h5_geometry(self, h5_filename: PathLike,
                         name: str='main', plot: bool=True) -> vtkUnstructuredGrid:
        """loads a geometry only an h5 file"""
        model = OP2Geom(debug=True, log=None, mode='msc',
                        idtype=self.idtype, fdtype=self.fdtype)
        self.gui.run_in_background(
            model.read_h5, h5_filename,
            message=f'Loading {os.path.basename(str(h5_filename))}...',
        )
        ugrid, form, cases, icase = self._load_geometry_from_model(
            model, name, plot)
        self._load_results_from_model(model,
                                      form, cases, icase,
                                      name, plot)
        if cases:
            self.gui._finish_results_io2(name, form, cases)
        self._create_groups(model)
        self._register_shell_thickness(model, name=name)
        return ugrid

    def load_bdf_geometry(self, bdf_filename: PathLike,
                          name: str='main', plot: bool=True,
                          mode: Optional[str]=None) -> vtkUnstructuredGrid:
        """loads a geometry from a bdf/inp file"""
        log = self.gui.log
        if isinstance(bdf_filename, (str, PurePath)):
            model = self.gui.run_in_background(
                self.get_bdf_geometry, bdf_filename, log=log, mode=mode,
                message=f'Loading {os.path.basename(str(bdf_filename))}...',
            )
        else:
            model = self.get_bdf_geometry(bdf_filename, log=log, mode=mode)
        ugrid, form, cases, unused_icase = self._load_geometry_from_model(
            model, name, plot)
        if cases:
            self.gui._finish_results_io2(name, form, cases)
        self._create_groups(model)
        self._register_shell_thickness(model, name=name)
        return ugrid

    def _create_nastran_coords(self, model: BDF, dim_max: float) -> None:
        """
        Creates the Nastran coordinate systems (matching NastranIO._create_nastran_coords).
        """
        cid_types = {
            'R': 'xyz',
            'C': 'Rtz',
            'S': 'Rtp',
        }
        gui: MainWindow = self.gui
        gui.create_global_axes(dim_max)
        if not gui.settings.nastran_settings.create_coords:
            return
        coord = model.coord
        if coord.n == 0:
            return
        try:
            origins = coord.origin
            i_vecs = coord.i
            j_vecs = coord.j
            k_vecs = coord.k
        except Exception as error:
            gui.log.warning(f'cannot build coordinate system actors: {error}')
            return

        order = np.argsort(coord.coord_id)
        for idx in order:
            cid = int(coord.coord_id[idx])
            if cid in (0, -1):
                continue
            ctype_raw = str(coord.coord_type[idx])
            cid_type = cid_types.get(ctype_raw)
            if cid_type is None:
                continue
            origin = origins[idx]
            beta = np.column_stack([i_vecs[idx], j_vecs[idx], k_vecs[idx]])
            if not (np.all(np.isfinite(origin)) and np.all(np.isfinite(beta))):
                continue
            gui.tool_actions.create_coordinate_system(
                cid, dim_max, label=f'{cid}', origin=origin,
                matrix_3x3=beta, coord_type=cid_type)

    def _register_shell_thickness(self, model: BDF, name: str='main') -> None:
        """Lazily register vectorized 2D shell thickness + ZOFFS for nastranv."""
        gui = self.gui
        gui.shell_thickness_data.pop(name, None)
        gui.shell_thickness_grids.pop(name, None)
        geom_prop = gui.geometry_properties.get(name)
        if geom_prop is not None:
            geom_prop.has_shell_thickness = False
            geom_prop.show_shell_thickness = False

        if not any(card.n > 0 for card in model.shell_element_cards):
            return

        def _extract():
            from pyNastran.gui.utils.vtk.shell_thickness import ShellThicknessData
            eids_gui = np.asarray(gui.element_ids, dtype=np.int64)
            if eids_gui.size == 0:
                return None
            isort = np.argsort(eids_gui)
            eids_sorted = eids_gui[isort]

            idx_parts: list[np.ndarray] = []
            t_parts: list[np.ndarray] = []
            off_parts: list[np.ndarray] = []
            for card in model.shell_element_cards:
                if card.n == 0:
                    continue
                try:
                    t = np.asarray(card.total_thickness(), dtype=np.float64)
                except Exception:
                    continue
                ceids = np.asarray(card.element_id, dtype=np.int64)
                pos = np.searchsorted(eids_sorted, ceids)
                in_bounds = pos < eids_sorted.size
                pos_safe = np.minimum(pos, eids_sorted.size - 1)
                matched = in_bounds & (eids_sorted[pos_safe] == ceids) & np.isfinite(t) & (t > 0.0)
                if not np.any(matched):
                    continue
                cell_idx = isort[pos_safe[matched]]
                zoff_raw = getattr(card, 'zoffset', None)
                if zoff_raw is None:
                    zoff = np.zeros(int(matched.sum()), dtype=np.float64)
                else:
                    zoff = np.asarray(zoff_raw[matched], dtype=np.float64)
                    zoff = np.where(np.isfinite(zoff), zoff, 0.0)
                idx_parts.append(cell_idx)
                t_parts.append(t[matched])
                off_parts.append(zoff)

            if not idx_parts:
                return None
            return ShellThicknessData(
                thickness=np.concatenate(t_parts),
                offset=np.concatenate(off_parts),
                cell_indices=np.concatenate(idx_parts),
            )

        gui.register_shell_thickness(name, provider=_extract)

    def _create_groups(self, model: BDF) -> None:
        """creates the property/material/'$ group:' groups from the loaded results"""
        gui = self.gui
        try:
            gui.group_actions.create_groups_by_nastran_model(
                get_bdfv_property_names(model),
                get_bdfv_material_names(model),
                getattr(model, 'model_groups', {}))
        except Exception as error:
            # the groups are a convenience; a bad group must not stop the model from loading
            gui.log.error(f'cannot create the property/material/model groups: {error}')
            if self.stop_on_failure:
                raise
        try:
            constrained_node_ids, node_links = get_model_check_data(model)
            gui.model_check_obj.set_model(self.node_id, self.xyz_cid0,
                                          constrained_node_ids, node_links)
            if gui.contact_display_obj is not None:
                gui.contact_display_obj.set_contact(*get_contact_data(model))
        except Exception as error:
            # the Model Check data is a convenience; it must not stop the model from loading
            gui.log.error(f'cannot create the Model Check/contact data: {error}')
            if self.stop_on_failure:
                raise

    def get_bdf_geometry(self, bdf_filename: PathLike | BDF,
                         log=None,
                         mode: Optional[str]=None,
                         idtype: Optional[str]=None,
                         fdtype: Optional[str]=None) -> BDF:
        if isinstance(bdf_filename, BDF):
            model = bdf_filename
        else:
            if mode is None:
                mode = _detect_bdf_mode(bdf_filename)
            if idtype is None:
                idtype = self.idtype
            if fdtype is None:
                fdtype = self.fdtype
            model = BDF(debug=True, log=log, mode=mode,
                        idtype=idtype, fdtype=fdtype)
            model.is_strict_card_parser = False
            model.allow_overwrites_set = {'GRID', 'CONM2'}
            model.read_bdf(bdf_filename)

        for prop in model.property_cards + model.aero_property_cards:
            # if prop.n == 0:
            #     continue
            try:
                assert len(prop.ifile) == len(prop.property_id)
            except:
                log.error(f'{prop.type}.ifile error; ifile={prop.ifile}')
                raise
        for mat in model.material_cards:
            # if mat.n == 0:
            #     continue
            try:
                assert len(mat.ifile) == len(mat.material_id)
            except:
                log.error(f'{mat.type}.ifile error; ifile={mat.ifile}')
                raise
        for elem in model.aero_element_cards + model.element_cards:
            # if elem.n == 0:
            #     continue
            try:
                assert len(elem.ifile) == len(elem.element_id), elem.type
            except:
                log.error(f'{elem.type}.ifile error; ifile={elem.ifile}')
                raise
        return model

    def _load_geometry_from_model(self, model: BDF, name: str, plot: bool,
                                  ) -> tuple[vtkUnstructuredGrid, Form, Cases, int]:
        self.model = model
        log = model.log
        gui = self.gui
        gui.model = model
        gui.eid_maps[name] = {}
        gui.nid_maps[name] = {}

        # drop the previous model's cases (like NastranIO._remove_old_nastran_geometry);
        # otherwise a 2nd load numbers its cases after the old ones and
        # cycle_results_explicit indexes past case_keys
        gui.turn_corner_text_off()
        gui.grid.Reset()
        gui.result_cases = {}
        gui.ncases = 0

        if model.superelement_models:
            node_id, xyz_cid0, node_cp, node_cd, se_entries = _collect_superelement_nodes(model)
            self.xyz_cid0 = xyz_cid0
            self.node_id = node_id
        else:
            self.xyz_cid0 = model.grid.xyz_cid0() # .astype('float32')
            self.node_id = model.grid.node_id
            xyz_cid0 = self.xyz_cid0
            node_id = self.node_id
            node_cp = None
            node_cd = None
            se_entries = None

        aero_xyz = create_alt_zaero(gui, model)
        if len(xyz_cid0):
            bbox_xyz = xyz_cid0
        elif aero_xyz is not None and len(aero_xyz):
            bbox_xyz = aero_xyz
        else:
            bbox_xyz = np.zeros((1, 3), dtype=model.fdtype)

        mmax = bbox_xyz.max(axis=0)
        mmin = bbox_xyz.min(axis=0)
        dim_max = (mmax - mmin).max()
        xmax, ymax, zmax = mmax
        xmin, ymin, zmin = mmin
        gui.log_info("xmin=%s xmax=%s dx=%s" % (xmin, xmax, xmax-xmin))
        gui.log_info("ymin=%s ymax=%s dy=%s" % (ymin, ymax, ymax-ymin))
        gui.log_info("zmin=%s zmax=%s dz=%s" % (zmin, zmax, zmax-zmin))
        self._create_nastran_coords(model, float(dim_max))

        points = numpy_to_vtk_points(xyz_cid0)

        ugrid: vtkUnstructuredGrid = gui.grid
        if len(xyz_cid0):
            create_alt_spcs(gui, model, node_id, xyz_cid0)
            create_alt_conm2_grids(gui, model, node_id, xyz_cid0)
            create_alt_rbe2_grids(gui, model, node_id, xyz_cid0)
            create_alt_rbe3_grids(gui, model, node_id, xyz_cid0)
            create_alt_axes(self, gui, model, node_id, xyz_cid0)
            create_monpnt(gui, model, node_id, xyz_cid0)
            create_plotels(gui, model, node_id, xyz_cid0)

        # add alternate actors
        gui._add_alt_actors(gui.alt_grids)

        if se_entries is not None:
            out_se = _load_elements_with_superelements(
                self.etypes_filter, self.ifile_filter,
                self.properties_filter, self.materials_filter,
                ugrid, model, node_id,
                self.include_mass_in_geometry, se_entries)
            etypes, element_id, property_id, element_cards, gui_elements, card_index, superelement_id = out_se
        else:
            out = load_elements(
                self.etypes_filter, self.ifile_filter,
                self.properties_filter, self.materials_filter,
                ugrid, model, node_id,
                self.include_mass_in_geometry)
            etypes, element_id, property_id, element_cards, gui_elements, card_index = out
            superelement_id = None
        self.element_types = etypes
        self.element_id = element_id
        self.element_cards = element_cards
        self.gui_elements = gui_elements
        self.card_index = card_index

        #print(f'nelements = {len(element_id)}')
        form, cases, icase = self.save_results(
            model, node_id, element_id, property_id,
            node_cp=node_cp, node_cd=node_cd, superelement_id=superelement_id)

        ugrid.SetPoints(points)
        ugrid.Modified()
        if hasattr(gui, 'duplicate_alternate_vtk_grid'):
            gui.duplicate_alternate_vtk_grid(
                'main_copy', name, color=(0., 0., 0.), line_width=5,
                opacity=0.1, is_visible=False)
            gui._add_alt_actors({'main_copy': gui.alt_grids['main_copy']})

        gui.scalar_bar_actor.VisibilityOn()
        gui.scalar_bar_actor.Modified()
        return ugrid, form, cases, icase

    def save_results(self,
                     model: BDF,
                     node_id: np.ndarray,
                     element_id: np.ndarray,
                     property_id: np.ndarray,
                     node_cp: Optional[np.ndarray]=None,
                     node_cd: Optional[np.ndarray]=None,
                     superelement_id: Optional[np.ndarray]=None) -> tuple[Form, Cases, int]:
        log = model.log
        node_index = np.arange(len(node_id))
        element_index = np.arange(len(element_id))

        gui = self.gui
        settings: Settings = gui.settings
        nastran_settings: NastranSettings = settings.nastran_settings

        # I think we specifically look up NodeID, ELementID,
        # but I think we want to look up by Index here
        self.node_id = node_id
        self.element_id = element_id

        gui.node_ids = node_id        # TODO: should this be node_id/index
        gui.element_ids = element_id  # TODO: should this be element_id/index
        gui.nnodes = len(node_id)
        gui.nelements = len(element_id)

        self.gui.log_info(f'nnodes={gui.nnodes:d} nelements={gui.nelements:d}')
        msg = model.get_bdf_stats(return_type='string')
        #print(msg)
        self.gui.log_debug(msg)
        #msg = model.get_bdf_stats(return_type='list')


        gui.isubcase_name_map = {1: ['Nastran', '']}
        cases: Cases = {}
        quality_form = []

        icase = self.gui.get_new_icase()

        subcase_id = 1
        geometry_form: list[Form] = []
        nelements = len(element_id)
        if len(node_id):
            icase = _add_integer_node_gui_result(icase, cases, geometry_form, subcase_id, 'NodeID', node_id)
        if nelements:
            icase = _add_integer_centroid_gui_result(icase, cases, geometry_form, subcase_id, 'ElementID', element_id)
        if len(node_id):
            icase = _add_integer_node_gui_result(icase, cases, geometry_form, subcase_id, 'NodeIndex', node_index)
        if nelements:
            icase = _add_integer_centroid_gui_result(icase, cases, geometry_form, subcase_id, 'ElementIndex', element_index)

        if node_cp is None and len(model.grid):
            node_cp = model.grid.cp
            node_cd = model.grid.cd
        if node_cp is not None and len(node_cp):
            if (node_cp.min(), node_cp.max()) != (0, 0):
                icase = _add_integer_node_gui_result(icase, cases, geometry_form, subcase_id, 'NodeCp', node_cp)
            if node_cd is not None and (node_cd.min(), node_cd.max()) != (0, 0):
                icase = _add_integer_node_gui_result(icase, cases, geometry_form, subcase_id, 'NodeCd', node_cd)

        if nelements:
            eid_lookup = _presort_ids(element_id)
            if superelement_id is not None and len(superelement_id) == nelements:
                icase = _add_integer_centroid_gui_result(
                    icase, cases, geometry_form, subcase_id, 'SuperelementID', superelement_id)
            icase = _add_integer_centroid_gui_result(
                icase, cases, geometry_form, subcase_id, 'PropertyID', property_id, mask_value=0)

            uproperty_id = get_property_index(property_id)
            icase = _add_integer_centroid_gui_result(
                icase, cases, geometry_form, subcase_id, 'PropertyIndex', uproperty_id)

            if superelement_id is not None:
                self.mean_edge_length = 1.0
            else:
                mean_edge_length, icase, quality_form = _set_quality(
                    icase, cases, nastran_settings,
                    model, subcase_id, self.gui_elements,
                    element_id, nelements, self.gui_elements,
                    eid_lookup=eid_lookup)
                self.mean_edge_length = mean_edge_length

                icase = _add_element_checks(
                    icase, cases, geometry_form, subcase_id, model, element_id,
                    nastran_settings.is_element_quality,
                    eid_lookup=eid_lookup)
                icase = _add_bar_types(
                    icase, cases, geometry_form, subcase_id, model, element_id,
                    eid_lookup=eid_lookup)

                try:
                    # material_id[***ieid, :ilayer***] = material_id_rect
                    #
                    # ValueError: shape mismatch: value array of shape (636,28) could not be
                    # broadcast to indexing result of shape (636,24)
                    icase = gui_material_ids(
                        model, icase, cases, geometry_form,
                        element_id, property_id, self.card_index)
                except Exception as e:
                    log.error('failed creating material_ids results')
                    if self.stop_on_failure:
                        raise

        form = [
            ('Geometry', None, geometry_form),
        ]
        if len(quality_form):
            geometry_form.append(('Quality', None, quality_form))

        return form, cases, icase# , nids, eids, data_map_dict

    def _simple_gui(self, ugrid: vtkUnstructuredGrid) -> None:  # pragma: no cover
        from pyNastran.gui.vtk_rendering_core import (
            vtkActor, vtkDataSetMapper, vtkRenderer,
            vtkRenderWindow, vtkRenderWindowInteractor)
        grid_mapper = vtkDataSetMapper()
        grid_mapper.SetInputData(ugrid)

        geom_actor = vtkActor()
        geom_actor.SetMapper(grid_mapper)

        # Setup renderer
        renderer = vtkRenderer()
        renderer.AddActor(geom_actor)
        #if make_glyphs:
            #renderer.AddActor(arrow_actor)
        renderer.ResetCamera()
        renderer.SetBackground(0.7, 0.8, 1.0)

        # Setup render window
        renderWindow = vtkRenderWindow()
        renderWindow.AddRenderer(renderer)

        # Setup render window
        render_window = vtkRenderWindow()
        render_window.AddRenderer(renderer)

        # Setup render window interactor
        renderWindowInteractor = vtkRenderWindowInteractor()
        #style = vtkInteractorStyleImage()

        # Render and start interaction
        renderWindowInteractor.SetRenderWindow(render_window)
        renderWindowInteractor.Initialize()

        renderWindowInteractor.Start()
        #x = 1


def load_elements(etypes_filter: set[str],
                  ifile_filter: np.ndarray,
                  properties_filter: np.ndarray,
                  materials_filter: np.ndarray,
                  ugrid: vtkUnstructuredGrid,
                  model: BDF,
                  grid_id: np.ndarray,
                  include_mass_in_geometry: bool,
                  ) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                             list[Any], set[str],
                             dict[str, tuple[int, int]]]:
    """
    Fills the vtkUnstructuredGrid.

    Elements are added by the order in model.element_cards, not by element id.
    This makes it easier to fill the geometry/results, but harder to lookup
    a specific element id.
    """
    log = model.log
    property_ids: list[np.ndarray] = []
    element_ids: list[np.ndarray] = []
    etypes: list[np.ndarray] = []
    #nodes_ids: list[np.ndarray] = []
    #nnodes: list[np.ndarray] = []
    n_nodes_ = []
    cell_type_ = []
    cell_offset_ = []
    etypes_ = []

    cell_type_point = 1  # vtkVertex().GetCellType()
    cell_type_line = 3  # vtkLine().GetCellType()
    cell_type_tri3 = 5
    cell_type_tri6 = 22
    cell_type_quad4 = 9
    cell_type_quad8 = 23

    cell_offset0 = 0

    # elements that don't use SPOINTs or
    basic_elements = {
        'CONROD', 'CTUBE', 'CROD',
        'CBEAM', 'CBAR', 'CBUSH',
        'CBAR', 'CBEAM', 'CSHEAR',
        'CTRIA3', 'CQUAD4', 'CTRIAR', 'CQUADR',
    }
    midside_elements = {
        'CTRIA6', 'CQUAD8', # 'CQUAD'
        'CTRIAX6',
    }
    solid_elements = {'CTETRA', 'CPENTA', 'CHEXA', 'CPYRAM'}

    gui_elements = basic_elements | solid_elements | midside_elements
    cards_to_drop_silenced = {
        'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
        'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CVISC',
        'CONM2',
    }

    nelement0 = 0
    card_index = {}
    element_cards = [card for card in model.element_cards if card.n]
    etypes_filter_list = list(etypes_filter)
    etypes_filter_list.sort()
    if len(etypes_filter_list):
        log.debug('filters:\n'
                  f'  etypes_filter = {etypes_filter_list}'
                  f'  ifile_filter = {ifile_filter}\n'
                  f'  properties_filter = {properties_filter}\n'
                  f'  materials_filter = {materials_filter}\n')
    for element in element_cards:
        etype = element.type
        is_removed = len(etypes_filter) and etype not in etypes_filter
        if is_removed:
            log.warning(
            f'\netype={etype!r} etypes_filter={etypes_filter}\n'
            f'  len(etypes_filter)={len(etypes_filter)}\n'
            f'  etype not in etypes_filter={etype not in etypes_filter}')
            log.warning(f'skipping {etype}')
            continue

        is_removed, element = element.filter_by_ifile_filter(ifile_filter)
        if is_removed:
            log.warning(f'skipping {etype} due to ifile_filter')
            continue
        #is_removed, element = element.filter(
            #ifile_filter, properties_filter, materials_filter)
        is_removed, element = element.filter_by_property_filter(
             properties_filter)
        if is_removed:
            #log.warning(f'skipping {etype} due to ifile/prop/mat filter')
            log.warning(f'skipping {etype} due to property_filter')
            continue
        nelement = element.n
        #log.info(f'working on {etype} with nelement={nelement}')

        if etype in basic_elements:
            #log.debug('  basic')
            # basic elements
            # missing nodes are not allowed
            if etype in {'CONROD'}:
                cell_type = cell_type_line
                property_id = np.full(nelement, -1)
            elif etype in {'CROD', 'CTUBE', 'CBAR', 'CBEAM', 'CBUSH', 'CGAP'}:
                cell_type = cell_type_line
                property_id = element.property_id
            elif etype in {'CTRIA3', 'CTRIAR'}:
                cell_type = cell_type_tri3
                property_id = element.property_id
            elif etype in {'CQUAD4', 'CQUADR'}:
                #log.debug('cell_type_quad4')
                cell_type = cell_type_quad4
                property_id = element.property_id
            elif etype == 'CSHEAR':
                cell_type = cell_type_quad4
                property_id = element.property_id
            else:  # pragma: no cover
                raise NotImplementedError(element)

            element_id = element.element_id
            assert len(element_id) == len(property_id), etype
            nodesi = element.nodes

            if 0:  # pragma: no cover
                pids_to_filter = []
                i = filter_property_ids(etype, property_id, pids_to_filter, log)
                #nelement = len(i)
                element_id = element_id[i]
                nelement = len(element_id)
                property_id = property_id[i]
                nodesi = nodesi[i, :]

            dnode = nodesi.shape[1]
            cell_offset0, n_nodesi, cell_typei, cell_offseti = create_offset_arrays(
                grid_id, nodesi,
                nelement, cell_type, cell_offset0, dnode)

            n_nodes_.append(n_nodesi.ravel())
            cell_type_.append(cell_typei)
            cell_offset_.append(cell_offseti)
            element_ids.append(element_id)
            property_ids.append(property_id)
            #nnodes_nodes = [nnodes, node_id]
            del cell_type
            del cell_offseti
            cell_offset0 += nelement * (dnode + 1)
            #log.debug(f'end of {etype} adding')
        elif etype in midside_elements:
            #log.debug('  midside')
            midside_nodes = element.midside_nodes
            min_midside_nid = midside_nodes.min(axis=1)
            assert len(min_midside_nid) == nelement

            #print('min_midside_nid =', min_midside_nid)
            is_partial = (min_midside_nid == 0)
            is_full = ~is_partial

            element_id = element.element_id
            if etype == 'CTRIAX6':
                property_id = np.full(element_id.shape, 0, dtype='int32')
            else:
                property_id = element.property_id
            nfull = is_full.sum()
            npartial = is_partial.sum()

            if nfull and npartial:
                log.warning(f'{etype} nelement={nelement} npartial={npartial} downcasting '
                            'elements with missing midside nodes to first order')

            #log.debug(f'{etype} nelement={nelement} nfull={nfull} npartial={npartial}')
            if nfull:
                if etype == 'CTRIA6':
                    cell_type = cell_type_tri6
                    nodes = element.nodes
                elif etype == 'CTRIAX6':
                    cell_type = cell_type_tri6
                    nodes = element.nodes[:, [0, 2, 4, 1, 3, 5]]
                elif etype == 'CQUAD8':
                    cell_type = cell_type_quad8
                    nodes = element.nodes
                else:  # pragma: no cover
                    raise NotImplementedError(f'full {etype}')
                cell_offset0 = _save_element(
                    is_full, grid_id, cell_type, cell_offset0,
                    element_id, property_id, nodes,
                    element_ids,
                    property_ids,
                    n_nodes_,
                    cell_type_,
                    cell_offset_)

            if npartial:
                #log.debug('  partial')
                if etype == 'CTRIA6':
                    cell_type = cell_type_tri3
                    nodes = element.nodes[:, :3]
                elif etype == 'CTRIAX6':
                    cell_type = cell_type_tri3
                    nodes = element.nodes[:, [0, 2, 4]]
                elif etype == 'CQUAD8':
                    # first order; a 4-noded VTK_QUADRATIC_QUAD crashes VTK
                    cell_type = cell_type_quad4
                    nodes = element.nodes[:, :4]
                else:  # pragma: no cover
                    raise NotImplementedError(f'partial {etype}')
                # only the partial elements; the full ones were saved above
                cell_offset0 = _save_element(
                    is_partial, grid_id, cell_type, cell_offset0,
                    element_id, property_id, nodes,
                    element_ids, property_ids,
                    n_nodes_, cell_type_, cell_offset_)
            nodesi = element.base_nodes

        elif etype in solid_elements:
            #log.debug('  solid')
            cell_offset0, n_nodesi, cell_typei, cell_offseti = _create_solid_vtk_arrays(
                element, grid_id, cell_offset0)

            n_nodes_.append(n_nodesi.ravel())
            element_ids.append(element.element_id)
            property_ids.append(element.property_id)
            cell_type_.append(cell_typei)
            cell_offset_.append(cell_offseti)
            del n_nodesi, cell_typei, cell_offseti

        elif include_mass_in_geometry and etype == 'CONM2' and 0:
            log.debug('  CONM2 include_mass_in_geometry')
            cell_type = cell_type_point
            property_ids.append(np.full(nelement, -1))

            nodesi = element.node_id.reshape(nelement, 1)
            nodes_indexi = np.searchsorted(grid_id, nodesi)
            dnode = 1
            nnodesi = np.ones((nelement, 1), dtype='int32') * dnode
            cell_typei = np.ones(nelement, dtype='int32') * cell_type

            # (nnodes+1) = 4+1 = 5
            # [0, 5, 10, 15, 20, ... (nelements-1)*5]
            #
            # for 2 CQUAD4s elements (4 nodes; 5 columns including the node count of 4)
            # [0, 5]
            # should be length nelement
            cell_offseti = cell_offset0 + np.arange(0, nelement * (dnode + 1), dnode + 1)
            assert len(cell_offseti) == nelement

            #nnodes
            #print('nnodesi =', nnodesi)
            #print('nodes_indexi =', nodes_indexi)
            n_nodesi = np.hstack([nnodesi, nodes_indexi])
            n_nodes_.append(n_nodesi.ravel())

            cell_type_.append(cell_typei)
            cell_offset_.append(cell_offseti)
            element_ids.append(element.element_id)
            #nnodes_nodes = [nnodes, node_id]
            del cell_type
            del cell_offseti, nnodesi, nodesi
            cell_offset0 += nelement * (dnode + 1)
        else:
            if element.type in cards_to_drop_silenced:
                #log.warning(f'  drop silenced {element}')
                continue
            # more complicated element
            log.warning(f'  dropping {element}')
            continue
            #raise NotImplementedError(element.type)
        card_index[etype] = (nelement0, nelement0 + nelement)
        nelement0 += nelement
        etypes_.append(np.full(nelement, etype))
        del nelement # , dnode

        if 0:  # pragma: no cover
            #  testing to make sure things work...useful when they don't :/
            # [number of nodes, nodes]
            n_nodes = np.hstack(n_nodes_)
            element_id = np.hstack(element_ids)
            property_id = np.hstack(property_ids)
            cell_type = np.hstack(cell_type_)  # 10, 12
            cell_offset = np.hstack(cell_offset_) # 0, 5
            etypes = np.hstack(etypes_)

            assert len(element_id) == len(etypes)
            assert len(element_id) == len(property_id)
            assert len(element_id) == len(cell_type)
            assert len(element_id) == len(cell_offset)
            #log.debug('***passed checks')
    # [number of nodes, nodes]
    assert len(element_ids) == len(property_ids)

    if len(element_ids) == 0:
        element_id = np.array([], dtype='int32')
        property_id = np.array([], dtype='int32')
    else:
        n_nodes = np.hstack(n_nodes_)
        element_id = np.hstack(element_ids)
        property_id = np.hstack(property_ids)
        cell_type = np.hstack(cell_type_)  # 10, 12
        cell_offset = np.hstack(cell_offset_) # 0, 5
        etypes = np.hstack(etypes_)
        #property_id = np.hstack(property_ids)

        assert len(element_id) == len(etypes)
        assert len(element_id) == len(property_id)
        assert len(element_id) == len(cell_type)
        assert len(element_id) == len(cell_offset)

        nelement_total = len(element_id)
        #nelement_total = 5 # len(element_id)
        build_vtk_geometry(
            nelement_total, ugrid,
            n_nodes, cell_type, cell_offset)
    return etypes, element_id, property_id, element_cards, gui_elements, card_index


def _collect_superelement_nodes(model: BDF) -> tuple[
        np.ndarray, np.ndarray, np.ndarray, np.ndarray,
        list[tuple[int, BDF, Optional[np.ndarray], Optional[np.ndarray]]]]:
    """
    Collects residual + superelement GRIDs into one sorted, non-overlapping node space
    so all superelements can be rendered in the same VTK actor.
    """
    xyz_parts: list[np.ndarray] = []
    nid_parts: list[np.ndarray] = []
    cp_parts: list[np.ndarray] = []
    cd_parts: list[np.ndarray] = []

    res_nids = model.grid.node_id
    if len(res_nids):
        xyz_parts.append(model.grid.xyz_cid0())
        nid_parts.append(res_nids)
        cp_parts.append(model.grid.cp)
        cd_parts.append(model.grid.cd)
    used_nids = set(res_nids.tolist())
    max_nid = int(res_nids.max()) if len(res_nids) else 0

    se_entries: list[tuple[int, BDF, Optional[np.ndarray], Optional[np.ndarray]]] = [
        (0, model, None, None),
    ]
    for super_key, se in sorted(model.superelement_models.items()):
        seid = super_key if isinstance(super_key, int) else super_key[1]
        se._parent_model = model
        if not se.grid._is_sorted and se.grid.n:
            se.grid.sort()
        se_nids = se.grid.node_id
        if len(se_nids):
            se_xyz = se.grid.xyz_cid0()
            if any(nid in used_nids for nid in se_nids.tolist()):
                display_nids = se_nids + max_nid
            else:
                display_nids = se_nids
            used_nids.update(display_nids.tolist())
            max_nid = max(max_nid, int(display_nids.max()))
            xyz_parts.append(se_xyz)
            nid_parts.append(display_nids)
            cp_parts.append(se.grid.cp)
            cd_parts.append(se.grid.cd)
            se_entries.append((seid, se, se_nids, display_nids))
        else:
            se_entries.append((seid, se, None, None))

    if not nid_parts:
        empty_i = np.array([], dtype=model.idtype)
        empty_xyz = np.zeros((0, 3), dtype=model.fdtype)
        return empty_i, empty_xyz, empty_i, empty_i, se_entries

    node_id = np.hstack(nid_parts)
    xyz_cid0 = np.vstack(xyz_parts)
    node_cp = np.hstack(cp_parts)
    node_cd = np.hstack(cd_parts)
    isort = np.argsort(node_id)
    return node_id[isort], xyz_cid0[isort, :], node_cp[isort], node_cd[isort], se_entries


def _remap_nodes_array(nodes: np.ndarray,
                       local_nids: Optional[np.ndarray],
                       local_display_nids: Optional[np.ndarray]) -> np.ndarray:
    """Maps local superelement node IDs to their display IDs while leaving parent-only IDs intact."""
    if local_nids is None or local_display_nids is None or len(local_nids) == 0:
        return nodes
    if np.array_equal(local_nids, local_display_nids):
        return nodes
    out = nodes.copy()
    valid = out > 0
    vals = out[valid]
    idx = np.searchsorted(local_nids, vals)
    in_local = (idx < len(local_nids)) & (local_nids[np.minimum(idx, len(local_nids) - 1)] == vals)
    vals[in_local] = local_display_nids[idx[in_local]]
    out[valid] = vals
    return out


def _load_elements_with_superelements(
    etypes_filter: set[str],
    ifile_filter: set[int],
    properties_filter: set[int],
    materials_filter: set[int],
    ugrid: vtkUnstructuredGrid,
    model: BDF,
    grid_id: np.ndarray,
    include_mass_in_geometry: bool,
    se_entries: list[tuple[int, BDF, Optional[np.ndarray], Optional[np.ndarray]]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[Any], set[str],
           dict[str, tuple[int, int]], np.ndarray]:
    """Loads elements from residual + all superelement sub-models into one VTK actor."""
    log = model.log
    property_ids: list[np.ndarray] = []
    element_ids: list[np.ndarray] = []
    superelement_ids_: list[np.ndarray] = []
    n_nodes_ = []
    cell_type_ = []
    cell_offset_ = []
    etypes_ = []
    all_element_cards: list[Any] = []

    cell_type_line = 3
    cell_type_tri3 = 5
    cell_type_tri6 = 22
    cell_type_quad4 = 9
    cell_type_quad8 = 23

    cell_offset0 = 0
    basic_elements = {
        'CONROD', 'CTUBE', 'CROD',
        'CBEAM', 'CBAR', 'CBUSH',
        'CSHEAR',
        'CTRIA3', 'CQUAD4', 'CTRIAR', 'CQUADR',
    }
    midside_elements = {'CTRIA6', 'CQUAD8', 'CTRIAX6'}
    solid_elements = {'CTETRA', 'CPENTA', 'CHEXA', 'CPYRAM'}
    gui_elements = basic_elements | solid_elements | midside_elements
    cards_to_drop_silenced = {
        'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
        'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CVISC',
        'CONM2',
    }

    nelement0 = 0
    card_index: dict[str, tuple[int, int]] = {}
    used_eids: set[int] = set()
    max_eid = 0

    for seid, sub_model, local_nids, local_display_nids in se_entries:
        sub_cards = [card for card in sub_model.element_cards if card.n]
        for element in sub_cards:
            etype = element.type
            if len(etypes_filter) and etype not in etypes_filter:
                continue
            is_removed, element = element.filter_by_ifile_filter(ifile_filter)
            if is_removed:
                continue
            is_removed, element = element.filter_by_property_filter(properties_filter)
            if is_removed:
                continue
            nelement = element.n
            eids = element.element_id
            if any(eid in used_eids for eid in eids.tolist()):
                eids = eids + max_eid
            used_eids.update(eids.tolist())
            max_eid = max(max_eid, int(eids.max()))

            if etype in basic_elements:
                if etype == 'CONROD':
                    cell_type = cell_type_line
                    pid = np.full(nelement, -1)
                elif etype in {'CROD', 'CTUBE', 'CBAR', 'CBEAM', 'CBUSH', 'CGAP'}:
                    cell_type = cell_type_line
                    pid = element.property_id
                elif etype in {'CTRIA3', 'CTRIAR'}:
                    cell_type = cell_type_tri3
                    pid = element.property_id
                elif etype in {'CQUAD4', 'CQUADR', 'CSHEAR'}:
                    cell_type = cell_type_quad4
                    pid = element.property_id
                else:  # pragma: no cover
                    raise NotImplementedError(element)

                nodesi = _remap_nodes_array(element.nodes, local_nids, local_display_nids)
                dnode = nodesi.shape[1]
                cell_offset0, n_nodesi, cell_typei, cell_offseti = create_offset_arrays(
                    grid_id, nodesi, nelement, cell_type, cell_offset0, dnode)
                n_nodes_.append(n_nodesi.ravel())
                cell_type_.append(cell_typei)
                cell_offset_.append(cell_offseti)
                element_ids.append(eids)
                property_ids.append(pid)
                cell_offset0 += nelement * (dnode + 1)
            elif etype in midside_elements:
                midside_nodes = element.midside_nodes
                is_partial = (midside_nodes.min(axis=1) == 0)
                is_full = ~is_partial
                pid = np.full(eids.shape, 0, dtype='int32') if etype == 'CTRIAX6' else element.property_id
                if etype in {'CTRIA6', 'CTRIAX6'}:
                    ct_full, ct_part = cell_type_tri6, cell_type_tri3
                else:
                    ct_full, ct_part = cell_type_quad8, cell_type_quad4
                if is_full.sum():
                    nodesi = _remap_nodes_array(element.nodes, local_nids, local_display_nids)
                    cell_offset0 = _save_element(
                        is_full, grid_id, ct_full, cell_offset0, eids, pid, nodesi,
                        element_ids, property_ids, n_nodes_, cell_type_, cell_offset_)
                if is_partial.sum():
                    nodesi = _remap_nodes_array(element.base_nodes, local_nids, local_display_nids)
                    cell_offset0 = _save_element(
                        is_partial, grid_id, ct_part, cell_offset0, eids, pid, nodesi,
                        element_ids, property_ids, n_nodes_, cell_type_, cell_offset_)
            elif etype in solid_elements:
                orig_nodes = element.nodes
                remapped = _remap_nodes_array(orig_nodes, local_nids, local_display_nids)
                if remapped is not orig_nodes:
                    element.nodes = remapped
                try:
                    cell_offset0, n_nodesi, cell_typei, cell_offseti = _create_solid_vtk_arrays(
                        element, grid_id, cell_offset0)
                finally:
                    if remapped is not orig_nodes:
                        element.nodes = orig_nodes
                n_nodes_.append(n_nodesi.ravel())
                element_ids.append(eids)
                property_ids.append(element.property_id)
                cell_type_.append(cell_typei)
                cell_offset_.append(cell_offseti)
            else:
                if etype not in cards_to_drop_silenced:
                    log.warning(f'  dropping {element}')
                continue

            all_element_cards.append(element)
            if etype not in card_index:
                card_index[etype] = (nelement0, nelement0 + nelement)
            nelement0 += nelement
            etypes_.append(np.full(nelement, etype))
            superelement_ids_.append(np.full(nelement, seid, dtype='int32'))

    if len(element_ids) == 0:
        empty_i = np.array([], dtype='int32')
        return np.array([], dtype='|U8'), empty_i, empty_i, all_element_cards, gui_elements, card_index, empty_i

    n_nodes = np.hstack(n_nodes_)
    element_id = np.hstack(element_ids)
    property_id = np.hstack(property_ids)
    cell_type = np.hstack(cell_type_)
    cell_offset = np.hstack(cell_offset_)
    etypes = np.hstack(etypes_)
    superelement_id = np.hstack(superelement_ids_)
    build_vtk_geometry(len(element_id), ugrid, n_nodes, cell_type, cell_offset)
    return etypes, element_id, property_id, all_element_cards, gui_elements, card_index, superelement_id

def _save_element(i: np.ndarray,
                  grid_id: np.ndarray,
                  cell_type: int,
                  cell_offset0: int,
                  element_id: np.ndarray,
                  property_id: list[np.ndarray],
                  nodes: list[np.ndarray],
                  element_ids: list[np.ndarray],
                  property_ids: list[np.ndarray],
                  n_nodes_: list[np.ndarray],
                  cell_type_: list[np.ndarray],
                  cell_offset_: list[np.ndarray]) -> int:
    nodesi = nodes[i, :]
    nelement, dnode = nodesi.shape
    element_idi = element_id[i]
    property_idi = property_id[i]

    cell_offset0, n_nodesi, cell_typei, cell_offseti = create_offset_arrays(
        grid_id, nodesi,
        nelement, cell_type, cell_offset0, dnode)

    element_ids.append(element_idi)
    property_ids.append(property_idi)
    n_nodes_.append(n_nodesi.ravel())
    cell_type_.append(cell_typei)
    cell_offset_.append(cell_offseti)
    return cell_offset0

def gui_material_ids(model: BDF,
                     icase: int,
                     cases: Cases,
                     form: Form,
                     element_ids: np.ndarray,
                     property_ids: np.ndarray,
                     card_index: dict[str, tuple[int, int]]) -> int:
    """
    Parameters
    ----------
    model : BDF
        the vectorized model
    icase : int
        the starting index for results
    cases : dict[int, Any]
        the cases
    element_ids : (nelement,) int ndarray
        the element ids
    property_ids : (nelement,) int ndarray
        the property ids
    card_index : dict[card_type, tuple[i0, i1]]
        card_type: str
            the type of card
        value: (i0, i1): (int, int):
            the element/property index into the relevant type

    card_index = {
        'CQUAD4': (i0, i1)
    }
    """
    cards = (
        ('Rod', False, [model.conrod], []),
        ('Rod', True, [model.crod], [model.prod]),
        ('Rod', True, [model.cbar], model.bar_property_cards),
        ('Rod', True, [model.cbeam], model.beam_property_cards),
        ('Shell', True, model.shell_element_cards, model.shell_property_cards),
        ('Solid', True, model.solid_element_cards, model.solid_property_cards),
    )
    #beams = [model.cbeam if model.cbeam.n > 0]
    #solids = [card for card in model.solid_element_cards if card.n > 0]
    #shells = [card for card in model.shell_element_cards if card.n > 0]
    idtype = element_ids.dtype
    fdtype = model.fdtype
    log = model.log

    materials_dict = {}
    neid = len(element_ids)
    for (base_flag, is_pid, element_cards, property_cards) in cards:
        element_cards2 = [card for card in element_cards if card.n > 0]
        property_cards2 = [card for card in property_cards if card.n > 0]
        if not element_cards2 or not property_cards2:
            continue
        prop_lookups = [
            (card_, _presort_ids(card_.property_id),
             card_.total_thickness() if card_.type == 'PSHELL' else None)
            for card_ in property_cards2
        ]

        for card in element_cards2:
            flag = base_flag
            etype = card.type
            if etype not in card_index:
                continue

            i0, i1 = card_index[etype]
            #eids = element_ids[i0:i1]
            pids = property_ids[i0:i1]
            if not is_pid:
                continue

            if flag in materials_dict:
                material_dicti = materials_dict[flag]
            else:
                if flag == 'Rod':
                    material_id = np.full(neid, 0, dtype=idtype)
                elif flag == 'Shell':
                    #material_id = np.array([], dtype=idtype)
                    pass
                    #pshell_material_id = np.full((neid, 4), 0, dtype=idtype)
                    #pcomp_material_id = np.full((neid, 4), 0, dtype=idtype)
                elif flag == 'Solid':
                    material_id = np.full(neid, 0, dtype=idtype)
                else:  # pragma: no cover
                    raise RuntimeError(flag)

                if flag != 'Shell':
                    material_dicti = {
                        'mid': material_id,
                    }
            for card_, prop_lookup, pshell_thickness in prop_lookups:
                jprop, is_match = _lookup_ids(card_.property_id, pids, prop_lookup)
                if len(jprop) == 0:
                    continue
                # is_match counts from the card's first GUI row (i0)
                index = i0 + np.flatnonzero(is_match)
                ptype = card_.type
                if flag in {'Rod'}:
                    material_id[index] = card_.material_id[jprop]
                elif flag == 'Solid' and ptype in {'PSOLID', 'PLSOLID'}:
                    material_id[index] = card_.material_id[jprop]

                elif ptype in {'PCOMP', 'PCOMPG', 'PCOMPS'}:
                    ujprop, inv = np.unique(jprop, return_inverse=True)
                    u_nlayer = card_.nlayer[ujprop]
                    nlayer = card_.nlayer.max()
                    #print('nlayer =', nlayer)
                    if ptype in {'PCOMP', 'PCOMPG'}:
                        flag = 'Shell - Composite'
                    elif ptype == 'PCOMPS':
                        flag = 'Solid - Composite'
                    else:
                        raise RuntimeError(ptype)

                    if flag in materials_dict:
                        material_dicti = materials_dict[flag]
                    else:
                        # hack...
                        material_id = np.full((neid, nlayer), -1, dtype=idtype, order='F')
                        thickness = np.full((neid, nlayer), np.nan, dtype=fdtype, order='F')
                        theta = np.full((neid, nlayer), np.nan, dtype=fdtype, order='F')
                        material_dicti = {
                            'mid': material_id,
                            't': thickness,
                            'theta': theta,
                        }
                    material_id = material_dicti['mid']
                    thickness = material_dicti['t']
                    theta = material_dicti['theta']

                    # Slice only the unique properties per layer count, then gather
                    # into element rows (avoids slicing/copying per element).
                    for ilayer in np.unique(u_nlayer):
                        u_mask = (u_nlayer == ilayer)
                        uk = ujprop[u_mask]
                        nuk = len(uk)
                        card_u = card_.slice_card_by_index(uk)
                        u_mid = card_u.material_id.reshape(nuk, ilayer)
                        u_t = card_u.thickness.reshape(nuk, ilayer)
                        u_theta = card_u.theta.reshape(nuk, ilayer)
                        elem_mask = u_mask[inv]
                        u_to_k = np.empty(len(ujprop), dtype='intp')
                        u_to_k[u_mask] = np.arange(nuk)
                        k_elem = u_to_k[inv[elem_mask]]
                        ieid = index[elem_mask]
                        material_id[ieid, :ilayer] = u_mid[k_elem]
                        thickness[ieid, :ilayer] = u_t[k_elem]
                        theta[ieid, :ilayer] = u_theta[k_elem]
                    del material_id, card_u, ieid, u_mid, u_t, u_theta
                elif ptype == 'PSHELL':
                    flag = 'Shell - PSHELL'
                    if flag in materials_dict:
                        material_dicti = materials_dict[flag]
                    else:
                        # hack...
                        material_id = np.full((neid, 4), -1, dtype=idtype, order='F')
                        thickness = np.full(neid, np.nan, dtype=fdtype)
                        material_dicti = {
                            'mid': material_id,
                            't': thickness,
                            '12/t^3': np.full(neid, np.nan, dtype=fdtype),
                            'ts/t': np.full(neid, np.nan, dtype=fdtype),
                        }
                    material_id = material_dicti['mid']
                    thickness = material_dicti['t']
                    material_id[index] = card_.material_id[jprop]
                    thickness[index] = pshell_thickness[jprop]
                    material_dicti['12/t^3'][index] = card_.twelveIt3[jprop]
                    material_dicti['ts/t'][index] = card_.tst[jprop]
                    del material_id, thickness, index

                else:  # pragma: no cover
                    raise RuntimeError(flag)
                materials_dict[flag] = material_dicti
                #if base_flag == 'Shell':
                    #del material_id
            del material_dicti

    #materials_dict2 = {}
    #for flag, material_dict in materials_dict.items():
        #mid_col_max = material_id.max(axis=0)
        #imat = (mid_col_max > 0)
        #material_id2 = material_id[:, imat]
        #materials_dict2[flag] = material_id2
    #del materials_dict

    subcase_id = 0
    pshell_result_name_map = {
        0: 'MID1 - Membrane',
        1: 'MID2 - Bending',
        2: 'MID3 - Shear',
        3: 'MID4 - Membrane/Bending',
    }

    for flag, material_dicti in materials_dict.items():
        material_id = material_dicti['mid']

        if 'Shell' in flag:
            mid_col_max = material_id.max(axis=0)
            imat = (mid_col_max > 0)
            #material_id2 = material_id[:, imat]
            #materials_dict2[flag] = material_id2

        #print(flag, material_id)
        materials_form = []
        if material_id.ndim == 1:
            material_id = material_id.reshape((neid, 1))

        nlayer = material_id.shape[1]
        for ilayer in range(nlayer):
            if flag in {'Rod', 'Solid'}:
                result_name = 'Material'
            elif 'Composite' in flag:
                result_name = f'Material Layer {ilayer+1}'

            elif 'PSHELL' in flag:
                if ilayer == 1:
                    # MID2 (bending) / MID3 (shear) ratios: next to Total Thickness
                    for result_namei, key in (('Total Thickness', 't'),
                                              ('12/t^3', '12/t^3'), ('ts/t', 'ts/t')):
                        icase = _add_finite_centroidal_gui_result(
                            icase, cases, materials_form, subcase_id,
                            result_namei, material_dicti[key])

                result_name = pshell_result_name_map[ilayer]
            else:  #  pragma: no cover
                raise RuntimeError(flag)

            material_idi = material_id[:, ilayer]
            material_idi[material_idi == 0] = -1
            if material_idi.max() == -1:
                continue
            icase = _add_integer_centroid_gui_result(
                icase, cases, materials_form, subcase_id,
                result_name, material_idi, mask_value=-1)
            icase = _add_youngs_modulus(icase, cases, materials_form, subcase_id,
                                        model, material_idi, nlayer, result_name)

        if 'Composite' in flag:
            for ilayer in range(nlayer):
                result_namei = f'Thickness Layer {ilayer+1}'
                resulti = material_dicti['t'][:, ilayer]
                icase = _add_finite_centroidal_gui_result(
                    icase, cases, materials_form, subcase_id,
                    result_namei, resulti)
            for ilayer in range(nlayer):
                result_namei = f'Theta {ilayer+1}'
                resulti = material_dicti['theta'][:, ilayer]
                icase = _add_finite_centroidal_gui_result(
                    icase, cases, materials_form, subcase_id,
                    result_namei, resulti)

        if len(materials_form):
            form.append((flag, None, materials_form))
    return icase

def _mean_min_edge_length(min_edge_length: np.ndarray) -> float:
    """
    gets the mean edge length for all the elements to size the
    picker/scale factor
    """
    ifinite = np.isfinite(min_edge_length)
    mean_edge_length_finite = min_edge_length[ifinite]
    mean_edge_length = 1.
    if len(mean_edge_length_finite):
        mean_edge_length = mean_edge_length_finite.mean()
    return mean_edge_length

def _set_quality(icase: int, cases: dict[int, Any],
                 nastran_settings: NastranSettings,
                 model: BDF, subcase_id: int,
                 gui_elements: set[str],
                 element_id: np.ndarray,
                 nelements: int,
                 cards_to_read,
                 eid_lookup: Optional[tuple[np.ndarray, Optional[np.ndarray]]]=None,
                 ) -> tuple[float, int, Form]:
    log = model.log
    #cards_to_read = {
        #'CBAR', 'CBEAM', 'CBUSH',
        #'CQUAD4', 'CTRIA3', 'CSHEAR',
        #'CTETRA', 'CPENTA', 'CPYRAM', 'CHEXA'}
    quality_form: Form = []
    try:
        (element_id_quality, taper_ratio, area_ratio, max_skew, aspect_ratio,
         min_theta, max_theta, dideal_theta, min_edge_length, max_warp,
         nastran_skew, nastran_taper, nastran_warp,
         #icard_type,
        ) = model.quality(cards_to_read=cards_to_read)
    except IndexError:
        mean_edge_length = 1.0
        return mean_edge_length, icase, quality_form

    # quality() skips line elements; their only edge is the element (like the classic GUI)
    line_cards = _line_element_cards(model)
    if line_cards:
        if eid_lookup is None:
            eid_lookup = _presort_ids(element_id)
        for card in line_cards:
            irow, ifound = _lookup_ids(element_id, card.element_id, eid_lookup)
            min_edge_length[irow] = card.length()[ifound]

    mean_edge_length = _mean_min_edge_length(min_edge_length)
    if not nastran_settings.is_element_quality:
        return mean_edge_length, icase, quality_form


    if not np.array_equal(element_id, element_id_quality):
        missing_ids = np.setdiff1d(element_id_quality, element_id)
        extra_ids = np.setdiff1d(element_id, element_id_quality)
        raise RuntimeError(f'quality map error; missing_eids={missing_ids}; extra_eids={extra_ids}')

    # not included in the vtk mesh
    NO_ELEMENT = {'CONM1', 'CONM2'}
    #is_valid_element = np.ones(nelements, dtype='bool')

    if 0:
        is_valid_list = []
        for elem in model.element_cards:
            if elem.n == 0:
                continue
            if elem.type in NO_ELEMENT:
                log.info(f'n {elem.type} {elem.n}')
                is_validi = np.zeros(elem.n, dtype='bool')
            else:
                log.info('fy {elem.type} {elem.n}')
                is_validi = np.ones(elem.n, dtype='bool')
            is_valid_list.append(is_validi)
        is_valid_element = np.hstack(is_valid_list)
        nvalid_elements = is_valid_element.sum()
        assert nvalid_elements == nelements, (nvalid_elements, nelements)


    #is_active_element = ~np.isnan(icard_type)
    #nactive_element = is_active_element.sum()
    #assert nactive_element == nelements, (nactive_element, nelements)

    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'AspectRatio', aspect_ratio)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'TaperRatio', taper_ratio)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'AreaRatio', area_ratio)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'Max Skew', max_skew)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'Min Theta', min_theta)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'Max Theta', max_theta)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'dIdeal Theta', dideal_theta)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'Min Edge Length', min_edge_length)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'Max Warp', max_warp)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'NX Skew', nastran_skew)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'NX Taper', nastran_taper)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'NX Warp', nastran_warp)

    element_id_jacobian, jacobian_ratio = model.jacobian_ratio(cards_to_read=cards_to_read)
    assert np.array_equal(element_id_jacobian, element_id_quality)
    icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'Jacobian Ratio', jacobian_ratio)
    #icase = _add_finite_centroidal_gui_result(icase, cases, quality_form, subcase_id, 'icard_type', icard_type[is_valid_element])

    return mean_edge_length, icase, quality_form


def _load_stress_strain(element_cards: list,
                        bdf_model: BDF,
                        op2_model: OP2,
                        name: str,
                        key: NastranKey,
                        subcase: Subcase,
                        subcase_form: Form,
                        cases: Cases, icase: int,
                        all_element_ids: np.ndarray,
                        is_stress: bool=True) -> int:
    """
    loads:
    """
    if not hasattr(bdf_model, 'celas1'):
        return icase

    is_strain = not is_stress
    # collect all the stresses
    #result_form = _get_res_form(subcase_form, 'Stress', ntimes)
    result_form = []
    if is_stress:
        stress_form = ('Stress', None, result_form)
        results = op2_model.op2_results.stress
        name_results = {
            # name, result_dicts
            'CELAS1' : (results.celas1_stress, ),
            'CELAS2' : (results.celas2_stress, ),
            'CELAS3' : (results.celas3_stress, ),
            'CELAS4' : (results.celas4_stress, ),

            #('CDAMP1', results.cdamp1_stress),
            #('CDAMP2', results.cdamp2_stress),
            #('CDAMP3', results.cdamp3_stress),
            #('CDAMP4', results.cdamp4_stress),

            'CROD' : (results.crod_stress, ),
            'CTUBE': (results.ctube_stress, ),
            'CONROD': (results.conrod_stress, ),

            'CBAR': (results.cbar_stress, ),
            'CBEAM': (results.cbeam_stress, ),

            'CTRIA3': (results.ctria3_stress, results.ctria3_composite_stress),
            'CTRIA6': (results.ctria6_stress, results.ctria6_composite_stress),
            'CTRIAR': (results.ctriar_stress, results.ctriar_composite_stress),

            'CQUAD4': (results.cquad4_stress, results.cquad4_composite_stress),
            'CQUAD8': (results.cquad8_stress, results.cquad8_composite_stress),
            'CQUADR': (results.cquadr_stress, results.cquadr_composite_stress),

            'CTETRA': (results.ctetra_stress, ),
            'CPENTA': (results.cpenta_stress, ),
            'CPYRAM': (results.cpyram_stress, ),
            'CHEXA': (results.chexa_stress, ),

            #('cplstn3', self.cplstn3_stress),
            #('cplstn4', self.cplstn4_stress),
            #('cplstn6', self.cplstn6_stress),
            #('cplstn8', self.cplstn8_stress),
            #('cplsts3', self.cplsts3_stress),
            #('cplsts4', self.cplsts4_stress),
            #('cplsts6', self.cplsts6_stress),
            #('cplsts8', self.cplsts8_stress),
        }
    else:
        results = op2_model.op2_results.strain
        stress_form = ('Strain', None, result_form)
        name_results = {
            # name, result_dicts
            'CELAS1' : (results.celas1_strain, ),
            'CELAS2' : (results.celas2_strain, ),
            'CELAS3' : (results.celas3_strain, ),
            'CELAS4' : (results.celas4_strain, ),

            #('CDAMP1', results.cdamp1_strain),
            #('CDAMP2', results.cdamp2_strain),
            #('CDAMP3', results.cdamp3_strain),
            #('CDAMP4', results.cdamp4_strain),

            'CROD' : (results.crod_strain, ),
            'CTUBE': (results.ctube_strain, ),
            'CONROD': (results.conrod_strain, ),

            'CBAR': (results.cbar_strain, ),
            'CBEAM': (results.cbeam_strain, ),

            'CTRIA3': (results.ctria3_strain, results.ctria3_composite_strain),
            'CTRIA6': (results.ctria6_strain, results.ctria6_composite_strain),
            'CTRIAR': (results.ctriar_strain, results.ctriar_composite_strain),

            'CQUAD4': (results.cquad4_strain, results.cquad4_composite_strain),
            'CQUAD8': (results.cquad8_strain, results.cquad8_composite_strain),
            'CQUADR': (results.cquadr_strain, results.cquadr_composite_strain),

            'CTETRA': (results.ctetra_strain, ),
            'CPENTA': (results.cpenta_strain, ),
            'CPYRAM': (results.cpyram_strain, ),
            'CHEXA': (results.chexa_strain, ),

            #('cplstn3', self.cplstn3_strain),
            #('cplstn4', self.cplstn4_strain),
            #('cplstn6', self.cplstn6_strain),
            #('cplstn8', self.cplstn8_strain),
            #('cplsts3', self.cplsts3_strain),
            #('cplsts4', self.cplsts4_strain),
            #('cplsts6', self.cplsts6_strain),
            #('cplsts8', self.cplsts8_strain),
        }

    name_results_dict = {}
    for name, results_dicts in name_results.items():
        results_dicts2 = []
        for result_dict in results_dicts:
            if key in result_dict:
                results_dicts2.append(result_dict[key])
        if len(results_dicts2):
            name_results_dict[name] = results_dicts2

    #assert np.array_equal(all_element_ids, np.unique(all_element_ids))
    nelement0 = 0
    nelements = len(all_element_ids)
    oxx = np.full(nelements, np.nan, dtype='float64')
    oyy = np.full(nelements, np.nan, dtype='float64')
    ozz = np.full(nelements, np.nan, dtype='float64')
    txy = np.full(nelements, np.nan, dtype='float64')
    txz = np.full(nelements, np.nan, dtype='float64')
    tyz = np.full(nelements, np.nan, dtype='float64')
    omax = np.full(nelements, np.nan, dtype='float64')
    omin = np.full(nelements, np.nan, dtype='float64')
    von_mises = np.full(nelements, np.nan, dtype='float64')

    is_von_mises = True
    model_etype_map = {
        'CELAS1': bdf_model.celas1,
        'CELAS2': bdf_model.celas2,
        'CELAS3': bdf_model.celas3,
        'CELAS4': bdf_model.celas4,

        'CDAMP1': bdf_model.cdamp1,
        'CDAMP2': bdf_model.cdamp2,
        'CDAMP3': bdf_model.cdamp3,
        'CDAMP4': bdf_model.cdamp4,

        'CROD': bdf_model.crod,
        'CTUBE': bdf_model.ctube,
        'CONROD': bdf_model.conrod,

        'CBAR': bdf_model.cbar,
        'CBEAM': bdf_model.cbeam,

        'CTETRA': bdf_model.ctetra,
        'CPENTA': bdf_model.cpenta,
        'CHEXA': bdf_model.chexa,
        'CPYRAM': bdf_model.cpyram,

        'CTRIA3': bdf_model.ctria3,
        'CTRIA6': bdf_model.ctria6,
        'CTRIAR': bdf_model.ctriar,

        'CQUAD4': bdf_model.cquad4,
        'CQUAD8': bdf_model.cquad8,
        'CQUADR': bdf_model.cquadr,
    }
    for element in element_cards:
        etype = element.type
        # not added to gui yet (see cards_to_drop_silenced)
        if etype in {'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
                     'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CVISC'}:
            continue

        if etype not in name_results_dict:
            nelement0 += element.n
            continue
        results_cases = name_results_dict[etype]
        model_element = model_etype_map[etype]
        model_element_id = model_element.element_id
        #print(element)
        if etype in {'CTETRA', 'CHEXA', 'CPENTA', 'CPYRAM'}:
            #oxx, oyy, ozz, txy, tyz, txz, omax, omid, omin, von_mises
            for result in results_cases:
                if result.is_complex:
                    continue
                is_von_mises = result.is_von_mises
                #if isinstance(result, RealSolidStressArray):
                elements = result.element_cid[:, 0]
                ielement0 = nelement0 + np.searchsorted(model_element_id, elements)

                # keep only the centroidal nodes
                nnodesi = result.nnodes_per_element
                stress = result.data[:, 0::nnodesi, :]

                stressi = stress[0, :, :]
                oxx[ielement0] = stressi[:, 0]
                oyy[ielement0] = stressi[:, 1]
                ozz[ielement0] = stressi[:, 2]
                txy[ielement0] = stressi[:, 3]
                tyz[ielement0] = stressi[:, 4]
                txz[ielement0] = stressi[:, 5]
                omax[ielement0] = stressi[:, 6]
                #omid[ielement0] = stressi[:, 7]
                omin[ielement0] = stressi[:, 8]
                von_mises[ielement0] = stressi[:, 9]
        #elif etype in {'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4'}:
            #for result in results_cases:
                #ielement0 = nelement0 + np.searchsorted(model_element_id, result.element)
                #stressi = result.data[0, :, :]
                #oxx[ielement0] = stressi[:, 0]
        elif etype in {'CROD', 'CTUBE', 'CONROD'}:
            for result in results_cases:
                if result.is_complex:
                    continue
                #[axial, SMa, torsion, SMt]
                ielement0 = nelement0 + np.searchsorted(model_element_id, result.element)
                stressi = result.data[0, :, :]
                oxx[ielement0] = stressi[:, 0]
                txy[ielement0] = stressi[:, 2]

        elif etype in {'CBAR'}:
            for result in results_cases:
                # if result.is_complex:
                continue
                # element does not has duplicate ids for A/B side
                ielement0 = nelement0 + np.searchsorted(model_element_id, result.element)
                # data is long
                irange = np.arange(0, len(result.element), 2)

                #type=RealBarStressArray nelements=1
                #data: [1, ntotal, 15] where
                # 15=[s1a, s2a, s3a, s4a, axial, smaxa, smina, MS_tension,
                #     s1b, s2b, s3b, s4b,        smaxb, sminb, MS_compression]
                #data.shape = (3, 1, 15)
                stressi = result.data[0, :, :]

                #[s1a, s2a, s3a, s4a, axial, smaxa, smina, MS_tension,
                # s1b, s2b, s3b, s4b,        smaxb, sminb, MS_compression]
                #oxx[ielement] = stressi[:, 0]
                #txy[ielement] = stressi[:, 2]

                #stressi[ielement, 0], # SXC
                #stressi[ielement, 1], # SXD
                #stressi[ielement, 2], # SXE
                #stressi[ielement, 3], # SXF
                oxxi = stressi[irange, 4]
                omaxi = np.column_stack([
                    stressi[irange, 5],   # omax
                    stressi[irange, 12],  # omax
                ]) #.max(axis=1)
                omaxi = omaxi.max(axis=1)
                assert len(omaxi) == len(ielement0), f'len(omaxi)={len(omaxi)}; len(ielement0)={len(ielement0)}'
                omini = np.column_stack([
                    stressi[irange, 6],   # omin
                    stressi[irange, 13],  # omin
                ]).min(axis=1)
                oxx[ielement0] = oxxi
                omax[ielement0] = omaxi
                omin[ielement0] = omini
                del oxxi, omaxi, omini
                x = 1
        elif etype in {'CBEAM'}:
            for result in results_cases:
                if result.is_complex:
                    continue
                # one row per station (2 to 11 per element), grouped by element:
                # the element value is the max smax / min smin over its stations
                # (RealBeamStressArray has element_node, not element)
                station_eids = result.element_node[:, 0]
                istart = np.flatnonzero(np.r_[True, station_eids[1:] != station_eids[:-1]])
                ielement0 = nelement0 + np.searchsorted(model_element_id, station_eids[istart])

                #[sxc, sxd, sxe, sxf, smax, smin, MS_tension, MS_compression]
                stressi = result.data[0, :, :]
                omax[ielement0] = np.maximum.reduceat(stressi[:, 4], istart)
                omin[ielement0] = np.minimum.reduceat(stressi[:, 5], istart)
        elif etype in {'CTRIA3', 'CTRIAR', 'CQUAD4', 'CQUADR',
                       'CTRIA6', 'CQUAD8'}:
            for result in results_cases:
                if result.is_complex:
                    continue

                nnodei = result.nnodes
                if result.data.shape[2] == 8:
                    # RealPlateStressArray
                    #[fiber_distance, oxx, oyy, txy, angle, omax, omin, max_shear]
                    # 2 fiber rows (z1, z2) per node; the centroid is the first
                    # node of each element (nnodes=1 for CENTER, 5 for CORNER quads)
                    nrows = 2 * nnodei
                    result_eids = result.element_node[::nrows, 0]
                    upper = result.data[0, ::nrows, :]
                    lower = result.data[0, 1::nrows, :]
                    oxxi = np.maximum(upper[:, 1], lower[:, 1])
                    oyyi = np.maximum(upper[:, 2], lower[:, 2])
                    txyi = np.maximum(upper[:, 3], lower[:, 3])
                    omaxi = np.maximum(upper[:, 5], lower[:, 5])
                    omini = np.minimum(upper[:, 6], lower[:, 6])
                elif result.data.shape[2] == 9:
                    # RealComplatePlateStressArray
                    #[o11, o22, t12, t1z, t2z, angle, major, minor, max_shear]
                    continue
                else:  # pragma: no cover
                    raise NotImplementedError(result)
                ielement0 = nelement0 + np.searchsorted(model_element_id, result_eids)
                oxx[ielement0] = oxxi
                oyy[ielement0] = oyyi
                txy[ielement0] = txyi
                omax[ielement0] = omaxi
                omin[ielement0] = omini
                del nnodei, oxxi, oyyi, txyi, omaxi, omini, upper, lower
        else:  # pragma: no cover
            raise NotImplementedError(etype)
        assert len(oxx) == nelements
        nelement0 += element.n
        x = 1

    vm_word = 'Von Mises' if is_von_mises else 'Max Shear'
    subcase_id = 1

    o = 'ϵ' if is_strain else 'σ'
    t = 'ϵ' if is_strain else '𝜏'
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        o+'xx', oxx)
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        o+'yy', oyy)
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        o+'zz', ozz)
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        t+'xy', txy)
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        t+'xz', txz)
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        t+'yz', tyz)
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        o+'max', omax)
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        o+'min', omin)
    icase = _add_finite_centroidal_gui_result(
        icase, cases, result_form, subcase_id,
        o+vm_word, von_mises)
    #del name_results
    # if len(result_form) == 1:
    #     stress_form.append(result_form[0])
    if len(result_form):
        formi = subcase_form
        formi.append(stress_form)
    return icase
    #x = 1

def _load_oug(model: OP2,
              name: str,
              name_results_deflects: list[tuple[str, Any, str]],
              key: NastranKey,
              subcase: Subcase,
              subcase_form: Form,
              cases: Cases, icase: int,
              node_id: np.ndarray, xyz_cid0: np.ndarray,
              dim_max: float) -> int:
    """
    loads:
     - eigenvector
     - displacement
     - velocity
     - acceleration
     - temperature

    """
    del name
    #print(f'name_results = {name_results}')
    for (res_name, results, deflects_str) in name_results_deflects:
        if subcase not in results:
            continue
        case = results[subcase]
        #print('key =', res_name, deflects_str)
        # combine=True keys are tuples when a subcase has 2 analysis codes
        # (e.g., the real and complex modes of a flutter subcase)
        subcase_id = key[0] if isinstance(key, tuple) else key

        uname = f'{res_name}Results'
        ntimes = case.data.shape[0]
        if deflects_str == 'temp':
            if not case.is_sort1:
                model.log.warning('Skipping because SORT2\n' + str(case))
                continue
            res_form = _get_res_form(subcase_form, res_name, ntimes)
            case_node_ids = case.node_gridtype[:, 0]
            is_dense = (
                len(node_id) == len(case_node_ids) and
                np.array_equal(node_id, case_node_ids)
            )
            if not is_dense:
                unused_common, inode_common, inode_result = np.intersect1d(
                    node_id, case_node_ids, return_indices=True)
            for itime in range(ntimes):
                dt = case._times[itime]
                header = _get_nastran_header(case, dt, itime)
                if is_dense:
                    scalar = case.data[itime, :, 0]
                else:
                    scalar = np.full(len(node_id), np.nan, dtype=case.data.dtype)
                    scalar[inode_common] = case.data[itime, inode_result, 0]
                header_full = f'{res_name}: {header}' if header else res_name
                temp_res = GuiResult(
                    subcase_id,
                    header=header_full,
                    title=res_name,
                    location='node',
                    scalar=scalar,
                    data_format='%g',
                    uname=uname)
                cases[icase] = (temp_res, (0, res_name))
                formii: Form = (header or res_name, icase, [])
                res_form.append(formii)
                icase += 1
            continue

        res_form = _get_res_form(subcase_form, res_name, ntimes)

        for t123_offset in [0, 3]:
            if t123_offset == 0:
                title1 = res_name + ' T_XYZ'
            else:
                assert t123_offset == 3, t123_offset
                title1 = res_name + ' R_XYZ'
            #title1 = f'v2 {title1}'

            if deflects_str == 'disp':
                nastran_res2 = DisplacementResults(
                    subcase_id, node_id, xyz_cid0, case,
                    title=res_name,
                    t123_offset=t123_offset,
                    dim_max=dim_max,
                    data_format='%g', nlabels=None, labelsize=None,
                    ncolors=None, colormap='', set_max_min=False,
                    uname=uname)
            elif deflects_str == 'force':
                force_index_to_base_title_annotation = {
                    0: {'title': 'F_', 'corner': 'F_'},
                    3: {'title': 'M_', 'corner': 'M_'},
                }
                methods_txyz_rxyz = ['Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz']
                nastran_res2 = ForceResults(
                    subcase_id, node_id, xyz_cid0, case,
                    title=res_name,
                    t123_offset=t123_offset,
                    methods_txyz_rxyz=methods_txyz_rxyz,
                    index_to_base_title_annotation=force_index_to_base_title_annotation,
                    dim_max=dim_max,
                    data_format='%g', nlabels=None, labelsize=None,
                    ncolors=None, colormap='', set_max_min=False,
                    uname=res_name)
            else:  # pragma: no cover
                raise RuntimeError((res_name, deflects_str))

            headers2 = []
            for itime in range(ntimes):
                # mode = 2; freq = 75.9575 Hz
                dt = case._times[itime]
                header = _get_nastran_header(case, dt, itime)
                #header_dict[(key, itime)] = header
                #keys_map[key] = KeyMap(case.subtitle, case.label,
                #                       case.superelement_adaptivity_index,
                #                       case.pval_step)
                headers2.append(header)
                cases[icase] = (nastran_res2, (itime, title1))  # do I keep this???
                formii: Form = (title1, icase, [])
                #form_dict[(key, itime)].append(formii)
                #print(f'adding formii={str(formii)} icase={icase}')
                res_form.append(formii)
                icase += 1
            nastran_res2.headers = headers2
            #form_dict[(key, itime)].append(formii)
        #form.append('')
    #print(f'res_form = {res_form}')
    return icase

def _get_res_form(subcase_form: Form, res_name: str,
                 ntimes: int) -> Form:
    # if ntimes == 1:
    #     res_form = subcase_form
    # else:
    res_form: Form = []
    subcase_form.append((res_name, None, res_form))
    return res_form

def get_case_headers(case) -> tuple[bool, list[str]]:
    """
    Returns
    -------
    scale_per_time : bool
        is this transient-like
    header_names : list[str]
        the lower left description
    """
    header_names = []
    if case.analysis_code == 1:
        scale_per_time = False
        header_names.append('Static')
    elif case.analysis_code == 2:  # modal
        scale_per_time = True
        #print(case.get_stats())
        if hasattr(case, 'eigrs'):
            for mode, eigr, freq in zip(case.modes, case.eigrs, case.model_cycles):
                header_names.append(f'mode={mode} eigr={eigr:g} freq={freq:g} Hz')
        else:
            for mode in zip(case.modes):
                header_names.append(f'mode={mode[0]}')
    elif case.analysis_code == 5:  # frequency
        scale_per_time = False
        for freq in case.freqs:
            header_names.append(f'freq={freq:g} Hz')
    elif case.analysis_code == 6:  # transient
        scale_per_time = False
        for time in case.dts:
            header_names.append(f'time={time:g} sec')
    elif case.analysis_code == 9:  # complex modes
        scale_per_time = False
        if isinstance(case.eigrs, list):
            warnings.warn('converting eigrs from a list to an array')
            case.eigrs = np.array(case.eigrs)
            case.eigis = np.array(case.eigis)
        eigr = case.eigrs
        eigi = case.eigis
        damping, abs_freqs = complex_damping_frequency(eigr, eigi)
        for mode, eigri, eigii, freq, damping, in zip(case.modes, eigr, eigi, abs_freqs, damping):
            header_names.append(f'mode={mode} eigr={eigri:g} eigi={eigii:g} f={freq:g} Hz ζ={damping:g}')
    else:  # pragma: no cover
        raise RuntimeError(case.analysis_code)
    return scale_per_time, header_names

def get_vector_scales(t123: np.ndarray, ntimes: int, dim_max: float,
                      scale_per_time: bool) -> list[float]:
    scales = []
    if scale_per_time:
        for itime in range(ntimes):
            dxyzi = t123[itime, :, :]
            normi = np.linalg.norm(dxyzi, axis=1)
            dmax = normi.max()
            scales.append(dim_max * 0.1 / dmax)
    else:
        # normalized to final time
        dxyzi = t123[-1, :, :]
        normi = np.linalg.norm(dxyzi, axis=1)
        dmax = normi.max()
        scale = dim_max * 0.1 / dmax
        scales = [scale] * ntimes
    return scales

def filter_property_ids(etype: str,
                        property_id: np.ndarray,
                        pids_to_filter: list[int],
                        log: SimpleLogger):
    #i = np.where((property_id != 2) & (property_id != 71))[0]
    if len(pids_to_filter) == 0:
        # I think None causes issues b/c it will change the shape of the array
        # this is intended to just create the nominal array
        i = slice(None, None)
        return i
    base = (property_id != pids_to_filter[0])
    for pid in pids_to_filter[1:]:
        new = (property_id != pid)
        base = np.logical_and(base, new)
    i = np.where(base)[0]
    nproperties = len(property_id)

    #print("i =", i)
    ni = len(i)
    if nproperties != ni:
        log.warning(f'filtering {etype} from {nproperties} to {ni} because pids_to_filter')
    return i

def _create_solid_vtk_arrays(element: SolidElement,
                             grid_id: np.ndarray, cell_offset0: int,
                             ) -> tuple[int, np.ndarray, np.ndarray, np.ndarray]:
    """solids"""
    cell_type_tetra4 = 10
    #cell_type_tetra10 = 24
    cell_type_pyram5 = 14   # vtkPyramid().GetCellType()
    #cell_type_pyram13 = 27  # vtkQuadraticPyramid().GetCellType()
    cell_type_hexa8 = 12
    #cell_type_hexa20 = 25
    cell_type_penta6 = 13
    #cell_type_penta15 = 26

    if element.type == 'CTETRA':
        cell_type = cell_type_tetra4
        dnode = 4
    elif element.type == 'CPYRAM':
        cell_type = cell_type_pyram5
        dnode = 5
    elif element.type == 'CPENTA':
        cell_type = cell_type_penta6
        dnode = 6
    elif element.type == 'CHEXA':
        cell_type = cell_type_hexa8
        dnode = 8
    else:  # pragma: no coer
        raise NotImplementedError(element.type)
    nelement = element.n
    nodesi = element.base_nodes[:nelement, :]
    cell_offset0, n_nodesi, cell_typei, cell_offseti = create_offset_arrays(
        grid_id, nodesi,
        nelement, cell_type, cell_offset0, dnode)
    return cell_offset0, n_nodesi, cell_typei, cell_offseti

# element dimension (0: spring/bush, 1: line, 2: shell, 3: solid) by card type
ELEMENT_DIM = {
    'CTETRA': 3, 'CPENTA': 3, 'CPYRAM': 3, 'CHEXA': 3,
    'CROD': 1, 'CONROD': 1, 'CTUBE': 1, 'CBAR': 1, 'CBEAM': 1, 'CBEND': 1, 'CGAP': 1,
    'CBUSH': 0, 'CBUSH1D': 0, 'CBUSH2D': 0, 'CFAST': 0, 'CVISC': 0,
    'CELAS1': 0, 'CELAS2': 0, 'CELAS3': 0, 'CELAS4': 0,
    'CDAMP1': 0, 'CDAMP2': 0, 'CDAMP3': 0, 'CDAMP4': 0, 'CDAMP5': 0,
    'CTRIA3': 2, 'CTRIAR': 2, 'CTRIA6': 2, 'CQUAD4': 2, 'CQUADR': 2,
    'CQUAD8': 2, 'CQUAD': 2, 'CSHEAR': 2,
    'CTRIAX': 2, 'CTRIAX6': 2, 'CQUADX': 2, 'CQUADX4': 2, 'CQUADX8': 2,
}


def _line_element_cards(model: BDF) -> list[Any]:
    """the non-empty line element cards with area() and length()"""
    return [card for card in (model.conrod, model.crod, model.ctube, model.cbar, model.cbeam)
            if card.n > 0]


def _presort_ids(all_ids: np.ndarray) -> tuple[np.ndarray, Optional[np.ndarray]]:
    """
    Returns ``(sorted_ids, isort)`` where ``isort`` is ``None`` if ``all_ids``
    is already sorted. Reuse across multiple ``_lookup_ids`` calls to avoid
    re-sorting the same id array.
    """
    n = len(all_ids)
    if n <= 1 or bool(np.all(all_ids[:-1] <= all_ids[1:])):
        return all_ids, None
    isort = np.argsort(all_ids)
    return all_ids[isort], isort


def _lookup_ids_sorted(sorted_id: np.ndarray, isort: Optional[np.ndarray],
                       ids: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = len(sorted_id)
    if n == 0 or len(ids) == 0:
        return np.empty(0, dtype='intp'), np.zeros(len(ids), dtype='bool')
    pos = np.minimum(np.searchsorted(sorted_id, ids), n - 1)
    ifound = sorted_id[pos] == ids
    rows = pos[ifound] if isort is None else isort[pos[ifound]]
    return rows, ifound


def _lookup_ids(all_ids: np.ndarray, ids: np.ndarray,
                presorted: Optional[tuple[np.ndarray, Optional[np.ndarray]]]=None,
                ) -> tuple[np.ndarray, np.ndarray]:
    """
    Finds ``ids`` in the (unsorted) ``all_ids``, e.g., a card's element ids
    in the GUI's ``element_id`` or a property's ids in a card's property ids

    Returns
    -------
    irow : (nfound,) int ndarray
        the rows of ``all_ids`` of the found ids
    ifound : (nids,) bool ndarray
        which ``ids`` are in ``all_ids`` (e.g., filtered/dropped elements aren't)

    Notes
    -----
    The GUI order is the card order (and a midside card can be split into its
    full and partial elements), so it's not sorted; look up by id, not by slice.
    """
    if presorted is not None:
        sorted_id, isort = presorted
        return _lookup_ids_sorted(sorted_id, isort, ids)
    sorted_id, isort = _presort_ids(all_ids)
    return _lookup_ids_sorted(sorted_id, isort, ids)


def _add_element_checks(icase: int, cases: Cases, form: Form, subcase_id: int,
                        model: BDF, element_id: np.ndarray,
                        is_element_quality: bool,
                        eid_lookup: Optional[tuple[np.ndarray, Optional[np.ndarray]]]=None,
                        ) -> int:
    """
    Adds the 'Element Checks' folder of the classic Nastran GUI:
    ElementDim, NormalX/Y/Z + Normals, Area, Offset/OffsetX/Y/Z,
    MaterialCoord and MaterialTheta.

    Notes
    -----
    - Offset is the distance from the grid points to the midsurface along the
      normal: ZOFFS (PSHELL) and ZOFFS + Z0 + t/2 (PCOMP/PCOMPG), like the
      classic loader's ``shell_midsurface_offset``.
    - Area is a quality result, so it follows ``is_element_quality``; it's the
      shell area and the rod/bar/beam cross-sectional area.
    """
    if eid_lookup is None:
        eid_lookup = _presort_ids(element_id)
    nelement = len(element_id)
    element_dim = np.full(nelement, -1, dtype='int32')
    for card in model.element_cards:
        if card.n == 0 or card.type not in ELEMENT_DIM:
            continue
        irow = _lookup_ids(element_id, card.element_id, eid_lookup)[0]
        element_dim[irow] = ELEMENT_DIM[card.type]

    fdtype = 'float32'
    normals = np.full((nelement, 3), np.nan, dtype=fdtype)
    area = np.full(nelement, np.nan, dtype=fdtype)
    zoffset = np.full(nelement, np.nan, dtype=fdtype)
    theta = np.full(nelement, np.nan, dtype=fdtype)
    mcid = np.full(nelement, -1, dtype='int32')
    comp_props = [
        (prop, _presort_ids(prop.property_id), prop.z0 + 0.5 * prop.total_thickness())
        for prop in (model.pcomp, model.pcompg) if prop.n > 0
    ]
    for card in model.shell_element_cards:
        if card.n == 0 or not hasattr(card, 'normal'):
            continue
        irow, ifound = _lookup_ids(element_id, card.element_id, eid_lookup)
        if not len(irow):
            continue
        area_i, unused_centroid, normal_i = card.area_centroid_normal()
        normals[irow, :] = normal_i[ifound, :]
        area[irow] = area_i[ifound]
        if hasattr(card, 'zoffset'):
            zoffset[irow] = card.zoffset[ifound]
            # a composite's Z0 also moves the laminate (default Z0=-t/2 doesn't)
            if comp_props:
                property_id = card.property_id[ifound]
                for prop, prop_lookup, laminate_offset in comp_props:
                    jprop, is_comp = _lookup_ids(prop.property_id, property_id, prop_lookup)
                    if len(jprop):
                        zoffset[irow[is_comp]] += laminate_offset[jprop]
        if hasattr(card, 'mcid'):
            mcid[irow] = card.mcid[ifound]
            theta[irow] = card.theta[ifound]
    if is_element_quality:
        for card in _line_element_cards(model):
            # cross-sectional area (classic GUI)
            irow, ifound = _lookup_ids(element_id, card.element_id, eid_lookup)
            area[irow] = card.area()[ifound]

    checks_form: Form = []
    if element_dim.max() > -1:
        icase = _add_integer_centroid_gui_result(
            icase, cases, checks_form, subcase_id, 'ElementDim', element_dim, mask_value=-1)
    if np.any(np.isfinite(normals[:, 0])):
        for i, name in enumerate(('NormalX', 'NormalY', 'NormalZ')):
            res = GuiResult(subcase_id, header=name, title=name, location='centroid',
                            scalar=normals[:, i], data_format='%.2f')
            cases[icase] = (res, (0, name))
            checks_form.append((name, icase, []))
            icase += 1
        res = NormalResult(subcase_id, 'Normals', 'Normals', nlabels=2, labelsize=5,
                           ncolors=2, data_format='%.1f', uname='NormalResult')
        cases[icase] = (res, (0, 'Normal'))
        checks_form.append(('Normal', icase, []))
        icase += 1
    if is_element_quality:
        icase = _add_finite_centroidal_gui_result(
            icase, cases, checks_form, subcase_id, 'Area', area)
    if np.any(np.isfinite(zoffset)):
        offsets = (zoffset, zoffset * normals[:, 0], zoffset * normals[:, 1],
                   zoffset * normals[:, 2])
        for name, offset in zip(('Offset', 'OffsetX', 'OffsetY', 'OffsetZ'), offsets):
            res = GuiResult(subcase_id, header=name, title=name, location='centroid',
                            scalar=offset, data_format='%g', scale_type='length')
            cases[icase] = (res, (0, name))
            checks_form.append((name, icase, []))
            icase += 1
    if checks_form:
        form.append(('Element Checks', None, checks_form))

    if mcid.max() > -1:
        icase = _add_integer_centroid_gui_result(
            icase, cases, form, subcase_id, 'MaterialCoord', mcid, mask_value=-1)
    if np.any(np.isfinite(theta)):
        res = GuiResult(subcase_id, header='MaterialTheta', title='MaterialTheta',
                        location='centroid', scalar=theta, data_format='%.3f')
        cases[icase] = (res, (0, 'MaterialTheta'))
        form.append(('MaterialTheta', icase, []))
        icase += 1
    return icase


def _add_bar_types(icase: int, cases: Cases, form: Form, subcase_id: int,
                   model: BDF, element_id: np.ndarray,
                   eid_lookup: Optional[tuple[np.ndarray, Optional[np.ndarray]]]=None,
                   ) -> int:
    """
    Adds the classic 'CBAR / CBEAM' folder: one ``is_<type>`` result per bar
    section type (1: that type, 0: another bar/beam, -1: not a bar/beam).

    The type is 'bar' for a PBAR/PBEAM and the section Type (e.g., 'BOX')
    for a PBARL/PBEAML, like ``beams3d.get_bar_type``.
    """
    bar_cards = [card for card in (model.cbar, model.cbeam) if card.n > 0]
    if not bar_cards:
        return icase
    if eid_lookup is None:
        eid_lookup = _presort_ids(element_id)

    section_props = [
        (prop, _presort_ids(prop.property_id))
        for prop in (model.pbarl, model.pbeaml) if prop.n > 0
    ]

    rows = []
    types_list = []
    for card in bar_cards:
        irow, ifound = _lookup_ids(element_id, card.element_id, eid_lookup)
        if not len(irow):
            continue
        rows.append(irow)
        types_i = np.full(len(irow), 'bar', dtype=object)
        if section_props:
            pids_i = card.property_id[ifound]
            for prop, prop_lookup in section_props:
                jprop, is_match = _lookup_ids(prop.property_id, pids_i, prop_lookup)
                if len(jprop):
                    types_i[is_match] = prop.Type[jprop]
        types_list.append(types_i)
    if not rows:
        return icase
    rows = np.hstack(rows)
    types = np.hstack(types_list)
    bar_form: Form = []
    for bar_type in sorted(set(types.tolist())):
        is_type = np.full(len(element_id), -1, dtype='int32')
        is_type[rows] = 0
        is_type[rows[types == bar_type]] = 1
        icase = _add_integer_centroid_gui_result(
            icase, cases, bar_form, subcase_id, f'is_{bar_type}', is_type, mask_value=-1)
    form.append(('CBAR / CBEAM', None, bar_form))
    return icase


def _add_youngs_modulus(icase: int, cases: Cases, form: Form, subcase_id: int,
                        model: BDF, material_id: np.ndarray, nlayer: int,
                        material_name: str) -> int:
    """
    Adds E (MAT1) or E_11/E_22 (any MAT8) for a material id result
    (``material_id`` = -1: no material)

    Notes
    -----
    The results are named after the material result for multi-layer
    materials (e.g., 'E: MID2 - Bending'), since they share a folder.
    """
    mat1 = model.mat1
    mat8 = model.mat8
    if mat1.n == 0 and mat8.n == 0:
        return icase

    valid_idx = np.flatnonzero(material_id > 0)
    if len(valid_idx) == 0:
        return icase
    valid_mids = material_id[valid_idx]

    e11 = np.full(len(material_id), np.nan)
    e22 = None
    has_mat8 = False

    if mat8.n > 0:
        irow8, ifound8 = _lookup_ids(mat8.material_id, valid_mids)
        if len(irow8):
            has_mat8 = True
            e22 = np.full(len(material_id), np.nan)
            dst8 = valid_idx[ifound8]
            e11[dst8] = mat8.E11[irow8]
            e22[dst8] = mat8.E22[irow8]

    if mat1.n > 0:
        irow1, ifound1 = _lookup_ids(mat1.material_id, valid_mids)
        if len(irow1):
            e1_vals = mat1.E[irow1]
            dst1 = valid_idx[ifound1]
            e11[dst1] = e1_vals
            if e22 is not None:
                e22[dst1] = e1_vals

    suffix = '' if nlayer == 1 else f': {material_name}'
    if has_mat8:
        icase = _add_finite_centroidal_gui_result(
            icase, cases, form, subcase_id, f'E_11{suffix}', e11)
        icase = _add_finite_centroidal_gui_result(
            icase, cases, form, subcase_id, f'E_22{suffix}', e22)
    else:
        icase = _add_finite_centroidal_gui_result(
            icase, cases, form, subcase_id, f'E{suffix}', e11)
    return icase


def _add_integer_node_gui_result(icase: int,
                                 cases: Cases,
                                 form: Form,
                                 subcase_id: int,
                                 result_name: str,
                                 result_array: np.ndarray,
                                 mask_value: Optional[int]=None) -> int:
    node_res = GuiResult(subcase_id, header=result_name, title=result_name,
                         location='node', scalar=result_array, mask_value=mask_value)

    cases[icase] = (node_res, (0, result_name))
    formi: Formi = (result_name, icase, [])
    form.append(formi)

    icase += 1
    return icase

def _add_integer_centroid_gui_result(icase: int,
                                     cases: Cases,
                                     form: Form,
                                     subcase_id: int,
                                     result_name: str,
                                     result_array: np.ndarray,
                                     mask_value: Optional[int]=None) -> int:
    """
    Parameters
    ----------
    mask_value : int
        a null value for elements without the result

    """
    node_res = GuiResult(subcase_id, header=result_name, title=result_name,
                         location='centroid', scalar=result_array,
                         mask_value=mask_value)

    cases[icase] = (node_res, (0, result_name))
    formi: Formi = (result_name, icase, [])
    form.append(formi)

    icase += 1
    return icase

def _add_finite_centroidal_gui_result(icase: int,
                                      cases: Cases,
                                      form: Form,
                                      subcase_id: int,
                                      result_name: str,
                                      result_array: np.ndarray) -> int:
    if np.any(np.isfinite(result_array)):
        res = GuiResult(subcase_id, header=result_name, title=result_name,
                        location='centroid', scalar=result_array)
        form.append((result_name, icase, []))
        cases[icase] = (res, (0, result_name))
        icase += 1
    return icase

def get_property_index(property_id: np.ndarray) -> np.ndarray:
    _, uproperty_id = np.unique(property_id, return_inverse=True)
    return uproperty_id.astype(property_id.dtype, copy=False)

def load_nastran():  # pragma: no cover
    m = NastranV(None)
    m.load_nastranv_geometry('spike.bdf')

if __name__ == '__main__':  # pragma: no cover
    load_nastran()


def _get_card_names(cards: list[Any], id_name: str, femap_word: str) -> dict[int, str]:
    """
    Gets id -> 'PSHELL: skin' (card type and Femap/Patran title) for the groups.

    Parameters
    ----------
    cards : list[VectorizedBaseCard]
        model.property_cards / model.material_cards
    id_name : str
        'property_id' / 'material_id'
    femap_word : str
        'Femap Property' / 'Femap Material' (or 'property' / 'material')
    """
    return get_bdfv_card_names(cards, id_name, femap_word)


def get_model_check_data(model: BDF) -> tuple[np.ndarray, list[np.ndarray]]:
    """
    Gets the data for the Model Check menu that isn't in the VTK cells

    Returns
    -------
    constrained_node_ids : (n, ) int ndarray
        nodes on an SPC/SPC1, GRID PS, SUPORT, or SUPORT1 (every set)
    node_links : list[(m, ) int ndarray]
        the nodes of each rigid element (RBAR, RBAR1, RROD, RBE1, RBE2,
        RBE3) and MPC equation (every set)
    """
    constrained = [model.spc.node_id, model.spc1.node_id, model.suport.node_id]
    if model.grid.n:
        constrained.append(model.grid.node_id[model.grid.ps > 0])
    constrained_node_ids = np.unique(np.hstack(
        [np.asarray(nids, dtype='int64').ravel() for nids in constrained]))

    node_links: list[np.ndarray] = []
    for elem in (model.rbar, model.rbar1, model.rrod):
        if elem.n:
            node_links.extend(np.asarray(elem.nodes, dtype='int64'))
    rbe1 = model.rbe1
    if rbe1.n:
        ind_nodes = np.asarray(rbe1.independent_node, dtype='int64')
        dep_nodes = np.asarray(rbe1.dependent_node, dtype='int64')
        for idep, iind in zip(rbe1.idependent, rbe1.iindependent):
            node_links.append(np.concatenate((ind_nodes[iind[0]:iind[1]],
                                              dep_nodes[idep[0]:idep[1]])))
    rbe2 = model.rbe2
    if rbe2.n:
        ind_nodes = np.asarray(rbe2.independent_node, dtype='int64')
        dep_nodes = np.asarray(rbe2.dependent_nodes, dtype='int64')
        for k, idim in enumerate(rbe2.idim):
            node_links.append(np.concatenate((ind_nodes[k:k + 1],
                                              dep_nodes[idim[0]:idim[1]])))
    rbe3 = model.rbe3
    if rbe3.n:
        # independent_nodes has ngrid_per_weight nodes for each weight
        igrid = np.hstack([[0], np.cumsum(rbe3.ngrid_per_weight)])
        ref_grids = np.asarray(rbe3.ref_grid, dtype='int64')
        ind_nodes = np.asarray(rbe3.independent_nodes, dtype='int64')
        dep_nodes = np.asarray(rbe3.dependent_nodes, dtype='int64')
        for k, (iweight, idep) in enumerate(zip(rbe3.iweight, rbe3.idependent)):
            node_links.append(np.concatenate((ref_grids[k:k + 1],
                                              ind_nodes[igrid[iweight[0]]:igrid[iweight[1]]],
                                              dep_nodes[idep[0]:idep[1]])))
    mpc = model.mpc
    if mpc.n:
        mpc_nodes = np.asarray(mpc.node_id, dtype='int64')
        for inode in make_idim(mpc.n, mpc.nnode):
            node_links.append(np.unique(mpc_nodes[inode[0]:inode[1]]))
    return constrained_node_ids, node_links


def get_contact_data(model: BDF) -> tuple[dict[int, ContactRegion], list[ContactPair]]:
    """
    Gets the Contact/Glue menu regions and pairs

    Returns
    -------
    regions : dict[int, ContactRegion]
        BSURF/BSURFS (element ids), BCPROP/BCPROPS (property ids)
    pairs : list[ContactPair]
        BCTSET (contact) and BGSET (glue) source/target pairs

    Notes
    -----
    BSURFS and BCPROPS solids are drawn with every face.
    TODO: use BSURFS.face_nodes (G1-G3) to draw only the contact face
    """
    has_eid_regions = (model.bsurf.n > 0) or (model.bsurfs.n > 0)
    has_pid_regions = (model.bcprop.n > 0) or (model.bcprops.n > 0)

    regions: dict[int, ContactRegion] = {}
    if has_eid_regions or has_pid_regions:
        needed_eids = (
            np.unique(np.hstack([
                np.asarray(card.ids, dtype='int64')
                for card in (model.bsurf, model.bsurfs) if card.n
            ])) if has_eid_regions else np.empty(0, dtype='int64')
        )
        needed_pids = (
            np.unique(np.hstack([
                np.asarray(card.ids, dtype='int64')
                for card in (model.bcprop, model.bcprops) if card.n
            ])) if has_pid_regions else np.empty(0, dtype='int64')
        )

        # element id -> (type, corner nodes) only for elements referenced by contact regions
        element_corners: dict[int, tuple[str, np.ndarray]] = {}
        pid_to_eids: dict[int, list[int]] = {}
        for card in model.element_cards:
            if card.n == 0 or card.type not in NCORNERS:
                continue
            ncorner = NCORNERS[card.type]
            card_eids = card.element_id
            card_pids = getattr(card, 'property_id', None)

            mask = np.zeros(card.n, dtype='bool')
            if needed_eids.size:
                irow, _ = _lookup_ids(card_eids, needed_eids)
                if len(irow):
                    mask[irow] = True
            pid_mask = None
            if needed_pids.size:
                if card_pids is None:
                    if 0 in needed_pids:
                        pid_mask = np.ones(card.n, dtype='bool')
                else:
                    pid_mask = np.isin(card_pids, needed_pids)
                if pid_mask is not None and pid_mask.any():
                    mask |= pid_mask

            if not mask.any():
                continue
            idx = np.flatnonzero(mask)
            sub_eids = card_eids[idx].tolist()
            sub_nodes = np.asarray(card.nodes[idx, :ncorner], dtype='int64')
            ctype = card.type
            for eid, nodes in zip(sub_eids, sub_nodes):
                element_corners[eid] = (ctype, nodes)
            if pid_mask is not None and pid_mask.any():
                pidx = np.flatnonzero(pid_mask)
                peids = card_eids[pidx].tolist()
                ppids = [0] * len(peids) if card_pids is None else card_pids[pidx].tolist()
                for eid, pid in zip(peids, ppids):
                    pid_to_eids.setdefault(pid, []).append(eid)

        def _region(region_id: int, card_type: str, eids: np.ndarray) -> None:
            faces = []
            used_eids = []
            for eid in eids.tolist():
                out = element_corners.get(eid)
                if out is None:
                    continue
                element_type, corners = out
                faces += get_element_faces(element_type, corners)
                used_eids.append(eid)
            merge_regions(regions, ContactRegion(int(region_id), card_type, faces,
                                                 np.array(used_eids, dtype='int64')))

        for card in (model.bsurf, model.bsurfs):
            if card.n:
                for sid, (i0, i1) in zip(card.sid, card.i_id):
                    _region(sid, card.type, card.ids[i0:i1])
        for card in (model.bcprop, model.bcprops):
            if card.n:
                for sid, (i0, i1) in zip(card.sid, card.i_id):
                    pids = set(card.ids[i0:i1].tolist())
                    eids = sorted({eid for pid in pids for eid in pid_to_eids.get(pid, ())})
                    _region(sid, card.type, np.array(eids, dtype='int64'))

    pairs = []
    for kind, card, set_ids in [('contact', model.bctset, 'contact_id'),
                                ('glue', model.bgset, 'glue_id')]:
        if card.n == 0:
            continue
        for set_id, (i0, i1) in zip(getattr(card, set_ids), card.isource):
            pairs += [ContactPair(kind, int(set_id), int(sid), int(tid))
                      for sid, tid in zip(card.source_ids[i0:i1], card.target_ids[i0:i1])]
    return regions, pairs


_ZAERO_DETECT_CARDS = frozenset({
    'AEROZ', 'CAERO7', 'BODY7', 'MKAEROZ', 'AESURFZ', 'PANLST1', 'PANLST2', 'PANLST3',
    'PAFOIL7', 'PAFOIL8', 'FIXHATM', 'FIXMATM', 'FIXMACH', 'FIXMDEN',
    'MLOADS', 'GLOADS', 'ASE', 'TRIMVAR',
})


def _detect_bdf_mode(bdf_filename: PathLike, max_lines: int=1000) -> str:
    """Lightweight sniff to detect ZAERO decks (defaulting to 'msc')."""
    try:
        with open(bdf_filename, 'r', encoding='latin-1', errors='ignore') as f:
            for iline, line in enumerate(f):
                if iline >= max_lines:
                    break
                sline = line.strip()
                if not sline:
                    continue
                if sline.startswith('$'):
                    low = sline.lower()
                    if 'version=zaero' in low or 'version=zona' in low:
                        return 'zaero'
                    continue
                upper = sline.upper()
                if upper.startswith('ASSIGN FEM=') or upper.startswith('ASSIGN MATRIX='):
                    return 'zaero'
                card_name = line.split(',', 1)[0].split('\t', 1)[0][:8].strip().upper().rstrip('*')
                if card_name in _ZAERO_DETECT_CARDS:
                    return 'zaero'
                if card_name == 'ENDDATA':
                    break
    except OSError:
        pass
    return 'msc'
