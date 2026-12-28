from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.op2.writer.h5_writer import (
    split_table_by_type, split_quad_table_by_type)
from pyNastran.op2.op2_interface.random_results import (
    RADCONS, RAECONS, RASCONS, RAPCONS, RAFCONS, RAGCONS, RANCONS, RARCONS, RAQCONS,
    RADEATC, RAEEATC, RASEATC, RAPEATC, RAFEATC, RAGEATC, RANEATC, RAREATC, RAQEATC,
    ROUGV1, ROQGM1,
    RADEFFM, SRSS, ABS, NRL,
    AutoCorrelationObjects, PowerSpectralDensityObjects, RootMeansSquareObjects,
    CumulativeRootMeansSquareObjects, NumberOfCrossingsObjects,
    PSDObjects,
)
from pyNastran.op2.result_objects.design_response import Responses
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.f06.flutter_response import FlutterResponse
    from pyNastran.f06.f06_tables.trim import (
        TrimVaribles, TrimDerivatives,
        HingeMomentDerivatives,
        ControlSurfacePositionHingeMoment,
        AeroPressure, AeroForce)
    from pyNastran.op2.tables.oef_forces.oef_force_objects import (
        RealCBushForceArray, RealPlateForceArray, RealPlateBilinearForceArray)

class Nonlinear:
    def __init__(self, word: str):
        self._word = word

        self.ctetra_stress_strain = {}
        self.cpenta_stress_strain = {}
        self.chexa_stress_strain = {}
        # self.cpyram_stress_strain = {}

        self.celas1_stress = {}
        self.celas2_stress = {}
        self.celas3_stress = {}
        self.celas4_stress = {}

        self.cquad4_stress = {}
        self.ctria3_stress = {}

        self.cgap_stress = {}

        self.crod_stress = {}
        self.ctube_stress = {}
        self.conrod_stress = {}

        #======================================================================
        #: OES - CBEAM 94
        self.cbeam_stress = {}

        self.cbush_force_stress_strain = {}  # CBUSH 226
        self.cbush1d_stress_strain = {}

        # hyperelastic 2D nonlinear (OESNLXR)
        self.hyperelastic_cquad4_stress = {}
        self.hyperelastic_cquad_stress = {}
        self.hyperelastic_cquadx4_stress = {}
        self.hyperelastic_cquadx_stress = {}
        self.hyperelastic_ctria3_stress = {}
        self.hyperelastic_ctria_stress = {}
        self.hyperelastic_ctriax3_stress = {}
        self.hyperelastic_ctriax_stress = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'celas1_stress', 'celas2_stress', 'celas3_stress', 'celas4_stress',
            'ctetra_stress_strain', 'cpenta_stress_strain', 'chexa_stress_strain',
            'cbeam_stress', 'cbush_force_stress_strain', 'cbush1d_stress_strain',
            'cquad4_stress', 'ctria3_stress',
            'cgap_stress',
            'crod_stress', 'ctube_stress', 'conrod_stress',
            'hyperelastic_cquad4_stress', 'hyperelastic_cquad_stress',
            'hyperelastic_cquadx4_stress', 'hyperelastic_cquadx_stress',
            'hyperelastic_ctria3_stress', 'hyperelastic_ctria_stress',
            'hyperelastic_ctriax3_stress', 'hyperelastic_ctriax_stress',
        ]
        if include_class:
            return [self._word + '.' + table for table in tables]
        return tables


class GridPointStrain:
    def __init__(self):
        # grid_point_strain_discontinuities: {}
        # grid_point_strains_volume_direct: {}
        # grid_point_strains_volume_principal: {}
        # grid_point_surface_strains: {}
        self.discontinuities = {}
        self.volume_direct = {}
        self.volume_principal = {}
        self.surface = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'discontinuities', 'volume_direct', 'volume_principal', 'surface',
        ]
        if include_class:
            return ['grid_point_strain.' + table for table in tables]
        return tables


class GridPointStress:
    def __init__(self):
        # grid_point_stresses_volume_direct: {}
        # grid_point_stresses_volume_principal: {}
        # grid_point_surface_stresses: {}
        # grid_point_stress_discontinuities: {}
        self.discontinuities = {}
        self.volume_direct = {}
        self.volume_principal = {}
        self.surface = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'discontinuities', 'volume_direct', 'volume_principal', 'surface',
        ]
        if include_class:
            return ['grid_point_stress.' + table for table in tables]
        return tables


class SuperelementResults:
    """
    Storage for superelement, CLA (NAS2CAM), and DRM1/DRM2 OP2 tables.

    Attributes
    ----------
    tree : np.ndarray | None
        ``(nse, 2)`` integer array from the ``SLIST`` table giving the
        superelement hierarchy: ``[seid, downstream_seid]`` (residual is
        ``[0, 0]``).
    summary : np.ndarray | None
        ``(nse, 7)`` integer array from record 1 of the ``EMAP`` table:
        ``[seid, bitpos, proc_order, downstream_seid, downstream_bitpos,
        primary_seid, se_type]``.
    downstream_boundary_grids : dict[int, np.ndarray]
        Mapping of upstream ``seid -> 1D int array`` of downstream boundary
        grid/SPOINT IDs, populated from ``EMAP`` or the ``DNIDS`` matrix
        (NX Nastran 2021+ alternative to ``EMAP``).
    uset : np.ndarray | None
        1D unsigned int array of Nastran DOF-set bitmasks from the most
        recently read ``USET`` / ``USETTAB`` table (bit 2 cleared for S-set
        DOFs).
    uset_list : list[np.ndarray]
        All ``USET`` / ``USETTAB`` arrays in file order (one per superelement
        in multi-SE OP2 files such as NAS2CAM).
    aset_maps : list[Matrix]
        All ``MAPS`` upstream-to-downstream A-set permutation/scale matrices
        in file order (also stored in ``op2.matrices['MAPS']``).
    bgpdt_list : list[BGPDT]
        All ``BGPDT`` / ``BGPDTS`` basic grid point definition tables in file
        order (one per superelement; ``op2_results.bgpdt`` holds the last one).
    drm_tables : dict[str, dict]
        DRM1/DRM2 DMAP data recovery tables keyed by table name:
          - ``'XYCDBDRS'`` : ``{'dr': 1D int array, 'drs': (n, 6) int array}``
          - ``'TOUGV1'``, ``'TOUGS1'``, ``'TOUGD1'``, ``'TOQGS1'``,
            ``'TOQGD1'``, ``'TOEFS1'``, ``'TOEFD1'``, ``'TOESS1'``,
            ``'TOESD1'`` : ``{'header', 'directory', 'dof_table', 'trailer'}``.
    tables : dict[str, dict]
        External superelement and data-recovery directory tables (``TUG1``,
        ``TEF1``, ``TES1``, ``TEE1``, ``TQMG1``, ``TUGD``, ``TUGF``,
        ``TEFD``, ``TEFF``, ``TESD``, ``TEED``, ``TQGD``, and DRM2 ``TO*``).
        Aliased by ``op2_results.superelement_tables`` for backward
        compatibility.
    """
    def __init__(self) -> None:
        #: (nse, 2) int array [seid, downstream_seid] from SLIST
        self.tree: Optional[np.ndarray] = None
        #: (nse, 7) int superelement summary array from EMAP
        self.summary: Optional[np.ndarray] = None
        #: {seid: downstream_boundary_grid_ids} from EMAP or DNIDS
        self.downstream_boundary_grids: dict[int, np.ndarray] = {}
        #: 1D uint DOF-set bitmask array from the last USET / USETTAB table
        self.uset: Optional[np.ndarray] = None
        #: all USET / USETTAB arrays in file order (one per SE)
        self.uset_list: list[np.ndarray] = []
        #: all MAPS upstream-to-downstream A-set matrices in file order
        self.aset_maps: list[Any] = []
        #: all BGPDT / BGPDTS objects in file order (one per SE)
        self.bgpdt_list: list[Any] = []
        #: DRM1/DRM2 request and directory tables (XYCDBDRS, TO*)
        self.drm_tables: dict[str, Any] = {}
        #: data recovery / OTM directory tables (TUG1, TUGD, TEFD, TO*, etc.)
        self.tables: dict[str, Any] = {}


class Results:
    """storage object for even more op2_results (see op2.op2_results)"""
    def __init__(self):
        self.eqexin = None
        self.gpdt = None
        self.bgpdt = None
        self.cddata = {}
        self.monitor1 = None
        self.monitor3 = None
        self.responses = Responses()
        self.trim = Trim()

        self.scalars = {}  # fake data
        self.separation_initial = {}
        self.separation_final = {}
        self.contact_slide_distance = {}
        self.glue_contact_slide_distance = {}
        self.contact_stress = {}
        self.contact_displacements = {}

        # bolts
        self.bolt_results = {}

        self.psds = PSDObjects()
        self.ato = AutoCorrelationObjects()
        self.psd = PowerSpectralDensityObjects()
        self.rms = RootMeansSquareObjects()
        self.no = NumberOfCrossingsObjects()
        self.crm = CumulativeRootMeansSquareObjects()

        self.acoustic = Acoustic()
        self.modal_contribution = ModalContribution()
        self.solution_set = SolutionSet()
        self.strength_ratio = StrengthRatio()
        self.failure_indices = FailureIndices('failure_indices')
        self.failure_indices_strain = FailureIndices('failure_indices_strain')
        self.force = Force()
        self.thermal_load = ThermalLoad()
        self.stress = Stress('stress')
        self.stressa = Stress('stressa')
        self.strain = Strain('strain')

        self.nonlinear = Nonlinear('nonlinear')
        # self.nonlinear_strain = NonlinearStress('nonlinear_strain')
        # self.nonlinear_force = Stress('nonlinear_force')

        self.elastic_strain = Strain('elastic_strain')
        self.plastic_strain = Strain('plastic_strain')
        self.thermal_strain = Strain('thermal_strain')
        self.creep_strain = Strain('creep_strain')

        self.grid_point_stress = GridPointStress()
        self.grid_point_strain = GridPointStrain()

        self.kinetic_energy = KineticEnergy()
        self.unit_kinetic_energy = UnitKineticEnergy()
        self.strain_energy = StrainEnergy()
        self.ROUGV1 = ROUGV1()   # relative disp/vel/acc/eigenvectors
        self.ROQGM1 = ROQGM1()   # relative mpc forces???

        self.RADEFFM = RADEFFM()  # eigenvectors

        self.RADCONS = RADCONS()  # eigenvectors
        self.RAFCONS = RAFCONS()  # force
        self.RASCONS = RASCONS()  # stress
        self.RAECONS = RAECONS()  # strain
        self.RAGCONS = RAGCONS()  # grid point forces
        self.RAPCONS = RAPCONS()  # composite stress
        self.RANCONS = RANCONS()  # strain energy
        self.RARCONS = RARCONS()  # spc force
        self.RAQCONS = RAQCONS()  # composite strain

        self.RADEATC = RADEATC()  # eigenvectors
        self.RAFEATC = RAFEATC()  # force
        self.RASEATC = RASEATC()  # stress
        self.RAEEATC = RAEEATC()  # strain
        self.RAGEATC = RAGEATC()  # grid point forces
        self.RAPEATC = RAPEATC()  # composite stress
        self.RANEATC = RANEATC()  # strain energy
        self.RAREATC = RAREATC()  # spc force
        self.RAQEATC = RAQEATC()  # composite strain
        self.srss = SRSS()
        self.abs = ABS()
        self.nrl = NRL()

        self.cstm = None
        self.trmbd = {}
        self.trmbu = {}
        self.vg_vf_response: dict[int, FlutterResponse] = {}
        self.se = SuperelementResults()
        self.superelement_tables = self.se.tables

    def _get_sum_objects_map(self):
        """what is this for?"""
        sum_objs = {
            'acoustic': self.acoustic,
            'responses': self.responses,
            'force': self.force,
            'thermal_load': self.thermal_load,
            'strain_energy': self.strain_energy,
            'kinetic_energy': self.kinetic_energy,
            'unit_kinetic_energy': self.unit_kinetic_energy,
            'stress': self.stress,
            'stressa': self.stressa,
            'strain': self.strain,
            'elastic_strain': self.elastic_strain,
            'plastic_strain': self.plastic_strain,
            'thermal_strain': self.thermal_strain,
            'creep_strain': self.creep_strain,
            'trim': self.trim,
            'nolinear': self.nonlinear,
            #self.ato,
            #self.psd,
            #self.rms,
            #self.no,
            #self.crm,
            #self.modal_contribution,
            #self.strength_ratio,
            #self.failure_indices,
            #self.solution_set,
            #self.ROUGV1,
            #self.RADEFFM,
            #self.RADCONS, self.RAFCONS, self.RASCONS, self.RAECONS, self.RAGCONS, self.RAPCONS, self.RANCONS,
            #self.RADEATC, self.RAFEATC, self.RASEATC, self.RAEEATC, self.RAGEATC, self.RAPEATC, self.RANEATC,
        }
        return sum_objs

    def _get_sum_objects(self) -> list[Any]:
        """these are the things that feed up"""
        sum_objs = [
            self.acoustic,
            self.responses,
            self.force, self.thermal_load,
            self.stress, self.strain,
            self.elastic_strain, self.plastic_strain, self.thermal_strain, self.creep_strain,
            self.stressa,
            self.kinetic_energy, self.unit_kinetic_energy, self.strain_energy,
            self.ato, self.psd, self.rms, self.no, self.crm,
            self.modal_contribution, self.strength_ratio, self.failure_indices, self.failure_indices_strain,
            self.solution_set,
            self.nonlinear,
            # self.nonlinear_stress, self.nonlinear_strain, self.nonlinear_force,
            self.grid_point_stress, self.grid_point_strain,

            self.ROUGV1, self.ROQGM1,
            self.RADEFFM,
            self.RADCONS, self.RAFCONS, self.RASCONS, self.RAECONS, self.RAGCONS, self.RAPCONS, self.RANCONS, self.RARCONS, self.RAQCONS,
            self.RADEATC, self.RAFEATC, self.RASEATC, self.RAEEATC, self.RAGEATC, self.RAPEATC, self.RANEATC, self.RAREATC, self.RAQEATC,

            self.srss, self.abs, self.nrl,
            # no dicts
            #self.cstm, self.trmbd, self.trmbu,
            #self.vg_vf_response,
            #self.superelement_tables,
            self.trim,
        ]
        return sum_objs

    def _get_base_objects_map(self) -> dict[str, Any]:
        """gets only the objects that are do not contain sub-objects"""
        base_names = [
            'eqexin', 'gpdt', 'bgpdt', 'psds', 'monitor1', 'monitor3',

            'scalars',
            'separation_initial', 'separation_final',
            'contact_slide_distance', 'glue_contact_slide_distance', 'contact_displacements',
            'superelement_tables',
            'cstm', 'trmbu', 'trmbd',
            'vg_vf_response',
        ]
        base_objs_map = {}
        for base_name in base_names:
            obj = getattr(self, base_name)
            if obj:
                base_objs_map[base_name] = obj
        return base_objs_map

    def get_table_types(self) -> list[str]:
        """combines all the table_types from all objects and sub-objects"""
        base = [
            'eqexin', 'gpdt', 'bgpdt', 'psds', 'monitor1', 'monitor3',
            'cddata',

            'scalars',
            'separation_initial', 'separation_final',
            'contact_slide_distance', 'glue_contact_slide_distance', 'contact_displacements',
            'bolt_results',
            'superelement_tables',
            # no dicts?
            #'cstm', 'trmbu', 'trmbd',
            'vg_vf_response',
        ]
        sum_objs = self._get_sum_objects()
        for objs in sum_objs:
            base.extend(objs.get_table_types())
        return base

    def __repr__(self):
        msg = 'Results:\n'

        # all these objects have data
        base_obj_map = self._get_base_objects_map()
        sum_obj_map = self._get_sum_objects_map()

        for key, obj in base_obj_map.items():
            msg += f'  {key}\n'

        for key, obj in sum_obj_map.items():
            sub_results = obj.get_table_types()

            msgi = ''
            for sub_result in sub_results:
                unused_base, sub_result2 = sub_result.split('.')
                res = getattr(obj, sub_result2)
                if res is None or res == {}:
                    continue
                msgi += f'    {sub_result2}\n'
                #msg += f'  {key}\n'
            if msgi:
                msg += f'  {key}:\n'
                msg += msgi
        return msg


class Load:
    def __len__(self) -> int:
        names = self.get_table_types(include_class=False)
        length = sum((len(getattr(self, name)) for name in names))
        return length

    def get_table_types(self, include_class: bool=True):
        raise NotImplementedError('get_table_types')


class Trim(Load):
    def __init__(self):
        super().__init__()
        self.derivatives: dict[int, TrimDerivatives] = {}
        # self.hinge_moments = {}
        self.hinge_moment_derivatives: dict[int, HingeMomentDerivatives] = {}
        self.control_surface_position_hinge_moment: dict[int, ControlSurfacePositionHingeMoment] = {}
        self.variables: dict[int, TrimVaribles] = {}
        self.aero_pressure: dict[int, AeroPressure] = {}
        self.aero_force: dict[int, AeroForce] = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            # derivatives are first b/c they are used to calculate
            # the trim state (variables)
            'derivatives',
            'variables',
            'hinge_moment_derivatives',
            'control_surface_position_hinge_moment',
            #'hinge_moments',
            'aero_pressure', 'aero_force',
        ]
        if include_class:
            return ['trim.' + table for table in tables]
        return tables


class SolutionSet(Load):
    def __init__(self):
        super().__init__()
        self.displacements = {}
        self.velocities = {}
        self.accelerations = {}
        self.eigenvectors = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'displacements', 'velocities', 'accelerations', 'eigenvectors',
        ]
        if include_class:
            return ['solution_set.' + table for table in tables]
        return tables


class Acoustic(Load):
    """
    NX acoustic results; see pyNastran.op2.tables.acoustic.oac for the
    table -> attribute map
    """
    def __init__(self):
        super().__init__()
        self.displacements = {}
        self.velocity = {}
        self.intensity = {}
        self.power = {}
        self.incident_power = {}
        self.transmitted_power = {}
        self.transmission_loss = {}
        self.power_psd = {}
        self.erp = {}
        self.erp_element = {}
        self.panel_contributions = {}
        self.grid_contributions = {}
        self.reciprocal_panel_contributions = {}
        self.fluid_modal_contributions = {}

        # FEMAO diagnostics (not subcase results)
        self.coupling_quality = None     # OACCQ
        self.femao_max_frequency = None  # OEFMXORD
        self.femao_performance = None    # OACPERF

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'displacements',
            'velocity', 'intensity',
            'power', 'incident_power', 'transmitted_power', 'transmission_loss',
            'power_psd',
            'erp', 'erp_element',
            'panel_contributions', 'grid_contributions',
            'reciprocal_panel_contributions', 'fluid_modal_contributions',
        ]
        if include_class:
            return ['acoustic.' + table for table in tables]
        return tables


class ModalContribution:
    def __init__(self):
        self.displacements = {}

        self.celas1_stress = {}
        self.celas2_stress = {}
        self.celas3_stress = {}
        self.celas4_stress = {}

        self.celas1_strain = {}
        self.celas2_strain = {}
        self.celas3_strain = {}
        self.celas4_strain = {}

        self.crod_stress = {}
        self.conrod_stress = {}
        self.ctube_stress = {}
        self.crod_strain = {}
        self.conrod_strain = {}
        self.ctube_strain = {}

        self.cbend_stress = {}

        self.ctetra_stress = {}
        self.cpenta_stress = {}
        self.chexa_stress = {}
        self.cpyram_stress = {}

        self.ctetra_strain = {}
        self.cpenta_strain = {}
        self.chexa_strain = {}
        self.cpyram_strain = {}

        self.cbar_stress = {}
        self.cbar_strain = {}
        self.cbeam_stress = {}
        self.cbeam_strain = {}

        self.ctria3_stress = {}
        self.ctria6_stress = {}
        self.cquad4_stress = {}
        self.cquad8_stress = {}
        self.cquadr_stress = {}
        self.ctriar_stress = {}

        self.ctria3_strain = {}
        self.ctria6_strain = {}
        self.cquad4_strain = {}
        self.cquad8_strain = {}
        self.cquadr_strain = {}
        self.ctriar_strain = {}

        self.cquad4_composite_stress = {}
        self.cquad8_composite_stress = {}
        self.cquadr_composite_stress = {}
        self.ctria3_composite_stress = {}
        self.ctria6_composite_stress = {}
        self.ctriar_composite_stress = {}

        self.cquad4_composite_strain = {}
        self.cquad8_composite_strain = {}
        self.cquadr_composite_strain = {}
        self.ctria3_composite_strain = {}
        self.ctria6_composite_strain = {}
        self.ctriar_composite_strain = {}

        self.cshear_stress = {}
        self.cshear_strain = {}
        self.cshear_force = {}
        self.cbush_stress = {}
        self.cbush_strain = {}
        self.cbush1d_stress_strain = {}
        self.cbend_strain = {}

    def get_h5_nodal_tables(self, nodal_dicts) -> None:
        split_table_by_type(nodal_dicts, self.displacements,
                            'DISPLACEMENT', 'DISPLACEMENT_CPLX', 'DISPLACEMENT_RANDOM')

    def get_h5_elemental_tables(self, elemental_dicts) -> None:
        split_table_by_type(elemental_dicts, self.crod_strain,
                            ('STRAIN', 'ROD'), ('STRAIN', 'ROD_CPLX'), ('STRAIN', 'ROD_RANDOM'))
        split_table_by_type(elemental_dicts, self.crod_stress,
                            ('STRESS', 'ROD'), ('STRESS', 'ROD_CPLX'), ('STRESS', 'ROD_RANDOM'))

        split_table_by_type(elemental_dicts, self.ctube_strain,
                            ('STRAIN', 'TUBE'), ('STRAIN', 'TUBE_CPLX'), ('STRAIN', 'TUBE_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctube_stress,
                            ('STRESS', 'TUBE'), ('STRESS', 'TUBE_CPLX'), ('STRESS', 'TUBE_RANDOM'))

        split_table_by_type(elemental_dicts, self.conrod_strain,
                            ('STRAIN', 'CONROD'), ('STRAIN', 'CONROD_CPLX'), ('STRAIN', 'CONROD_RANDOM'))
        split_table_by_type(elemental_dicts, self.conrod_stress,
                            ('STRESS', 'CONROD'), ('STRESS', 'CONROD_CPLX'), ('STRESS', 'CONROD_RANDOM'))

        # only tested for complex
        split_table_by_type(elemental_dicts, self.celas1_strain,
                            ('STRAIN', 'ELAS1_COMP'), ('STRAIN', 'ELAS1_CPLX'), ('STRAIN', 'ELAS1_RANDOM'))
        split_table_by_type(elemental_dicts, self.celas2_strain,
                            ('STRAIN', 'ELAS2_COMP'), ('STRAIN', 'ELAS2_CPLX'), ('STRAIN', 'ELAS2_RANDOM'))
        split_table_by_type(elemental_dicts, self.celas3_strain,
                            ('STRAIN', 'ELAS3_COMP'), ('STRAIN', 'ELAS3_CPLX'), ('STRAIN', 'ELAS3_RANDOM'))
        split_table_by_type(elemental_dicts, self.celas4_strain,
                            ('STRAIN', 'ELAS4_COMP'), ('STRAIN', 'ELAS4_CPLX'), ('STRAIN', 'ELAS4_RANDOM'))

        # split_table_by_type(elemental_dicts, self.cbar_strain,
        #                     ('STRAIN', 'BAR'), ('STRAIN', 'BAR_CPLX'), ('STRAIN', 'BAR_RANDOM'))
        split_table_by_type(elemental_dicts, self.cbeam_strain,
                            ('STRAIN', 'BEAM'), ('STRAIN', 'BEAM_CPLX'), ('STRAIN', 'BEAM_RANDOM'))

        # split_table_by_type(elemental_dicts, self.cdamp1_strain,
        #                     ('STRAIN', 'DAMP1_COMP'), ('STRAIN', 'DAMP1_CPLX'), ('STRAIN', 'DAMP1_RANDOM'))
        # split_table_by_type(elemental_dicts, self.ctria3_composite_strain,
        #                     ('STRAIN', 'TRIA3_COMP'), ('STRAIN', 'TRIA3_COMP_CPLX'), ('STRAIN', 'TRIA3_COMP_RANDOM'))

        split_table_by_type(elemental_dicts, self.ctria3_composite_strain,
                            ('STRAIN', 'TRIA3_COMP'), ('STRAIN', 'TRIA3_COMP_CPLX'), ('STRAIN', 'TRIA3_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctria6_composite_strain,
                            ('STRAIN', 'TRIA6_COMP'), ('STRAIN', 'TRIA6_COMP_CPLX'), ('STRAIN', 'TRIA6_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctriar_composite_strain,
                                    ('STRAIN', 'TRIAR_COMP'), ('STRAIN', 'TRIAR_COMP_CPLX'), ('STRAIN', 'TRIAR_COMP_RANDOM'))

        split_table_by_type(elemental_dicts, self.cquad4_composite_strain,
                            ('STRAIN', 'QUAD4_COMP'), ('STRAIN', 'QUAD4_COMP_CPLX'), ('STRAIN', 'QUAD4_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquad8_composite_strain,
                            ('STRAIN', 'QUAD8_COMP'), ('STRAIN', 'QUAD8_COMP_CPLX'), ('STRAIN', 'QUAD8_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquadr_composite_strain,
                            ('STRAIN', 'QUADR_COMP'), ('STRAIN', 'QUADR_COMP_CPLX'), ('STRAIN', 'QUADR_COMP_RANDOM'))

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'displacements',  # 'velocities', 'accelerations',
            #'load_vectors', 'spc_forces', 'mpc_forces',

            #'celas1_force', 'celas2_force', 'celas3_force', 'celas4_force',
            #'crod_force', 'conrod_force', 'ctube_force',
            #'cbar_force', 'cbeam_force',
            #'cquad4_force', 'cquad8_force', 'cquadr_force',
            #'ctria3_force', 'ctria6_force', 'ctriar_force',

            'celas1_stress', 'celas2_stress', 'celas3_stress', 'celas4_stress',
            'crod_stress', 'conrod_stress', 'ctube_stress',
            'cbar_stress', 'cbeam_stress',
            'ctria3_stress', 'ctriar_stress', 'ctria6_stress',
            'cquadr_stress', 'cquad4_stress', 'cquad8_stress',
            'ctetra_stress', 'cpenta_stress', 'chexa_stress', 'cpyram_stress',

            'celas1_strain', 'celas2_strain', 'celas3_strain', 'celas4_strain',
            'crod_strain', 'conrod_strain', 'ctube_strain',
            'cbar_strain', 'cbeam_strain',
            'ctria3_strain', 'ctriar_strain', 'ctria6_strain',
            'cquadr_strain', 'cquad4_strain', 'cquad8_strain',
            'ctetra_strain', 'cpenta_strain', 'chexa_strain', 'cpyram_strain',

            'cbend_stress', 'cbend_strain',  # 'cbend_force',
            'cbush_stress', 'cbush_strain', 'cbush1d_stress_strain',
            'cshear_stress', 'cshear_strain', 'cshear_force',

            'cquad4_composite_stress', 'cquad8_composite_stress', 'cquadr_composite_stress',
            'ctria3_composite_stress', 'ctria6_composite_stress', 'ctriar_composite_stress',

            'cquad4_composite_strain', 'cquad8_composite_strain', 'cquadr_composite_strain',
            'ctria3_composite_strain', 'ctria6_composite_strain', 'ctriar_composite_strain',

            #'cbush_force',
            #'cdamp1_force', 'cdamp2_force', 'cdamp3_force', 'cdamp4_force',
            #'cvisc_force',
        ]
        if include_class:
            return ['modal_contribution.' + table for table in tables]
        return tables


class StrengthRatio:
    def __init__(self):
        self.cquad4_composite_stress = {}
        self.cquad8_composite_stress = {}
        self.cquadr_composite_stress = {}
        self.ctria3_composite_stress = {}
        self.ctria6_composite_stress = {}
        self.ctriar_composite_stress = {}

        self.cquad4_composite_strain = {}
        self.cquad8_composite_strain = {}
        self.cquadr_composite_strain = {}
        self.ctria3_composite_strain = {}
        self.ctria6_composite_strain = {}
        self.ctriar_composite_strain = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'cquad4_composite_stress', 'cquad8_composite_stress', 'cquadr_composite_stress',
            'ctria3_composite_stress', 'ctria6_composite_stress', 'ctriar_composite_stress',

            'cquad4_composite_strain', 'cquad8_composite_strain', 'cquadr_composite_strain',
            'ctria3_composite_strain', 'ctria6_composite_strain', 'ctriar_composite_strain',
        ]
        if include_class:
            return ['strength_ratio.' + table for table in tables]
        return tables


class FailureIndices:
    def __init__(self, name: str='failure_indices'):
        self.name = name
        self.cquad4_composite_force = {}
        self.cquad8_composite_force = {}
        self.cquadr_composite_force = {}
        self.ctria3_composite_force = {}
        self.ctria6_composite_force = {}
        self.ctriar_composite_force = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'cquad4_composite_force',
            'cquad8_composite_force',
            'cquadr_composite_force',
            'ctria3_composite_force',
            'ctria6_composite_force',
            'ctriar_composite_force',
        ]
        if include_class:
            return [f'{self.name}.{table}' for table in tables]
        return tables


class Force(Load):
    def __init__(self):
        super().__init__()
        self.celas1_force = {}
        self.celas2_force = {}
        self.celas3_force = {}
        self.celas4_force = {}

        self.cdamp1_force = {}
        self.cdamp2_force = {}
        self.cdamp3_force = {}
        self.cdamp4_force = {}

        self.crod_force = {}
        self.conrod_force = {}
        self.ctube_force = {}

        self.cbeam_force = {}
        self.cbar_force = {}
        self.cbar_force_10nodes = {}
        self.cbend_force = {}

        self.ctria3_force = {}
        self.ctria6_force = {}
        self.ctriar_force = {}
        self.cquad4_force = {}
        self.cquad8_force = {}
        self.cquadr_force = {}

        self.cvisc_force = {}
        self.cgap_force = {}
        self.cbear_force = {}
        self.cbush_force: dict[Any, RealCBushForceArray] = {}
        self.cfast_force = {}
        self.cweld_force = {}
        self.cvisc_force = {}

        self.cshear_force = {}
        self.cconeax_force = {}

        # solidPressureForces
        self.chexa_pressure_force = {}
        self.cpenta_pressure_force = {}
        self.ctetra_pressure_force = {}
        self.cpyram_pressure_force = {}

    def get_h5_elemental_tables(self, elemental_dicts) -> None:
        # only tested for real
        split_table_by_type(elemental_dicts, self.crod_force,
                            ('ELEMENT_FORCE', 'ROD'), ('ELEMENT_FORCE', 'ROD_CPLX'), ('ELEMENT_FORCE', 'ROD_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctube_force,
                            ('ELEMENT_FORCE', 'TUBE'), ('ELEMENT_FORCE', 'TUBE_CPLX'), ('ELEMENT_FORCE', 'TUBE_RANDOM'))
        split_table_by_type(elemental_dicts, self.conrod_force,
                            ('ELEMENT_FORCE', 'CONROD'), ('ELEMENT_FORCE', 'CONROD_CPLX'), ('ELEMENT_FORCE', 'CONROD_RANDOM'))
        split_table_by_type(elemental_dicts, self.cvisc_force,
                            ('ELEMENT_FORCE', 'VISC'), ('ELEMENT_FORCE', 'VISC_CPLX'), ('ELEMENT_FORCE', 'VISC_RANDOM'))

        split_table_by_type(elemental_dicts, self.celas1_force,
                            ('ELEMENT_FORCE', 'ELAS1'), ('ELEMENT_FORCE', 'ELAS1_CPLX'), ('ELEMENT_FORCE', 'ELAS1_RANDOM'))
        split_table_by_type(elemental_dicts, self.celas2_force,
                            ('ELEMENT_FORCE', 'ELAS2'), ('ELEMENT_FORCE', 'ELAS2_CPLX'), ('ELEMENT_FORCE', 'ELAS2_RANDOM'))
        split_table_by_type(elemental_dicts, self.celas3_force,
                            ('ELEMENT_FORCE', 'ELAS3'), ('ELEMENT_FORCE', 'ELAS3_CPLX'), ('ELEMENT_FORCE', 'ELAS3_RANDOM'))
        split_table_by_type(elemental_dicts, self.celas4_force,
                            ('ELEMENT_FORCE', 'ELAS4'), ('ELEMENT_FORCE', 'ELAS4_CPLX'), ('ELEMENT_FORCE', 'ELAS4_RANDOM'))

        split_table_by_type(elemental_dicts, self.cdamp1_force,
                            ('ELEMENT_FORCE', 'DAMP1'), ('ELEMENT_FORCE', 'DAMP1_CPLX'), ('ELEMENT_FORCE', 'ELAS1_RANDOM'))
        split_table_by_type(elemental_dicts, self.cdamp2_force,
                            ('ELEMENT_FORCE', 'DAMP2'), ('ELEMENT_FORCE', 'DAMP2_CPLX'), ('ELEMENT_FORCE', 'DAMP2_RANDOM'))
        split_table_by_type(elemental_dicts, self.cdamp3_force,
                            ('ELEMENT_FORCE', 'DAMP3'), ('ELEMENT_FORCE', 'DAMP3_CPLX'), ('ELEMENT_FORCE', 'DAMP3_RANDOM'))
        split_table_by_type(elemental_dicts, self.cdamp4_force,
                            ('ELEMENT_FORCE', 'DAMP4'), ('ELEMENT_FORCE', 'DAMP4_CPLX'), ('ELEMENT_FORCE', 'DAMP4_RANDOM'))

        split_table_by_type(elemental_dicts, self.ctria3_force,
                            ('ELEMENT_FORCE', 'TRIA3'), ('ELEMENT_FORCE', 'TRIA3_CPLX'), ('ELEMENT_FORCE', 'TRIA3_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctria6_force,
                            ('ELEMENT_FORCE', 'TRIA6'), ('ELEMENT_FORCE', 'TRIA6_CPLX'), ('ELEMENT_FORCE', 'TRIA6_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctriar_force,
                                    ('ELEMENT_FORCE', 'TRIAR'), ('ELEMENT_FORCE', 'TRIAR_CPLX'), ('ELEMENT_FORCE', 'TRIAR_RANDOM'))

        split_table_by_type(elemental_dicts, self.cquad4_force,
                            ('ELEMENT_FORCE', 'QUAD4'), ('ELEMENT_FORCE', 'QUAD4_CPLX'), ('ELEMENT_FORCE', 'QUAD4_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquad8_force,
                            ('ELEMENT_FORCE', 'QUAD8'), ('ELEMENT_FORCE', 'QUAD8_CPLX'), ('ELEMENT_FORCE', 'QUAD8_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquadr_force,
                            ('ELEMENT_FORCE', 'QUADR'), ('ELEMENT_FORCE', 'QUADR_CPLX'), ('ELEMENT_FORCE', 'QUADR_RANDOM'))


    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            # 0d
            'celas1_force', 'celas2_force', 'celas3_force', 'celas4_force',
            'cdamp1_force', 'cdamp2_force', 'cdamp3_force', 'cdamp4_force',
            'cvisc_force', 'cgap_force', 'cbush_force', 'cconeax_force',

            # 1d
            'crod_force', 'conrod_force', 'ctube_force',
            'cbar_force', 'cbeam_force', 'cbend_force', 'cbar_force_10nodes',
            'cfast_force', 'cweld_force', 'cbear_force',

            # 2d
            'ctria3_force', 'ctria6_force', 'ctriar_force',
            'cquad4_force', 'cquad8_force', 'cquadr_force',
            'cshear_force',

            # solid pressure forces
            'chexa_pressure_force', 'cpenta_pressure_force',
            'ctetra_pressure_force', 'cpyram_pressure_force',
        ]
        if include_class:
            return ['force.' + table for table in tables]
        return tables


class ThermalLoad(Load):
    def __init__(self):
        super().__init__()
        #OEF - Fluxes - tCode=4 thermal=1
        self.conv_thermal_load = {}

        #self.thermalLoad_CHBDY = {}
        self.chbdye_thermal_load = {}
        self.chbdyg_thermal_load = {}
        self.chbdyp_thermal_load = {}
        self.chbdye_thermal_load_flux = {}
        self.chbdyg_thermal_load_flux = {}
        self.chbdyp_thermal_load_flux = {}

        #self.thermalLoad_1D
        self.crod_thermal_load = {}
        self.cbeam_thermal_load = {}
        self.ctube_thermal_load = {}
        self.conrod_thermal_load = {}
        self.cbar_thermal_load = {}
        self.cbend_thermal_load = {}
        self.crod_thermal_load_flux = {}
        self.cbeam_thermal_load_flux = {}
        self.ctube_thermal_load_flux = {}
        self.conrod_thermal_load_flux = {}
        self.cbar_thermal_load_flux = {}
        self.cbend_thermal_load_flux = {}

        #self.thermalLoad_2D_3D
        self.cquad4_thermal_load = {}
        self.ctriax6_thermal_load = {}
        self.cquad8_thermal_load = {}
        self.ctria3_thermal_load = {}
        self.ctria6_thermal_load = {}
        self.ctetra_thermal_load = {}
        self.chexa_thermal_load = {}
        self.cpenta_thermal_load = {}
        self.cpyram_thermal_load = {}

        self.cquad4_thermal_load_flux = {}
        self.ctriax6_thermal_load_flux = {}
        self.cquad8_thermal_load_flux = {}
        self.ctria3_thermal_load_flux = {}
        self.ctria6_thermal_load_flux = {}
        self.ctetra_thermal_load_flux = {}
        self.chexa_thermal_load_flux = {}
        self.cpenta_thermal_load_flux = {}
        self.cpyram_thermal_load_flux = {}
        #self.temperatureForces = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            'conv_thermal_load',
            # flux
            'chbdye_thermal_load',
            'chbdyg_thermal_load',
            'chbdyp_thermal_load',
            'chbdye_thermal_load_flux',
            'chbdyg_thermal_load_flux',
            'chbdyp_thermal_load_flux',

            # 1D
            'crod_thermal_load',
            'cbeam_thermal_load',
            'ctube_thermal_load',
            'conrod_thermal_load',
            'cbar_thermal_load',
            'cbend_thermal_load',
            'crod_thermal_load_flux',
            'cbeam_thermal_load_flux',
            'ctube_thermal_load_flux',
            'conrod_thermal_load_flux',
            'cbar_thermal_load_flux',
            'cbend_thermal_load_flux',

            #self.thermalLoad_2D_3D
            'cquad4_thermal_load',
            'ctriax6_thermal_load',
            'cquad8_thermal_load',
            'ctria3_thermal_load',
            'ctria6_thermal_load',
            'ctetra_thermal_load',
            'chexa_thermal_load',
            'cpenta_thermal_load',
            'cpyram_thermal_load',

            # 2d/3d
            'cquad4_thermal_load_flux',
            'ctriax6_thermal_load_flux',
            'cquad8_thermal_load_flux',
            'ctria3_thermal_load_flux',
            'ctria6_thermal_load_flux',
            'ctetra_thermal_load_flux',
            'chexa_thermal_load_flux',
            'cpenta_thermal_load_flux',
            'cpyram_thermal_load_flux',
        ]
        if include_class:
            return ['thermal_load.' + table for table in tables]
        return tables


class Stress:
    def __init__(self, word: str):
        """word : str
            'stress', 'stressa'
        """
        self.word = word
        self.celas1_stress = {}
        self.celas2_stress = {}
        self.celas3_stress = {}
        self.celas4_stress = {}

        # rods
        self.crod_stress = {}
        self.conrod_stress = {}
        self.ctube_stress = {}

        # bars/beams
        self.cbar_stress = {}
        self.cbar_stress_10nodes = {}
        self.cbeam_stress = {}
        self.cbend_stress = {}

        # other 1d/2d
        self.cshear_stress = {}
        self.cweld_stress = {}
        self.cfast_stress = {}
        self.cbush_stress = {}

        # shells
        self.ctria3_stress = {}
        self.ctria6_stress = {}
        self.cquad4_stress = {}
        self.cquad8_stress = {}
        self.cquadr_stress = {}
        self.ctriar_stress = {}

        self.cquad4_composite_stress = {}
        self.cquad8_composite_stress = {}
        self.cquadr_composite_stress = {}
        self.ctria3_composite_stress = {}
        self.ctria6_composite_stress = {}
        self.ctriar_composite_stress = {}

        self.cplstn3_stress = {}
        self.cplstn4_stress = {}
        self.cplstn6_stress = {}
        self.cplstn8_stress = {}

        self.cplsts3_stress = {}
        self.cplsts4_stress = {}
        self.cplsts6_stress = {}
        self.cplsts8_stress = {}

        # solids
        self.ctetra_stress = {}
        self.cpenta_stress = {}
        self.chexa_stress = {}
        self.cpyram_stress = {}

        # 269, 270
        self.chexa_composite_stress = {}
        self.cpenta_composite_stress = {}

        #: OES - CTRIAX6
        self.ctriax_stress = {}

        # bushing
        self.cbush1d_stress_strain = {}
        self.hyperelastic_cquad4_stress = {}
        self.hyperelastic_cquad_stress = {}
        self.hyperelastic_cquadx4_stress = {}
        self.hyperelastic_cquadx_stress = {}
        self.hyperelastic_ctria3_stress = {}
        self.hyperelastic_ctria_stress = {}
        self.hyperelastic_ctriax3_stress = {}
        self.hyperelastic_ctriax_stress = {}
        self.hyperelastic_chexa_stress = {}
        self.hyperelastic_cpenta6_stress = {}
        self.hyperelastic_cpenta_stress = {}
        self.hyperelastic_ctetra4_stress = {}
        self.hyperelastic_ctetra_stress = {}

    def get_h5_elemental_tables(self, elemental_dicts) -> None:
        split_table_by_type(elemental_dicts, self.crod_stress,
                            ('STRESS', 'ROD'), ('STRESS', 'ROD_CPLX'), ('STRESS', 'ROD_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctube_stress,
                            ('STRESS', 'TUBE'), ('STRESS', 'TUBE_CPLX'), ('STRESS', 'TUBE_RANDOM'))
        split_table_by_type(elemental_dicts, self.conrod_stress,
                            ('STRESS', 'CONROD'), ('STRESS', 'CONROD_CPLX'), ('STRESS', 'CONROD_RANDOM'))

        # split_table_by_type(elemental_dicts, self.cbar_stress,
        #                     ('STRESS', 'BAR'), ('STRESS', 'BAR_CPLX'), ('STRESS', 'BAR_RANDOM'))
        split_table_by_type(elemental_dicts, self.cbeam_stress,
                            ('STRESS', 'BEAM'), ('STRESS', 'BEAM_CPLX'), ('STRESS', 'BEAM_RANDOM'))

        split_table_by_type(elemental_dicts, self.ctria3_stress,
                            ('STRESS', 'TRIA3'), ('STRESS', 'TRIA3_CPLX'), ('STRESS', 'TRIA3_RANDOM'))
        # special tables b/c element type 33 and 144 are in the same table
        split_quad_table_by_type(elemental_dicts,
                                 self.cquad4_stress, 'STRESS', 'QUAD')

        split_table_by_type(elemental_dicts, self.ctria3_composite_stress,
                            ('STRESS', 'TRIA3_COMP'), ('STRESS', 'TRIA3_COMP_CPLX'), ('STRESS', 'TRIA3_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctria6_composite_stress,
                            ('STRESS', 'TRIA6_COMP'), ('STRESS', 'TRIA6_COMP_CPLX'), ('STRESS', 'TRIA6_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctriar_composite_stress,
                            ('STRESS', 'TRIAR_COMP'), ('STRESS', 'TRIAR_COMP_CPLX'), ('STRESS', 'TRIAR_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquad4_composite_stress,
                            ('STRESS', 'QUAD4_COMP'), ('STRESS', 'QUAD4_COMP_CPLX'), ('STRESS', 'QUAD4_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquad8_composite_stress,
                            ('STRESS', 'QUAD8_COMP'), ('STRESS', 'QUAD8_COMP_CPLX'), ('STRESS', 'QUAD8_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquadr_composite_stress,
                            ('STRESS', 'QUADR_COMP'), ('STRESS', 'QUADR_COMP_CPLX'), ('STRESS', 'QUADR_COMP_RANDOM'))

        split_table_by_type(elemental_dicts, self.ctetra_stress,
                            ('STRESS', 'TETRA'), ('STRESS', 'TETRA_CPLX'), ('STRESS', 'TETRA_RANDOM'))
        split_table_by_type(elemental_dicts, self.chexa_stress,
                            ('STRESS', 'HEXA'), ('STRESS', 'HEXA_CPLX'), ('STRESS', 'HEXA_RANDOM'))
        split_table_by_type(elemental_dicts, self.cpenta_stress,
                            ('STRESS', 'PENTA'), ('STRESS', 'PENTA_CPLX'), ('STRESS', 'PENTA_RANDOM'))

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            # OES - CELAS1/CELAS2/CELAS3/CELAS4 stress
            'celas1_stress', 'celas2_stress', 'celas3_stress', 'celas4_stress',

            # OES - isotropic CTETRA/CHEXA/CPENTA stress
            'ctetra_stress', 'cpenta_stress', 'chexa_stress', 'cpyram_stress',

            'chexa_composite_stress', 'cpenta_composite_stress',

            # OES - isotropic CROD/CONROD/CTUBE stress/strain
            'crod_stress', 'conrod_stress', 'ctube_stress',

            # OES - isotropic CBAR stress/strain
            'cbar_stress',
            'cbar_stress_10nodes',

            # OES - isotropic CBEAM stress/strain
            'cbeam_stress',

            # CBEND - isotropic CBEAM stress/strain
            'cbend_stress',  # 'cbend_force',

            # OES - isotropic CTRIA3/CQUAD4 stress/strain
            'ctria3_stress', 'ctriar_stress', 'ctria6_stress',
            'cquadr_stress', 'cquad4_stress', 'cquad8_stress',
            'ctriax_stress',
            # OES - CTRIAX6
            'cbush_stress',

            # OES - composite CTRIA3/CQUAD4 stress/strain
            'cquad4_composite_stress', 'cquad8_composite_stress', 'cquadr_composite_stress',
            'ctria3_composite_stress', 'ctria6_composite_stress', 'ctriar_composite_stress',

            # OES - CSHEAR stress/strain
            'cshear_stress',

            'cplstn3_stress', 'cplstn4_stress', 'cplstn6_stress', 'cplstn8_stress',
            'cplsts3_stress', 'cplsts4_stress', 'cplsts6_stress', 'cplsts8_stress',

            'cweld_stress',
            'cfast_stress',
            'cbush1d_stress_strain',
            'hyperelastic_cquad4_stress', 'hyperelastic_cquad_stress',
            'hyperelastic_cquadx4_stress', 'hyperelastic_cquadx_stress',
            'hyperelastic_ctria3_stress', 'hyperelastic_ctria_stress',
            'hyperelastic_ctriax3_stress', 'hyperelastic_ctriax_stress',
            'hyperelastic_chexa_stress', 'hyperelastic_cpenta6_stress',
            'hyperelastic_cpenta_stress', 'hyperelastic_ctetra4_stress',
            'hyperelastic_ctetra_stress',
        ]
        if include_class:
            return [f'{self.word}.' + table for table in tables]
        return tables


class Strain:
    def __init__(self, word: str):
        self.word = word
        # springs
        self.celas1_strain = {}
        self.celas2_strain = {}
        self.celas3_strain = {}
        self.celas4_strain = {}

        # rods
        self.crod_strain = {}
        self.conrod_strain = {}
        self.ctube_strain = {}

        # bars/beams
        self.cbar_strain = {}
        self.cbar_strain_10nodes = {}
        self.cbeam_strain = {}
        self.cbend_strain = {}

        # other 1d
        self.cbush_strain = {}
        self.cfast_strain = {}
        self.cweld_strain = {}
        self.cshear_strain = {}

        # shells
        self.ctria3_strain = {}
        self.ctria6_strain = {}
        self.cquad4_strain = {}
        self.cquad8_strain = {}
        self.cquadr_strain = {}
        self.ctriar_strain = {}

        self.cquad4_composite_strain = {}
        self.cquad8_composite_strain = {}
        self.cquadr_composite_strain = {}
        self.ctria3_composite_strain = {}
        self.ctria6_composite_strain = {}
        self.ctriar_composite_strain = {}

        self.cplstn3_strain = {}
        self.cplstn4_strain = {}
        self.cplstn6_strain = {}
        self.cplstn8_strain = {}

        self.cplsts3_strain = {}
        self.cplsts4_strain = {}
        self.cplsts6_strain = {}
        self.cplsts8_strain = {}

        # solids
        self.ctetra_strain = {}
        self.cpenta_strain = {}
        self.chexa_strain = {}
        self.cpyram_strain = {}

        # 269, 270
        self.chexa_composite_strain = {}
        self.cpenta_composite_strain = {}

        #: OES - CTRIAX6
        self.ctriax_strain = {}
        self.ctriax6_strain = {}

        self.hyperelastic_cquad4_strain = {}
        self.hyperelastic_cquad_strain = {}
        self.hyperelastic_cquadx4_strain = {}
        self.hyperelastic_cquadx_strain = {}
        self.hyperelastic_ctria3_strain = {}
        self.hyperelastic_ctria_strain = {}
        self.hyperelastic_ctriax3_strain = {}
        self.hyperelastic_ctriax_strain = {}

    def get_h5_elemental_tables(self, elemental_dicts) -> None:
        # only tested for real
        split_table_by_type(elemental_dicts, self.ctube_strain,
                            ('STRAIN', 'TUBE'), ('STRAIN', 'TUBE_CPLX'), ('STRAIN', 'TUBE_RANDOM'))
        split_table_by_type(elemental_dicts, self.conrod_strain,
                            ('STRAIN', 'CONROD'), ('STRAIN', 'CONROD_CPLX'), ('STRAIN', 'CONROD_RANDOM'))
        split_table_by_type(elemental_dicts, self.crod_strain,
                            ('STRAIN', 'ROD'), ('STRAIN', 'ROD_CPLX'), ('STRAIN', 'ROD_RANDOM'))

        split_table_by_type(elemental_dicts, self.ctetra_strain,
                            ('STRAIN', 'TETRA'), ('STRAIN', 'TETRA_CPLX'), ('STRAIN', 'TETRA_RANDOM'))
        split_table_by_type(elemental_dicts, self.chexa_strain,
                            ('STRAIN', 'HEXA'), ('STRAIN', 'HEXA_CPLX'), ('STRAIN', 'HEXA_RANDOM'))
        split_table_by_type(elemental_dicts, self.cpenta_strain,
                            ('STRAIN', 'PENTA'), ('STRAIN', 'PENTA_CPLX'), ('STRAIN', 'PENTA_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctria3_strain,
                            ('STRAIN', 'TRIA3'), ('STRAIN', 'TRIA3_CPLX'), ('STRAIN', 'TRIA3_RANDOM'))

        # special tables b/c element type 33 and 144 are in the same table
        split_quad_table_by_type(elemental_dicts,
                                 self.cquad4_strain, 'STRAIN', 'QUAD')

        # split_table_by_type(elemental_dicts, stress.cquad4_stress,
        #                     ('STRESS', 'QUAD4'), ('STRESS', 'QUAD4_CPLX'), ('STRESS', 'QUAD4_RANDOM'))
        # split_table_by_type(elemental_dicts, strain.cquad4_strain,
        #                     ('STRAIN', 'QUAD4'), ('STRAIN', 'QUAD4_CPLX'), ('STRAIN', 'QUAD4_RANDOM'))

        split_table_by_type(elemental_dicts, self.ctria3_composite_strain,
                            ('STRAIN', 'TRIA3_COMP'), ('STRAIN', 'TRIA3_COMP_CPLX'), ('STRAIN', 'TRIA3_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctria6_composite_strain,
                            ('STRAIN', 'TRIA6_COMP'), ('STRAIN', 'TRIA6_COMP_CPLX'), ('STRAIN', 'TRIA6_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.ctriar_composite_strain,
                                    ('STRAIN', 'TRIAR_COMP'), ('STRAIN', 'TRIAR_COMP_CPLX'), ('STRAIN', 'TRIAR_COMP_RANDOM'))

        split_table_by_type(elemental_dicts, self.cquad4_composite_strain,
                            ('STRAIN', 'QUAD4_COMP'), ('STRAIN', 'QUAD4_COMP_CPLX'), ('STRAIN', 'QUAD4_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquad8_composite_strain,
                            ('STRAIN', 'QUAD8_COMP'), ('STRAIN', 'QUAD8_COMP_CPLX'), ('STRAIN', 'QUAD8_COMP_RANDOM'))
        split_table_by_type(elemental_dicts, self.cquadr_composite_strain,
                            ('STRAIN', 'QUADR_COMP'), ('STRAIN', 'QUADR_COMP_CPLX'), ('STRAIN', 'QUADR_COMP_RANDOM'))

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            # OES - CELAS1/CELAS2/CELAS3/CELAS4 strain
            'celas1_strain', 'celas2_strain', 'celas3_strain', 'celas4_strain',

            # OES - isotropic CTETRA/CHEXA/CPENTA strain
            'ctetra_strain', 'cpenta_strain', 'chexa_strain', 'cpyram_strain',

            'chexa_composite_strain', 'cpenta_composite_strain',

            # OES - isotropic CROD/CONROD/CTUBE
            'crod_strain', 'conrod_strain', 'ctube_strain',

            # OES - isotropic CBAR
            'cbar_strain',          # OES - isotropic CBAR
            'cbar_strain_10nodes',  # OES - isotropic CBAR
            'cbeam_strain',         # OES - isotropic CBEAM
            'cbend_strain',         # OES - isotropic CBEND

            # OES - isotropic CTRIA3/CQUAD4
            'ctria3_strain', 'ctriar_strain', 'ctria6_strain',
            'cquadr_strain', 'cquad4_strain', 'cquad8_strain',
            'ctriax_strain', 'ctriax6_strain',

            # OES - composite CTRIA3/CQUAD4
            'cquad4_composite_strain', 'cquad8_composite_strain', 'cquadr_composite_strain',
            'ctria3_composite_strain', 'ctria6_composite_strain', 'ctriar_composite_strain',

            # OES - CSHEAR stress/strain
            'cplstn3_strain', 'cplstn4_strain', 'cplstn6_strain', 'cplstn8_strain',
            'cplsts3_strain', 'cplsts4_strain', 'cplsts6_strain', 'cplsts8_strain',

            # other 1d/2d
            'cshear_strain',
            'cweld_strain',
            'cfast_strain',
            'cbush_strain',
            'hyperelastic_cquad4_strain', 'hyperelastic_cquad_strain',
            'hyperelastic_cquadx4_strain', 'hyperelastic_cquadx_strain',
            'hyperelastic_ctria3_strain', 'hyperelastic_ctria_strain',
            'hyperelastic_ctriax3_strain', 'hyperelastic_ctriax_strain',
        ]
        if include_class:
            return [f'{self.word}.' + table for table in tables]
        return tables


class KineticEnergy:
    def __init__(self):
        """
        EKE - kinetic energy density; tCode=36
        """
        self.celas1_kinetic_energy = {}
        self.celas2_kinetic_energy = {}
        self.celas3_kinetic_energy = {}
        self.celas4_kinetic_energy = {}

        self.cdamp1_kinetic_energy = {}
        self.cdamp2_kinetic_energy = {}
        self.cdamp3_kinetic_energy = {}
        self.cdamp4_kinetic_energy = {}

        self.cquad4_kinetic_energy = {}
        self.cquad8_kinetic_energy = {}
        self.cquadr_kinetic_energy = {}
        self.cquadx_kinetic_energy = {}

        self.ctria3_kinetic_energy = {}
        self.ctria6_kinetic_energy = {}
        self.ctriar_kinetic_energy = {}
        self.ctriax_kinetic_energy = {}
        self.ctriax6_kinetic_energy = {}

        self.ctetra_kinetic_energy = {}
        self.cpenta_kinetic_energy = {}
        self.chexa_kinetic_energy = {}
        self.cpyram_kinetic_energy = {}

        self.crod_kinetic_energy = {}
        self.ctube_kinetic_energy = {}
        self.conrod_kinetic_energy = {}

        self.cbar_kinetic_energy = {}
        self.cbeam_kinetic_energy = {}
        self.cbend_kinetic_energy = {}
        self.cbeam3_kinetic_energy = {}

        self.cgap_kinetic_energy = {}
        self.cdum8_kinetic_energy = {}
        self.cbush_kinetic_energy = {}
        #self.chexa8fd_kinetic_energy = {}
        self.dmig_kinetic_energy = {}
        self.genel_kinetic_energy = {}
        self.cshear_kinetic_energy = {}
        self.conm2_kinetic_energy = {}
        self.rbe1_kinetic_energy = {}
        self.rbe3_kinetic_energy = {}
        self.cweld_kinetic_energy = {}
        self.cfast_kinetic_energy = {}
        self.cseam_kinetic_energy = {}

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            # OEE - kinetic energy density # tCode=18
            'cquad4_kinetic_energy', 'cquad8_kinetic_energy', 'cquadr_kinetic_energy',
            'cquadx_kinetic_energy',

            'ctria3_kinetic_energy', 'ctria6_kinetic_energy', 'ctriar_kinetic_energy',
            'ctriax_kinetic_energy', 'ctriax6_kinetic_energy',

            'cshear_kinetic_energy',

            'ctetra_kinetic_energy', 'cpenta_kinetic_energy',
            'chexa_kinetic_energy', 'cpyram_kinetic_energy',

            'crod_kinetic_energy', 'ctube_kinetic_energy', 'conrod_kinetic_energy',

            'cbar_kinetic_energy', 'cbeam_kinetic_energy', 'cbeam3_kinetic_energy',

            'cgap_kinetic_energy',
            'cbush_kinetic_energy',
            'celas1_kinetic_energy', 'celas2_kinetic_energy',
            'celas3_kinetic_energy', 'celas4_kinetic_energy',

            'cdamp1_kinetic_energy', 'cdamp2_kinetic_energy',
            'cdamp3_kinetic_energy', 'cdamp4_kinetic_energy',

            'cdum8_kinetic_energy',
            #'chexa8fd_kinetic_energy'
            'cbend_kinetic_energy',
            'dmig_kinetic_energy',
            'genel_kinetic_energy',
            'conm2_kinetic_energy',
            'rbe1_kinetic_energy', 'rbe3_kinetic_energy',
            'cweld_kinetic_energy', 'cfast_kinetic_energy', 'cseam_kinetic_energy',
        ]
        if include_class:
            return ['kinetic_energy.' + table for table in tables]
        return tables


class UnitKineticEnergy(KineticEnergy):
    def __init__(self):
        """
        ONRGY2 - element kinetic energy per unit frequency^2 (PARAM,OUMU,YES;
        default for SOL 103/200 with ESE and PARAM,POST,-1).

        Notes
        -----
        The energy is 1/2*phi^T*M*phi, so it is the EKE (OEKE1) energy divided
        by omega^2; the percent column is identical to OEKE1 and each mode sums
        to 0.5 for mass-normalized modes.  NX/MSC write it with the ESE
        table_code (18), but it is not strain energy and not SORT2.
        """
        KineticEnergy.__init__(self)

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = KineticEnergy.get_table_types(self, include_class=False)
        if include_class:
            return ['unit_kinetic_energy.' + table for table in tables]
        return tables


class StrainEnergy:
    def __init__(self):
        """
        OEE - strain energy density; tCode=18
        """
        self.celas1_strain_energy = {}
        self.celas2_strain_energy = {}
        self.celas3_strain_energy = {}
        self.celas4_strain_energy = {}

        self.cdamp1_strain_energy = {}
        self.cdamp2_strain_energy = {}
        self.cdamp3_strain_energy = {}
        self.cdamp4_strain_energy = {}

        self.cquad4_strain_energy = {}
        self.cquad8_strain_energy = {}
        self.cquadr_strain_energy = {}
        self.cquadx_strain_energy = {}

        self.ctria3_strain_energy = {}
        self.ctria6_strain_energy = {}
        self.ctriar_strain_energy = {}
        self.ctriax_strain_energy = {}
        self.ctriax6_strain_energy = {}

        self.ctetra_strain_energy = {}
        self.cpenta_strain_energy = {}
        self.chexa_strain_energy = {}
        self.cpyram_strain_energy = {}

        self.crod_strain_energy = {}
        self.ctube_strain_energy = {}
        self.conrod_strain_energy = {}

        self.cbar_strain_energy = {}
        self.cbeam_strain_energy = {}
        self.cbend_strain_energy = {}
        self.cbeam3_strain_energy = {}

        self.cgap_strain_energy = {}
        self.cdum8_strain_energy = {}
        self.cbush_strain_energy = {}
        self.cbush1d_strain_energy = {}
        self.cbush2d_strain_energy = {}
        #self.chexa8fd_strain_energy = {}
        self.dmig_strain_energy = {}
        self.genel_strain_energy = {}
        self.cshear_strain_energy = {}
        self.conm2_strain_energy = {}
        self.rbe1_strain_energy = {}
        self.rbe3_strain_energy = {}
        self.cweld_strain_energy = {}
        self.cfast_strain_energy = {}
        self.cseam_strain_energy = {}

    def get_h5_strain_energy_tables(self) -> tuple[list, list]:
        # only tested for real
        tables = self.get_table_types(include_class=False)
        reals = []
        imags = []
        for table_name in tables:
            name = table_name.split('_')[0].upper()
            if name.startswith('C') and name not in {'CONM2', 'CONROD'}:
                # CBAR -> BAR
                name = name[1:]
            objs_dict = getattr(self, table_name)
            for key, obj in objs_dict.items():
                #print('SE', name)
                if obj.is_real:
                    reals.append((key, obj))
                elif obj.is_complex:
                    imags.append((key, obj))
                else:  # pragma: no cover
                    raise NotImplementedError(obj.get_stats())
        return reals, imags

    def get_table_types(self, include_class: bool=True) -> list[str]:
        tables = [
            # OEE - strain energy density # tCode=18
            'cquad4_strain_energy', 'cquad8_strain_energy', 'cquadr_strain_energy',
            'cquadx_strain_energy',

            'ctria3_strain_energy', 'ctria6_strain_energy', 'ctriar_strain_energy',
            'ctriax_strain_energy', 'ctriax6_strain_energy',

            'cshear_strain_energy',

            'ctetra_strain_energy', 'cpenta_strain_energy',
            'chexa_strain_energy', 'cpyram_strain_energy',

            'crod_strain_energy', 'ctube_strain_energy', 'conrod_strain_energy',

            'cbar_strain_energy', 'cbeam_strain_energy', 'cbeam3_strain_energy',

            'cgap_strain_energy',
            'cbush_strain_energy', 'cbush1d_strain_energy', 'cbush2d_strain_energy',
            'celas1_strain_energy', 'celas2_strain_energy',
            'celas3_strain_energy', 'celas4_strain_energy',

            'cdamp1_strain_energy', 'cdamp2_strain_energy',
            'cdamp3_strain_energy', 'cdamp4_strain_energy',

            'cdum8_strain_energy',
            #'chexa8fd_strain_energy'
            'cbend_strain_energy',
            'dmig_strain_energy',
            'genel_strain_energy',
            'conm2_strain_energy',
            'rbe1_strain_energy', 'rbe3_strain_energy',
            'cweld_strain_energy', 'cfast_strain_energy', 'cseam_strain_energy',
        ]
        if include_class:
            return ['strain_energy.' + table for table in tables]
        return tables


class CSTM:
    def __init__(self):
        self.headers = {
            "cid": 0,
            "cid_type": 1,
            "unused_int_index": 2,
            "unused_double_index": 3,
            "ox": 4,
            "oy": 5,
            "oz": 6,
            "T11": 7,
            "T12": 8,
            "T13": 9,
            "T21": 10,
            "T22": 11,
            "T23": 12,
            "T31": 13,
            "T32": 14,
            "T33": 15,
        }
        self.data = None  # type: Optional[np.ndarray]  # Coordinate Transformation Matrices from Native to Global

    def get_local_to_basic_matrix(self, cid: int) -> np.ndarray:
        """Returns the 3x3 local-to-basic rotation matrix for coordinate system ``cid``."""
        if self.data is None:
            raise KeyError(f'CSTM has no data; cid={cid} not found')
        cids = np.rint(self.data[:, self.headers['cid']]).astype(int)
        matches = np.flatnonzero(cids == cid)
        if len(matches) == 0:
            raise KeyError(f'cid={cid} not found in CSTM (available: {cids.tolist()})')
        row = self.data[matches[0]]
        h = self.headers
        return np.array([
            [row[h['T11']], row[h['T12']], row[h['T13']]],
            [row[h['T21']], row[h['T22']], row[h['T23']]],
            [row[h['T31']], row[h['T32']], row[h['T33']]],
        ], dtype=np.float64)

    def get_stats(self, short=False):
        return str(self) + '\n'

    def __repr__(self) -> str:
        msg = 'CSTM:\n'
        msg += f'  headers_str = {self.headers.keys()}\n'
        msg += f'  headers_ints = {self.headers.values()}\n'
        if self.data is not None:
            msg += f'  data.shape = {self.data.shape}'
        else:
            msg += '  data = None'
        return msg


class TRMBD:
    def __init__(self, **data: dict[str, Any]):
        self.isubcase = data['isubcase']
        self.analysis_code = data['analysis_code']
        self.device_code = data['device_code']
        self.sort_code = data['sort_code']
        self.table_name = data['table_name']
        self.table_code = data['table_code']
        self.title = data['title']
        self.subtitle = data['subtitle']
        self.label = data['label']

        self.time = np.array([], dtype='float64')  # default type
        self.nodes: dict[str, np.ndarray] = {}
        self.eulersx: dict[str, np.ndarray] = {}
        self.eulersy: dict[str, np.ndarray] = {}
        self.eulersz: dict[str, np.ndarray] = {}

    @property
    def times(self) -> np.ndarray:
        return self.time

    @times.setter
    def times(self, value: np.ndarray) -> None:
        self.time = value

    def etypes(self) -> list[str]:
        etypes = list(self.nodes.keys())
        return etypes

    def get_material_to_basic_matrices(
        self, element: str, itime: Optional[int] = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Returns ``(eids, grids, R_mat_to_basic)`` for ``element`` in the
        deformed configuration.

        Parameters
        ----------
        element : str
            Element type name (e.g. ``'CHEXA'``, ``'CQUAD4'``).
        itime : int | None
            Time-step index. If ``None``, returns all time steps with shape
            ``(ntimes, nelems, nnodes, 3, 3)``; otherwise returns
            ``(nelems, nnodes, 3, 3)``.
        """
        from pyNastran.op2.tools.trmb_transforms import trmb_rotvec_to_material_to_basic
        nodes = self.nodes[element]
        eids = nodes[:, 0]
        grids = nodes[:, 1:]
        if itime is None:
            rotvec = np.stack(
                [self.eulersx[element], self.eulersy[element], self.eulersz[element]],
                axis=-1,
            )
        else:
            rotvec = np.stack(
                [self.eulersx[element][itime], self.eulersy[element][itime], self.eulersz[element][itime]],
                axis=-1,
            )
        R_mat_to_basic = trmb_rotvec_to_material_to_basic(rotvec)
        return eids, grids, R_mat_to_basic

    def get_material_to_coord_matrices(
        self, element: str, coord_to=None, itime: Optional[int] = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Returns ``(eids, grids, R_mat_to_coord)`` transforming from the deformed
        material frame into ``coord_to`` (``None`` -> basic).
        """
        from pyNastran.op2.tools.trmb_transforms import coord_to_local_to_basic
        eids, grids, R_mat_to_basic = self.get_material_to_basic_matrices(element, itime=itime)
        R_to = coord_to_local_to_basic(coord_to)
        return eids, grids, R_to.T @ R_mat_to_basic

    @classmethod
    def from_matrices(
        cls,
        isubcase: int,
        times: np.ndarray | list[float],
        nodes_by_element: dict[str, np.ndarray],
        matrices_by_element: dict[str, np.ndarray],
        title: str = '',
        subtitle: str = '',
        label: str = '',
    ) -> TRMBD:
        """
        Constructs a ``TRMBD`` object from material-to-basic 3x3 rotation
        matrices of shape ``(ntimes, nelems, nnodes, 3, 3)`` per element type.
        """
        from pyNastran.op2.tools.trmb_transforms import material_to_basic_to_trmb_rotvec
        trmbd = cls(
            isubcase=int(isubcase),
            analysis_code=6,
            device_code=0,
            sort_code=0,
            table_name=b'TRMBD',
            table_code=90,
            title=title,
            subtitle=subtitle,
            label=label,
        )
        trmbd.time = np.asarray(times, dtype=np.float64)
        for etype, nodes in nodes_by_element.items():
            trmbd.nodes[etype] = np.asarray(nodes, dtype=np.int32)
            rv = material_to_basic_to_trmb_rotvec(matrices_by_element[etype])
            trmbd.eulersx[etype] = rv[..., 0]
            trmbd.eulersy[etype] = rv[..., 1]
            trmbd.eulersz[etype] = rv[..., 2]
        return trmbd

    def get_stats(self, short=False):
        etypes = self.etypes()
        if short:
            return [f'op2_results.trmbd[{self.isubcase}]: TRMBD(time, nodes, eulersx, eulersy, eulersz)\n']
        else:
            return [
                f'op2_results.trmbd[{self.isubcase}]: TRMBD\n'
                f'  time = {self.time}\n'
                f'  etypes = {etypes}\n'
                f'  nodes = {self.nodes}\n'
                f'  eulersx, eulersy, eulersz\n']

    def __eq__(self, trmbd) -> bool:
        if not isinstance(trmbd, TRMBD):
            return False
        if self.isubcase != trmbd.isubcase:
            return False
        if not np.allclose(self.time, trmbd.time):
            return False
        if set(self.nodes.keys()) != set(trmbd.nodes.keys()):
            return False
        for etype in self.nodes:
            if not np.array_equal(self.nodes[etype], trmbd.nodes[etype]):
                return False
            if not (np.allclose(self.eulersx[etype], trmbd.eulersx[etype]) and
                    np.allclose(self.eulersy[etype], trmbd.eulersy[etype]) and
                    np.allclose(self.eulersz[etype], trmbd.eulersz[etype])):
                return False
        return True

    def __repr__(self) -> str:
        msg = 'op2_results.trmbd:\n'
        msg += f'  isubcase = {self.isubcase}\n'
        msg += f'  nodes, eulersx, eulersy, eulersz'
        return msg


class TRMBU:
    def __init__(self, ntimes: int, **data: dict[str, Any]):
        self.isubcase = data['isubcase']
        self.analysis_code = data['analysis_code']
        self.device_code = data['device_code']
        self.sort_code = data['sort_code']
        self.table_name = data['table_name']
        self.table_code = data['table_code']
        self.title = data['title']
        self.subtitle = data['subtitle']
        self.label = data['label']

        self.ntimes = ntimes
        self.time = np.array([], dtype='float64')  # default dtype
        self.eulers: dict[str, np.ndarray] = {}

    @property
    def times(self) -> np.ndarray:
        return self.time

    @times.setter
    def times(self, value: np.ndarray) -> None:
        self.time = value

    def etypes(self) -> list[str]:
        etypes = list(self.eulers.keys())
        return etypes

    def get_material_to_basic_matrices(
        self, element: str, itime: int = 0,
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Returns ``(eids, R_mat_to_basic)`` for ``element`` in the undeformed
        configuration at time index ``itime``.
        """
        from pyNastran.op2.tools.trmb_transforms import trmb_rotvec_to_material_to_basic
        arr = self.eulers[element][itime]
        eids = np.rint(arr[:, 0]).astype(np.int32)
        rotvec = arr[:, 1:4]
        R_mat_to_basic = trmb_rotvec_to_material_to_basic(rotvec)
        return eids, R_mat_to_basic

    def get_material_to_coord_matrices(
        self, element: str, coord_to=None, itime: int = 0,
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Returns ``(eids, R_mat_to_coord)`` transforming from the undeformed
        material frame into ``coord_to`` (``None`` -> basic).
        """
        from pyNastran.op2.tools.trmb_transforms import coord_to_local_to_basic
        eids, R_mat_to_basic = self.get_material_to_basic_matrices(element, itime=itime)
        R_to = coord_to_local_to_basic(coord_to)
        return eids, R_to.T @ R_mat_to_basic

    @classmethod
    def from_matrices(
        cls,
        isubcase: int,
        times: np.ndarray | list[float],
        eids_by_element: dict[str, np.ndarray],
        matrices_by_element: dict[str, np.ndarray],
        title: str = '',
        subtitle: str = '',
        label: str = '',
    ) -> TRMBU:
        """
        Constructs a ``TRMBU`` object from material-to-basic 3x3 rotation
        matrices of shape ``(ntimes, nelems, 3, 3)`` per element type.
        """
        from pyNastran.op2.tools.trmb_transforms import material_to_basic_to_trmb_rotvec
        tarr = np.asarray(times, dtype=np.float64)
        trmbu = cls(
            len(tarr),
            isubcase=int(isubcase),
            analysis_code=6,
            device_code=0,
            sort_code=0,
            table_name=b'TRMBU',
            table_code=91,
            title=title,
            subtitle=subtitle,
            label=label,
        )
        trmbu.time = tarr
        for etype, eids in eids_by_element.items():
            eids_arr = np.asarray(eids, dtype=np.float64)
            rv = material_to_basic_to_trmb_rotvec(matrices_by_element[etype])
            ntimes, nelems = rv.shape[0], rv.shape[1]
            arr = np.empty((ntimes, nelems, 4), dtype=np.float64)
            arr[:, :, 0] = eids_arr[None, :]
            arr[:, :, 1:4] = rv
            trmbu.eulers[etype] = arr
        return trmbu

    def get_stats(self, short=False):
        etypes = self.etypes()
        if short:
            return [f'op2_results.trmbu[{self.isubcase}]: TRMBU(time, eulers); etypes={etypes}\n']
        else:
            return [
                f'op2_results.trmbu[{self.isubcase}]: TRMBU\n'
                f'  time = {self.time}\n'
                f'  etypes = {etypes}\n'
                f'  eulers\n']

    def __eq__(self, trmbu) -> bool:
        if not isinstance(trmbu, TRMBU):
            return False
        if self.isubcase != trmbu.isubcase:
            return False
        if not np.allclose(self.time, trmbu.time):
            return False
        if set(self.eulers.keys()) != set(trmbu.eulers.keys()):
            return False
        for etype in self.eulers:
            if not np.allclose(self.eulers[etype], trmbu.eulers[etype]):
                return False
        return True

    def __repr__(self) -> str:
        msg = 'op2_results.trmbu:\n'
        msg += f'  isubcase = {self.isubcase}\n'
        msg += f'  eulers'
        return msg
