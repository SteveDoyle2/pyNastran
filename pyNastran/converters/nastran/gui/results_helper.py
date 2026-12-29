"""Interface for converting OP2 results to the GUI format"""
# pylint: disable=C1801, C0103
from __future__ import annotations
import os
from collections import defaultdict
from typing import Optional, Any, TYPE_CHECKING

import numpy as np

from pyNastran.femutils.utils import hypot_norm, get_rows, ElementRowMap
from pyNastran.gui.gui_objects.gui_result import GuiResult, GuiResultIDs
from pyNastran.converters.nastran.gui.result_objects.energy_results import (
    CentroidalNodalGuiResult)
from pyNastran.gui.gui_objects.displacements import (
    #DisplacementResults,
    ForceTableResults) #, TransientElementResults
from pyNastran.op2.result_objects.stress_object import (
    StressObject,
    _get_nastran_header,
    get_rod_stress_strain,
    get_bar_stress_strain, get_bar100_stress_strain, get_beam_stress_strain,
    get_plate_stress_strain, get_solid_stress_strain
)
from pyNastran.op2.tools.result_transforms import ResultGeometry
from pyNastran.gui.gui_objects.gui_result import GridPointForceResult
from pyNastran.gui.gui_objects.types import Form, FormDict, HeaderDict, Case, Cases
from pyNastran.converters.nastran.gui.types import KeysMap, KeyMap, NastranKey
from pyNastran.op2.tables.oef_forces.oef_force_objects import RealCBarForceArray

from .acoustic_results import (
    fill_nastran_acoustic, get_acoustic_times, get_acoustic_reference_pressure,
    get_panel_element_ids)
from .geometry_helper import NastranGuiAttributes
from .stress import (
    _get_subcase_id,
    get_spring_stress_strains, get_rod_stress_strains,
    get_bar_stress_strains, get_beam_stress_strains,
    get_bush_stress_strains, get_shear_stress_strains,
    #get_plate_stress_strains, get_composite_plate_stress_strains, get_solid_stress_strains,
    get_plate_stress_strains2, get_composite_plate_stress_strains2, get_solid_stress_strains2,
)
from .force import (
    get_spring_force, get_rod_force, get_bar_force, get_beam_force,
    get_bush_force, get_shear_force, get_plate_force,
)
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults2
from pyNastran.gui.gui_objects.force_results import ForceResults2

if TYPE_CHECKING: # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.bdf.bdf import BDF
    from pyNastran.bdf.cards.coordinate_systems import Coord
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tools.result_transforms import ResultGeometry
    from pyNastran.gui.gui_objects.settings import Settings, NastranSettings
    from pyNastran.op2.result_objects.table_object import RealTableArray
    #from pyNastran.op2.result_objects.design_response import Desvars

#from pyNastran.converters.nastran.gui.types import
#GuiResults = GuiResult | GuiResultIDs | GridPointForceResult

Form = tuple[str, Optional[int], Any]
FormDict = dict[tuple[Any, Any], Form]
Case = tuple[GuiResult, tuple[int, str]]
Cases = dict[int, Case]


class NastranGuiResults(NastranGuiAttributes):
    """Defines OP2 specific methods NastranIO"""
    def __init__(self):
        super(NastranGuiResults, self).__init__()
        # maps element ids to GUI rows when self.element_ids isn't sorted
        # (e.g., cells grouped by element type); None -> sorted
        self.element_rows: Optional[ElementRowMap] = None
        self._gui = None

    @property
    def gui(self):
        return self if self._gui is None else self._gui

    @gui.setter
    def gui(self, value) -> None:
        self._gui = value

    def _fill_grid_point_forces(self, cases: Cases,
                                model: OP2, key, icase: int,
                                form_dict: FormDict,
                                header_dict: HeaderDict,
                                keys_map: KeysMap,
                                stop_on_failure: bool) -> int:
        if key not in model.grid_point_forces:
            return icase
        grid_point_forces = model.grid_point_forces[key]
        case = grid_point_forces
        if not case.is_real:
            #raise RuntimeError(grid_point_forces.is_real)
            return icase

        subcase_id = _get_subcase_id(key)
        title = 'Grid Point Forces'
        header = 'Grid Point Forces'
        node_ids = self.node_ids
        nnodes = len(node_ids)
        nastran_res = GridPointForceResult(subcase_id, header, title,
                                           grid_point_forces, nnodes)

        itime = 0
        cases[icase] = (nastran_res, (itime, 'Grid Point Forces'))
        formii: Form = ('Grid Point Forces', icase, [])
        form_dict[(key, itime)].append(formii)

        dt = case._times[itime]
        header = _get_nastran_header(case, dt, itime)
        header_dict[(key, itime)] = header
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)
        icase += 1
        return icase

    def _fill_op2_oug_oqg(self, cases: Cases, model: OP2, key, icase: int,
                          form_dict: FormDict,
                          header_dict: HeaderDict,
                          keys_map: KeysMap,
                          log: SimpleLogger,
                          stop_on_failure: bool) -> int:
        """
        loads nodal results vector results (e.g., displacements/temperatures)
        """
        settings: Settings = self.gui.settings
        dim_max = settings.dim_max
        nnodes = self.nnodes
        node_ids = self.node_ids
        # coordinate systems for the 'Transform' pulldown (the model's coords
        # dict for the standard BDF; resolved CORD2x objects for the vectorized BDF)
        geometry = self.result_geometry
        coords = geometry.coords if geometry is not None else None

        icase = _fill_nastran_displacements(
            cases, model, key, icase,
            form_dict, header_dict, keys_map,
            self.xyz_cid0,
            nnodes, node_ids, log,
            dim_max=dim_max,
            coords=coords,
            stop_on_failure=stop_on_failure,
        )

        icase = _fill_nastran_temperatures(
            cases, model, key, icase,
            form_dict, header_dict, keys_map,
            nnodes, log,
            stop_on_failure=stop_on_failure,
        )
        return icase

    def _fill_op2_gpstress(self, cases: Cases,
                           model: OP2,
                           times: np.ndarray, key, icase: int,
                           form_dict: FormDict,
                           header_dict: HeaderDict,
                           keys_map: KeysMap,
                           log: SimpleLogger,
                           stop_on_failure: bool) -> int:
        """Creates the time accurate grid point stress objects"""
        grid_point_stress = model.op2_results.grid_point_stress
        if key in grid_point_stress.discontinuities:
            log.warning('skipping grid_point_stress.discontinuities')
        if key in grid_point_stress.volume_principal:
            log.warning('skipping grid_point_stress.volume_principal')

        icase = _fill_op2_grid_point_surface_stresses(
            self.element_ids,
            cases, model,
            times, key, icase,
            form_dict, header_dict, keys_map)

        icase = _fill_op2_grid_point_stresses_volume_direct(
            self.node_ids,
            cases, model,
            times, key, icase,
            form_dict, header_dict, keys_map)
        return icase

    def _fill_op2_centroidal_strain_energy(self, cases: Cases, model: OP2,
                                           times: np.ndarray, key, icase: int,
                                           form_dict: FormDict,
                                           header_dict: HeaderDict,
                                           keys_map: KeysMap,
                                           log: SimpleLogger,
                                           stop_on_failure: bool) -> int:
        """
        Creates the time accurate element energy objects:
         - strain energy (ONRGY1)
         - kinetic energy (OEKE1); in a 'Kinetic Energy' folder
         - unit kinetic energy (ONRGY2, PARAM,OUMU); in a 'Unit Kinetic Energy' folder
        """
        icase = self._fill_op2_centroidal_energy(
            cases, model, times, key, icase, form_dict, header_dict, keys_map,
            log, 'strain')
        for energy_type, folder in (('kinetic', 'Kinetic Energy'),
                                    ('unit_kinetic', 'Unit Kinetic Energy')):
            folder_dict: FormDict = defaultdict(list)
            icase = self._fill_op2_centroidal_energy(
                cases, model, times, key, icase, folder_dict, header_dict, keys_map,
                log, energy_type)
            for key_itime, formi in folder_dict.items():
                form_dict[key_itime].append((folder, None, formi))
        return icase

    def _fill_op2_centroidal_energy(self, cases: Cases, model: OP2,
                                    times: np.ndarray, key, icase: int,
                                    form_dict: FormDict,
                                    header_dict: HeaderDict,
                                    keys_map: KeysMap,
                                    log: SimpleLogger,
                                    energy_type: str) -> int:
        """
        Creates the time accurate element energy objects of one type

        Parameters
        ----------
        energy_type : str
            'strain' (op2_results.strain_energy),
            'kinetic' (op2_results.kinetic_energy),
            'unit_kinetic' (op2_results.unit_kinetic_energy)

        Notes
        -----
        The kinetic energy objects use the strain energy layout
        (energy, percent, density) with *_kinetic_energy names.
        """
        case = None

        # (isubcase, analysis_code, sort_method,
        #  count, ogs, superelement_adaptivity_index, pval_step) = key ????
        subcase_id = _get_subcase_id(key)

        energy_results, suffix, title, percent_title, density_title = {
            'strain': (model.op2_results.strain_energy, 'strain_energy', 'Strain Energy',
                       'Percent of Total Strain', 'Strain Energy Density'),
            'kinetic': (model.op2_results.kinetic_energy, 'kinetic_energy', 'Kinetic Energy',
                        'Percent of Total Kinetic', 'Kinetic Energy Density'),
            'unit_kinetic': (model.op2_results.unit_kinetic_energy, 'kinetic_energy',
                             'Unit Kinetic Energy', 'Percent of Total Unit Kinetic',
                             'Unit Kinetic Energy Density'),
        }[energy_type]

        # element type, flag of the element being supported
        etypes = [
            ('CQUAD4', True), ('CQUAD8', True), ('CQUADR', True), ('CQUADX', True),
            ('CTRIA3', True), ('CTRIA6', True), ('CTRIAR', True), ('CTRIAX', True),
            ('CTRIAX6', True),
            ('CTETRA', True), ('CPENTA', True), ('CHEXA', True), ('CPYRAM', True),
            ('CROD', True), ('CTUBE', True), ('CONROD', True),
            ('CBAR', True), ('CBEAM', True),
            ('CGAP', True),
            ('CELAS1', True), ('CELAS2', True), ('CELAS3', True), ('CELAS4', True),
            ('CDAMP1', True), ('CDAMP2', True), ('CDAMP3', True), ('CDAMP4', True),
            ('CDUM8', False), ('CBUSH', True),
            #('CHEXA8FD', False),
            ('CBEND', False), ('DMIG', False), ('GENEL', False), ('CSHEAR', True),
            ('CONM2', False),
        ]
        # results_dict, name, flag; StrainEnergy doesn't have the CDAMPx
        # (dampers have no strain energy), so a missing attribute is no results
        strain_energies = [
            (getattr(energy_results, f'{etype.lower()}_{suffix}', {}), etype, flag)
            for etype, flag in etypes]
        #  find the cases that have results for this key
        has_strain_energy = [key in res[0] for res in strain_energies]
        if not any(has_strain_energy):
            return icase

        header = ''
        itrue = has_strain_energy.index(True)
        unused_ese0 = strain_energies[itrue][0]
        #times = ese0._times

        #fmt = '%g'
        #header = ''
        #form0 = ('Element Strain Energy', None, [])

        #op2.strain_energy[1]
            #type=StrainEnergyObject ntimes=3 nelements=16
            #energy, percent, density
            #modes = [1, 2, 3]

        nelements = self.nelements
        eids = self.element_ids

        for itime, unused_dt in enumerate(times):
            ese = np.full(nelements, np.nan, dtype='float32')
            percent = np.full(nelements, np.nan, dtype='float32')
            strain_energy_density = np.full(nelements, np.nan, dtype='float32')
            for istrain_energy, is_true in enumerate(has_strain_energy):
                if not is_true:
                    continue
                resdict, name, unused_flag = strain_energies[istrain_energy]
                case = resdict[key]

                dt = case._times[itime]
                header = _get_nastran_header(case, dt, itime)
                header_dict[(key, itime)] = header
                keys_map[key] = KeyMap(case.subtitle, case.label,
                                       case.superelement_adaptivity_index,
                                       case.pval_step)

                if case.is_complex:
                    continue

                data = case.data
                itotals = np.where(case.element[itime, :] == 100000000)[0]
                assert len(itotals) == 1, itotals
                itotal = itotals[0]

                eidsi2 = case.element[itime, :itotal]

                # find eids2i in eids
                i = get_rows(eids, eidsi2, self.element_rows)
                #if 0 and name == 'CELAS1':  # pragma: no cover
                    ## check that the elements were mapped correctly
                    #eids_actual = self.element_ids[i]
                    #for eid in eids_actual:
                        #element = self.model.elements[eid]
                        #assert element.type == name, element
                    #assert np.all(eids_actual == eidsi2)

                if len(i) != len(np.unique(i)):
                    msg = f'{title} i{name}={i} is not unique because there are missing elements'
                    log.warning(msg)
                    continue

                # verifies the try-except is what we think it is (missing elements)
                esei = data[itime, :itotal, 0]

                try:
                    ese[i] = esei
                    percent[i] = data[itime, :itotal, 1]
                    strain_energy_density[i] = data[itime, :itotal, 2]
                except IndexError:
                    log.warning(f'error reading {title}')
                    continue

            # helicopter.dat
            #CBEAM : 10
            #CQUAD4 : 11388
            #CROD : 544
            #CTRIA3 : 151
            # nelements = 12093

            if np.any(np.isfinite(ese)):
                geometry = getattr(self, 'result_geometry', None)
                node_ids = getattr(self, 'node_ids', None)
                ese_res = CentroidalNodalGuiResult(
                    subcase_id, header=f'{title}: {header}',
                    title=title, data_format='%.3e',
                    scalar=ese, element_id=eids, node_id=node_ids,
                    geometry=geometry)
                percent_res = CentroidalNodalGuiResult(
                    subcase_id, header='Percent of Total: ' + header,
                    title='Percent of Total', data_format='%.3f',
                    scalar=percent, element_id=eids, node_id=node_ids,
                    geometry=geometry)
                cases[icase] = (ese_res, (subcase_id, title))
                cases[icase + 1] = (percent_res, (subcase_id, percent_title))

                form_dict[(key, itime)].append((title, icase, []))
                form_dict[(key, itime)].append((percent_title, icase + 1, []))
                icase += 2
                if np.any(np.isfinite(strain_energy_density)):
                    sed_res = CentroidalNodalGuiResult(
                        subcase_id, header=f'{density_title}: {header}',
                        title=density_title, data_format='%.3e',
                        scalar=strain_energy_density, element_id=eids, node_id=node_ids,
                        geometry=geometry)
                    cases[icase] = (sed_res, (subcase_id, density_title))
                    form_dict[(key, itime)].append((density_title, icase, []))
                    icase += 1
        return icase

    def _create_op2_time_centroidal_force_arrays(self, model: OP2, nelements: int,
                                                 key,
                                                 itime: int,
                                                 header_dict: HeaderDict,
                                                 keys_map: KeysMap,
                                                 log: SimpleLogger,
                                                 stop_on_failure: bool) -> Any:
        """
        creates the following force outputs:
         - fx, fy, fz, mx, my, mz
         - thermal_load
        """
        element_ids = self.element_ids
        fx = np.full(nelements, np.nan, dtype='float32') # axial
        fy = np.full(nelements, np.nan, dtype='float32') # shear_y
        fz = np.full(nelements, np.nan, dtype='float32') # shear_z

        rx = np.full(nelements, np.nan, dtype='float32') # torque
        ry = np.full(nelements, np.nan, dtype='float32') # bending_y
        rz = np.full(nelements, np.nan, dtype='float32') # bending_z

        is_element_on = np.zeros(nelements, dtype='float32') # torque
        unused_fmt = '%g'
        header = ''
        unused_form0 = ('Force', None, [])

        case = None
        found_force = False
        force = model.op2_results.force
        for res_type in (force.conrod_force, force.crod_force, force.ctube_force):
            if key in res_type:
                case = res_type[key]
                if case.is_complex:
                    continue
                if case.nonlinear_factor is None:
                    found_force = True
                    keys_map[key] = KeyMap(case.subtitle, case.label,
                                           case.superelement_adaptivity_index,
                                           case.pval_step)
                    data = case.data
                    unused_ntimes = data.shape[:1]
                    eids = case.element
                    dt = case._times[itime]
                    header = _get_nastran_header(case, dt, itime)
                    header_dict[(key, itime)] = header
                    #eids_to_find = intersect1d(self.element_ids, eids)
                    i = get_rows(element_ids, eids, self.element_rows)
                    assert np.array_equal(element_ids[i], eids)
                    fxi = data[itime, :, 0]
                    rxi = data[itime, :, 1]
                    if fxi.size != i.size:
                        msg = 'fx.size=%s i.size=%s fx=%s eids_to_find=%s' % (
                            fxi.size, i.size, fxi, eids)
                        raise RuntimeError(msg)
                    fx[i] = fxi
                    rx[i] = rxi
                    is_element_on[i] = 1.
                else:
                    continue

        if key in force.cbar_force:
            case: RealCBarForceArray = force.cbar_force[key]
            if case.element_type == 34:
                ## CBAR-34
                if case.is_real:
                    found_force = True
                    eids = case.element
                    i = get_rows(element_ids, eids, self.element_rows)
                    is_element_on[i] = 1.

                    dt = case._times[itime]
                    header = _get_nastran_header(case, dt, itime)
                    header_dict[(key, itime)] = header
                    keys_map[key] = KeyMap(case.subtitle, case.label,
                                           case.superelement_adaptivity_index,
                                           case.pval_step)

                    #[bending_moment_a1, bending_moment_a2, bending_moment_b1, bending_moment_b2,
                    # shear1, shear2, axial, torque]
                    #fx[i] = case.data[:, :, 6]
                    #fy[i] = case.data[:, :, 4]
                    #fz[i] = case.data[:, :, 5]

                    if i.size == 1:
                        rxi = case.data[itime, :, 7].max()
                        ryi = np.vstack([case.data[itime, :, 0], case.data[itime, :, 2]]).max()
                        rzi = np.vstack([case.data[itime, :, 1], case.data[itime, :, 3]]).max()
                    else:
                        rxi = case.data[itime, :, 7]#.max(axis=0)
                        ryi = np.vstack([case.data[itime, :, 0], case.data[itime, :, 2]]).max(axis=0)
                        rzi = np.vstack([case.data[itime, :, 1], case.data[itime, :, 3]]).max(axis=0)
                        unused_rzv = rzi

                        # rza = array([case.data[itime, :, 1], case.data[itime, :, 3]])#.max(axis=0)
                        # rzh = hstack([case.data[itime, :, 1], case.data[itime, :, 3]])#.max(axis=0)
                        # print(rzv.shape, rzv.shape, rzv.shape)
                    assert rxi.size == i.size, 'rx.size=%s i.size=%s rx=%s' % (rxi.size, i.size, rxi)
                    assert ryi.size == i.size, 'ry.size=%s i.size=%s ry=%s' % (ryi.size, i.size, ryi)
                    assert rzi.size == i.size, 'rz.size=%s i.size=%s rz=%s' % (rzi.size, i.size, rzi)

                    rx[i] = rxi
                    ry[i] = ryi
                    rz[i] = rzi
            elif case.element_type == 100:
                ## CBAR-100
                eids = case.element
                ueids = np.unique(eids)

                dt = case._times[itime]
                header = _get_nastran_header(case, dt, itime)
                header_dict[(key, itime)] = header
                keys_map[key] = KeyMap(case.subtitle, case.label,
                                       case.superelement_adaptivity_index,
                                       case.pval_step)

                # TODO: assumes self.element_ids is sorted (element_rows is None);
                #       the station slicing below needs contiguous rows
                j = np.searchsorted(self.element_ids, ueids)
                di = j[1:-1] - j[0:-2]
                if len(di) == 0:
                    # pload1
                    log.error('Error loading CBAR-100 forces; failed slicing element_ids')
                else:
                    is_element_on[j] = 1.

                    if di.max() != 2:
                        #print('di =', np.unique(di))
                        # [station, bending_moment1, bending_moment2, shear1, shear2, axial, torque]
                        ii = 0
                        unused_eid_old = eids[0]
                        fxi = defaultdict(list)
                        fyi = defaultdict(list)
                        fzi = defaultdict(list)
                        rxi = defaultdict(list)
                        ryi = defaultdict(list)
                        rzi = defaultdict(list)
                        for ii, eid in enumerate(eids):
                            fxi[eid].append(case.data[:, ii, 5])
                            fyi[eid].append(case.data[:, ii, 3])
                            fzi[eid].append(case.data[:, ii, 4])

                            rxi[eid].append(case.data[:, ii, 6])
                            ryi[eid].append(case.data[:, ii, 1])
                            rzi[eid].append(case.data[:, ii, 2])
                            #if eidi == eid_old:
                            #    fx[ii] = array([case.data[:, j, 5], case.data[:, j, 5]]).max(axis=0)
                            #else:
                        for ii, eidi in zip(j, eids[j]):
                            fx[ii] = max(fxi[eidi])
                            fy[ii] = max(fyi[eidi])
                            fz[ii] = max(fyi[eidi])
                            rx[ii] = max(rxi[eidi])
                            ry[ii] = max(ryi[eidi])
                            rz[ii] = max(rzi[eidi])
                    else:
                        # [station, bending_moment1, bending_moment2, shear1, shear2, axial, torque]
                        neids = len(np.unique(eids)) * 2
                        if len(eids) != len(np.unique(eids)) * 2:
                            msg = 'CBAR-100 Error: len(eids)=%s neids=%s' % (len(eids), neids)
                            raise RuntimeError(msg)
                        fx[i] = np.array(
                            [case.data[itime, ::-1, 5],
                             case.data[itime, 1::-1, 5]]).max(axis=0)
                        fy[i] = np.array(
                            [case.data[itime, ::-1, 3],
                             case.data[itime, 1::-1, 3]]).max(axis=0)
                        fz[i] = np.array(
                            [case.data[itime, ::-1, 4],
                             case.data[itime, 1::-1, 4]]).max(axis=0)
                        rx[i] = np.array(
                            [case.data[itime, ::-1, 6],
                             case.data[itime, 1::-1, 6]]).max(axis=0)
                        ry[i] = np.array(
                            [case.data[itime, ::-1, 1],
                             case.data[itime, 1::-1, 1]]).max(axis=0)
                        rz[i] = np.array(
                            [case.data[itime, ::-1, 2],
                             case.data[itime, 1::-1, 2]]).max(axis=0)
            else:
                raise NotImplementedError(case)
        return found_force, fx, fy, fz, rx, ry, rz, is_element_on

    def _fill_op2_time_centroidal_force(self,
                                        cases: Cases,
                                        model: OP2,
                                        key: tuple[Any, int], icase: int, itime: int,
                                        form_dict: dict[Any, Any],
                                        #form_dict: dict[tuple[Any, int], Any],
                                        header_dict: HeaderDict,
                                        keys_map: dict[Any, Any],
                                        log: SimpleLogger,
                                        stop_on_failure: bool) -> int:
        """
        Creates the time accurate force objects
        """
        nelements = self.nelements
        out = self._create_op2_time_centroidal_force_arrays(
            model, nelements, key, itime, header_dict, keys_map,
            log, stop_on_failure)
        found_force, fx, fy, fz, rx, ry, rz, is_element_on = out

        #new_cases = True
        subcase_id = _get_subcase_id(key)
        if found_force:
            fmt = '%.4f'
            # header = _get_nastran_header(case, dt, itime)

            #num_on = nelements
            num_off = 0
            if itime == 0 and is_element_on.min() == 0.0:
                icase = self.save_filtered_forces(key, itime, icase, is_element_on,
                                                  subcase_id, cases, form_dict, log)

            is_fx = np.any(np.isfinite(fx)) and np.nanmin(fx) != np.nanmax(fx)
            is_fy = np.any(np.isfinite(fy)) and np.nanmin(fy) != np.nanmax(fy)
            is_fz = np.any(np.isfinite(fz)) and np.nanmin(fz) != np.nanmax(fz)

            is_rx = np.any(np.isfinite(rx)) and np.nanmin(rx) != np.nanmax(rx)
            #is_ry = np.any(np.isfinite(ry)) and np.nanmin(ry) != np.nanmax(ry)
            #is_rz = np.any(np.isfinite(rz)) and np.nanmin(rz) != np.nanmax(rz)
            if is_fx or is_rx and not num_off == nelements:
                # header = _get_nastran_header(case, dt, itime)
                header = header_dict[(key, itime)]
                form_dicti = form_dict[(key, itime)]
                if is_fx:
                    fx_res = GuiResult(subcase_id, header=f'Axial: {header}', title='Axial',
                                       location='centroid', scalar=fx)
                    form_dicti.append(('Axial', icase, []))
                    cases[icase] = (fx_res, (subcase_id, 'Axial'))
                    icase += 1

                if is_fy:
                    fy_res = GuiResult(subcase_id, header=f'ShearY: {header}', title='ShearY',
                                       location='centroid', scalar=fy)
                    form_dicti.append(('ShearY', icase, []))
                    cases[icase] = (fy_res, (subcase_id, 'ShearY'))
                    icase += 1

                if is_fz:
                    fz_res = GuiResult(subcase_id, header=f'ShearZ: {header}', title='ShearZ',
                                       location='centroid', scalar=fz)
                    form_dicti.append(('ShearZ', icase, []))
                    cases[icase + 2] = (fz_res, (subcase_id, 'ShearZ'))
                    icase += 1

                if is_rx:
                    mx_res = GuiResult(subcase_id, header=f'Torsion: {header}', title='Torsion',
                                       location='centroid', scalar=rx)
                    my_res = GuiResult(subcase_id, header=f'BendingY: {header}', title='BendingY',
                                       location='centroid', scalar=ry)
                    mz_res = GuiResult(subcase_id, header=f'BendingZ: {header}', title='BendingZ',
                                       location='centroid', scalar=rz)

                    form_dicti.append(('Torsion', icase, []))
                    form_dicti.append(('BendingY', icase + 1, []))
                    form_dicti.append(('BendingZ', icase + 2, []))
                    cases[icase] = (mx_res, (subcase_id, 'Torsion'))
                    cases[icase + 1] = (my_res, (subcase_id, 'BendingY'))
                    cases[icase + 2] = (mz_res, (subcase_id, 'BendingZ'))
                    icase += 3

                is_axial = np.full(nelements, -1, dtype='int8')
                is_shear_y = np.full(nelements, -1, dtype='int8')
                is_shear_z = np.full(nelements, -1, dtype='int8')
                is_torsion = np.full(nelements, -1, dtype='int8')
                is_bending_y = np.full(nelements, -1, dtype='int8')
                is_bending_z = np.full(nelements, -1, dtype='int8')

                arrays = [
                    (is_axial, fx), (is_shear_y, fy), (is_shear_z, fz),
                    (is_torsion, rx), (is_bending_y, ry), (is_bending_z, rz),
                ]
                for is_array, force in arrays:
                    iany = np.where(is_element_on)
                    iwhere = np.where(np.abs(force) > 0.0)[0]
                    is_array[iany] = 0
                    is_array[iwhere] = 1
                #is_axial[np.where(np.abs(fx) > 0.0)[0]] = 1
                #is_shear_y[np.where(np.abs(fy) > 0.0)[0]] = 1
                #is_shear_z[np.where(np.abs(fz) > 0.0)[0]] = 1
                #is_torsion[np.where(np.abs(rx) > 0.0)[0]] = 1
                #is_bending_y[np.where(np.abs(ry) > 0.0)[0]] = 1
                #is_bending_z[np.where(np.abs(rz) > 0.0)[0]] = 1
                #is_bending[where(abs(rx) > 0.0)[0]] = 1

                is_fx_res = GuiResult(subcase_id, header='IsAxial', title='IsAxial',
                                      location='centroid', scalar=is_axial, data_format=fmt,
                                      mask_value=-1)
                is_fy_res = GuiResult(subcase_id, header='IsShearY', title='IsShearY',
                                      location='centroid', scalar=is_shear_y, data_format=fmt,
                                      mask_value=-1)
                is_fz_res = GuiResult(subcase_id, header='IsShearZ', title='IsShearZ',
                                      location='centroid', scalar=is_shear_z, data_format=fmt,
                                      mask_value=-1)
                is_mx_res = GuiResult(subcase_id, header='IsTorsion', title='IsTorsion',
                                      location='centroid', scalar=is_torsion, data_format=fmt,
                                      mask_value=-1)
                is_my_res = GuiResult(subcase_id, header='IsBendingY', title='IsBendingY',
                                      location='centroid', scalar=is_bending_y, data_format=fmt,
                                      mask_value=-1)
                is_mz_res = GuiResult(subcase_id, header='IsBendingZ', title='IsBendingZ',
                                      location='centroid', scalar=is_bending_z, data_format=fmt,
                                      mask_value=-1)

                cases[icase] = (is_fx_res, (subcase_id, 'IsAxial'))
                cases[icase + 1] = (is_fy_res, (subcase_id, 'IsShearY'))
                cases[icase + 2] = (is_fz_res, (subcase_id, 'IsShearZ'))
                cases[icase + 3] = (is_mx_res, (subcase_id, 'IsTorsion'))
                cases[icase + 4] = (is_my_res, (subcase_id, 'IsBendingY'))
                cases[icase + 5] = (is_mz_res, (subcase_id, 'IsBendingZ'))

                form_dicti.append(('IsAxial', icase, []))
                form_dicti.append(('IsShearY', icase + 1, []))
                form_dicti.append(('IsShearZ', icase + 2, []))
                form_dicti.append(('IsTorsion', icase + 3, []))
                form_dicti.append(('IsBendingY', icase + 4, []))
                form_dicti.append(('IsBendingZ', icase + 5, []))
                icase += 6
        return icase

    def save_filtered_forces(self, key: NastranKey,
                             itime: int, icase: int,
                             is_element_on: bool, subcase_id: int,
                             cases: Cases,
                             form_dict: FormDict,
                             log: SimpleLogger) -> int:
        ioff = np.where(is_element_on == 0)[0]
        num_off = len(ioff)

        # elements without force output that aren't expected to be off
        eids_off = self.element_ids[ioff]
        etypes_off = self.result_geometry.get_element_type(eids_off)
        is_unexpected = ~np.isin(etypes_off, [
            'CTRIA3', 'CQUAD4', 'CHEXA', 'CPENTA', 'CTETRA',
            'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4', 'CSHEAR',
            'CQUADR', 'CTRIAR', 'CQUAD8', 'CTRIA6', 'CVISC',
            'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CTUBE',
            'CONROD', 'CROD'])
        eids_off = eids_off[is_unexpected]
        if len(eids_off):
            msgs = ['Elements are lacking results:']
            for eid, etype in zip(eids_off[:20].tolist(), etypes_off[is_unexpected][:20].tolist()):
                msgs.append(f' - {etype} eid={eid}')
            log.warning('\n'.join(msgs))
            del msgs

        if len(eids_off):
            log.error(f'force_eids_off = {eids_off.tolist()}; n={num_off}')
        force_on_res = GuiResult(subcase_id, header='Force - IsElementOn',
                                 title='Force\nIsElementOn',
                                 location='centroid', scalar=is_element_on)
        cases[icase] = (force_on_res, (subcase_id, 'Force\nIsElementOn'))
        form_dict[(key, itime)].append(('Force - IsElementOn', icase, []))
        #num_on -= num_off
        icase += 1
        return icase


    def _fill_op2_time_centroidal_composite_stress(self, cases: Cases, model: OP2,
                                                   key: NastranKey,
                                                   icase: int, itime: int,
                                                   form_dict: FormDict,
                                                   header_dict: HeaderDict,
                                                   keys_map: KeysMap,
                                                   is_stress: bool=True) -> int:
        nelements = self.nelements
        #oxx = np.full(nelements, np.nan, dtype='float32')
        #oyy = np.full(nelements, np.nan, dtype='float32')

        #txy = np.full(nelements, np.nan, dtype='float32')
        #tyz = np.full(nelements, np.nan, dtype='float32')
        #txz = np.full(nelements, np.nan, dtype='float32')

        #max_principal = np.full(nelements, np.nan, dtype='float32')  # max
        #min_principal = np.full(nelements, np.nan, dtype='float32')  # min
        #ovm = np.full(nelements, np.nan, dtype='float32')

        if is_stress:
            stress_obj = self.stress[key]
            word = 'Stress'
            fmt = '%.3f'
        else:
            stress_obj = self.strain[key]
            word = 'Strain'
            fmt = '%.4e'

        vm_word = None
        if len(stress_obj.composite_data_dict):
            print(stress_obj)
            out = stress_obj.set_composite_stress_by_layer(
                key, itime, nelements, header_dict,
            )
            vm_word, element_ids, oxx, oyy, txy, tyz, txz, max_principal, min_principal, ovm = out
        if vm_word is None:
            return icase

        #form0 = (word, None, [])
        #unused_formis = form0[2]
        subcase_id = _get_subcase_id(key)
        if np.any(np.isfinite(oxx)):
            header = header_dict[(key, itime)]
            oxx_res = GuiResultIDs(subcase_id, header=word + f'XX: {header}', title=word + 'XX',
                                   location='centroid',
                                   ids=element_ids, scalar=oxx, data_format=fmt)
            cases[icase] = (oxx_res, (subcase_id, word + 'XX'))
            form_dict[(key, itime)].append((word + 'XX', icase, []))
            icase += 1
        return icase

    def _fill_op2_centroidal_stress(self, cases: Cases, model: OP2,
                                    times: np.ndarray,
                                    key: NastranKey,
                                    icase_old: int,
                                    form_dict: FormDict,
                                    header_dict: HeaderDict,
                                    keys_map: KeysMap,
                                    log: SimpleLogger,
                                    stop_on_failure: bool) -> int:
        """Creates the time accurate stress objects"""
        icase = icase_old
        #ncases_old = len(cases)
        #assert icase_old == ncases_old
        #icasei = icase_old
        log = model.log
        settings: Settings = self.settings
        nastran_settings: NastranSettings = settings.nastran_settings
        use_new_terms = settings.use_new_terms
        assert isinstance(icase, int), icase
        if nastran_settings.stress and self.element_rows is None:
            for itime in range(len(times)):
                # shell stress
                try:
                    icase = self._fill_op2_time_centroidal_stress(
                        cases, model, key, icase_old, itime,
                        form_dict, header_dict, keys_map, log,
                        stop_on_failure, is_stress=True)
                    assert isinstance(icase, int), icase
                except IndexError:
                    log.error('problem getting stress...')
                    #raise
                    break
                    #pass
                except Exception as e:  # pragma: no cover
                    log.error(str(e))
                    if stop_on_failure:
                        raise
            del itime
            #if icase == icase_old:
                #return icase

        #self.settings.nastran_plate_stress
        nids = self.node_ids
        eids = self.element_ids
        assert isinstance(icase, int), icase

        if nastran_settings.plate_stress:
            icase = get_plate_stress_strains2(
                log, stop_on_failure,
                cases, nids, eids, model, times, key, icase,
                form_dict, header_dict, keys_map,
                log, use_new_terms, is_stress=True,
                geometry=self.result_geometry,
                element_rows=self.element_rows)
            icase = get_plate_stress_strains2(
                log, stop_on_failure,
                cases, nids, eids, model, times, key, icase,
                form_dict, header_dict, keys_map,
                log, use_new_terms, is_stress=True,
                 prefix='modal_contribution',
                geometry=self.result_geometry,
                element_rows=self.element_rows)

        if nastran_settings.composite_plate_stress:
            icase = get_composite_plate_stress_strains2(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map,
                log, is_stress=True,
                geometry=self.result_geometry,
                element_rows=self.element_rows)

        if nastran_settings.rod_stress:
            icase = get_rod_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=True,
                element_rows=self.element_rows)

        if nastran_settings.bar_stress:
            icase = get_bar_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=True,
                element_rows=self.element_rows)

        if nastran_settings.beam_stress:
            icase = get_beam_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=True,
                element_rows=self.element_rows)

        if nastran_settings.solid_stress:
            icase = get_solid_stress_strains2(
                log, stop_on_failure,
                cases, nids, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                use_new_terms, is_stress=True,
                geometry=self.result_geometry,
                element_rows=self.element_rows)

        if nastran_settings.spring_stress:
            icase = get_spring_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=True,
                element_rows=self.element_rows)

        if getattr(nastran_settings, 'cbush_stress', True):
            icase = get_bush_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=True,
                element_rows=self.element_rows)

        if getattr(nastran_settings, 'cshear_stress', True):
            icase = get_shear_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=True,
                element_rows=self.element_rows)
        assert isinstance(icase, int), icase
        return icase

    def _fill_op2_centroidal_force(self, cases: Cases, model: OP2,
                                   times: np.ndarray,
                                   key: NastranKey,
                                   icase: int,
                                   form_dict: FormDict,
                                   header_dict: HeaderDict,
                                   keys_map: KeysMap,
                                   log: SimpleLogger,
                                   stop_on_failure: bool) -> int:
        """Creates the time accurate force objects"""
        nastran_settings: NastranSettings = self.settings.nastran_settings

        for _key, scalar in model.op2_results.scalars.items():
            print(key)
            print(_key)
            print('-----------')
            if key == _key:
                subcase_id = _get_subcase_id(key)
                title = scalar.title
                header = scalar.header
                res = GuiResult(
                    subcase_id, header, title, location='node',
                     scalar=scalar.result,
                     #mask_value: Optional[int]=None, nlabels: Optional[int]=None,
                     #labelsize: Optional[int]=None, ncolors: Optional[int]=None,
                     #colormap: str='jet',
                     #data_map: Any=None,
                     #data_format: Optional[str]=None,
                     #scale_type: str='',
                )
                cases[icase] = (res, (subcase_id, header))
                form_dict['scalars'].append((header, icase, []))
                icase += 1

        force = model.op2_results.force
        if nastran_settings.force:
            for itime, unused_dt in enumerate(times):
                try:
                    icase = self._fill_op2_time_centroidal_force(
                        cases, model, key, icase, itime,
                        form_dict, header_dict, keys_map, log, stop_on_failure)
                except IndexError:
                    log.error('problem getting force...')
                    break
                except Exception as e:  # pragma: no cover
                    log.error(str(e))
                    if stop_on_failure:
                        raise

        eids = self.element_ids
        if getattr(nastran_settings, 'rod_force', True):
            icase = get_rod_force(
                eids, cases, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                element_rows=self.element_rows)

        if nastran_settings.bar_force:
            icase = get_bar_force(
                eids, cases, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                element_rows=self.element_rows)

        if nastran_settings.beam_force:
            icase = get_beam_force(
                eids, cases, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                element_rows=self.element_rows)

        if nastran_settings.plate_force:
            icase = get_plate_force(
                eids, cases, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                geometry=self.result_geometry,
                element_rows=self.element_rows)

        if nastran_settings.spring_force:
            icase = get_spring_force(
                eids, cases, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                element_rows=self.element_rows)

        if nastran_settings.cbush_force:
            icase = get_bush_force(
                eids, cases, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                element_rows=self.element_rows)

        if getattr(nastran_settings, 'cshear_force', True):
            icase = get_shear_force(
                eids, cases, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                element_rows=self.element_rows)
        #if key in model.bush1d_force:
            #log.warning('skipping nastran bush1d force')

        if nastran_settings.gap_force:
            if key in force.cgap_force:
                log.warning('skipping nastran gap force')

        return icase

    def _fill_op2_centroidal_strain(self, cases: Cases, model: OP2,
                                    times: np.ndarray,
                                    key: NastranKey,
                                    icase: int,
                                    form_dict: FormDict,
                                    header_dict: HeaderDict,
                                    keys_map: KeysMap,
                                    log: SimpleLogger,
                                    stop_on_failure: bool) -> int:
        """Creates the time accurate strain objects"""
        settings = self.settings
        use_new_terms = settings.use_new_terms
        nastran_settings: NastranSettings = settings.nastran_settings
        if nastran_settings.strain and self.element_rows is None:
            for itime in range(len(times)):
                try:
                    icase = self._fill_op2_time_centroidal_stress(
                        cases, model, key, icase, itime, form_dict, header_dict, keys_map,
                        log, stop_on_failure, is_stress=False)
                except IndexError:
                    log.error('problem getting strain...')
                    break
                    #pass
                except Exception as e:  # pragma: no cover
                    log.error(str(e))
                    if stop_on_failure:
                        raise
            del itime

        nids = self.node_ids
        eids = self.element_ids
        if nastran_settings.plate_strain:
            icase = get_plate_stress_strains2(
                log, stop_on_failure,
                cases, nids, eids, model, times, key, icase,
                form_dict, header_dict, keys_map,
                log, use_new_terms,
                is_stress=False,
                geometry=self.result_geometry,
                element_rows=self.element_rows)
            icase = get_plate_stress_strains2(
                log, stop_on_failure,
                cases, nids, eids, model, times, key, icase,
                form_dict, header_dict, keys_map,
                log, use_new_terms,
                is_stress=False,
                prefix='modal_contribution',
                geometry=self.result_geometry,
                element_rows=self.element_rows)

        if nastran_settings.composite_plate_strain:
            icase = get_composite_plate_stress_strains2(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map,
                log, is_stress=False,
                geometry=self.result_geometry,
                element_rows=self.element_rows)

        if nastran_settings.rod_strain:
            icase = get_rod_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=False,
                element_rows=self.element_rows)

        if nastran_settings.bar_strain:
            icase = get_bar_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=False,
                element_rows=self.element_rows)

        if nastran_settings.beam_strain:
            icase = get_beam_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log, is_stress=False,
                element_rows=self.element_rows)

        if nastran_settings.solid_strain:
            icase = get_solid_stress_strains2(
                log, stop_on_failure,
                cases, nids, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                use_new_terms, is_stress=False,
                geometry=self.result_geometry,
                element_rows=self.element_rows)

        if nastran_settings.spring_strain:
            icase = get_spring_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                is_stress=False,
                element_rows=self.element_rows)

        if getattr(nastran_settings, 'cbush_strain', True):
            icase = get_bush_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                is_stress=False,
                element_rows=self.element_rows)

        if getattr(nastran_settings, 'cshear_strain', True):
            icase = get_shear_stress_strains(
                log, stop_on_failure,
                cases, eids, model, times, key, icase,
                form_dict, header_dict, keys_map, log,
                is_stress=False,
                element_rows=self.element_rows)
        return icase

    def _fill_op2_time_centroidal_stress(self, cases: Cases, model: OP2,
                                         key: NastranKey,
                                         icase: int, itime: int,
                                         form_dict: FormDict,
                                         header_dict: HeaderDict,
                                         keys_map: KeysMap,
                                         log: SimpleLogger,
                                         stop_on_failure: bool,
                                         is_stress: bool=True) -> int:
        """Creates the time accurate stress objects"""
        log = model.log

        #new_cases = True
        #assert isinstance(subcase_id, int), type(subcase_id)
        assert isinstance(icase, int), icase
        #assert isinstance(itime, int), type(itime)
        assert is_stress in [True, False], is_stress
        eids = self.element_ids
        assert len(eids) > 0, eids
        nelements = self.nelements
        #print('***nelements', nelements)

        is_element_on = np.zeros(nelements, dtype='int8')  # is the element supported
        oxx = np.full(nelements, np.nan, dtype='float32')
        oyy = np.full(nelements, np.nan, dtype='float32')
        ozz = np.full(nelements, np.nan, dtype='float32')

        txy = np.full(nelements, np.nan, dtype='float32')
        tyz = np.full(nelements, np.nan, dtype='float32')
        txz = np.full(nelements, np.nan, dtype='float32')

        max_principal = np.full(nelements, np.nan, dtype='float32')  # max
        mid_principal = np.full(nelements, np.nan, dtype='float32')  # mid
        min_principal = np.full(nelements, np.nan, dtype='float32')  # min
        #max_shear = np.full(nelements, np.nan, dtype='float32')
        ovm = np.full(nelements, np.nan, dtype='float32')

        vm_word = ''
        #-------------------------------------------------------------
        #vm_word = get_spring_stress_strain(
            #model, key, is_stress, vm_word, itime,
            #oxx, txy,
            #max_principal, min_principal, ovm, is_element_on,
            #eids, header_dict, keys_map)

        #-------------------------------------------------------------
        try:
            vm_word = get_rod_stress_strain(
                model, key, is_stress, vm_word, itime,
                oxx, txy,
                max_principal, min_principal, ovm, is_element_on,
                eids, header_dict, keys_map, log)
        except NotImplementedError:  # pragma: no cover
            raise
        except Exception as e:  # pragma: no cover
            log.error(str(e))
            if stop_on_failure:
                raise

        try:
            vm_word = get_bar_stress_strain(
                model, key, is_stress, vm_word, itime,
                oxx,
                max_principal, min_principal, ovm, is_element_on,
                eids, header_dict, keys_map, log)
        except NotImplementedError:  # pragma: no cover
            raise
        except Exception as e:  # pragma: no cover
            log.error(str(e))
            if stop_on_failure:
                raise

        try:
            vm_word = get_bar100_stress_strain(
                model, key, is_stress, vm_word, itime,
                oxx,
                max_principal, min_principal, ovm, is_element_on,
                eids, header_dict, keys_map, log)
        except NotImplementedError:  # pragma: no cover
            raise
        except Exception as e:  # pragma: no cover
            log.error(str(e))
            if stop_on_failure:
                raise

        try:
            vm_word = get_beam_stress_strain(
                model, key, is_stress, vm_word, itime,
                oxx,
                max_principal, min_principal, ovm, is_element_on,
                header_dict, keys_map, self.eid_map, log)
        except NotImplementedError:  # pragma: no cover
            raise
        except Exception as e:  # pragma: no cover
            log.error(str(e))
            if stop_on_failure:
                raise
        #-------------------------------------------------------------
        try:
            vm_word = get_plate_stress_strain(
                model, key, is_stress, vm_word, itime,
                oxx, oyy, txy, max_principal, min_principal, ovm, is_element_on,
                eids, header_dict, keys_map, log)
        except NotImplementedError:  # pragma: no cover
            raise
        except Exception as e:  # pragma: no cover
            log.error(str(e))
            if stop_on_failure:
                raise

        #vm_word = get_shear_stress_strain(
            #model, key, is_stress, vm_word, itime,
            #oxx, txy,
            #max_principal, min_principal, ovm, is_element_on,
            #eids, header_dict, keys_map)

        if is_stress:
            stress_obj = self.stress[key]
        else:
            stress_obj = self.strain[key]

        if len(stress_obj.composite_data_dict):
            str(stress_obj)
            vm_word = stress_obj.set_composite_stress_old(
                key, itime, oxx, oyy, txy, tyz, txz,
                max_principal, min_principal, ovm,
                is_element_on, header_dict,
            )

        try:
            vm_word = get_solid_stress_strain(
                model, key, is_stress, vm_word, itime,
                oxx, oyy, ozz, txy, tyz, txz,
                max_principal, mid_principal, min_principal, ovm, is_element_on,
                eids, header_dict, keys_map, log)
        except NotImplementedError:  # pragma: no cover
            raise
        except Exception as e:  # pragma: no cover
            log.error(str(e))
            if stop_on_failure:
                raise

        #o = 'ϵ' if is_strain else 'σ'
        #t = 'ϵ' if is_strain else '𝜏'
        if is_stress:
            word = 'Stress'
            fmt = '%.3f'
            #sigma = 'σ'
            #tau = '𝜏'
        else:
            word = 'Strain'
            fmt = '%.4e'
            #sigma = 'ϵ'
            #tau = 'ϵ'
        sigma = word + ' '
        tau = word + ' '

        # a form is the table of output...
        # Subcase 1         <--- formi  - form_isubcase
        #    Time 1
        #        Stress     <--- form0  - the root level
        #            oxx    <--- formis - form_itime_stress
        #            oyy
        #            ozz

        if vm_word == '':
            #print('vm_word is None')
            return icase

        form0: Form = (word, None, [])
        unused_formis = form0[2]
        subcase_id = _get_subcase_id(key)
        header = header_dict[(key, itime)]
        formi: list[Form] = []
        form_dict[(key, itime)].append(('Absolute Max Corner ' + word, None, formi))

        if is_stress and itime == 0:
            if is_element_on.min() == 0:  # if all elements aren't on
                print_empty_elements(self.result_geometry, eids, is_element_on, log)
                print(f'is_element_on = {is_element_on}')

                is_element_on = np.isfinite(oxx)
                is_element_on = is_element_on.astype('|i1')
                stress_res = GuiResult(
                    subcase_id, header=f'Stress - isElementOn: {header}', title='Stress\nisElementOn',
                    location='centroid', scalar=is_element_on, mask_value=0, data_format=fmt)

                cases[icase] = (stress_res, (subcase_id, 'Stress - isElementOn'))
                formi.append(('Stress - IsElementOn', icase, []))
                icase += 1

        #print('max/min', max_principal.max(), max_principal.min())
        # header = _get_nastran_header(case, dt, itime)
        if np.any(np.isfinite(oxx)):
            oxx_res = GuiResult(subcase_id, header=sigma + f'XX: {header}', title=sigma + 'XX',
                                location='centroid', scalar=oxx, data_format=fmt)
            cases[icase] = (oxx_res, (subcase_id, sigma + 'XX'))
            formi.append((sigma + 'XX', icase, []))
            icase += 1

        if np.any(np.isfinite(oyy)):
            oyy_res = GuiResult(subcase_id, header=word + f'YY: {header}', title=sigma + 'YY',
                                location='centroid', scalar=oyy, data_format=fmt)
            cases[icase] = (oyy_res, (subcase_id, sigma + 'YY'))
            formi.append((sigma + 'YY', icase, []))
            icase += 1

        if np.any(np.isfinite(ozz)):
            ozz_res = GuiResult(subcase_id, header=word + f'ZZ: {header}', title=sigma + 'ZZ',
                                location='centroid', scalar=ozz, data_format=fmt)
            cases[icase] = (ozz_res, (subcase_id, sigma + 'ZZ'))
            formi.append((sigma + 'ZZ', icase, []))
            icase += 1

        if np.any(np.isfinite(txy)):
            oxy_res = GuiResult(subcase_id, header=word + f'XY: {header}', title=word + 'XY',
                                location='centroid', scalar=txy, data_format=fmt)
            cases[icase] = (oxy_res, (subcase_id, tau + 'XY'))
            formi.append((tau + 'XY', icase, []))
            icase += 1

        if np.any(np.isfinite(tyz)):
            oyz_res = GuiResult(subcase_id, header=word + f'YZ: {header}', title=word + 'YZ',
                                location='centroid', scalar=tyz, data_format=fmt)
            cases[icase] = (oyz_res, (subcase_id, tau + 'YZ'))
            formi.append((tau + 'YZ', icase, []))
            icase += 1

        if np.any(np.isfinite(txz)):
            oxz_res = GuiResult(subcase_id, header=word + f'XZ: {header}', title=word + 'XZ',
                                location='centroid', scalar=txz, data_format=fmt)
            cases[icase] = (oxz_res, (subcase_id, tau + 'XZ'))
            formi.append((tau + 'XZ', icase, []))
            icase += 1

        if np.any(np.isfinite(max_principal)):
            maxp_res = GuiResult(subcase_id, header=f'MaxPrincipal: {header}', title=sigma + 'Max',
                                 location='centroid', scalar=max_principal, data_format=fmt)
            cases[icase] = (maxp_res, (subcase_id, sigma + 'Max'))
            formi.append((sigma + 'Max', icase, []))
            icase += 1

        if np.any(np.isfinite(mid_principal)):
            midp_res = GuiResult(subcase_id, header=f'MidPrincipal: {header}', title=sigma + 'Mid',
                                 location='centroid', scalar=mid_principal, data_format=fmt)
            cases[icase] = (midp_res, (subcase_id, sigma + 'Mid'))
            formi.append((sigma + 'Mid', icase, []))
            icase += 1

        if np.any(np.isfinite(min_principal)):
            minp_res = GuiResult(subcase_id, header=f'MinPrincipal: {header}', title=sigma + 'Min',
                                 location='centroid', scalar=min_principal, data_format=fmt)
            cases[icase] = (minp_res, (subcase_id, sigma + 'Min'))
            formi.append((sigma + 'Min', icase, []))
            icase += 1

        if vm_word is not None:
            ovm_res = GuiResult(subcase_id, header=f'{sigma} {vm_word}: {header}', title=sigma + vm_word,
                                location='centroid', scalar=ovm, data_format=fmt)
            cases[icase] = (ovm_res, (subcase_id, vm_word))
            formi.append((sigma + vm_word, icase, []))
            icase += 1

        #, case, header, form0
        return icase

def fill_responses(cases: Cases, model: OP2, icase: int) -> tuple[int, list[Form]]:
    """adds the optimization responses"""
    form_optimization = []
    #fractional_mass_response = model.op2_results.responses.fractional_mass_response
    #if fractional_mass_response is not None:
        #print(fractional_mass_response)

    des_filename = model.des_filename
    if des_filename is not None and os.path.exists(des_filename):
        des_desvars = read_des_filename(des_filename)
        if des_desvars:
            subcase_id = 0
            #eids = des_desvars['eids']
            fractional_mass = des_desvars['fractional_mass']
            minp_res = GuiResult(subcase_id, header='Fractional Mass', title='% Mass',
                                 location='centroid', scalar=fractional_mass, ) # data_format=fmt
            cases[icase] = (minp_res, (subcase_id, 'Fractional Mass'))
            form_optimization.append(('Fractional Mass', icase, []))
            icase += 1
    #f06_filename = model.f06_filename
    #print('f06_filename =', f06_filename)
    #from pyNastran.f06.dev.read_sol_200 import read_sol_200
    #read_sol_200(f06_filename)

    #desvars = model.op2_results.responses.desvars  # type: Desvars
    #if desvars is not None:
        #itop = np.where(desvars.label == 'TOPVAR')[0]
        #if len(itop):
            #print(desvars)
            #print('itop =', itop)
            #asdf
            #form_optimization.append(('TOPVAR', icase, []))

        #minp_res = GuiResult(subcase_id, header=f'MinPrincipal: {header}', title='MinPrincipal',
                             #location='centroid', scalar=min_principal, data_format=fmt)
        #cases[icase] = (minp_res, (subcase_id, 'MinPrincipal'))

        #desvars.internal_id = np.zeros(ndesvars, dtype='int32')
        #desvars.desvar_id = np.zeros(ndesvars, dtype='int32')
        #desvars.label = np.zeros(ndesvars, dtype='|U8')
        #desvars.lower = np.zeros(ndesvars, dtype='float32')
        #desvars.upper = np.zeros(ndesvars, dtype='float32')
        #desvars.delxv = np.zeros(ndesvars, dtype='float32')
        #desvars.dunno = np.zeros(ndesvars, dtype='float32')
    return icase, form_optimization


def _fill_nastran_displacements(cases: Cases, model: OP2,
                                key: NastranKey,
                                icase: int,
                                form_dict: FormDict,
                                header_dict: HeaderDict,
                                keys_map: KeysMap,
                                xyz_cid0: np.ndarray,
                                nnodes: int, node_ids: np.ndarray,
                                log: SimpleLogger,
                                dim_max: float=1.0,
                                prefix: str='',
                                coords: Optional[dict[int, Coord]]=None,
                                stop_on_failure: bool=False,
                                results_obj=None) -> int:
    """
    loads the nodal displacements/velocity/acceleration/eigenvector/spc/mpc forces

    coords : dict[int, Coord]; default=None
        the coordinate systems for the 'Transform' pulldown
    results_obj : RandomObjects; default=None
        when set, loads nodal tables from this random container (rms/no/psd/crm/ato)
    """
    # acoustic pressure is in acoustic_results.py
    if results_obj is not None:
        displacement_like = [
            (results_obj.displacements, 'Displacement', True),
            (results_obj.velocities, 'Velocity', True),
            (results_obj.accelerations, 'Acceleration', True),
            (results_obj.spc_forces, 'SPC Forces', False),
            (results_obj.mpc_forces, 'MPC Forces', False),
            (results_obj.load_vectors, 'LoadVectors', False),
        ]
    elif prefix == '':
        displacement_like = [
            # slot, name, deflects

            # TODO: what is a velocity/acceleration?
            #       is it a fringe, displacement, force?
            # result, name, deflects (vs. force)
            (model.displacements, 'Displacement', True),
            (model.velocities, 'Velocity', True),
            (model.accelerations, 'Acceleration', True),
            (model.eigenvectors, 'Eigenvectors', True),
            (model.spc_forces, 'SPC Forces', False),
            (model.mpc_forces, 'MPC Forces', False),

            (model.contact_forces, 'Contact Forces', False),
            (model.glue_forces, 'Glue Forces', False),

            (model.load_vectors, 'LoadVectors', False),
            #(model.applied_loads, 'AppliedLoads', False),
            (model.force_vectors, 'ForceVectors', False),
        ]
    else:  # pragma: no cover
        raise NotImplementedError(prefix)

    for (result, name, deflects) in displacement_like:
        if key not in result:
            continue
        resulti = result[key]
        if resulti.data.shape[2] != 6:
            model.log.warning(f'expected a vector and didnt get one...skipping!\n{str(resulti)}')
            continue

        for t123_offset in [0, 3]:
            #if t123_offset == 3:
                #continue
            try:
                icase = _fill_nastran_ith_displacement(
                    result, name, deflects, t123_offset,
                    cases, model, key, icase,
                    form_dict, header_dict, keys_map,
                    xyz_cid0,
                    nnodes, node_ids,
                    log,
                    dim_max=dim_max,
                    coords=coords)
            except ValueError:
                if not t123_offset == 3:
                    raise
                log.error('skipping %s result; t123_offset=%s; type=%s' % (
                    name, t123_offset, result[key].__class__.__name__))
                if stop_on_failure:
                    raise
            except Exception as e:  # pragma: no cover
                log.error(str(e))
                if stop_on_failure:
                    raise

    return icase

def _fill_nastran_ith_displacement(result, resname: str,
                                   deflects: bool, t123_offset: int,
                                   cases: Cases, model: OP2,
                                   key: NastranKey,
                                   icase: int,
                                   form_dict: FormDict,
                                   header_dict: HeaderDict,
                                   keys_map: KeysMap,
                                   xyz_cid0: np.ndarray,
                                   nnodes: int, node_ids: np.ndarray,
                                   log: SimpleLogger,
                                   dim_max: float=1.0,
                                   coords: Optional[dict[int, Coord]]=None) -> int:
    """helper for ``_fill_nastran_displacements`` to unindent the code a bit"""
    if t123_offset == 0:
        title1 = resname + ' T_XYZ'
    else:
        assert t123_offset == 3, t123_offset
        title1 = resname + ' R_XYZ'

    case = result[key]
    subcase_idi = case.isubcase
    if not hasattr(case, 'data'):
        print('str(%s) has no data...' % case.__class.__name__)
        return icase

    if not case.is_sort1:
        log.warning('Skipping because SORT2\n' + str(case))
        return icase

    ntimes = case.ntimes

    titles = []
    scales = []
    headers = []
    headers2 = []
    force_index_to_base_title_annotation = {
        0: {'title': 'F_', 'corner': 'F_'},
        3: {'title': 'M_', 'corner': 'M_'},
    }
    if deflects:
        nastran_res2 = DisplacementResults2(
            subcase_idi, node_ids, xyz_cid0, case,
            title=resname,
            t123_offset=t123_offset,
            dim_max=dim_max,
            data_format='%g', nlabels=None, labelsize=None,
            ncolors=None, colormap='', set_max_min=False,
            uname=resname, coords=coords)

        for itime in range(ntimes):
            # mode = 2; freq = 75.9575 Hz
            dt = case._times[itime]
            header = _get_nastran_header(case, dt, itime)
            header_dict[(key, itime)] = header
            keys_map[key] = KeyMap(case.subtitle, case.label,
                                   case.superelement_adaptivity_index,
                                   case.pval_step)

            headers2.append(header)
            cases[icase] = (nastran_res2, (itime, title1))  # do I keep this???
            formii: Form = (title1, icase, [])
            form_dict[(key, itime)].append(formii)
            icase += 1

        #if name == 'Displacement':
            # Displacement; itime=361 time=3.61 tnorm=1.46723
            #print('dmax = ', max(dmax))
            #pass
    else:
        dim_max = 1.0

        methods_txyz_rxyz = ['Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz']
        nastran_res2 = ForceResults2(
            subcase_idi, node_ids, xyz_cid0, case,
            title=resname,
            t123_offset=t123_offset,
            methods_txyz_rxyz=methods_txyz_rxyz,
            index_to_base_title_annotation=force_index_to_base_title_annotation,
            dim_max=dim_max,
            data_format='%g', nlabels=None, labelsize=None,
            ncolors=None, colormap='', set_max_min=False,
            uname=resname, coords=coords)
        for itime in range(ntimes):
            dt = case._times[itime]
            header = _get_nastran_header(case, dt, itime)
            header_dict[(key, itime)] = header
            keys_map[key] = KeyMap(case.subtitle, case.label,
                                   case.superelement_adaptivity_index,
                                   case.pval_step)

            #tnorm_abs_max = get_tnorm_abs_max(case, t123, tnorm, itime)
            #tnorm_abs_max = tnorm.max()
            headers2.append(header)
            cases[icase] = (nastran_res2, (itime, title1))  # do I keep this???
            formii: Form = (title1, icase, [])
            form_dict[(key, itime)].append(formii)
            icase += 1
    nastran_res2.headers = headers2
    return icase

def _fill_nastran_temperatures(cases: Cases, model: OP2,
                               key: NastranKey,
                               icase: int,
                               form_dict: FormDict,
                               header_dict: HeaderDict,
                               keys_map: KeysMap,
                               nnodes: int, log: SimpleLogger,
                               stop_on_failure: bool=False) -> int:
    """loads the nodal temperatures"""
    #nids = self.node_ids
    temperature_like = [
        (model.temperatures, 'Temperature'),
    ]
    for (result, name) in temperature_like:
        if key not in result:
            continue
        case = result[key]
        subcase_idi = case.isubcase
        if not hasattr(case, 'data'):
            continue

        if not case.is_sort1:
            log.warning('Skipping because SORT2\n' + str(case))
            continue
        assert case.is_sort1, case.is_sort1

        ntimes = case.ntimes
        for itime in range(ntimes):
            dt = case._times[itime]
            header = _get_nastran_header(case, dt, itime)
            header_dict[(key, itime)] = header
            keys_map[key] = KeyMap(case.subtitle, case.label,
                                   case.superelement_adaptivity_index,
                                   case.pval_step)

            loads = case.data[itime, :, :]
            nxyz = hypot_norm(loads[:, :3], axis=1)
            assert len(nxyz) == nnodes, 'len(nxyz)=%s nnodes=%s' % (
                len(nxyz), nnodes)

            temp_res = GuiResult(subcase_idi, header=f'{name}: {header}', title=name,
                                 location='node', scalar=loads[:, 0])
            cases[icase] = (temp_res, (0, name))
            form_dict[(key, itime)].append((name, icase, []))
            icase += 1
    return icase

def print_empty_elements(geometry: ResultGeometry,
                         element_ids: np.ndarray,
                         is_element_on: np.ndarray,
                         log: SimpleLogger) -> None:
    """
    Prints the first 20 elements that aren't supported as part of the
    stress results (dampers are expected to be off).
    """
    ioff = np.where(is_element_on == 0)[0]
    eids_off = element_ids[ioff]
    log.error(f'stress_eids_off = {eids_off}')

    etypes_off = geometry.get_element_type(eids_off)
    is_unexpected = ~np.isin(etypes_off, ['CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CVISC'])
    for eid, etype in zip(eids_off[is_unexpected][:20].tolist(),
                          etypes_off[is_unexpected][:20].tolist()):
        print(f'{etype} eid={eid}')
    print('-----------------------------------')


def _get_times(model: OP2,
               key: NastranKey) -> tuple[bool, bool, bool, np.ndarray]:
    """
    Get the times/frequencies/eigenvalues/loadsteps used on a given
    subcase
    """
    table_types = model.get_table_types()
    is_real = True
    is_data = False
    is_static = False
    times = None
    for table_type in table_types:
        if not model.has_result(table_type) or table_type.startswith('responses.'):
            #model.log.debug('no table_type=%s' % table_type)
            continue

        table = model.get_result(table_type)
        if table is None or len(table) == 0:
            continue
        #print(key, table, type(table))

        if key in table:
            case = table[key]
            if not (hasattr(case, 'is_real') and hasattr(case, 'data')):
                continue
            is_data = True
            #print(case)
            is_real = case.is_real

            # you're presumably looking here because of a bug
            # are you sure the keys are the right length?
            #print("is_real=%r nonlinear_factor=%r _times=%s" % (
                #is_real, case.nonlinear_factor, case._times))
            if case.nonlinear_factor is not None:
                times = case._times
                is_static = False
            else:
                is_static = True
                times = np.zeros(1, dtype='int32')
            #print('times = ', times)
            break
            #return is_data, is_static, is_real, times
    return is_data, is_static, is_real, times

def get_tnorm_abs_max(case, t123: np.ndarray,
                      tnorm: np.ndarray,
                      itime: int) -> float:
    """
    The normalization value is consistent for static, frequency, transient,
    and load step cases, but is independent for modal cases.
    """
    if case.analysis_code in [1, 5, 6, 10, 11]:
        # dependent
        # 1-statics
        # 5-frequency
        # 6-transient
        # 10-nonlinear statics
        # 11-old nonlinear statics
        tnorm_abs_max = tnorm.max()
    elif case.analysis_code in [2, 7, 8, 9]:
        # independent
        # 2-eigenvectors
        # 7-pre-buckling
        # 8-post-buckling
        # 9-complex eigenvalues
        tnorm_abs_max = hypot_norm(t123[itime, :, :], axis=1).max()
    else:
        raise NotImplementedError(f'analysis_code={case.analysis_code}\ncase:\n{case}')
    return tnorm_abs_max

def read_des_filename(des_filename: str) -> dict[str, np.ndarray]:
    """
    DESIGN CYCLE :    30
    1
    Topology Optimization Element Density Distribution
    Total number of element     3912
        1115       0
    0.1408992E-01
        1116       0
    0.1628276E-01
    """
    with open(des_filename, 'r') as des_file:
        lines = des_file.readlines()

    i = 0
    word, ncycles_str = lines[0].split(':')
    word = word.strip()
    assert word == 'DESIGN CYCLE'
    unused_ncycles = int(ncycles_str)
    i += 3
    assert lines[i].startswith('Total number of element'), lines[i]
    nelements = int(lines[i].split()[-1])
    i += 1

    eids = []
    fractional_mass = []
    for unused_ielement in range(nelements):
        #print(lines[i].strip())
        eid, zero = lines[i].split()
        frac = float(lines[i+1])
        assert zero == '0', lines[i].strip()
        eids.append(eid)
        fractional_mass.append(frac)
        i += 2
    eids = np.array(eids, dtype='int32')
    fractional_mass = np.array(fractional_mass, dtype='float32')
    desvars = {
        'eids' : eids,
        'fractional_mass' : fractional_mass,}
    return desvars


def _get_stress_table_types() -> list[str]:  # pragma: no cover
    """
    Gets the list of Nastran stress objects that the GUI supports
    """
    table_types = [
        # OES - tCode=5 thermal=0 s_code=0,1 (stress/strain)
        # OES - CELAS1/CELAS2/CELAS3/CELAS4 stress
        'celas1_stress',
        'celas2_stress',
        'celas3_stress',
        'celas4_stress',

        # OES - CELAS1/CELAS2/CELAS3/CELAS4 strain
        'celas1_strain',
        'celas2_strain',
        'celas3_strain',
        'celas4_strain',

        # OES - isotropic CROD/CONROD/CTUBE stress
        'crod_stress',
        'conrod_stress',
        'ctube_stress',

        # OES - isotropic CROD/CONROD/CTUBE strain
        'crod_strain',
        'conrod_strain',
        'ctube_strain',

        # OES - isotropic CBAR stress
        'cbar_stress',
        # OES - isotropic CBAR strain
        'cbar_strain',
        # OES - isotropic CBEAM stress
        'cbeam_stress',
        # OES - isotropic CBEAM strain
        'cbeam_strain',

        # OES - isotropic CTRIA3/CQUAD4 stress
        'ctria3_stress',
        'cquad4_stress',

        # OES - isotropic CTRIA3/CQUAD4 strain
        'ctria3_strain',
        'cquad4_strain',

        # OES - isotropic CTETRA/CHEXA/CPENTA stress
        'ctetra_stress',
        'chexa_stress',
        'cpenta_stress',

        # OES - isotropic CTETRA/CHEXA/CPENTA strain
        'ctetra_strain',
        'chexa_strain',
        'cpenta_strain',

        # OES - CSHEAR stress
        'cshear_stress',
        # OES - CSHEAR strain
        'cshear_strain',
        # OES - CEALS1 224, CELAS3 225
        'nonlinear_spring_stress',
        # OES - GAPNL 86
        'nonlinear_cgap_stress',
        # OES - CBUSH 226
        'nolinear_cbush_stress',
    ]

    table_types += [
        # OES - CTRIAX6
        'ctriax_stress',
        'ctriax_strain',

        'cbush_stress',
        'cbush_strain',
        'cbush1d_stress_strain',

        # OES - nonlinear CROD/CONROD/CTUBE stress
        'nonlinear_rod_stress',
        'nonlinear_rod_strain',

        # OESNLXR - CTRIA3/CQUAD4 stress
        'nonlinear_plate_stress',
        'nonlinear_plate_strain',
        #'hyperelastic_plate_stress',
        'hyperelastic_cquad4_strain',

        # OES - composite CTRIA3/CQUAD4 stress
        'cquad4_composite_stress',
        'cquad8_composite_stress',
        'ctria3_composite_stress',
        'ctria6_composite_stress',

        'cquad4_composite_strain',
        'cquad8_composite_strain',
        'ctria3_composite_strain',
        'ctria6_composite_strain',

        # OGS1 - grid point stresses
        'grid_point_surface_stresses',        # tCode=26
        'grid_point_volume_stresses',  # tCode=27
    ]
    return table_types

def _get_stress_times(model: OP2, isubcase: int) -> tuple[bool, bool, bool, Any]: # pragma: no cover
    """Are there any stress/strain results?"""
    table_types = _get_stress_table_types()
    is_real = True
    is_data = False
    is_static = False
    times = None
    for table_type in table_types:
        if not hasattr(model, table_type):
            # print('no table_type=%s' % table_type)
            continue
        table = getattr(model, table_type)
        if isubcase in table:
            is_data = True
            case = table[isubcase]
            is_real = case.is_real
            if case.nonlinear_factor is not None:
                times = case._times
                is_static = False
            else:
                is_static = True
                times = np.zeros(1, dtype='int32')
            break
            #return is_data, is_static, is_real, times
    return is_data, is_static, is_real, times

def _fill_op2_grid_point_surface_stresses(eids_all, cases, model: OP2,
                                          times, key: NastranKey,
                                          icase: int,
                                          form_dict: FormDict,
                                          header_dict: HeaderDict,
                                          keys_map: KeysMap) -> int:
    surface_stresses = model.op2_results.grid_point_stress.surface
    if key not in surface_stresses:
        return icase

    #grid_point_surface_stresses[(1, 1, 1, 0, 666, '', '')]
    #    type=GridPointSurfaceStressesArray nelements=99
    #    data: [1, nelements, 8] where 8=[nx, ny, txy, angle, majorP, minorP, tmax, ovm]
    #    node_element.shape = (99, 2)
    #    location.shape = (99,)
    #    data.shape = (1, 99, 8)
    #    sort1
    #    lsdvmns = [1]
    case = surface_stresses[key]

    if case.is_complex:
        return icase
    #print(case.get_stats())
    #eids_all = self.element_ids
    nelements = len(eids_all)
    keys_map[key] = KeyMap(case.subtitle, case.label,
                           case.superelement_adaptivity_index,
                           case.pval_step)
    subcase_id = key[0]


    eidsi = case.node_element[:, 0]
    nidsi = case.node_element[:, 1]

    icentroid = np.where(nidsi == 0)[0]
    eids_res = eidsi[icentroid]
    assert eids_res.min() > 0, eids_res
    ueids_res = np.unique(eids_res)
    #print('eids_res =', eids_res.tolist(), len(eids_res))
    #print('ueids_res=', ueids_res.tolist(), len(ueids_res))

    i = np.searchsorted(eids_all, ueids_res)
    ui = np.unique(i)
    j = np.where(i < len(ui) - 1)[0]
    i2 = i[j]

    #print('i        =', i.tolist(), len(i))
    #print('ui       =', ui.tolist(), len(ui))
    #print('j        =', j.tolist(), len(j))
    #print('i2       =', i2.tolist(), len(i2))
    #ueids_res2 = eids_all[i2]

    #ueids_res1 = ueids_res[:len(ui) - 1]
    #print('ueids_res1 =', ueids_res1.tolist(), len(ueids_res1))
    #print('ueids_res2 =', ueids_res2.tolist(), len(ueids_res2))

    #eid_exists = ueids_res1 == ueids_res2
    #print("eid_exists =", eid_exists)
    #ueids3 = ueids_res1[eid_exists]
    #print('ueids3=', ueids3, len(ueids3))

    if len(i2) != len(np.unique(i2)):
        msg = 'i_gpstress=%s is not unique\n' % str(i2)
        #print('eids = %s\n' % str(list(eids)))
        #print('eidsi = %s\n' % str(list(eidsi)))
        raise RuntimeError(msg)

    for itime, unused_dt in enumerate(times):
        dt = case._times[itime]
        header = _get_nastran_header(case, dt, itime)
        header_dict[(key, itime)] = header

        # [nx, ny, txy, angle, majorP, minorP, tmax, ovm]
        nx = np.full(nelements, np.nan, dtype='float32')
        ny = np.full(nelements, np.nan, dtype='float32')
        txy = np.full(nelements, np.nan, dtype='float32')
        angle = np.full(nelements, np.nan, dtype='float32')
        major = np.full(nelements, np.nan, dtype='float32')
        minor = np.full(nelements, np.nan, dtype='float32')
        tmax = np.full(nelements, np.nan, dtype='float32')
        ovm = np.full(nelements, np.nan, dtype='float32')

        nx[i2] = case.data[itime, i2, 0]
        ny[i2] = case.data[itime, i2, 1]
        txy[i2] = case.data[itime, i2, 2]
        angle[i2] = case.data[itime, i2, 3]
        major[i2] = case.data[itime, i2, 4]
        minor[i2] = case.data[itime, i2, 5]
        tmax[i2] = case.data[itime, i2, 6]
        ovm[i2] = case.data[itime, i2, 7]

        headers = ['nx', 'ny', 'txy', 'Max Principal', 'Min Principal', 'Max Shear', 'von Mises']
        form: list[Form] = [('Surface Stresses', None, [])]
        formi = form[0][2]
        form_dict[(key, itime)] = form

        for header, resi in zip(headers, (nx, ny, txy, angle, major, minor, ovm)):
            ese_res = GuiResult(subcase_id, header=header,
                                title=header, data_format='%.3e',
                                location='centroid', scalar=resi)
            cases[icase] = (ese_res, (subcase_id, header))
            formi.append((header, icase, []))
            icase += 1
    return icase

def _fill_op2_grid_point_stresses_volume_direct(nids: np.ndarray,
                                                cases,
                                                model: OP2,
                                                times: np.ndarray,
                                                key: NastranKey,
                                                icase: int,
                                                form_dict: FormDict,
                                                header_dict: HeaderDict,
                                                keys_map: KeysMap) -> int:
    volume_direct = model.op2_results.grid_point_stress.volume_direct
    if key not in volume_direct:
        return icase

    case = volume_direct[key]
    if case.is_complex:
        return icase
    nnodes = len(nids)

    keys_map[key] = KeyMap(case.subtitle, case.label,
                           case.superelement_adaptivity_index,
                           case.pval_step)
    subcase_id = key[0]

    nids2 = case.node
    i = np.searchsorted(nids, nids2)
    if len(i) != len(np.unique(i)):
        msg = 'i_gpstress=%s is not unique\n' % str(i)
        #print('eids = %s\n' % str(list(eids)))
        #print('eidsi = %s\n' % str(list(eidsi)))
        raise RuntimeError(msg)

    for itime, unused_dt in enumerate(times):
        dt = case._times[itime]
        header = _get_nastran_header(case, dt, itime)
        header_dict[(key, itime)] = header

        # volume direct
        #['ox', 'oy', 'oz', 'txy', 'tyz', 'txz', 'pressure', 'ovm']
        ox = np.full(nnodes, np.nan, dtype='float32')
        oy = np.full(nnodes, np.nan, dtype='float32')
        oz = np.full(nnodes, np.nan, dtype='float32')
        txy = np.full(nnodes, np.nan, dtype='float32')
        tyz = np.full(nnodes, np.nan, dtype='float32')
        txz = np.full(nnodes, np.nan, dtype='float32')
        ovm = np.full(nnodes, np.nan, dtype='float32')

        ox[i] = case.data[itime, :, 0]
        oy[i] = case.data[itime, :, 1]
        oz[i] = case.data[itime, :, 2]
        txy[i] = case.data[itime, :, 3]
        tyz[i] = case.data[itime, :, 4]
        txz[i] = case.data[itime, :, 5]
        ovm[i] = case.data[itime, :, 7]

        headers = ['Stress XX', 'Stress YY', 'Stress ZZ', 'Shear XY', 'Shear YZ', 'Shear XZ', 'von Mises']
        form: list[Form] = [('Volume Direct', None, [])]
        formi = form[0][2]
        form_dict[(key, itime)] = form

        for header, resi in zip(headers, (ox, oy, oz, txy, tyz, txz, ovm)):
            ese_res = GuiResult(subcase_id, header=header,
                                title=header, data_format='%.3e',
                                location='node', scalar=resi)
            cases[icase] = (ese_res, (subcase_id, header))
            formi.append((header, icase, []))
            icase += 1
    return icase


RANDOM_RESULT_TYPES = (
    ('rms', 'RMS'),
    ('no', 'NO'),
    ('psd', 'PSD'),
    ('crm', 'CRM'),
    ('ato', 'ATO'),
)


def _get_op2_keys(model: OP2) -> list[Any]:
    """
    Gets the ordered OP2 result keys for both combine=False (7-tuple keys)
    and combine=True (integer/mixed keys, e.g., HDF5 or Load Case Combination).
    """
    try:
        keys = model.get_key_order(filter_keys=False)
        if keys is not None:
            return keys
    except TypeError:
        pass

    keys_list = []
    seen = set()
    for table_type in model.get_table_types():
        if not model.has_result(table_type) or table_type.startswith('responses.'):
            continue
        table = model.get_result(table_type)
        if not isinstance(table, dict) or len(table) == 0:
            continue
        for key, case in table.items():
            if not (hasattr(case, 'is_real') and hasattr(case, 'data')):
                continue
            if key not in seen:
                seen.add(key)
                keys_list.append(key)
    return keys_list


def _get_random_keys(rand_obj) -> list[Any]:
    """Returns ordered unique keys present across all tables in a RandomObjects container."""
    keys = []
    seen = set()
    for attr in rand_obj.get_table_types(include_class=False):
        table = getattr(rand_obj, attr, None)
        if not isinstance(table, dict) or not table:
            continue
        for key in table:
            if key not in seen:
                seen.add(key)
                keys.append(key)
    return keys


def _get_random_times(rand_obj, key) -> Optional[np.ndarray]:
    """Returns the _times array for key from the first matching table in rand_obj."""
    for attr in rand_obj.get_table_types(include_class=False):
        table = getattr(rand_obj, attr, None)
        if isinstance(table, dict) and key in table:
            case = table[key]
            if hasattr(case, '_times') and len(case._times):
                return case._times
            return np.zeros(case.data.shape[0], dtype='int32')
    return None


def _unpack_key(key) -> tuple[int, int, int, int, int, str, str]:
    """Unpacks a 7-tuple NastranKey or an int subcase key (combine=True)."""
    if isinstance(key, int):
        return (key, 0, 1, 0, 0, '', '')
    if len(key) >= 7:
        return key[:7]
    padded = list(key) + [0, 1, 0, 0, '', '']
    return tuple(padded[:7])


def _fill_op2_random_results(
    res_helper: NastranGuiResults,
    cases: Cases,
    model: OP2,
    icase: int,
    keys_map: KeysMap,
    log: SimpleLogger,
    stop_on_failure: bool,
) -> tuple[int, dict[int, list[Form]], dict[int, KeyMap]]:
    """
    Loads random OP2 results (RMS, NO, PSD, CRM, ATO) into GUI cases.

    Returns
    -------
    icase : int
        next available case id
    random_forms_by_subcase : dict[int, list[Form]]
        subcase_id -> list of (rand_label, None, children) form tuples
    random_subcase_keymap : dict[int, KeyMap]
        subcase_id -> KeyMap metadata (for subcases that only have random results)
    """
    random_forms_by_subcase: dict[int, list[Form]] = defaultdict(list)
    random_subcase_keymap: dict[int, KeyMap] = {}

    op2_results = getattr(model, 'op2_results', None)
    if op2_results is None:
        return icase, random_forms_by_subcase, random_subcase_keymap

    settings: Settings = res_helper.gui.settings
    nastran_settings: NastranSettings = settings.nastran_settings
    dim_max = settings.dim_max
    use_new_terms = settings.use_new_terms
    nnodes = res_helper.nnodes
    nids = res_helper.node_ids
    eids = res_helper.element_ids
    geometry = res_helper.result_geometry
    coords = geometry.coords if geometry is not None else None
    element_rows = res_helper.element_rows

    for rand_attr, rand_label in RANDOM_RESULT_TYPES:
        rand_obj = getattr(op2_results, rand_attr, None)
        if rand_obj is None:
            continue
        rand_keys = _get_random_keys(rand_obj)
        if not rand_keys:
            continue

        forms_for_subcase: dict[int, list[Form]] = defaultdict(list)
        for key in rand_keys:
            times = _get_random_times(rand_obj, key)
            if times is None or len(times) == 0:
                continue

            subcase_id = _get_subcase_id(key)
            r_disp_dict: FormDict = defaultdict(list)
            r_stress_dict: FormDict = defaultdict(list)
            r_strain_dict: FormDict = defaultdict(list)
            r_force_dict: FormDict = defaultdict(list)
            r_header_dict: HeaderDict = {}
            r_keys_map: KeysMap = {}

            icase_start = icase

            # nodal (displacements, velocities, accelerations, spc/mpc forces, load vectors)
            icase = _fill_nastran_displacements(
                cases, model, key, icase,
                r_disp_dict, r_header_dict, r_keys_map,
                res_helper.xyz_cid0, nnodes, nids, log,
                dim_max=dim_max, coords=coords,
                stop_on_failure=stop_on_failure,
                results_obj=rand_obj,
            )

            # stress
            if nastran_settings.plate_stress:
                icase = get_plate_stress_strains2(
                    log, stop_on_failure,
                    cases, nids, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, use_new_terms, is_stress=True,
                    geometry=geometry, element_rows=element_rows,
                    results_obj=rand_obj)
            if nastran_settings.composite_plate_stress:
                icase = get_composite_plate_stress_strains2(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, is_stress=True,
                    geometry=geometry, element_rows=element_rows,
                    results_obj=rand_obj)
            if nastran_settings.rod_stress:
                icase = get_rod_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, is_stress=True,
                    element_rows=element_rows, results_obj=rand_obj)
            if nastran_settings.bar_stress:
                icase = get_bar_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, is_stress=True,
                    element_rows=element_rows, results_obj=rand_obj)
            if nastran_settings.beam_stress:
                icase = get_beam_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, is_stress=True,
                    element_rows=element_rows, results_obj=rand_obj)
            if nastran_settings.solid_stress:
                icase = get_solid_stress_strains2(
                    log, stop_on_failure,
                    cases, nids, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, use_new_terms, is_stress=True,
                    geometry=geometry, element_rows=element_rows,
                    results_obj=rand_obj)
            if nastran_settings.spring_stress:
                icase = get_spring_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, is_stress=True,
                    element_rows=element_rows, results_obj=rand_obj)
            if getattr(nastran_settings, 'cbush_stress', True):
                icase = get_bush_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, is_stress=True,
                    element_rows=element_rows, results_obj=rand_obj)
            if getattr(nastran_settings, 'cshear_stress', True):
                icase = get_shear_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_stress_dict, r_header_dict, r_keys_map,
                    log, is_stress=True,
                    element_rows=element_rows, results_obj=rand_obj)

            # strain
            if nastran_settings.plate_strain:
                icase = get_plate_stress_strains2(
                    log, stop_on_failure,
                    cases, nids, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, use_new_terms, is_stress=False,
                    geometry=geometry, element_rows=element_rows,
                    results_obj=rand_obj)
            if nastran_settings.composite_plate_strain:
                icase = get_composite_plate_stress_strains2(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, is_stress=False,
                    geometry=geometry, element_rows=element_rows,
                    results_obj=rand_obj)
            if nastran_settings.rod_strain:
                icase = get_rod_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, is_stress=False,
                    element_rows=element_rows, results_obj=rand_obj)
            if nastran_settings.bar_strain:
                icase = get_bar_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, is_stress=False,
                    element_rows=element_rows, results_obj=rand_obj)
            if nastran_settings.beam_strain:
                icase = get_beam_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, is_stress=False,
                    element_rows=element_rows, results_obj=rand_obj)
            if nastran_settings.solid_strain:
                icase = get_solid_stress_strains2(
                    log, stop_on_failure,
                    cases, nids, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, use_new_terms, is_stress=False,
                    geometry=geometry, element_rows=element_rows,
                    results_obj=rand_obj)
            if nastran_settings.spring_strain:
                icase = get_spring_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, is_stress=False,
                    element_rows=element_rows, results_obj=rand_obj)
            if getattr(nastran_settings, 'cbush_strain', True):
                icase = get_bush_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, is_stress=False,
                    element_rows=element_rows, results_obj=rand_obj)
            if getattr(nastran_settings, 'cshear_strain', True):
                icase = get_shear_stress_strains(
                    log, stop_on_failure,
                    cases, eids, model, times, key, icase,
                    r_strain_dict, r_header_dict, r_keys_map,
                    log, is_stress=False,
                    element_rows=element_rows, results_obj=rand_obj)

            # force
            if getattr(nastran_settings, 'rod_force', True):
                icase = get_rod_force(
                    eids, cases, model, times, key, icase,
                    r_force_dict, r_header_dict, r_keys_map, log,
                    element_rows=element_rows, force_obj=rand_obj)
            if nastran_settings.bar_force:
                icase = get_bar_force(
                    eids, cases, model, times, key, icase,
                    r_force_dict, r_header_dict, r_keys_map, log,
                    element_rows=element_rows, force_obj=rand_obj)
            if nastran_settings.beam_force:
                icase = get_beam_force(
                    eids, cases, model, times, key, icase,
                    r_force_dict, r_header_dict, r_keys_map, log,
                    element_rows=element_rows, force_obj=rand_obj)
            if nastran_settings.plate_force:
                icase = get_plate_force(
                    eids, cases, model, times, key, icase,
                    r_force_dict, r_header_dict, r_keys_map, log,
                    geometry=geometry, element_rows=element_rows,
                    force_obj=rand_obj)
            if nastran_settings.spring_force:
                icase = get_spring_force(
                    eids, cases, model, times, key, icase,
                    r_force_dict, r_header_dict, r_keys_map, log,
                    element_rows=element_rows, force_obj=rand_obj)
            if nastran_settings.cbush_force:
                icase = get_bush_force(
                    eids, cases, model, times, key, icase,
                    r_force_dict, r_header_dict, r_keys_map, log,
                    element_rows=element_rows, force_obj=rand_obj)
            if getattr(nastran_settings, 'cshear_force', True):
                icase = get_shear_force(
                    eids, cases, model, times, key, icase,
                    r_force_dict, r_header_dict, r_keys_map, log,
                    element_rows=element_rows, force_obj=rand_obj)

            if icase == icase_start:
                continue

            if key in r_keys_map:
                if key not in keys_map:
                    keys_map[key] = r_keys_map[key]
                if subcase_id not in random_subcase_keymap:
                    random_subcase_keymap[subcase_id] = r_keys_map[key]

            itimes_present = sorted({
                it for d in (r_disp_dict, r_stress_dict, r_strain_dict, r_force_dict)
                for (k, it) in d if k == key
            })
            for itime in itimes_present:
                form_outi: list[Form] = []
                if r_disp_dict[(key, itime)]:
                    form_outi += r_disp_dict[(key, itime)]
                if r_stress_dict[(key, itime)]:
                    form_outi.append(('Stress', None, r_stress_dict[(key, itime)]))
                if r_strain_dict[(key, itime)]:
                    form_outi.append(('Strain', None, r_strain_dict[(key, itime)]))
                if r_force_dict[(key, itime)]:
                    form_outi.append(('Force', None, r_force_dict[(key, itime)]))
                if not form_outi:
                    continue
                if len(itimes_present) == 1:
                    forms_for_subcase[subcase_id].extend(form_outi)
                else:
                    header = r_header_dict.get((key, itime), f'itime={itime}').strip()
                    forms_for_subcase[subcase_id].append((header, None, form_outi))

        for subcase_id, children in forms_for_subcase.items():
            if children:
                random_forms_by_subcase[subcase_id].append((rand_label, None, children))

    return icase, random_forms_by_subcase, random_subcase_keymap


def fill_op2_output(res_helper: NastranGuiResults,
                    op2_filename: str,
                    cases: Cases,
                    model: OP2,
                    form: list,
                    icase: int,
                    log: SimpleLogger) -> tuple[list, int]:
    """
    Common OP2 results loader shared between Nastran (NastranIO) and
    NastranV (nastran_io3).
    """
    keys = _get_op2_keys(model)
    assert keys is not None, keys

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

    res_helper.result_geometry = ResultGeometry.from_bdf(
        res_helper.model, node_id=res_helper.node_ids, xyz_cid0=res_helper.xyz_cid0)

    other_settings = res_helper.gui.settings.other_settings
    reference_pressure, is_rms_db = get_acoustic_reference_pressure(
        res_helper.model, other_settings.acoustic_reference_pressure,
        other_settings.units_model_in[-1], log)
    panel_eids = get_panel_element_ids(res_helper.model)

    stop_on_failure = res_helper.stop_on_failure
    for key in keys:
        unused_is_data, unused_is_static, unused_is_real, times = _get_times(model, key)
        if times is None:
            # SOL 111 ERP/PANCON only keys
            times = get_acoustic_times(model, key)
        if times is None:
            continue

        if res_helper.element_rows is None:
            res_helper.stress[key] = StressObject(model, key, res_helper.element_ids, is_stress=True)
            res_helper.strain[key] = StressObject(model, key, res_helper.element_ids, is_stress=False)

        ncases_old = icase

        icase = res_helper._fill_op2_oug_oqg(
            cases, model, key, icase,
            disp_dict, header_dict, keys_map,
            log, stop_on_failure=stop_on_failure)

        icase = fill_nastran_acoustic(
            cases, model, key, icase,
            disp_dict, header_dict, keys_map, times,
            res_helper.node_ids, res_helper.element_ids, panel_eids,
            reference_pressure=reference_pressure, is_rms_db=is_rms_db)

        icase = res_helper._fill_grid_point_forces(
            cases, model, key, icase,
            disp_dict, header_dict, keys_map,
            stop_on_failure=stop_on_failure)

        # stress
        icase = res_helper._fill_op2_centroidal_stress(
            cases, model, times, key, icase,
            stress_dict, header_dict, keys_map,
            log, stop_on_failure=stop_on_failure)

        # strain
        icase = res_helper._fill_op2_centroidal_strain(
            cases, model, times, key, icase,
            strain_dict, header_dict, keys_map,
            log, stop_on_failure=stop_on_failure)

        # force
        icase = res_helper._fill_op2_centroidal_force(
            cases, model, times, key, icase,
            force_dict, header_dict, keys_map,
            log, stop_on_failure=stop_on_failure)

        # strain energy
        icase = res_helper._fill_op2_centroidal_strain_energy(
            cases, model, times, key, icase,
            strain_energy_dict, header_dict, keys_map,
            log, stop_on_failure=stop_on_failure)

        ncases = icase - ncases_old
        if ncases:
            for itime, unused_dt in enumerate(times):
                new_key = (key, itime)
                key_itimes.append(new_key)

    # random results (RMS, NO, PSD, CRM, ATO)
    icase, random_forms_by_subcase, random_subcase_keymap = _fill_op2_random_results(
        res_helper, cases, model, icase, keys_map, log, stop_on_failure)

    form_resultsi = form_optimization
    basename = os.path.basename(str(op2_filename)).rstrip() if op2_filename else 'OP2'
    form_results = (basename + '-Results', None, form_optimization)

    if len(key_itimes) == 0 and len(random_forms_by_subcase) == 0:
        if form_optimization:
            form.append(form_results)
        else:
            log.error('No OP2 results were found')
        return form, icase

    form = build_sort1_table(
        key_itimes, keys_map, header_dict,
        form, form_results, form_resultsi,
        disp_dict, stress_dict, strain_dict, force_dict,
        strain_energy_dict, gpstress_dict,
        log,
        random_forms_by_subcase=random_forms_by_subcase,
        random_subcase_keymap=random_subcase_keymap)
    return form, icase


def build_sort1_table(key_itimes: list[tuple[NastranKey, int]],
                      keys_map: KeysMap,
                      header_dict: HeaderDict,
                      form, form_results, form_resultsi,
                      disp_dict, stress_dict, strain_dict, force_dict,
                      strain_energy_dict, gpstress_dict,
                      log: SimpleLogger,
                      random_forms_by_subcase: Optional[dict[int, list[Form]]]=None,
                      random_subcase_keymap: Optional[dict[int, KeyMap]]=None):
    """
    Combines the SORT1-based OP2 results (and optional random result folders)
    into a SORT1 table grouped by subcase.
    """
    is_results = False
    attached_random_subcases: set[int] = set()
    if random_forms_by_subcase is None:
        random_forms_by_subcase = {}
    if random_subcase_keymap is None:
        random_subcase_keymap = {}

    if len(key_itimes) > 0:
        form_resultsi_subcase = []
        key_itime0 = key_itimes[0]
        key0 = key_itime0[0]
        subcase_id_old, _, _, count_old, ogs_old, _, _ = _unpack_key(key0)

        keys_mapi = keys_map[key0]
        subtitle_old = keys_mapi.subtitle

        subcase_id = subcase_id_old
        counti = count_old
        ogs = ogs_old
        subtitle = subtitle_old

        for key_itime in key_itimes:
            key, itime = key_itime
            subcase_id, analysis_code, sort_method, counti, ogs, se_idx, pval_step = _unpack_key(key)

            mapped_key = keys_map[key]
            subtitle = mapped_key.subtitle
            superelement_adaptivity_index = mapped_key.superelement_adaptivity_index

            if subcase_id != subcase_id_old or subtitle != subtitle_old or ogs != ogs_old:
                if subcase_id_old in random_forms_by_subcase and subcase_id_old not in attached_random_subcases:
                    form_resultsi_subcase.extend(random_forms_by_subcase[subcase_id_old])
                    attached_random_subcases.add(subcase_id_old)
                    is_results = True
                count_str = '' if counti == 0 else ' ; opt_count=%s' % count_old
                ogs_str = '' if ogs == 0 else '; OGS=%s' % ogs_old
                subcase_str = 'Subcase %s; %s%s%s%s' % (
                    subcase_id_old, subtitle_old, superelement_adaptivity_index, count_str, ogs_str)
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
                msg += f'    subcase={subcase_id}\n'
                msg += f'    analysis_code={analysis_code}\n'
                msg += f'    sort_method={sort_method}\n'
                msg += f'    count={counti}\n'
                msg += f'    ogs={ogs}\n'
                msg += f'    superelement_adaptivity_index={se_idx!r}\n'
                msg += f'    pval_step={pval_step!r}\n'
                msg += '  itime=%s\n' % itime
                log.error(msg.rstrip() + '\n')
                continue
            header = header.strip()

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

        if subcase_id in random_forms_by_subcase and subcase_id not in attached_random_subcases:
            form_resultsi_subcase.extend(random_forms_by_subcase[subcase_id])
            attached_random_subcases.add(subcase_id)
            is_results = True

        if subcase_id and form_resultsi_subcase:
            count_str = '' if counti == 0 else ' ; opt_count=%s' % count_old
            ogs_str = '' if ogs == 0 else '; OGS=%s' % ogs_old
            subcase_str = 'Subcase %s; %s%s%s' % (subcase_id, subtitle, count_str, ogs_str)
            res = (
                subcase_str.strip('; '),
                None,
                form_resultsi_subcase
            )
            form_resultsi.append(res)

    # attach any random-only subcases (not already attached above)
    for subcase_id, rand_forms in random_forms_by_subcase.items():
        if subcase_id in attached_random_subcases or not rand_forms:
            continue
        km = random_subcase_keymap.get(subcase_id)
        subtitle = km.subtitle if km is not None else ''
        subcase_str = f'Subcase {subcase_id}; {subtitle}'.strip('; ')
        form_resultsi.append((subcase_str, None, list(rand_forms)))
        is_results = True

    if is_results:
        form.append(form_results)
    return form
