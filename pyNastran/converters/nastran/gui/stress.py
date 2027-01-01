# coding: utf-8
from __future__ import annotations
import sys
import traceback
from copy import deepcopy
from functools import wraps
from collections import defaultdict
from typing import Optional, TYPE_CHECKING
import numpy as np

from pyNastran.femutils.utils import unique2d, get_rows, ElementRowMap # pivot_table,

from pyNastran.op2.result_objects.stress_object import _get_nastran_header
from pyNastran.op2.op2_interface.op2_classes import (
    RealBarStressArray, # ComplexBarStressArray,
    #RealSolidStressArray, RealSolidStressArrayNx, ComplexSolidStressArray,
)
# from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import RealSolidArray
# from pyNastran.op2.tables.oes_stressStrain.real.oes_solids_nx import RealSolidArrayNx
# from pyNastran.op2.tables.oes_stressStrain.complex.oes_solids import ComplexSolidArray

from pyNastran.converters.nastran.gui.result_objects.simple_table_results import SimpleTableResults
from pyNastran.converters.nastran.gui.result_objects.layered_table_results import (
    LayeredTableResults)

from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import (
    PlateStrainStressResults, plate_cases_to_iresult, _get_plates)
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import (
    SolidStrainStressResults, solid_cases_to_iresult)
from pyNastran.op2.tools.results.nodal_averaging import get_plate_cases, get_solid_cases
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import (
    CompositeStrainStressResults, get_composite_methods, _composite_method_map)
from pyNastran.converters.nastran.gui.types import CasesDict, NastranKey, KeysMap, KeyMap

if TYPE_CHECKING: # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tools.result_transforms import ResultGeometry
    from pyNastran.op2.result_objects.stress_object import CompositeDict


def nocrash_log(func):
    @wraps(func)
    def wrapper(log: SimpleLogger, stop_on_failure: bool,
                cases, *args, **kwargs):
        assert isinstance(cases, dict), cases
        ncases = len(cases)
        try:
            icase = func(cases, *args, **kwargs)
        except NotImplementedError:  # pragma: no cover
            raise
        except (AttributeError, TypeError) as e:  # pragma: no cover
            raise
        except Exception as e:
            raise
            #print('dont crash...')
            traceback.print_exc(file=sys.stdout)
            log.error(str(e))
            if stop_on_failure:
                raise
            ncases2 = len(cases)
            # TODO: was icase += ncases2 - ncases; explicitly pass icase?
            icase = ncases2 - ncases
        return icase
    return wrapper

def _get_subcase_id(key: NastranKey | int) -> int:
    return int(key) if isinstance(key, (int, np.integer)) else int(key[0])


def _match_element_ids(eids: np.ndarray,
                       eidsi: np.ndarray,
                       element_rows: Optional[ElementRowMap]=None,
                       ) -> tuple[np.ndarray, np.ndarray]:
    """Returns (gui_rows, case_indices) for elements present in both eids and eidsi."""
    common_eids, _, j = np.intersect1d(eids, eidsi, return_indices=True)
    if len(common_eids) == 0:
        return np.empty(0, dtype='int32'), np.empty(0, dtype='int32')
    i = get_rows(eids, common_eids, element_rows)
    return i, j


def _reduce_station_data(data: np.ndarray,
                         station_eids: np.ndarray,
                         headers: Optional[list[str]]=None) -> tuple[np.ndarray, np.ndarray]:
    """
    Reduces (ntimes, nstations, nresults) station data to
    (ntimes, nelements, nresults).

    For real arrays, 'smax'/'emax' columns take the max across stations and
    'smin'/'emin' columns take the min across stations; all other columns
    (and complex arrays) pick the station with the largest |value| per element
    (preserving sign or complex value).
    """
    ueids, inv = np.unique(station_eids, return_inverse=True)
    ntimes, nstations, nresults = data.shape
    nelements = len(ueids)
    if nstations == nelements:
        return ueids, data[:, np.argsort(station_eids), :]
    out = np.empty((ntimes, nelements, nresults), dtype=data.dtype)
    is_real = not np.iscomplexobj(data)
    max_cols = set()
    min_cols = set()
    if is_real and headers is not None:
        for icol, h in enumerate(headers):
            if h in ('smax', 'emax'):
                max_cols.add(icol)
            elif h in ('smin', 'emin'):
                min_cols.add(icol)
    abs_data = np.abs(data)
    order = np.argsort(inv, kind='mergesort')
    inv_sorted = inv[order]
    splits = np.flatnonzero(np.r_[True, inv_sorted[1:] != inv_sorted[:-1]])
    ends = np.r_[splits[1:], len(inv_sorted)]
    for ielem, (s0, s1) in enumerate(zip(splits, ends)):
        idx = order[s0:s1]
        if len(idx) == 1:
            out[:, ielem, :] = data[:, idx[0], :]
        else:
            best = np.argmax(abs_data[:, idx, :], axis=1)  # (ntimes, nresults)
            out[:, ielem, :] = np.take_along_axis(
                data[:, idx, :], best[:, np.newaxis, :], axis=1)[:, 0, :]
            for icol in max_cols:
                out[:, ielem, icol] = np.max(data[:, idx, icol], axis=1)
            for icol in min_cols:
                out[:, ielem, icol] = np.min(data[:, idx, icol], axis=1)
    return ueids, out


@nocrash_log
def get_rod_stress_strains(cases: CasesDict,
                           eids: np.ndarray,
                           model: OP2,
                           times: np.ndarray,
                           key: NastranKey,
                           icase: int,
                           form_dict, header_dict,
                           keys_map: KeysMap,
                           log: SimpleLogger,
                           is_stress: bool,
                           element_rows: Optional[ElementRowMap]=None,
                           results_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    """
    subcase_id = _get_subcase_id(key)
    if is_stress:
        stress = model.op2_results.stress if results_obj is None else results_obj
        rods = [
            stress.crod_stress, stress.conrod_stress, stress.ctube_stress,
        ]
        word = 'Stress'
    else:
        strain = model.op2_results.strain if results_obj is None else results_obj
        rods = [
            strain.crod_strain, strain.conrod_strain, strain.ctube_strain,
        ]
        word = 'Strain'

    #titles = []
    rod_cases = []
    rod_ieids = []
    rod_js = []
    for result in rods:
        if key not in result:
            continue
        case = result[key]

        eidsi = case.element
        i, j = _match_element_ids(eids, eidsi, element_rows)
        if len(i) == 0:
            continue
        rod_cases.append(case)
        rod_ieids.append(i)
        rod_js.append(j)
    if not rod_ieids:
        return icase

    rod_ieids = np.hstack(rod_ieids)
    ieid_max = len(eids)
    #print('ieid_max =', ieid_max)

    case = rod_cases[0]
    case_headers = case.get_headers()
    #print(case_headers)
    if is_stress:
        #sigma = 'σ'
        method_map = {
            'axial' : 'Axial',
            'torsion' : 'Torsion',
            'SMa' : 'MS_axial',
            'SMt' : 'MS_torsion',
            #'omax' : 'σmax',
            #'omin' : 'σmin',
            #'von_mises' : 'σ von Mises',
        }
        data_format = '%.3f'
    else:
        #sigma = 'ϵ'
        method_map = {
            'axial' : 'Axial',
            'torsion' : 'Torsion',
            'SMa' : 'MS_axial',
            'SMt' : 'MS_torsion',
            #'emax' : 'ϵmax',
            #'emin' : 'ϵmin',
            #'von_mises' : 'ϵ von Mises',
        }
        data_format = '%.3e'
    methods = [method_map.get(headeri, headeri) for headeri in case_headers]

    scalars_array = []
    for case, j in zip(rod_cases, rod_js):
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)
        scalars = case.data[:, j, :]
        scalars_array.append(scalars)

    if len(scalars_array) == 0:
        return icase

    scalars_array = concatenate_scalars(scalars_array)
    headers = [] # sidebar word
    res = SimpleTableResults(
        subcase_id, headers, rod_ieids, ieid_max, scalars_array, methods,
        data_format=data_format,
        colormap='', uname='Rod ' + word)

    icase = add_simple_methods_to_form(icase, cases, key, subcase_id, word, res, case,
                                       form_dict, header_dict, methods,
                                       name='Rod')
    return icase

@nocrash_log
def get_bar_stress_strains(cases: CasesDict,
                           eids: np.ndarray,
                           model: OP2,
                           times: np.ndarray,
                           key: NastranKey,
                           icase: int,
                           form_dict, header_dict,
                           keys_map: KeysMap,
                           log: SimpleLogger,
                           is_stress: bool,
                           element_rows: Optional[ElementRowMap]=None,
                           results_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    """
    #print("***stress eids=", eids)
    subcase_id = _get_subcase_id(key)
    if is_stress:
        stress = model.op2_results.stress if results_obj is None else results_obj
        result = stress.cbar_stress
        word = 'Stress'
        method_map = {
             's1a' : 'Stress 1A',
             's2a' : 'Stress 2A',
             's3a' : 'Stress 3A',
             's4a' : 'Stress 4A',

             's1b' : 'Stress 1B',
             's2b' : 'Stress 2B',
             's3b' : 'Stress 3B',
             's4b' : 'Stress 4B',

             's1c' : 'Stress 1C',
             's1d' : 'Stress 1D',
             's2c' : 'Stress 2C',
             's2d' : 'Stress 2D',

            'axial' : 'Stress XX',
            'MS_tension' : 'MS_tension',
            'MS_compression' : 'MS_compression',
            'smaxa' : 'Max Principal A',
            'smina' : 'Min Principal A',
            'smaxb' : 'Max Principal B',
            'sminb' : 'Min Principal B',
            'smax' : 'Max Principal',
            'smin' : 'Min Principal',
            's1' : 'Stress 1',
            's2' : 'Stress 2',
            's3' : 'Stress 3',
            's4' : 'Stress 4',
            #'von_mises' : 'σ von Mises',
        }
        data_format = '%.3f'
    else:
        strain = model.op2_results.strain if results_obj is None else results_obj
        result = strain.cbar_strain
        word = 'Strain'
        method_map = {
            'e1a' : 'Strain 1A',
            'e2a' : 'Strain 2A',
            'e3a' : 'Strain 3A',
            'e4a' : 'Strain 4A',

            'e1b' : 'Strain 1B',
            'e2b' : 'Strain 2B',
            'e3b' : 'Strain 3B',
            'e4b' : 'Strain 4B',

            'e1c': 'Strain 1C',
            'e1d': 'Strain 1D',
            'e2c': 'Strain 2C',
            'e2d': 'Strain 2D',

           'axial' : 'Strain XX',
           'MS_tension' : 'MS_tension',
           'MS_compression' : 'MS_compression',
           'emaxa' : 'Max Principal A',
           'emina' : 'Min Principal A',
           'emaxb' : 'Max Principal B',
           'eminb' : 'Min Principal B',
           'emax' : 'Max Principal',
           'emin' : 'Min Principal',
           'e1' : 'Strain 1',
           'e2' : 'Strain 2',
           'e3' : 'Strain 3',
           'e4' : 'Strain 4',
            #'emax' : 'ϵmax',
            #'emin' : 'ϵmin',
            #'von_mises' : 'ϵ von Mises',
        }
        data_format = '%.3e'

    if key not in result:
        return icase
    case = result[key]
    case_headers = list(case.get_headers())

    eidsi = case.element
    data = case.data
    # CBAR-100 station output has repeated element ids and a 'sd'/'station' column
    if case_headers and case_headers[0] in ('sd', 'station'):
        case_headers = case_headers[1:]
        data = data[:, :, 1:]
    if len(eidsi) != len(np.unique(eidsi)):
        eidsi, data = _reduce_station_data(data, eidsi)

    i, j = _match_element_ids(eids, eidsi, element_rows)
    if len(i) == 0:
        return icase

    bar_ieids = i
    ieid_max = len(eids)
    methods = [method_map.get(headeri, headeri) for headeri in case_headers]

    keys_map[key] = KeyMap(case.subtitle, case.label,
                           case.superelement_adaptivity_index,
                           case.pval_step)
    scalars_array = data[:, j, :]

    exclude_tension_margin = False
    exclude_compression_margin = False
    if 'MS_tension' in methods and 'MS_compression' in methods:
        # real
        itension = methods.index('MS_tension')
        icompression = methods.index('MS_compression')
        exclude_tension_margin = np.allclose(np.abs(scalars_array[:, :, itension]).max(), 0.0)
        exclude_compression_margin = np.allclose(np.abs(scalars_array[:, :, icompression]).max(), 0.0)
        iresults = list(range(len(methods)))
        for idx in sorted(
            ([icompression] if exclude_compression_margin else []) +
            ([itension] if exclude_tension_margin else []),
            reverse=True,
        ):
            methods.pop(idx)
            iresults.pop(idx)

    if exclude_tension_margin or exclude_compression_margin:
        scalars_array = scalars_array[:, :, iresults]

    headers = [] # sidebar word
    res = SimpleTableResults(
        subcase_id, headers, bar_ieids, ieid_max, scalars_array, methods,
        data_format=data_format,
        colormap='', uname='Bar ' + word)

    icase = add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods,
        name='Bar')
    return icase

@nocrash_log
def get_beam_stress_strains(cases: CasesDict,
                            eids: np.ndarray,
                            model: OP2,
                            times: np.ndarray,
                            key: NastranKey,
                            icase: int,
                            form_dict, header_dict,
                            keys_map: KeysMap,
                            log: SimpleLogger,
                            is_stress: bool,
                            element_rows: Optional[ElementRowMap]=None,
                            results_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    Reduces multi-station CBEAM stress/strain to one centroidal value per element
    by picking the station with the largest |value| (preserving sign/complex value).
    """
    subcase_id = _get_subcase_id(key)
    if is_stress:
        stress = model.op2_results.stress if results_obj is None else results_obj
        beams = [stress.cbeam_stress]
        word = 'Stress'
        method_map = {
            'sxc' : 'Stress C',
            'sxd' : 'Stress D',
            'sxe' : 'Stress E',
            'sxf' : 'Stress F',
            'MS_tension' : 'MS_tension',
            'MS_compression' : 'MS_compression',
            'smax' : 'Max Principal',
            'smin' : 'Min Principal',
        }
        data_format = '%.3f'
    else:
        strain = model.op2_results.strain if results_obj is None else results_obj
        beams = [strain.cbeam_strain]
        word = 'Strain'
        method_map = {
            'sxc' : 'Strain C',
            'sxd' : 'Strain D',
            'sxe' : 'Strain E',
            'sxf' : 'Strain F',

            'exc' : 'Strain C',
            'exd' : 'Strain D',
            'exe' : 'Strain E',
            'exf' : 'Strain F',
            'MS_tension' : 'MS_tension',
            'MS_compression' : 'MS_compression',
            'smax' : 'Max Principal',
            'smin' : 'Min Principal',
            'emax' : 'Max Principal',
            'emin' : 'Min Principal',
        }
        data_format = '%.3e'

    beam_cases = []
    beam_ieids = []
    scalars_list: list[np.ndarray] = []
    for result in beams:
        if key not in result:
            continue
        case = result[key]
        station_eids = case.element_node[:, 0]
        ueids, reduced = _reduce_station_data(
            case.data, station_eids, headers=list(case.get_headers()))
        i, j = _match_element_ids(eids, ueids, element_rows)
        if len(i) == 0:
            continue
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)
        beam_cases.append(case)
        beam_ieids.append(i)
        scalars_list.append(reduced[:, j, :])
    if not beam_ieids:
        return icase

    beam_ieids = np.hstack(beam_ieids)
    ieid_max = len(eids)
    case = beam_cases[0]
    case_headers = case.get_headers()
    methods = [method_map.get(headeri, headeri) for headeri in case_headers]
    scalars_array = concatenate_scalars(scalars_list)

    headers = [] # sidebar word
    res = SimpleTableResults(
        subcase_id, headers, beam_ieids, ieid_max, scalars_array, methods,
        data_format=data_format,
        colormap='', location='centroid', uname='Beam ' + word)

    icase = add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods,
        name='Beam')
    return icase

@nocrash_log
def get_plate_stress_strains(cases: CasesDict,
                             eids: np.ndarray,
                             model: OP2,
                             times: np.ndarray,
                             key: NastranKey,
                             icase: int,
                             form_dict, header_dict,
                             keys_map: KeysMap,
                             log: SimpleLogger,
                             use_old_sidebar_objects: bool,
                             is_stress: bool,
                             prefix: str='',
                             element_rows: Optional[ElementRowMap]=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    Gets the max/min stress for each layer.

    key : varies
        (1, 5, 1, 0, 0, '', '')
        (isubcase, analysis_code, sort_method, count, ogs,
         superelement_adaptivity_index, pval_step)
    """
    if not use_old_sidebar_objects:  # pragma: no cover
        return icase
    plates, word, subcase_id, analysis_code = _get_plates(model, key, is_stress, prefix)
    word += ' (centroid)'

    #analysis_code = key[1]
    ##print("***stress eids=", eids)
    #subcase_id = key[0]
    #if prefix == 'modal_contribution':
        #results = model.op2_results.modal_contribution
        #preword = 'Modal Contribution '
    #elif prefix == '':
        #results = model
        #preword = ''
    #else:  # pragma: no cover
        #raise NotImplementedError(prefix)

    #if is_stress:
        #plates = [
            #results.ctria3_stress, results.cquad4_stress,
            #results.ctria6_stress, results.cquad8_stress,
            #results.ctriar_stress, results.cquadr_stress, # results.cquad_stress,
        #]
        #word = preword + 'Stress (centroid)'
    #else:
        #plates = [
            #results.ctria3_strain, results.cquad4_strain,
            #results.ctria6_strain, results.cquad8_strain,
            #results.ctriar_strain, results.cquadr_strain, # results.cquad_strain,
        #]
        #word = preword + 'Strain (centroid)'

    #titles = []
    plate_cases = []
    plates_ieids = []
    #print('key =', key)
    for iplate, result in enumerate(plates):
        #if result:
        #print(f'keys[{iplate}] = {result.keys()}')
        if key not in result:
            continue
        case = result[key]

        if analysis_code in [5, 9]:  # complex
            # 5-freq
            # 9-complex eigenvalues
            if not case.is_complex:
                log.info(f'skipping:\n{case}{case.code_information()}')
                continue
        else:
            assert analysis_code in [1, 2, 6, 7, 8, 10], case.code_information()
            # 1-statics
            # 2-modes
            # 6-transient
            # 7-pre buckling
            # 8-post buckling
            # 10-nonlinear statics
            if not case.is_real:
                log.info(f'skipping:\n{case}{case.code_information()}')
                continue

        nnodes_per_element = case.nnodes_per_element
        nlayers_per_element = nnodes_per_element * 2
        eidsi = case.element_node[::nlayers_per_element, 0]  # ::2 is for layer skipping
        #print(case.element_name, eidsi)
        i = get_rows(eids, eidsi, element_rows)
        if len(i) != len(np.unique(i)):
            #print(case.element_node)
            #print('element_name=%s nnodes_per_element=%s' % (case.element_name, nnodes_per_element))
            #print('iplate = %s' % i)
            #print('  eids = %s' % eids)
            #print('  eidsiA = %s' % case.element_node[:, 0])
            #print('  eidsiB = %s' % eidsi)
            msg = 'i%s (plate)=%s is not unique' % (case.element_name, str(i))
            #msg = 'iplate=%s is not unique' % str(i)
            log.warning(msg)
            continue
        if i.max() == len(eids):
            log.error('skipping because lookup is out of range...')
            continue
        #print('i =', i, i.max())
        #print('eids =', eids, len(eids))
        #print('eidsi =', eidsi, eids)
        #print(f'------------adding i={i} for {case.element_name}-----------')
        plate_cases.append(case)
        plates_ieids.append(i)
    if not plates_ieids:
        return icase

    plates_ieids = np.hstack(plates_ieids)
    ieid_max = len(eids)
    #print('ieid_max =', ieid_max)

    case = plate_cases[0]
    case_headers = case.get_headers()
    #print(case_headers)
    if is_stress:
        method_map = {
            'fiber_curvature' : 'FiberCurvature',
            'fiber_distance' : 'FiberDistance',
            'oxx' : 'Normal XX',
            'oyy' : 'Normal YY',
            'txy' : 'Shear XY',
            'angle' : 'Theta',
            'omax' : 'Max Principal',
            'omin' : 'Min Principal',
            'von_mises' : 'von Mises',
            'max_shear' : 'Max Shear',
        }
    else:
        method_map = {
            'fiber_curvature' : 'FiberCurvature',
            'fiber_distance' : 'FiberDistance',
            'exx' : 'Normal XX',
            'eyy' : 'Normal YY',
            'exy' : 'Shear XY',
            'angle' : 'Theta',
            'emax' : 'Max Principal',
            'emin' : 'Min Principal',
            'evm' : 'von Mises',
            'von_mises' : 'von Mises',
            'max_shear' : 'Max Shear',
        }
    methods = [method_map[headeri] for headeri in case_headers]
    #if 'Mises' in methods:
        #methods.append('Max shear')
    #else:
        #methods.append(f'{sigma} von Mises')

    #if case.is_von_mises:
        #vm_word = 'vonMises'
    #else:
        #vm_word = 'maxShear'

    #headersi = case.get_headers()
    #print('headersi =', headersi)

    scalars_array = []
    for case in plate_cases:
        #if case.is_complex:
            #print(f"skipping {case.class_name} because it's complex")
            #model.log.warning(f"skipping {case.class_name} because it's complex")
            #continue

        ntimes, nnodes_nlayers, nresults = case.data.shape
        #self.data[self.itime, self.itotal, :] = [fd, oxx, oyy,
        #                                         txy, angle,
        #                                         majorP, minorP, ovm]
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)

        nnodes_per_element = case.nnodes_per_element
        nelements_nnodes = nnodes_nlayers // 2
        nelements = nelements_nnodes // nnodes_per_element
        nlayers = 2
        scalars = case.data.reshape(ntimes, nelements, nnodes_per_element, nlayers, nresults)
        scalars_array.append(scalars[:, :, 0, :, :])

    if len(scalars_array) == 0:
        return icase

    element_name = case.element_name
    scalars_array = concatenate_scalars(scalars_array)

    #titles = []  # legend title
    headers = [] # sidebar word
    res = LayeredTableResults(
        subcase_id, headers, plates_ieids, ieid_max, scalars_array, methods,
        data_formats=None,
        colormap='', uname='Plate ' + word)

    if 'fiber_curvature' in case_headers:
        layer_names = {
            0 : 'Layer 1 (Mean)',
            1 : 'Layer 2 (Slope)',
        }
    else:
        layer_names = {
            0 : 'Layer 1 (Upper)',
            1 : 'Layer 2 (Lower)',
        }

    times = case._times

    form_names = []
    for itime, dt in enumerate(times):
        #dt = case._times[itime]
        header = _get_nastran_header(case, dt, itime)
        header2 = header.replace(' = ', '=')
        header_dict[(key, itime)] = header

        formi = []
        form = form_dict[(key, itime)]
        form.append(('Plate ' + word, None, formi))
        # formi = form[0][2]
        form_dict[(key, itime)] = form

        form_namesi = []
        for ilayer in range(2):
            layer = layer_names[ilayer]
            form_layeri = []
            formi.append((layer, None, form_layeri))

            form_namesii = []
            for imethod, method in enumerate(methods):
                #cases[icase] = (res, (subcase_id, header))
                cases[icase] = (res, (subcase_id, (itime, ilayer, imethod, header)))
                form_layeri.append((f'{method} ({layer})', icase, []))
                form_name2 = f'{element_name} Plate {word}: {method} ({layer}) {header2}'.rstrip()
                form_namesii.append(form_name2)
                icase += 1
            form_namesi.append(form_namesii)
        form_names.append(form_namesi)
    res.form_names = np.array(form_names)
    return icase

def _add_layered_plate_stress_strains(cases: CasesDict,
                                      eids: np.ndarray,
                                      model: OP2,
                                      key: NastranKey,
                                      icase: int,
                                      form_dict, header_dict,
                                      keys_map: KeysMap,
                                      log: SimpleLogger,
                                      is_stress: bool,
                                      prefix: str='',
                                      element_rows: Optional[ElementRowMap]=None,
                                      results_obj=None) -> int:
    """
    Loads complex or random plate stress/strain (e.g., ComplexPlateStressArray,
    RandomPlateStressArray, RandomPlateVMStressArray, RandomPlateStrainArray)
    as centroidal Upper/Lower LayeredTableResults.
    """
    subcase_id = _get_subcase_id(key)
    if results_obj is not None:
        results = results_obj
        preword = ''
    elif prefix == 'modal_contribution':
        results = model.op2_results.modal_contribution
        preword = 'Modal Contribution '
    elif prefix == '':
        results = model.op2_results.stress if is_stress else model.op2_results.strain
        preword = ''
    else:  # pragma: no cover
        raise NotImplementedError(prefix)

    word = preword + ('Stress' if is_stress else 'Strain')
    suffix = 'stress' if is_stress else 'strain'
    plate_names = ['ctria3', 'cquad4', 'ctria6', 'cquad8', 'ctriar', 'cquadr']

    plate_cases = []
    plate_ieids = []
    scalars_list = []
    for pname in plate_names:
        result_dict = getattr(results, f'{pname}_{suffix}', None)
        if not result_dict or key not in result_dict:
            continue
        case = result_dict[key]
        # when called as fallback for standard results, only handle complex/random
        # (real standard 8-column plates are handled by PlateStrainStressResults2)
        if results_obj is None and case.is_real and case.data.shape[2] == 8:
            continue
        en = case.element_node
        icentroid = np.where(en[:, 1] == 0)[0]
        if len(icentroid) == 0 or len(icentroid) % 2 != 0:
            continue
        eidsi = en[icentroid[::2], 0]
        i, j = _match_element_ids(eids, eidsi, element_rows)
        if len(i) == 0:
            continue
        ntimes, unused_nrows, nresults = case.data.shape
        # centroid has 2 rows per element: [upper, lower]
        centroid_data = case.data[:, icentroid, :].reshape(ntimes, len(eidsi), 2, nresults)
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)
        plate_cases.append(case)
        plate_ieids.append(i)
        scalars_list.append(centroid_data[:, j, :, :])

    if not plate_ieids:
        return icase

    plate_ieids = np.hstack(plate_ieids)
    ieid_max = len(eids)
    case = plate_cases[0]
    case_headers = case.get_headers()
    if is_stress:
        method_map = {
            'fiber_curvature' : 'FiberCurvature',
            'fiber_distance' : 'FiberDistance',
            'oxx' : 'Normal XX',
            'oyy' : 'Normal YY',
            'txy' : 'Shear XY',
            'angle' : 'Theta',
            'omax' : 'Max Principal',
            'omin' : 'Min Principal',
            'ovm' : 'von Mises',
            'von_mises' : 'von Mises',
            'max_shear' : 'Max Shear',
        }
        data_format = '%.3f'
    else:
        method_map = {
            'fiber_curvature' : 'FiberCurvature',
            'fiber_distance' : 'FiberDistance',
            'exx' : 'Normal XX',
            'eyy' : 'Normal YY',
            'exy' : 'Shear XY',
            'angle' : 'Theta',
            'emax' : 'Max Principal',
            'emin' : 'Min Principal',
            'evm' : 'von Mises',
            'ovm' : 'von Mises',
            'von_mises' : 'von Mises',
            'max_shear' : 'Max Shear',
        }
        data_format = '%.3e'
    methods = [method_map.get(headeri, headeri) for headeri in case_headers]
    # ensure all cases have the same number of result columns before concatenating
    nresults0 = scalars_list[0].shape[-1]
    if any(arr.shape[-1] != nresults0 for arr in scalars_list):
        log.warning(f'skipping mixed-column Plate {word} cases')
        return icase
    scalars_array = concatenate_scalars(scalars_list)

    headers = []
    res = LayeredTableResults(
        subcase_id, headers, plate_ieids, ieid_max, scalars_array, methods,
        data_formats=[data_format],
        colormap='', uname='Plate ' + word)

    if 'fiber_curvature' in case_headers:
        layer_names = {0: 'Layer 1 (Mean)', 1: 'Layer 2 (Slope)'}
    else:
        layer_names = {0: 'Layer 1 (Upper)', 1: 'Layer 2 (Lower)'}

    times = case._times
    for itime, dt in enumerate(times):
        header = _get_nastran_header(case, dt, itime)
        header_dict[(key, itime)] = header

        formi = []
        form = form_dict[(key, itime)]
        form.append(('Plate ' + word, None, formi))
        form_dict[(key, itime)] = form

        for ilayer in range(2):
            layer = layer_names[ilayer]
            form_layeri = []
            formi.append((layer, None, form_layeri))
            for imethod, method in enumerate(methods):
                cases[icase] = (res, (subcase_id, (itime, ilayer, imethod, header)))
                form_layeri.append((f'{method} ({layer})', icase, []))
                icase += 1
    return icase


@nocrash_log
def get_plate_stress_strains2(cases: CasesDict,
                              node_id: np.ndarray,
                              element_id: np.ndarray,
                              model: OP2,
                              times: np.ndarray,
                              key: NastranKey,
                              icase: int,
                              form_dict, header_dict,
                              keys_map: KeysMap,
                              log: SimpleLogger,
                              use_new_terms: bool,
                              is_stress: bool,
                              prefix: str='',
                              geometry: Optional[ResultGeometry]=None,
                              element_rows: Optional[ElementRowMap]=None,
                              results_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    Gets the max/min stress for each layer.

    key : varies
        (1, 5, 1, 0, 0, '', '')
        (isubcase, analysis_code, sort_method, count, ogs,
         superelement_adaptivity_index, pval_step)
    """
    if results_obj is not None:
        return _add_layered_plate_stress_strains(
            cases, element_id, model, key, icase,
            form_dict, header_dict, keys_map, log,
            is_stress=is_stress, prefix=prefix,
            element_rows=element_rows, results_obj=results_obj)

    plate_cases = get_plate_cases(model, key, is_stress, prefix=prefix,
                                  element_id=element_id)
    subcase_id = _get_subcase_id(key)

    if len(plate_cases) == 0:
        return _add_layered_plate_stress_strains(
            cases, element_id, model, key, icase,
            form_dict, header_dict, keys_map, log,
            is_stress=is_stress, prefix=prefix,
            element_rows=element_rows)

    plate_case = plate_cases[0]
    iresult_to_title_annotation_map, is_fiber_distance, word, max_sheari = plate_cases_to_iresult(
        plate_cases, is_stress)

    if not use_new_terms:
        # Abs Principal (the signed larger |major|/|minor|; the critical
        # principal value) is always shown
        del iresult_to_title_annotation_map[max_sheari]

    title = f'Plate {word}'
    keys_map[key] = KeyMap(plate_case.subtitle, plate_case.label,
                           plate_case.superelement_adaptivity_index,
                           plate_case.pval_step)

    res = PlateStrainStressResults(
        subcase_id, model,
        node_id, element_id,
        plate_cases, iresult_to_title_annotation_map, title,
        data_format='%g', is_variable_data_format=False,
        nlabels=None, labelsize=None, ncolors=None, colormap='',
        set_max_min=False,
        is_fiber_distance=is_fiber_distance,
        uname='PlateStressStrainResults2',
        geometry=geometry, element_rows=element_rows)

    times = plate_case._times
    for itime, dt in enumerate(times):
        #dt = case._times[itime]
        header = _get_nastran_header(plate_case, dt, itime)
        header2 = header.replace(' = ', '=')
        header_dict[(key, itime)] = header

        formi = []
        form = form_dict[(key, itime)]
        form.append(('Plate ' + word, None, formi))
        form_dict[(key, itime)] = form

        for iresult, (sidebar_label, annotation_label) in iresult_to_title_annotation_map.items():
            cases[icase] = (res, (subcase_id, (itime, iresult, header2)))
            formi.append((sidebar_label, icase, []))
            icase += 1
    return icase


def _stack_composite_results(model: OP2, log: SimpleLogger,
                             is_stress: bool,
                             key: tuple | int,
                             results_obj=None):
    if is_stress:
        stress = model.op2_results.stress if results_obj is None else results_obj
        case_map = {
            # element_name
            'CTRIA3': stress.ctria3_composite_stress,
            'CTRIA6': stress.ctria6_composite_stress,
            'CTRIAR': stress.ctriar_composite_stress,
            'CQUAD4': stress.cquad4_composite_stress,
            'CQUAD8': stress.cquad8_composite_stress,
            'CQUADR': stress.cquadr_composite_stress,
        }
    else:
        strain = model.op2_results.strain if results_obj is None else results_obj
        case_map = {
            # element_name
            'CTRIA3': strain.ctria3_composite_strain,
            'CTRIA6': strain.ctria6_composite_strain,
            'CTRIAR': strain.ctriar_composite_strain,
            'CQUAD4': strain.cquad4_composite_strain,
            'CQUAD8': strain.cquad8_composite_strain,
            'CQUADR': strain.cquadr_composite_strain,
        }

    keys_map = {}
    key_cases = defaultdict(list)
    assert key is not None, key
    #use_old_composite_method = True
    use_old_composite_method = False
    use_new_composite_method = not use_old_composite_method

    # find all the cases (elements) associated with this key
    # there will be at most 1 CTRIA3, CQUAD4, ... case
    for res_cases in case_map.values():
        for case_key, case in res_cases.items():
            if case.table_name_str in {'OESCP', 'OESTRCP'}:
                log.warning(f'skipping strength ratio {case.table_name_str}')
                continue
            if case.is_complex or case.data.shape[2] < 9:
                continue

            if isinstance(key, int) or isinstance(case_key, int):
                if case_key != key:
                    continue
            elif use_new_composite_method and (case_key[0] != key[0] or case_key[5:] != key[5:]):
                # (subcase_id, static/mode/transient, 1/2, 0, 0, '', '');
                #(1, 2, 1, 0, 0, '', '');
                #(1, 2, 2, 0, 0, '', '')
                # the superelement_adaptivity_index/pval_step must match too;
                # otherwise a SOL 144 hinge moment key (1, 1, 1, 0, 0, '', 'TFLAP')
                # gets subcase 1's composite results a second time
                log.warning(f'***case_key={case_key}; key={key}')
                continue
            key_cases[key].append(case)
            if use_new_composite_method and key in keys_map:
                continue
            if use_old_composite_method and (case_key != key or key in keys_map):
                continue
            # print(f'key={key} case_key={case_key}')
            keys_map[key] = KeyMap(case.subtitle, case.label,
                                   case.superelement_adaptivity_index,
                                   case.pval_step)

    cases2 = {}
    key_cases = dict(key_cases)
    for key_, cases_ in key_cases.items():
        case = deepcopy(cases_[0])
        cases = cases_[1:]
        #nelements = case.nelements
        #ntotal = case.ntotal
        #ntimes = case.ntimes
        #nresults = case.data.shape[2]
        #itotal0 = 0
        #itotal1 = ntotal

        if len(cases):
            nelements_all = case.nelements + sum([casei.nelements for casei in cases])
            ntotal_all = case.ntotal + sum([casei.ntotal for casei in cases])
            #data2 = np.full((ntimes, ntotal, nresults), np.nan, dtype=case.data.dtype)
            #for itime in range(ntimes):
                #data2[itime, itotal0:itotal1, :] = case.data[itime, :, :]

            #element_ids = [case.element_id]
            element_layers = [case.element_layer]
            datas = [case.data]
            eids_list = [np.unique(case.element_layer[:, 0])]
            element_names = [case.element_name]
            for casei in cases:
                #itotal0 += case.ntotal
                #itotal1 += case.ntotal
                eidsi = np.unique(casei.element_layer[:, 0])
                element_layers.append(casei.element_layer)
                datas.append(casei.data)
                eids_list.append(eidsi)
                element_names.append(case.element_name)
                #element_ids.append(case.element_id)
                #data2[itime, itotal0:itotal1, :] = casei.data[itime, :, :]

            eids = np.hstack(eids_list)
            ueids = np.unique(eids)
            if len(eids) != len(ueids):  # pragma: no cover
                msg = f'eids = {eids}\n'
                msg += str(case)
                for casei_ in cases_:
                    msg += str(casei_)
                    msg += f'  eids = {np.unique(casei_.element_layer[:, 0])}\n'
                    msg += f'  eids* = {eids}\n'
                    msg += f'  ueids = {ueids}\n'
                    msg += f'  element_layer:\n{casei_.element_layer}\n\n'
                    for i, eidsi in enumerate(eids_list):
                        msg += f'  eids_list[{i}] = {eidsi}\n'
                    msg += f'  element_names = {element_names}'
                    log.error(msg)
                    case_map = {}
                    keys_map2 = {}
                    cases2 = []
                    return case_map, keys_map2, cases2
                raise RuntimeError(msg)
            #  stack on [*nlayers*, eid_layer]
            element_layer2 = np.vstack(element_layers)
            # stack on [itime, *nlayers*, 10]
            data3 = np.hstack(datas)

            #isort1 = np.argsort(element_layer2[:,1])
            #isort2 = np.argsort(element_layer2[isort1,0])
            #indexs = np.arange(len(isort1))
            #isort = indexs[isort1][isort2]
            element_layer4, iisort = get_composite_sort(element_layer2)
            data4 = data3[:, iisort, :]
            assert data3.shape == data4.shape

            #assert np.array_equal(data2, data3), 'wut...'

            case.data = data4
            #case.element_id = np.hstack(element_ids)
            case.element_layer = element_layer4
            case.nelements = nelements_all
            case.ntotal = ntotal_all
            #case.data = data2
        cases2[key] = case

    return case_map, keys_map, cases2

def get_composite_sort(element_layers: list[np.ndarray]):
    uelement_layers = unique2d(element_layers)
    assert len(element_layers) == len(uelement_layers)

    iisort = np.lexsort((
        element_layers[:, 1],
        element_layers[:, 0],
    ))
    element_layer_stacked = element_layers[iisort]

    uelement_layers_stacked = unique2d(element_layer_stacked)
    assert len(element_layer_stacked) == len(uelement_layers_stacked)
    return element_layer_stacked, iisort

@nocrash_log
def get_composite_plate_stress_strains2(#log: SimpleLogger,
                                        #stop_on_failure: bool,
                                        cases: CasesDict,
                                        eids: np.ndarray,
                                        model: OP2,
                                        times: np.ndarray,
                                        key: NastranKey,
                                        icase: int,
                                        form_dict, header_dict,
                                        keys_map: KeysMap,
                                        log: SimpleLogger,
                                        is_stress: bool=True,
                                        geometry: Optional[ResultGeometry]=None,
                                        element_rows: Optional[ElementRowMap]=None,
                                        results_obj=None) -> int:
    case_map, keys_map2, cases2 = _stack_composite_results(
        model, log, is_stress, key=key, results_obj=results_obj)
    subcase_id = _get_subcase_id(key)

    if not cases2:
        return icase

    for key, value in keys_map2.items():
        if key not in keys_map:
            keys_map[key] = value

    case, method_map, methods, word = get_composite_methods(key, cases2, is_stress)

    if len(case._times) != case.data.shape[0]:
        return icase

    titleii = f'Composite Plate {word}'
    res = CompositeStrainStressResults(
        subcase_id, model, eids,
        case, method_map, titleii,
        #dim_max=1.0,
        data_format='%g',
        is_variable_data_format=False,
        nlabels=None, labelsize=None, ncolors=None, colormap='',
        set_max_min=False, uname=titleii,  # 'CompositeStressResults2'
        geometry=geometry, element_rows=element_rows)

    #form_layers = {'temp': [],}
    form_names = []
    ntimes_max = case.data.shape[0]
    for itime, dt in enumerate(times):
        if itime == ntimes_max:
            break
        #dt = case._times[itime]
        header = _get_nastran_header(case, dt, itime)
        header_dict[(key, itime)] = header

        formi = []
        form = form_dict[(key, itime)]
        form.append((f'Composite Plate {word}', None, formi))
        form_dict[(key, itime)] = form

        # o11, o22, o12, maxprincipal, ...; the iresult is the data column
        iresult_methods = list(enumerate(methods))
        # the signed larger |major|/|minor| (the critical principal value)
        iresult_methods.append(('abs_principal', method_map['abs_principal']))
        for iresult, method in iresult_methods:
            cases[icase] = (res, (subcase_id, (itime, iresult, header)))
            formi.append((f'{method}', icase, []))
            form_name2 = f'Composite Plate {word}: {method}'
            form_names.append(form_name2)
            icase += 1
    return icase

@nocrash_log
def get_composite_plate_stress_strains(cases: CasesDict,
                                       eids: np.ndarray,
                                       model: OP2,
                                       times: np.ndarray,
                                       key: NastranKey,
                                       icase: int,
                                       form_dict, header_dict,
                                       keys_map: KeysMap,
                                       composite_data_dict: CompositeDict,
                                       log: SimpleLogger,
                                       use_old_sidebar_objects: bool,
                                       is_stress: bool=True,
                                       element_rows: Optional[ElementRowMap]=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    Gets the stress/strain for each layer.

    element_type = 'CTRIA3'
    key = (1, 1, 1, 0, 0, '', '')
    composite_data_dict[element_type][key]
    """
    if not use_old_sidebar_objects:  # pragma: no cover
        return icase

    case_map, keys_map2, cases2 = _stack_composite_results(
        model, log, is_stress, key=key)
    if len(case_map) == 0:
        # we got into an error state
        return icase
    subcase_id = key[0]

    #assert len(cases) == icase
    #icase0 = icase

    composite_plates_ieids = []
    for element_type, composite_data in composite_data_dict.items():
        try:
            element_layer, ueids, data2, vm_word, ntimes, headers = composite_data[key]
        except KeyError:
            print(composite_data)
            raise

        #print(element_type, ueids)
        i = get_rows(eids, ueids, element_rows)
        if len(i) != len(np.unique(i)):
            log.error(f' duplicate eids for composite {element_type}...'
                      f'i={i} eids={eids} ueids={ueids}')
            continue
        composite_plates_ieids.append(i)
        #for itime2, header in enumerate(headers):
            #header_dict[(key, itime2)] = header
            #asdf

    #  no elements
    if not composite_plates_ieids:
        return icase

    try:
        case_dict = case_map[element_type]
    except KeyError:
        log.warning(f'skipping is_stress={is_stress} element_type={element_type}')
        raise
        #return icase
    case = case_dict[key]

    composite_plates_ieids = np.hstack(composite_plates_ieids)
    ieid_max = len(eids)
    #print('ieid_max =', ieid_max)

    case_headers = case.get_headers()
    #print('case_headers =', case_headers, vm_word)
    method_map, word = _composite_method_map(is_stress)
    methods = [method_map[headeri] for headeri in case_headers]

    #headersi = case.get_headers()
    #print('headersi =', headersi)
    #titles = []

    scalars_array = []
    for element_type, composite_data in composite_data_dict.items():
        unused_element_layer, unused_ueids, data2, unused_vm_word, unused_ntimes, unused_headers = composite_data[key]
        scalars_array.append(data2)
    if len(scalars_array) == 0:
        return icase

    try:
        scalars_array = concatenate_scalars(scalars_array)
    except ValueError:
        log.error('problem concatenating composite plates')
        return icase

    #print('scalars_array.shape =', scalars_array.shape)
    unused_ntimes, unused_nelements, nlayers, unused_nresults = scalars_array.shape

    #titles = []  # legend title
    headers = [] # sidebar word
    uname = f'Composite Plate {word}'
    res = LayeredTableResults(
        subcase_id, headers, composite_plates_ieids,
        ieid_max, scalars_array, methods,
        data_formats=None,
        colormap='', uname=uname)
    form_names = res.form_names

    #times = case._times
    for itime, dt in enumerate(times):
        #dt = case._times[itime]
        header = _get_nastran_header(case, dt, itime)
        header_dict[(key, itime)] = header

        formi = []
        form = form_dict[(key, itime)]
        form.append((f'Composite Plate {word}', None, formi))
        # formi = form[0][2]
        form_dict[(key, itime)] = form

        form_layers = {'temp': [],}
        for ilayer in range(nlayers):
            layer_name = f' Layer {ilayer+1}'
            form_layeri = []
            formi.append((layer_name.strip().lstrip(), None, form_layeri))
            #formi.append((layer_name.strip() + ' ' + str(case.element_name), None, form_layeri))
            form_layers[layer_name] = form_layeri

        for imethod, method in enumerate(methods): # o11, o22, o12, maxprincipal, ...
            for ilayer in range(nlayers):
                layer_name = f' Layer {ilayer+1}'
                form_layeri = form_layers[layer_name]
                #cases[icase] = (res, (subcase_id, header))
                #cases[icase] = (res2, (subcase_id, (itime, ilayer, imethod, header)))
                #form_layeri.append((f'{method} ({layer_name})', icase, []))
                #form_name2 = f'{element_type} Composite Plate2 {word}: {method} ({layer_name})'
                #form_names.append(form_name2)
                #icase += 1

                cases[icase] = (res, (subcase_id, (itime, ilayer, imethod, header)))
                form_layeri.append((f'{method} ({layer_name})', icase, []))
                #form_name2 = f'Composite Plate {word}: {method} ({layer_name})'
                #form_names.append(form_name2)
                icase += 1
    #assert len(cases) == icase
    return icase

def _add_simple_solid_stress_strains(cases: CasesDict,
                                     eids: np.ndarray,
                                     model: OP2,
                                     key: NastranKey,
                                     icase: int,
                                     form_dict, header_dict,
                                     keys_map: KeysMap,
                                     log: SimpleLogger,
                                     is_stress: bool,
                                     prefix: str='',
                                     element_rows: Optional[ElementRowMap]=None,
                                     results_obj=None) -> int:
    """
    Loads complex or random solid stress/strain (ComplexSolidStressArray,
    RandomSolidStressArray, RandomSolidVMStressArray, and strain equivalents)
    at the element centroid as SimpleTableResults.
    """
    subcase_id = _get_subcase_id(key)
    if results_obj is not None:
        results = results_obj
    elif prefix == 'modal_contribution':
        results = model.op2_results.modal_contribution
    elif prefix == '':
        results = model.op2_results.stress if is_stress else model.op2_results.strain
    else:  # pragma: no cover
        raise NotImplementedError(prefix)

    word = 'Stress' if is_stress else 'Strain'
    suffix = 'stress' if is_stress else 'strain'
    solid_names = ['ctetra', 'cpenta', 'chexa', 'cpyram']

    solid_cases = []
    solid_ieids = []
    scalars_list = []
    for sname in solid_names:
        result_dict = getattr(results, f'{sname}_{suffix}', None)
        if not result_dict or key not in result_dict:
            continue
        case = result_dict[key]
        if results_obj is None and case.is_real and case.data.shape[2] >= 10:
            continue
        en = case.element_node
        icentroid = np.where(en[:, 1] == 0)[0]
        if len(icentroid) == 0:
            continue
        eidsi = en[icentroid, 0]
        i, j = _match_element_ids(eids, eidsi, element_rows)
        if len(i) == 0:
            continue
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)
        solid_cases.append(case)
        solid_ieids.append(i)
        scalars_list.append(case.data[:, icentroid[j], :])

    if not solid_ieids:
        return icase

    solid_ieids = np.hstack(solid_ieids)
    ieid_max = len(eids)
    case = solid_cases[0]
    case_headers = case.get_headers()
    if is_stress:
        method_map = {
            'oxx': 'Normal XX',
            'oyy': 'Normal YY',
            'ozz': 'Normal ZZ',
            'txy': 'Shear XY',
            'tyz': 'Shear YZ',
            'txz': 'Shear XZ',
            'omax': 'Max Principal',
            'omid': 'Mid Principal',
            'omin': 'Min Principal',
            'ovm': 'von Mises',
            'von_mises': 'von Mises',
            'max_shear': 'Max Shear',
        }
        data_format = '%.3f'
    else:
        method_map = {
            'exx': 'Normal XX',
            'eyy': 'Normal YY',
            'ezz': 'Normal ZZ',
            'exy': 'Shear XY',
            'eyz': 'Shear YZ',
            'exz': 'Shear XZ',
            'emax': 'Max Principal',
            'emid': 'Mid Principal',
            'emin': 'Min Principal',
            'evm': 'von Mises',
            'ovm': 'von Mises',
            'von_mises': 'von Mises',
            'max_shear': 'Max Shear',
        }
        data_format = '%.3e'
    methods = [method_map.get(headeri, headeri) for headeri in case_headers]
    nresults0 = scalars_list[0].shape[-1]
    if any(arr.shape[-1] != nresults0 for arr in scalars_list):
        log.warning(f'skipping mixed-column Solid {word} cases')
        return icase
    scalars_array = concatenate_scalars(scalars_list)

    headers = []
    res = SimpleTableResults(
        subcase_id, headers, solid_ieids, ieid_max, scalars_array, methods,
        data_format=data_format,
        colormap='', uname='Solid ' + word)

    icase = add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods,
        name='Solid')
    return icase


@nocrash_log
def get_solid_stress_strains2(cases: CasesDict,
                              node_id: np.ndarray,
                              element_id: np.ndarray,
                              model: OP2,
                              times: np.ndarray,
                              key: NastranKey,
                              icase: int,
                              form_dict, header_dict,
                              keys_map: KeysMap,
                              log: SimpleLogger,
                              use_new_terms: bool,
                              is_stress: bool,
                              prefix: str='',
                              geometry: Optional[ResultGeometry]=None,
                              element_rows: Optional[ElementRowMap]=None,
                              results_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    Gets the max/min stress for each layer.

    key : varies
        (1, 5, 1, 0, 0, '', '')
        (isubcase, analysis_code, sort_method, count, ogs,
         superelement_adaptivity_index, pval_step)

    """
    if results_obj is not None:
        return _add_simple_solid_stress_strains(
            cases, element_id, model, key, icase,
            form_dict, header_dict, keys_map, log,
            is_stress=is_stress, prefix=prefix,
            element_rows=element_rows, results_obj=results_obj)

    solid_cases = get_solid_cases(model, key, is_stress, prefix=prefix,
                                  element_id=element_id)
    subcase_id = _get_subcase_id(key)

    if len(solid_cases) == 0:
        return _add_simple_solid_stress_strains(
            cases, element_id, model, key, icase,
            form_dict, header_dict, keys_map, log,
            is_stress=is_stress, prefix=prefix,
            element_rows=element_rows)

    solid_case = solid_cases[0]
    iresult_to_title_annotation_map, word, max_sheari = solid_cases_to_iresult(
        solid_cases, is_stress)

    if not use_new_terms:
        del iresult_to_title_annotation_map[max_sheari]
        #del iresult_to_title_annotation_map['abs_principal']

    title = f'Solid {word}'
    keys_map[key] = KeyMap(solid_case.subtitle, solid_case.label,
                           solid_case.superelement_adaptivity_index,
                           solid_case.pval_step)

    res = SolidStrainStressResults(
        subcase_id, model,
        node_id, element_id,
        solid_cases, iresult_to_title_annotation_map, title,
        data_format='%g', is_variable_data_format=False,
        nlabels=None, labelsize=None, ncolors=None, colormap='',
        set_max_min=False,
        uname='SolidStressStrainResults2',
        geometry=geometry, element_rows=element_rows)

    times = solid_case._times
    for itime, dt in enumerate(times):
        #dt = case._times[itime]
        header = _get_nastran_header(solid_case, dt, itime)
        header2 = header.replace(' = ', '=')
        header_dict[(key, itime)] = header

        formi = []
        form = form_dict[(key, itime)]
        form.append(('Solid ' + word, None, formi))
        form_dict[(key, itime)] = form

        for iresult, (sidebar_label, annotation_label) in iresult_to_title_annotation_map.items():
            cases[icase] = (res, (subcase_id, (itime, iresult, header2)))
            formi.append((sidebar_label, icase, []))
            icase += 1
    return icase


# @nocrash_log
# def get_solid_stress_strains(cases: CasesDict,
#                              eids: np.ndarray,
#                              model: OP2,
#                              times: np.ndarray,
#                              key: NastranKey,
#                              icase: int,
#                              form_dict, header_dict,
#                              keys_map: KeysMap,
#                              log: SimpleLogger,
#                              use_old_sidebar_objects: bool,
#                              is_stress: bool) -> int:
#     """
#     helper method for _fill_op2_time_centroidal_stress.
#     """
#     if not use_old_sidebar_objects:
#         return icase
#     #print("***stress eids=", eids)
#     subcase_id = key[0]
#     if is_stress:
#         results = model.op2_results.stress
#         solids = [
#             results.ctetra_stress, results.cpenta_stress, results.chexa_stress,
#             results.cpyram_stress,
#         ]
#         word = 'Stress (centroid)'
#     else:
#         results = model.op2_results.strain
#         solids = [
#             results.ctetra_strain, results.cpenta_strain, results.chexa_strain,
#             results.cpyram_strain,
#         ]
#         word = 'Strain (centroid)'
#
#     #titles = []
#     solid_cases = []
#     solid_ieids = []
#     for result in solids:
#         if key not in result:
#             continue
#         case = result[key]
#         if isinstance(case, RealSolidArrayNx):
#             log.info(f'converting {case.class_name}')
#             case = case.to_real_solid_array()
#             result[key] = case
#
#         #print(case)
#         nnodes = case.nnodes_per_element
#         all_eidsi = case.element_node[:, 0]
#         nall_eidsi = len(all_eidsi)
#         nelementsi = nall_eidsi // nnodes
#         eidsi = all_eidsi.reshape(nelementsi, nnodes)[:, 0]
#
#         i = np.searchsorted(eids, eidsi)
#         if len(i) != len(np.unique(i)):
#             #print(case.element_node)
#             #print('element_name=%s nnodes_per_element=%s' % (case.element_name, nnodes_per_element))
#             #print('iplate = %s' % i)
#             #print('  eids = %s' % eids)
#             #print('  eidsiA = %s' % case.element_node[:, 0])
#             #print('  eidsiB = %s' % eidsi)
#             msg = 'i%s (solid)=%s is not unique' % (case.element_name, str(i))
#             #msg = 'iplate=%s is not unique' % str(i)
#             log.warning(msg)
#             continue
#         if i.max() == len(eids):
#             log.error('skipping because lookup is out of range...')
#             continue
#         #print('i =', i, i.max())
#         #print('eids =', eids, len(eids))
#         #print('eidsi =', eidsi, eids)
#         #print(f'------------adding i={i} for {case.element_name}-----------')
#         solid_element_id = np.unique(case.element_node[:, 0])
#         common_eids = np.intersect1d(eids, solid_element_id)
#         if len(common_eids) == 0:
#             continue
#
#         solid_cases.append(case)
#         solid_ieids.append(i)
#     if not solid_ieids:
#         return icase
#
#     solid_ieids = np.hstack(solid_ieids)
#     ieid_max = len(eids)
#     #print('ieid_max =', ieid_max)
#
#     case = solid_cases[0]
#     case_headers = case.get_headers()
#     if is_stress:
#         #sigma = 'σ'
#         method_map = {
#             'oxx' : 'Normal XX',
#             'oyy' : 'Normal YY',
#             'ozz' : 'Normal ZZ',
#             'txy' : 'Shear XY',
#             'tyz' : 'Shear YZ',
#             'txz' : 'Shear XZ',
#
#             'omax' : 'Max Principal',
#             'omin' : 'Min Principal',
#             'omid' : 'Mid Principal',
#             'von_mises' : 'von Mises',
#             'max_shear' : 'Max Shear',
#         }
#         data_format = '%.3f'
#     else:
#         #sigma = 'ϵ'
#         method_map = {
#             'exx' : 'Normal XX',
#             'eyy' : 'Normal YY',
#             'ezz' : 'Normal ZZ',
#             'exy' : 'Shear XY',
#             'eyz' : 'Shear YZ',
#             'exz' : 'Shear XZ',
#
#             'emax' : 'Max Principal',
#             'emin' : 'Min Principal',
#             'emid' : 'Mid Principal',
#             'von_mises' : 'von Mises',
#             'max_shear' : 'Max Shear',
#         }
#         data_format = '%.3e'
#     methods = [method_map[headeri] for headeri in case_headers]
#     #if 'Mises' in methods:
#         #methods.append('Max shear')
#     #else:
#         #methods.append(f'{sigma} von Mises')
#
#     #if case.is_von_mises:
#         #vm_word = 'vonMises'
#     #else:
#         #vm_word = 'maxShear'
#
#     #headersi = case.get_headers()
#     #print('headersi =', headersi)
#
#     scalars_array = []
#     for case in solid_cases:
#         #if case.is_complex:
#             #log.warning(f'skipping complex Rod {word}')
#             #continue
#
#         #ntimes, nelements, nresults = case.data.shape
#         #self.data[self.itime, self.itotal, :] = [fd, oxx, oyy,
#         #                                         txy, angle,
#         #                                         majorP, minorP, ovm]
#
#         keys_map[key] = KeyMap(case.subtitle, case.label,
#                                case.superelement_adaptivity_index,
#                                case.pval_step)
#
#         #nnodes_per_element = case.nnodes
#         #nelements_nnodes = nnodes_nlayers // 2
#         #nelements = nelements_nnodes // nnodes_per_element
#         #nlayers = 2
#         nnodes = case.nnodes_per_element
#         scalars = case.data
#         #print('scalars.shape', scalars.shape)
#         ntimes, nall, nresults = scalars.shape
#         nelements = nall // nnodes
#
#         if isinstance(case, (RealSolidArray, ComplexSolidArray)):
#             scalars_save = scalars.reshape(ntimes, nelements, nnodes, nresults)
#             scalars_array.append(scalars_save[:, :, 0, :])  # centroidal stress
#         else:
#             raise NotImplementedError(case.class_name)
#
#     if len(scalars_array) == 0:
#         return icase
#
#     scalars_array = concatenate_scalars(scalars_array)
#
#     #titles = []  # legend title
#     headers = [] # sidebar word
#     assert scalars_array.shape[2] == len(methods), f'shape={scalars_array.shape}; methods={methods} n={len(methods)}'
#     uname = f'Solid {word}'
#     res = SimpleTableResults(
#         subcase_id, headers, solid_ieids, ieid_max, scalars_array, methods,
#         data_format=data_format,
#         colormap='', uname=uname)
#     icase = add_simple_methods_to_form(icase, cases, key, subcase_id, word, res, case,
#                                        form_dict, header_dict, methods,
#                                        name='Solid')
    return icase

@nocrash_log
def get_spring_stress_strains(cases: CasesDict,
                              eids: np.ndarray,
                              model: OP2,
                              times: np.ndarray,
                              key: NastranKey,
                              icase: int,
                              form_dict, header_dict,
                              keys_map: KeysMap,
                              log: SimpleLogger,
                              is_stress: bool,
                              element_rows: Optional[ElementRowMap]=None,
                              results_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    """
    subcase_id = _get_subcase_id(key)
    if is_stress:
        stress = model.op2_results.stress if results_obj is None else results_obj
        springs = [
            stress.celas1_stress, stress.celas2_stress,
            stress.celas3_stress, stress.celas4_stress]
        word = 'Stress'
    else:
        strain = model.op2_results.strain if results_obj is None else results_obj
        springs = [
            strain.celas1_strain, strain.celas2_strain,
            strain.celas3_strain, strain.celas4_strain]
        word = 'Strain'

    spring_cases = []
    spring_ieids = []
    spring_js = []
    for result in springs:
        if key not in result:
            continue
        case = result[key]

        eidsi = case.element
        i, j = _match_element_ids(eids, eidsi, element_rows)
        if len(i) == 0:
            continue
        spring_cases.append(case)
        spring_ieids.append(i)
        spring_js.append(j)
    if not spring_ieids:
        return icase

    spring_ieids = np.hstack(spring_ieids)
    ieid_max = len(eids)

    case = spring_cases[0]
    case_headers = case.get_headers()
    if is_stress:
        method_map = {
            'spring_stress' : 'Stress XX',
        }
        data_format = '%.3f'
    else:
        method_map = {
            'spring_strain' : 'Strain XX',
        }
        data_format = '%.3e'
    methods = [method_map.get(headeri, headeri) for headeri in case_headers]

    scalars_array = []
    for case, j in zip(spring_cases, spring_js):
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)
        scalars = case.data[:, j, :]
        scalars_array.append(scalars)

    if len(scalars_array) == 0:
        return icase

    scalars_array = concatenate_scalars(scalars_array)

    headers = [] # sidebar word
    res = SimpleTableResults(
        subcase_id, headers, spring_ieids, ieid_max, scalars_array, methods,
        data_format=data_format,
        colormap='', uname='Spring ' + word)

    icase = add_simple_methods_to_form(icase, cases, key, subcase_id, word, res, case,
                                       form_dict, header_dict, methods,
                                       name='Spring')
    return icase


@nocrash_log
def get_bush_stress_strains(cases: CasesDict,
                            eids: np.ndarray,
                            model: OP2,
                            times: np.ndarray,
                            key: NastranKey,
                            icase: int,
                            form_dict, header_dict,
                            keys_map: KeysMap,
                            log: SimpleLogger,
                            is_stress: bool,
                            element_rows: Optional[ElementRowMap]=None,
                            results_obj=None) -> int:
    """Loads CBUSH stress/strain (real, complex, or random) into SimpleTableResults."""
    subcase_id = _get_subcase_id(key)
    if is_stress:
        results = model.op2_results.stress if results_obj is None else results_obj
        result = getattr(results, 'cbush_stress', {})
        word = 'Stress'
        data_format = '%.3f'
    else:
        results = model.op2_results.strain if results_obj is None else results_obj
        result = getattr(results, 'cbush_strain', {})
        word = 'Strain'
        data_format = '%.3e'

    if key not in result:
        return icase
    case = result[key]
    i, j = _match_element_ids(eids, case.element, element_rows)
    if len(i) == 0:
        return icase

    keys_map[key] = KeyMap(case.subtitle, case.label,
                           case.superelement_adaptivity_index,
                           case.pval_step)
    method_map = {
        'tx': 'Tx', 'ty': 'Ty', 'tz': 'Tz',
        'rx': 'Rx', 'ry': 'Ry', 'rz': 'Rz',
    }
    methods = [method_map.get(h, h) for h in case.get_headers()]
    scalars_array = case.data[:, j, :]
    res = SimpleTableResults(
        subcase_id, [], i, len(eids), scalars_array, methods,
        data_format=data_format, colormap='', uname='Bush ' + word)
    return add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods, name='Bush')


@nocrash_log
def get_shear_stress_strains(cases: CasesDict,
                             eids: np.ndarray,
                             model: OP2,
                             times: np.ndarray,
                             key: NastranKey,
                             icase: int,
                             form_dict, header_dict,
                             keys_map: KeysMap,
                             log: SimpleLogger,
                             is_stress: bool,
                             element_rows: Optional[ElementRowMap]=None,
                             results_obj=None) -> int:
    """Loads CSHEAR stress/strain (real, complex, or random) into SimpleTableResults."""
    subcase_id = _get_subcase_id(key)
    if is_stress:
        results = model.op2_results.stress if results_obj is None else results_obj
        result = getattr(results, 'cshear_stress', {})
        word = 'Stress'
        data_format = '%.3f'
    else:
        results = model.op2_results.strain if results_obj is None else results_obj
        result = getattr(results, 'cshear_strain', {})
        word = 'Strain'
        data_format = '%.3e'

    if key not in result:
        return icase
    case = result[key]
    i, j = _match_element_ids(eids, case.element, element_rows)
    if len(i) == 0:
        return icase

    keys_map[key] = KeyMap(case.subtitle, case.label,
                           case.superelement_adaptivity_index,
                           case.pval_step)
    method_map = {
        'max_shear': 'Max Shear',
        'avg_shear': 'Avg Shear',
        'margin': 'Margin',
    }
    methods = [method_map.get(h, h) for h in case.get_headers()]
    scalars_array = case.data[:, j, :]
    res = SimpleTableResults(
        subcase_id, [], i, len(eids), scalars_array, methods,
        data_format=data_format, colormap='', uname='Shear ' + word)
    return add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods, name='Shear')

def add_simple_methods_to_form(icase: int,
                               cases: CasesDict,
                               key: NastranKey,
                               subcase_id: int,
                               word: str,
                               res, case,
                               form_dict, header_dict,
                               methods, name: str) -> int:
    times = case._times
    nmethods = len(methods)
    if nmethods == 1:
        imethod = 0
        method = methods[imethod]
        for itime, dt in enumerate(times):
            header = _get_nastran_header(case, dt, itime)
            header_dict[(key, itime)] = header

            form = form_dict[(key, itime)]
            form.append((name + ' ' + word, icase, []))
            cases[icase] = (res, (subcase_id, (itime, imethod, header)))
            icase += 1
    else:
        for itime, dt in enumerate(times):
            header = _get_nastran_header(case, dt, itime)
            header_dict[(key, itime)] = header

            formi = []
            form = form_dict[(key, itime)]
            form.append((name + ' ' + word, None, formi))
            # formi = form[0][2]

            for imethod, method in enumerate(methods):
                #cases[icase] = (res, (subcase_id, header))
                cases[icase] = (res, (subcase_id, (itime, imethod, header)))
                formi.append((method, icase, []))
                icase += 1
    return icase

def concatenate_scalars(scalars_array: list[np.ndarray]) -> np.ndarray:
    if len(scalars_array) == 1:
        scalars_array = scalars_array[0]
    else:
        #print(len(scalars_array))
        #for arrayi in scalars_array:
            #print('   ', arrayi.shape)
        scalars_array = np.concatenate(scalars_array, axis=1)
    return scalars_array
