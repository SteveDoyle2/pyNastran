from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np
from pyNastran.femutils.utils import get_rows, ElementRowMap
from pyNastran.converters.nastran.gui.result_objects.simple_table_results import (
    SimpleTableResults, PlateForceTableResults)  # , LayeredTableResults
from pyNastran.op2.tools.result_transforms import PLATE_NCORNER_BY_ELEMENT_TYPE
from .stress import (
    add_simple_methods_to_form, concatenate_scalars,
    _get_subcase_id, _match_element_ids, _reduce_station_data)
#from pyNastran.gui.gui_objects.types import Form, FormDict, HeaderDict # , Case, Cases
from pyNastran.converters.nastran.gui.types import KeysMap, KeyMap

if TYPE_CHECKING: # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tools.result_transforms import ResultGeometry


def get_spring_force(eids: np.ndarray,
                     cases,
                     model: OP2,
                     times: np.ndarray, key, icase: int,
                     form_dict, header_dict,
                     keys_map: KeysMap,
                     log: SimpleLogger,
                     element_rows: Optional[ElementRowMap]=None,
                     force_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    """
    subcase_id = _get_subcase_id(key)
    force = model.op2_results.force if force_obj is None else force_obj

    springs = [
        force.celas1_force, force.celas2_force,
        force.celas3_force, force.celas4_force]
    word = 'Force'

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
    method_map = {
        'spring_force' : 'Fspring',
    }
    data_format = '%.3f'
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

    icase = add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods,
        name='Spring')
    return icase


def get_rod_force(eids: np.ndarray,
                  cases,
                  model: OP2,
                  times: np.ndarray, key, icase: int,
                  form_dict, header_dict,
                  keys_map: KeysMap,
                  log: SimpleLogger,
                  element_rows: Optional[ElementRowMap]=None,
                  force_obj=None) -> int:
    """Loads CROD/CONROD/CTUBE force (real, complex, or random) into SimpleTableResults."""
    subcase_id = _get_subcase_id(key)
    force = model.op2_results.force if force_obj is None else force_obj
    rods = [force.crod_force, force.conrod_force, force.ctube_force]
    word = 'Force'

    rod_cases = []
    rod_ieids = []
    rod_js = []
    for result in rods:
        if key not in result:
            continue
        case = result[key]
        i, j = _match_element_ids(eids, case.element, element_rows)
        if len(i) == 0:
            continue
        rod_cases.append(case)
        rod_ieids.append(i)
        rod_js.append(j)
    if not rod_ieids:
        return icase

    rod_ieids = np.hstack(rod_ieids)
    case = rod_cases[0]
    method_map = {
        'axial': 'Axial',
        'axial_force': 'Axial',
        'torque': 'Torque',
    }
    methods = [method_map.get(h, h) for h in case.get_headers()]

    scalars_array = []
    for case, j in zip(rod_cases, rod_js):
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)
        scalars_array.append(case.data[:, j, :])
    scalars_array = concatenate_scalars(scalars_array)

    res = SimpleTableResults(
        subcase_id, [], rod_ieids, len(eids), scalars_array, methods,
        data_format='%.3f', colormap='', uname='Rod ' + word)
    return add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods, name='Rod')


def get_bar_force(eids: np.ndarray, cases,
                  model: OP2,
                  times: np.ndarray, key, icase: int,
                  form_dict, header_dict,
                  keys_map: KeysMap,
                  log: SimpleLogger,
                  element_rows: Optional[ElementRowMap]=None,
                  force_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.
    """
    #print("***stress eids=", eids)
    subcase_id = _get_subcase_id(key)
    force = model.op2_results.force if force_obj is None else force_obj
    result = force.cbar_force

    #titles = []
    bar_cases = []
    bar_ieids = []
    if key not in result:
        return icase
    case = result[key]
    if case.get_headers()[0] == 'station':
        # RealCBar100ForceArray (NX CBAR station output) has a row per station, not
        # per element; it crashed the OP2 load here (KeyError 'station')
        # TODO: centroidal fringes of the station table (e.g., the max over the stations)
        log.warning(f'skipping the CBAR station forces of subcase {subcase_id}; '
                    'see Tools -> Bar/Beam Force Diagrams')
        return icase

    eidsi = case.element
    i, j = _match_element_ids(eids, eidsi, element_rows)
    if len(i) == 0:
        return icase
    if 0:  # pragma: no cover
        if len(i) != len(np.unique(i)):
            #print(case.element_node)
            #print('element_name=%s nnodes_per_element=%s' % (case.element_name, nnodes_per_element))
            #print('iplate = %s' % i)
            #print('  eids = %s' % eids)
            #print('  eidsiA = %s' % case.element_node[:, 0])
            #print('  eidsiB = %s' % eidsi)
            msg = 'i%s (bar)=%s is not unique' % (case.element_name, str(i))
            #msg = 'iplate=%s is not unique' % str(i)
            log.warning(msg)
            return icase
        if i.max() == len(eids):
            log.error('skipping because lookup is out of range...')
            return icase
    #print('i =', i, i.max())
    #print('eids =', eids, len(eids))
    #print('eidsi =', eidsi, eids)
    #print(f'------------adding i={i} for {case.element_name}-----------')
    bar_cases.append(case)
    bar_ieids.append(i)

    if not bar_ieids:
        return icase

    bar_ieids = np.hstack(bar_ieids)
    ieid_max = len(eids)
    #print('ieid_max =', ieid_max)

    case = bar_cases[0]
    case_headers = case.get_headers()
    #print(case_headers)

    word = 'Force'
    method_map = {
        # real
        'bending_moment_a1' : 'My Bending 1',
        'bending_moment_a2' : 'My Bending 2',
        'bending_moment_b1' : 'Mz Bending 1',
        'bending_moment_b2' : 'Mz Bending 2',

        # complex
        'bending_moment_1a' : 'My Bending 1',
        'bending_moment_2a' : 'My Bending 2',
        'bending_moment_1b' : 'Mz Bending 1',
        'bending_moment_2b' : 'Mz Bending 2',
        'shear1' : 'Fy Shear',
        'shear2' : 'Fz Shear',
        'axial' : 'Fx',
        'torque' : 'Torque',
    }
    data_format = '%.3f'
    methods = [method_map[headeri] for headeri in case_headers]

    scalars_array = []
    for case in bar_cases:
        #if case.is_complex:
            #model.log.warning(f'skipping complex Bar {word}')
            #continue

        #ntimes, nelements, nresults = case.data.shape
        #self.data[self.itime, self.itotal, :] = [fd, oxx, oyy,
        #                                         txy, angle,
        #                                         majorP, minorP, ovm]

        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)

        #nnodes_per_element = case.nnodes
        #nelements_nnodes = nnodes_nlayers // 2
        #nelements = nelements_nnodes // nnodes_per_element
        #nlayers = 2
        scalars = case.data[:, j, :]
        scalars_array.append(scalars)

    if len(scalars_array) == 0:
        return icase

    scalars_array = concatenate_scalars(scalars_array)

    #include_tension_margin = True
    #include_compression_margin = True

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


def get_beam_force(eids: np.ndarray, cases,
                   model: OP2,
                   times: np.ndarray, key, icase: int,
                   form_dict, header_dict,
                   keys_map: KeysMap,
                   log: SimpleLogger,
                   element_rows: Optional[ElementRowMap]=None,
                   force_obj=None) -> int:
    """
    Loads CBEAM force (real, complex, or random) into SimpleTableResults by
    picking the station with largest |value| per element (skipping 'sd').
    """
    subcase_id = _get_subcase_id(key)
    force = model.op2_results.force if force_obj is None else force_obj
    result = force.cbeam_force
    if key not in result:
        return icase

    case = result[key]
    case_headers = list(case.get_headers())
    data = case.data
    if case_headers and case_headers[0] in ('sd', 'station'):
        case_headers = case_headers[1:]
        data = data[:, :, 1:]
    station_eids = case.element_node[:, 0] if hasattr(case, 'element_node') else case.element
    ueids, reduced = _reduce_station_data(data, station_eids)
    i, j = _match_element_ids(eids, ueids, element_rows)
    if len(i) == 0:
        return icase

    keys_map[key] = KeyMap(case.subtitle, case.label,
                           case.superelement_adaptivity_index,
                           case.pval_step)
    method_map = {
        'bending_moment1': 'My Bending',
        'bending_moment2': 'Mz Bending',
        'shear1': 'Fy Shear',
        'shear2': 'Fz Shear',
        'axial_force': 'Fx',
        'total_torque': 'Total Torque',
        'warping_torque': 'Warping Torque',
    }
    word = 'Force'
    methods = [method_map.get(h, h) for h in case_headers]
    scalars_array = reduced[:, j, :]
    res = SimpleTableResults(
        subcase_id, [], i, len(eids), scalars_array, methods,
        data_format='%.3f', colormap='', uname='Beam ' + word)
    return add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods, name='Beam')


def get_bush_force(eids: np.ndarray, cases,
                   model: OP2,
                   times: np.ndarray, key, icase: int,
                   form_dict, header_dict,
                   keys_map: KeysMap,
                   log: SimpleLogger,
                   element_rows: Optional[ElementRowMap]=None,
                   force_obj=None) -> int:
    """Loads CBUSH force (real, complex, or random) into SimpleTableResults."""
    subcase_id = _get_subcase_id(key)
    force = model.op2_results.force if force_obj is None else force_obj
    result = getattr(force, 'cbush_force', {})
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
        'fx': 'Fx', 'fy': 'Fy', 'fz': 'Fz',
        'mx': 'Mx', 'my': 'My', 'mz': 'Mz',
    }
    word = 'Force'
    methods = [method_map.get(h, h) for h in case.get_headers()]
    scalars_array = case.data[:, j, :]
    res = SimpleTableResults(
        subcase_id, [], i, len(eids), scalars_array, methods,
        data_format='%.3f', colormap='', uname='Bush ' + word)
    return add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods, name='Bush')


def get_shear_force(eids: np.ndarray, cases,
                    model: OP2,
                    times: np.ndarray, key, icase: int,
                    form_dict, header_dict,
                    keys_map: KeysMap,
                    log: SimpleLogger,
                    element_rows: Optional[ElementRowMap]=None,
                    force_obj=None) -> int:
    """Loads CSHEAR force (real, complex, or random) into SimpleTableResults."""
    subcase_id = _get_subcase_id(key)
    force = model.op2_results.force if force_obj is None else force_obj
    result = getattr(force, 'cshear_force', {})
    if key not in result:
        return icase

    case = result[key]
    i, j = _match_element_ids(eids, case.element, element_rows)
    if len(i) == 0:
        return icase

    keys_map[key] = KeyMap(case.subtitle, case.label,
                           case.superelement_adaptivity_index,
                           case.pval_step)
    word = 'Force'
    methods = list(case.get_headers())
    scalars_array = case.data[:, j, :]
    res = SimpleTableResults(
        subcase_id, [], i, len(eids), scalars_array, methods,
        data_format='%.3f', colormap='', uname='Shear ' + word)
    return add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods, name='Shear')


def get_plate_force(eids: np.ndarray, cases,
                    model: OP2,
                    times: np.ndarray,
                    key,
                    icase: int,
                    form_dict, header_dict,
                    keys_map: KeysMap,
                    log: SimpleLogger,
                    geometry: Optional[ResultGeometry]=None,
                    element_rows: Optional[ElementRowMap]=None,
                    force_obj=None) -> int:
    """
    helper method for _fill_op2_time_centroidal_stress.

    geometry : ResultGeometry; default=None
        the coords/nodes for the 'Transform' pulldown
    """
    #print("***stress eids=", eids)
    subcase_id = _get_subcase_id(key)
    force = model.op2_results.force if force_obj is None else force_obj
    plates = [
        force.ctria3_force, force.ctria6_force, force.ctriar_force,
        force.cquad4_force, force.cquad8_force, force.cquadr_force,
    ]

    plate_cases = []
    plate_ieids = []
    for result in plates:
        if key not in result:
            continue
        case = result[key]

        nnodes = case.nnodes_per_element
        if nnodes > 1:
            # element_node.shape = (20, 2)
            # element type: QUAD144
            #RealPlateBilinearForceArray
            # 8=[mx, my, mxy, bmx, bmy, bmxy, tx, ty]

            all_eids = case.element_node[:, 0]
            nids = case.element_node[:, 1]
            if nids[-1] != 0:
                eidsi = all_eids[::nnodes]
                #print(nids[::nnodes])
                #print('nnodes =', nnodes)
            else:
                eidsi = all_eids
        else:
            eidsi = case.element

        i, j = _match_element_ids(eids, eidsi, element_rows)
        if len(i) == 0:
            continue
        if 0:  # pragma: no cover
            if len(i) != len(np.unique(i)):
                #print(case.element_node)
                #print('element_name=%s nnodes_per_element=%s' % (case.element_name, nnodes_per_element))
                #print('iplate = %s' % i)
                #print('  eids = %s' % eids)
                #print('  eidsiA = %s' % case.element_node[:, 0])
                #print('  eidsiB = %s' % eidsi)
                msg = 'i%s (plate)=%s is not unique' % (case.element_name, str(i))
                #msg = 'iplate=%s is not unique' % str(i)
                model.log.warning(msg)
                continue
            if i.max() == len(eids):
                model.log.error('skipping because lookup is out of range...')
                continue
        #model.log.info('saving i%s (plate)' % (case.element_name))
        #print(f'------------adding i={i} for {case.element_name}-----------')
        plate_cases.append((case, j))
        plate_ieids.append(i)
    if not plate_ieids:
        return icase

    plate_ieids = np.hstack(plate_ieids)
    ieid_max = len(eids)
    #print('ieid_max =', ieid_max)

    case, j = plate_cases[0]
    case_headers = case.get_headers()
    #print(case_headers)

    word = 'Force'
    method_map = {
        # real
        'mx': 'Fx',
        'my': 'Fy',
        'mxy': 'Fxy',
        'bmx': 'Mx',
        'bmy': 'My',
        'bmxy': 'Mxy',
        'tx': 'Vx',
        'ty': 'Vy',

        # complex
        #'bending_moment_1a' : 'M bending 1A',
        #'bending_moment_2a' : 'M bending 2A',
        #'bending_moment_1b' : 'M bending 1B',
        #'bending_moment_2b' : 'M bending 2B',
        #'shear1' : 'F shear 1',
        #'shear2' : 'F shear 2',
        #'axial' : 'F axial',
        #'torque' : 'torque',
        #'s1a' : 'σxx 1A',
        #'e1a' : 'ϵxx 1A',
    }
    data_format = '%.3f'
    methods = [method_map[headeri] for headeri in case_headers]

    scalars_array = []
    ncorner_list = []
    for case, j in plate_cases:
        ncorner_list.append(np.full(len(j), PLATE_NCORNER_BY_ELEMENT_TYPE[case.element_type],
                                    dtype='int32'))
        keys_map[key] = KeyMap(case.subtitle, case.label,
                               case.superelement_adaptivity_index,
                               case.pval_step)

        nnodes = case.nnodes_per_element
        #if nnodes == 1:
            #scalars = case.data[:, j, :]
        #else:
        scalars = case.data[:, j*nnodes, :]
        scalars_array.append(scalars)

    if len(scalars_array) == 0:
        return icase

    scalars_array = concatenate_scalars(scalars_array)

    headers = [] # sidebar word
    if scalars_array.shape[2] == 8:
        # [mx, my, mxy, bmx, bmy, bmxy, tx, ty]
        res = PlateForceTableResults(
            subcase_id, headers, plate_ieids, ieid_max, scalars_array, methods,
            eids[plate_ieids], np.hstack(ncorner_list),
            geometry=geometry,
            data_format=data_format,
            colormap='', uname='Plate ' + word)
    else:  # pragma: no cover
        res = SimpleTableResults(
            subcase_id, headers, plate_ieids, ieid_max, scalars_array, methods,
            data_format=data_format,
            colormap='', uname='Plate ' + word)

    icase = add_simple_methods_to_form(
        icase, cases, key, subcase_id, word, res, case,
        form_dict, header_dict, methods,
        name='Plate')
    return icase
