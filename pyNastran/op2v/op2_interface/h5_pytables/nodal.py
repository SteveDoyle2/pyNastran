from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
from itertools import count
#from collections import defaultdict

import numpy as np
from tables import Group, Node

from pyNastran.femutils.utils import real_imag_to_complex
from pyNastran.op2.op2_interface.op2_classes import (
    RealDisplacementArray, RealVelocityArray, RealAccelerationArray,
    RealLoadVectorArray, RealSPCForcesArray, RealMPCForcesArray, RealEigenvectorArray,
    RealGridPointForcesArray, RealTemperatureArray,

    ComplexDisplacementArray, ComplexVelocityArray, ComplexAccelerationArray, ComplexEigenvectorArray,
    ComplexLoadVectorArray, ComplexSPCForcesArray, # ComplexMPCForcesArray
)
from pyNastran.op2.tables.ogf_gridPointForces.ogf_objects import ogpf_data_code
from pyNastran.op2.result_objects.table_object import oug_data_code
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    set_static_case, set_modal_case, set_transient_case, set_post_buckling_case,
)
from .utils import break_domain_by_case, get_name, get_analysis_code_times, get_subcase_key
from .stress_strain import get_idomain, _get_data_by_group_element

from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name, get_attributes
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2v.op2_geom import OP2 # , OP2Geom
    from tables import Table
    import pandas as pd


def read_nodal_result(model: OP2, domains: np.ndarray,
                      nodal: Group, nodal_index: Group):
    iresult = 0
    results = {}
    #geom_model = None
    ids = None

    for h5_node_ in nodal._f_iter_nodes():
        if isinstance(h5_node_, Group):
            print(h5_node_)
            name = get_group_name(h5_node_)
            if name == 'ELEMENTAL':
                group1
            else:
                raise NotImplementedError(name)

        elif isinstance(h5_node_, Node):
            attrs = get_attributes(h5_node_)
            assert len(attrs) >= 1, attrs
            version = 1
            if len(attrs) == 1:
                version = attrs['version'][0]

            #data = h5_node_.read()
            #assert isinstance(data, np.ndarray), data
            name = h5_node_.name

            group = nodal[name].read()
            index = nodal_index[name].read()
            if name == 'GRID_FORCE':
                load_grid_point_forces(
                    'grid_point_forces', iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'TEMPERATURE':
                load_temperature(
                    'temperatures', iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name in {'GRID_WEIGHT', 'KINETIC_ENERGY'}:
                model.log.debug(f'skipping nodal {name} (no OP2 class)')
            #--------------------------------------------------------------------------
            elif name == 'DISPLACEMENT':
                basename = 'displacements'
                load_displacement(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'VELOCITY':
                basename = 'velocities'
                load_displacement(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name == 'APPLIED_LOAD':
                basename = 'load_vectors'
                load_displacement(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'SPC_FORCE':
                basename = 'spc_forces'
                load_displacement(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'MPC_FORCE':
                basename = 'mpc_forces'
                load_displacement(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
                #--------------------------------------------------------------------------
            elif name == 'EIGENVECTOR':
                basename = 'eigenvectors'
                load_displacement(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            #--------------------------------------------------------------------------
            elif name == 'EIGENVECTOR_CPLX':
                basename = 'eigenvectors'
                load_eigenvector_complex(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'DISPLACEMENT_CPLX':
                basename = 'displacements'
                load_eigenvector_complex(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'APPLIED_LOAD_CPLX':
                basename = 'load_vectors'
                load_eigenvector_complex(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'SPC_FORCE_CPLX':
                basename = 'spc_forces'
                load_eigenvector_complex(
                    basename, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            #elif name == 'MPC_FORCE_CPLX':
                #basename = 'mpc_forces'
                #load_eigenvector_complex(
                    #basename, iresult, results, domains, group, index, ids,
                    #model, subcases=None)
            elif name == 'GRID_POINT_FORCE_CPLX':
                model.log.warning(f'skipping {name}')
            else:
                raise NotImplementedError(name)
        else:
            raise NotImplementedError(h5_node_)

def load_displacement(result_name: str,
                      iresult: int,
                      results: dict[int, Function],
                      domains_df: pd.DataFrame,
                      group: Table,
                      index: Table,
                      version: int,
                      ids: np.ndarray,
                      model: OP2,
                      subcases: Optional[list[int]]=None) -> int:
    assert version == 1, version
    if result_name == 'displacements':
        class_obj = RealDisplacementArray
        table_name = 'OUGV1'
    elif result_name == 'velocities':
        class_obj = RealVelocityArray
        table_name = 'OVG1'
    elif result_name == 'eigenvectors':
        class_obj = RealEigenvectorArray
        table_name = 'OUGV1'
    elif result_name == 'load_vectors':
        class_obj = RealLoadVectorArray
        table_name = 'OPG1'
    elif result_name == 'spc_forces':
        class_obj = RealSPCForcesArray
        table_name = 'OQG1'
    elif result_name == 'mpc_forces':
        class_obj = RealMPCForcesArray
        table_name = 'OQG1'
    else:
        #table_name = 'OUGV1'
        raise RuntimeError(result_name)

    basename = result_name + ' (real)'

    # dtype([('ID', '<i8'), ('X', '<f8'), ('Y', '<f8'), ('Z', '<f8'),
    #       ('RX', '<f8'), ('RY', '<f8'), ('RZ', '<f8'), ('DOMAIN_ID', '<i8')])
    NID = group['ID']
    nnodes = len(NID)
    #names = group.dtype.names
    TXYZ_RXYZ = np.stack([group['X'], group['Y'], group['Z'],
                          group['RX'], group['RY'], group['RZ'],
    ], axis=1)
    #DOMAIN = group['DOMAIN_ID']
    # what are the subcases...
    #udomains = np.unique(DOMAIN)
    #all_data = np.stack([X, Y, Z, RX, RY, RZ], axis=1, out=None)

    mode, eigr, eigi, data_by_group = _get_data_by_group_node(
        basename, domains_df, index,
        NID, TXYZ_RXYZ)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            node_gridtype = []
            datas = []
            idomain = []
            nnode_gridtype = []
            ntimes = len(group)

            #is_modes, is_freq,
            for itime, (idomaini, node_gridtypei, datai) in group.items():
                idomain.append(idomaini)
                node_gridtype = node_gridtypei
                nnode_gridtypei = node_gridtypei.shape[0]
                nnode_gridtype.append(nnode_gridtypei)
                datas.append(datai)

            assert max(nnode_gridtype) == min(nnode_gridtype)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            nnodes = node_gridtype.shape[0]
            assert data.shape == (ntimes, nnodes, 6), data.shape
            #freqs = np.zeros(ntimes, dtype=TX.dtype)
            if is_static:
                disp = class_obj.add_static_case(
                    table_name, node_gridtype, data, isubcase, # freqs,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
                #model.displacements[isubcase] = disp
                #model.subcase_key[isubcase].append(isubcase)
            elif is_modes:
                modes, eigenvalues, mode_cycles = modes_data
                disp = class_obj.add_modal_case(
                    table_name, node_gridtype, data, isubcase,
                    modes, eigenvalues, mode_cycles,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_post_buckling:
                if not hasattr(class_obj, 'add_buckling_case'):
                    model.log.warning(f'skipping {result_name} - add_buckling_case')
                    continue
                modes, eigenvalues, mode_cycles = buckling_data
                disp = class_obj.add_buckling_case(
                    table_name, node_gridtype, data, isubcase,
                    modes, eigenvalues, mode_cycles,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_transient:
                times = transient_data
                disp = class_obj.add_transient_case(
                    table_name, node_gridtype, data, isubcase, times,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            else:
                raise NotImplementedError(analysis_code)
            if result_name == 'mpc_forces':
                disp.table_name = 'OQMG1'
            key = get_subcase_key(isubcase, analysis_code, data_analysis)
            if key not in model.subcase_key[isubcase]:
                model.subcase_key[isubcase].append(key)
            getattr(model, result_name)[key] = disp
    return iresult

def load_eigenvector_complex(result_name: str,
                             iresult: int,
                             results: dict[int, Function],
                             domains_df: pd.DataFrame,
                             group: Table,
                             index: Table,
                             version: int,
                             ids: np.ndarray,
                             model: OP2,
                             subcases: Optional[list[int]]=None) -> int:
    assert version == 1, version
    if result_name == 'displacements':
        class_obj = ComplexDisplacementArray
        table_name = 'OUGV1'
    elif result_name == 'eigenvectors':
        class_obj = ComplexEigenvectorArray
        table_name = 'OUGV1'
    elif result_name == 'load_vectors':
        class_obj = ComplexLoadVectorArray
        table_name = 'OPGV1'
    elif result_name == 'spc_forces':
        class_obj = ComplexSPCForcesArray
        table_name = 'OQG1'
    else:
        #table_name = 'OUGV1'
        raise RuntimeError(result_name)

    basename = result_name + ' (complex)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'

    #dtype=[('ID', '<i8'),
    # ('XR', '<f8'), ('YR', '<f8'), ('ZR', '<f8'),
    #('RXR', '<f8'), ('RYR', '<f8'), ('RZR', '<f8'),
    # ('XI', '<f8'), ('YI', '<f8'), ('ZI', '<f8'),
    #('RXI', '<f8'), ('RYI', '<f8'), ('RZI', '<f8'), ('DOMAIN_ID', '<i8')])

    NID = group['ID']
    nnodes = len(NID)
    #names = group.dtype.names
    TX = real_imag_to_complex(group['XR'], group['XI'])
    TY = real_imag_to_complex(group['YR'], group['YI'])
    TZ = real_imag_to_complex(group['ZR'], group['ZI'])
    RX = real_imag_to_complex(group['RXR'], group['RXI'])
    RY = real_imag_to_complex(group['RYR'], group['RYI'])
    RZ = real_imag_to_complex(group['RZR'], group['RZI'])
    TXYZ_RXYZ = np.stack([TX, TY, TZ,
                          RX, RY, RZ], axis=1)
    mode, eigr, eigi, data_by_group = _get_data_by_group_node(
        basename, domains_df, index,
        NID, TXYZ_RXYZ)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for ianalysis_code, group in data_analysis.items():
            node_gridtype = []
            datas = []
            #modes = []
            #eigrs = []
            #eigis = []
            idomain = []
            nnode_gridtype = []
            ntimes = len(group)
            for itime, (idomaini, node_gridtypei, datai) in group.items():
                #(modei, eigri, eigii) = key
                #modes.append(modei)
                #eigrs.append(eigri)
                #eigis.append(eigii)
                idomain.append(idomaini)
                node_gridtype = node_gridtypei
                nnode_gridtypei = node_gridtypei.shape[0]
                nnode_gridtype.append(nnode_gridtypei)
                datas.append(datai)

            #is_static = True
            #is_modes = True
            #is_static = False
            #is_modes = False
            #is_freq = False
            #if ianalysis_code == 5: # frequency
                #times = eigr.loc[idomain].values
                #is_freq = True
            #else:
                #raise NotImplementedError(ianalysis_code)
            assert max(nnode_gridtype) == min(nnode_gridtype)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes_data) = get_analysis_code_times(
                ianalysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            nnodes = node_gridtype.shape[0]
            assert data.shape == (ntimes, nnodes, 6), data.shape
            #freqs = np.zeros(ntimes, dtype=TX.dtype)
            if is_freq:
                freq = freq_data
                disp = class_obj.add_freq_case(
                    table_name, node_gridtype, data, isubcase, freq,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_complex_modes:
                #model.log.warning(f'skipping {result_name} - add_complex_modes_case')
                freqs, eigrs, eigis = complex_modes_data
                disp = class_obj.add_complex_modes_case(
                    table_name, node_gridtype, data, isubcase, freqs, eigrs, eigis,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            else:
                raise NotImplementedError(ianalysis_code)
            key = get_subcase_key(isubcase, ianalysis_code, data_analysis)
            if key not in model.subcase_key[isubcase]:
                model.subcase_key[isubcase].append(key)
            getattr(model, result_name)[key] = disp
    return iresult


def _set_grid_point_forces_case(cls, data_code, is_sort1: bool, isubcase: int,
                                node_element: np.ndarray, element_names: np.ndarray,
                                data: np.ndarray, times: np.ndarray):
    ntimes, ntotal = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.node_element = node_element
    obj.element_names = element_names
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = ntotal
    obj._ntotals = [ntotal]
    obj._times = times
    return obj


def _set_temperature_case(cls, data_code, is_sort1: bool, isubcase: int,
                          node_gridtype: np.ndarray, data: np.ndarray, times: np.ndarray):
    ntimes, nnodes = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.node_gridtype = node_gridtype
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = nnodes
    obj._times = times
    return obj


def load_grid_point_forces(result_name: str,
                           iresult: int,
                           results: dict[int, Any],
                           domains_df: pd.DataFrame,
                           group: Table,
                           index: Table,
                           version: int,
                           ids: np.ndarray,
                           model: OP2,
                           subcases: Optional[list[int]]=None) -> int:
    assert version in {0, 1}, version
    class_obj = RealGridPointForcesArray
    table_name = 'OGPFB1'
    node_element_all = np.column_stack([group['ID'], group['EID']])
    elname_all = np.array([el.decode('latin1') for el in group['ELNAME']], dtype='<U8')
    forces_all = np.stack([
        group['F1'], group['F2'], group['F3'],
        group['M1'], group['M2'], group['M3'],
    ], axis=1)

    INDEX_DOMAIN = index['DOMAIN_ID']
    INDEX_POSITION = index['POSITION']
    INDEX_LENGTH = index['LENGTH']
    data_by_group: dict[int, dict[int, dict[int, Any]]] = {}
    grouped_df = break_domain_by_case(domains_df, INDEX_DOMAIN)
    for grouped_dfi in grouped_df:
        no_domain, idomain, dfi = get_idomain(grouped_dfi, INDEX_DOMAIN)
        if no_domain:
            continue
        position = INDEX_POSITION[idomain]
        length = INDEX_LENGTH[idomain]
        for itime, subcasei, analysis_codei, df_idx, positioni, lengthi in zip(
                count(), dfi['SUBCASE'], dfi['ANALYSIS'], dfi.index, position, length):
            i0 = positioni
            i1 = positioni + lengthi
            data_by_group.setdefault(subcasei, {}).setdefault(analysis_codei, {})[itime] = (
                df_idx, node_element_all[i0:i1], elname_all[i0:i1], forces_all[i0:i1])

    mode = domains_df['MODE']
    eigr = domains_df['TIME_FREQ_EIGR']
    eigi = domains_df['EIGI']
    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, grp in data_analysis.items():
            ne_list, en_list, datas, idomain, nrows = [], [], [], [], []
            for itime, (idomaini, nei, eni, datai) in grp.items():
                idomain.append(idomaini)
                ne_list.append(nei)
                en_list.append(eni)
                datas.append(datai)
                nrows.append(len(nei))
            if max(nrows) != min(nrows):
                # Align rows across time steps using ordered union of (nid, eid, elname)
                row_keys: list[tuple[int, int, str]] = []
                key_to_pos: dict[tuple[int, int, str], int] = {}
                for nei, eni in zip(ne_list, en_list):
                    for (nid_v, eid_v), ename_v in zip(nei, eni):
                        rk = (int(nid_v), int(eid_v), str(ename_v))
                        if rk not in key_to_pos:
                            key_to_pos[rk] = len(row_keys)
                            row_keys.append(rk)
                n_all = len(row_keys)
                ntimes = len(datas)
                node_element_2d = np.array([[rk[0], rk[1]] for rk in row_keys], dtype=ne_list[0].dtype)
                element_names_1d = np.array([rk[2] for rk in row_keys], dtype='<U8')
                data = np.zeros((ntimes, n_all, 6), dtype=datas[0].dtype)
                for t_idx, (nei, eni, datai) in enumerate(zip(ne_list, en_list, datas)):
                    for r_idx, ((nid_v, eid_v), ename_v) in enumerate(zip(nei, eni)):
                        pos = key_to_pos[(int(nid_v), int(eid_v), str(ename_v))]
                        data[t_idx, pos, :] = datai[r_idx, :]
            else:
                node_element_2d = ne_list[0]
                element_names_1d = en_list[0]
                data = np.stack(datas, axis=0)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)
            if is_static:
                obj = class_obj.add_static_case(
                    table_name, node_element_2d, element_names_1d, data, isubcase,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_transient:
                data_code = ogpf_data_code(
                    table_name, is_real=True, is_sort1=True, is_random=False,
                    random_code=0, title='', subtitle='', label='', is_msc=True)
                obj = set_transient_case(
                    class_obj, True, isubcase, data_code,
                    _set_grid_point_forces_case, (node_element_2d, element_names_1d, data),
                    transient_data)
            elif is_modes:
                modes, eigenvalues, freqs = modes_data
                data_code = ogpf_data_code(
                    table_name, is_real=True, is_sort1=True, is_random=False,
                    random_code=0, title='', subtitle='', label='', is_msc=True)
                obj = set_modal_case(
                    class_obj, True, isubcase, data_code,
                    _set_grid_point_forces_case, (node_element_2d, element_names_1d, data),
                    modes, eigenvalues, freqs)
            elif is_post_buckling:
                modes, eigrs, eigis = buckling_data
                data_code = ogpf_data_code(
                    table_name, is_real=True, is_sort1=True, is_random=False,
                    random_code=0, title='', subtitle='', label='', is_msc=True)
                obj = set_post_buckling_case(
                    class_obj, True, isubcase, data_code,
                    _set_grid_point_forces_case, (node_element_2d, element_names_1d, data),
                    modes, eigrs, eigis)
            else:
                raise NotImplementedError(analysis_code)
            if result_name == 'mpc_forces':
                disp.table_name = 'OQMG1'
            key = get_subcase_key(isubcase, analysis_code, data_analysis)
            if key not in model.subcase_key[isubcase]:
                model.subcase_key[isubcase].append(key)
            getattr(model, result_name)[key] = obj
    return iresult


def load_temperature(result_name: str,
                     iresult: int,
                     results: dict[int, Any],
                     domains_df: pd.DataFrame,
                     group: Table,
                     index: Table,
                     version: int,
                     ids: np.ndarray,
                     model: OP2,
                     subcases: Optional[list[int]]=None) -> int:
    assert version in {0, 1}, version
    class_obj = RealTemperatureArray
    table_name = 'OUGV1'
    NID = group['ID']
    VAL = group['VALUE'].reshape(len(NID), 1)
    mode, eigr, eigi, data_by_group = _get_data_by_group_node(
        result_name, domains_df, index, NID, VAL)
    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, grp in data_analysis.items():
            datas, idomain, nnode_gridtype = [], [], []
            for itime, (idomaini, node_gridtypei, datai) in grp.items():
                idomain.append(idomaini)
                node_gridtype = node_gridtypei
                nnode_gridtype.append(node_gridtypei.shape[0])
                datas.append(datai)
            assert max(nnode_gridtype) == min(nnode_gridtype)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)
            data = np.stack(datas, axis=0)
            data_code = oug_data_code(
                table_name, is_real=True, is_sort1=True, is_random=False,
                table_code=1, random_code=0, title='', subtitle='', label='', is_msc=True)
            data_code['thermal'] = 1
            if is_static:
                obj = set_static_case(
                    class_obj, True, isubcase, data_code,
                    _set_temperature_case, (node_gridtype, data))
            elif is_transient:
                obj = set_transient_case(
                    class_obj, True, isubcase, data_code,
                    _set_temperature_case, (node_gridtype, data), transient_data)
            else:
                raise NotImplementedError(analysis_code)
            if result_name == 'mpc_forces':
                disp.table_name = 'OQMG1'
            key = get_subcase_key(isubcase, analysis_code, data_analysis)
            if key not in model.subcase_key[isubcase]:
                model.subcase_key[isubcase].append(key)
            getattr(model, result_name)[key] = obj
    return iresult


def _get_data_by_group_node(basename: str,
                            domains_df: pd.Dataframe, index: Group,
                            NID, DATA: np.ndarray) -> dict[Any, Any]:
    INDEX_DOMAIN = index['DOMAIN_ID']
    INDEX_POSITION = index['POSITION']
    INDEX_LENGTH = index['LENGTH']

    data_by_group: dict[int, dict[int, dict[int, Any]]] = {}
    grouped_df = break_domain_by_case(domains_df, INDEX_DOMAIN)
    for grouped_dfi in grouped_df:
        no_domain, idomain, dfi = get_idomain(grouped_dfi, INDEX_DOMAIN)
        if no_domain:
            continue

        position = INDEX_POSITION[idomain]
        length = INDEX_LENGTH[idomain]
        subcase = dfi['SUBCASE']
        analysis_code = dfi['ANALYSIS']

        step = dfi['STEP'].values[0]
        design_cycle = dfi['DESIGN_CYCLE'].values[0]
        random = dfi['RANDOM'].values[0]
        se = dfi['SE'].values[0]
        afpm = dfi['AFPM'].values[0]
        trmc = dfi['TRMC'].values[0]
        inst = dfi['INSTANCE'].values[0]
        module = dfi['MODULE'].values[0]
        assert step in [0, 1], step
        assert design_cycle == 0, design_cycle
        assert random == 0, random
        assert se == 0, se
        assert afpm == 0, afpm
        assert trmc == 0, trmc
        assert inst == 0, inst
        assert module == 0, module

        for itime, subcasei, analysis_codei, df_idx, positioni, lengthi in zip(
                count(), subcase, analysis_code, dfi.index, position, length):
            nnodesi = lengthi
            i0 = positioni
            i1 = positioni + lengthi
            nodei = NID[i0:i1]
            node_gridtype = np.ones((nnodesi, 2), dtype=nodei.dtype)
            node_gridtype[:, 0] = nodei
            datai = DATA[i0:i1]
            data_by_group.setdefault(subcasei, {}).setdefault(analysis_codei, {})[itime] = (
                df_idx, node_gridtype, datai)
    return domains_df['MODE'], domains_df['TIME_FREQ_EIGR'], domains_df['EIGI'], data_by_group

def xor(*values):
    assert len(values) > 0, values
    return sum(values) == 1
