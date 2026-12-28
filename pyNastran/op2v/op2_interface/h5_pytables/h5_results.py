from __future__ import annotations
import os
from typing import TYPE_CHECKING
#from itertools import count
#from collections import defaultdict

import numpy as np
#from numpy.lib import recfunctions as rfn  # random numpy package to merge arrays...
try:
    from tables import open_file, Group, Node, File
except ImportError:
    print('pytables was not found; no h5 support.  Run ">>> pip install tables"\n'
          'Do you have h5py installed?  That can cause conflicts.')
    #raise

#from .nodes import load_h5_node
#from .coords import load_h5_coord
#from .properties import load_h5_property
#from .materials import load_h5_material
#from .elements import load_h5_element
#from pyNastran.op2.op2_interface.op2_classes import (
    #ComplexDisplacementArray, ComplexLoadVectorArray, ComplexSPCForcesArray, ComplexMPCForcesArray
#)
from pyNastran.op2.op2_interface.op2_classes import (
    RealStrainEnergyArray, RealEigenvalues, ComplexEigenvalues,
)
from pyNastran.op2.tables.oee_energy.oee_objects import oee_data_code
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    set_static_case, set_modal_case, set_transient_case, set_post_buckling_case,
    set_freq_case, set_complex_modes_case,
)
from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name, get_attributes
from .nodal import read_nodal_result
from .stress_strain import read_elemental_stress, read_elemental_strain, read_elemental_force, _store_result
from .utils import get_analysis_code_times, get_subcase_key
from pyNastran.utils import print_bad_path
#from .utils import get_name
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2v.op2_geom import OP2, OP2Geom
    from tables import Table


USE_PANDAS = True
if USE_PANDAS:
    import pandas as pd

# -------------------------------------------------------------------------------------------
class MyDataFrame:
    def __init__(self, data, names):
        self.data = data
        self.names = list(names)
        data2 = {name: self.data[name] for name in self.names}
        x = 1
    def __getattr__(self, name):
        if name == 'loc':
            return self
        else:
            raise NotImplementedError(name)
        x = 1
    def __getitem__(self, value):
        if isinstance(value, str):
            i = self.names.index(value)
            return self.data[value]
        elif isinstance(value, np.ndarray):
            dtype_name = value.dtype.name
            if dtype_name == 'bool':
                data2 = {name: self.data[name][value] for name in self.names}
                return data2
            else:
                raise RuntimeError(value)
        else:
            raise TypeError((value, type(value)))
        raise RuntimeError((value, type(value)))
        #return self.data[value]

# -------------------------------------------------------------------------------------------

def read_h5_geometry_result(model: OP2Geom, h5_filename: str, root_path: str='/'):
    assert os.path.exists(h5_filename), print_bad_path(h5_filename)
    from pyNastran.bdfv.bdf_interface.h5_pytables.h5_geometry import read_geometry_from_h5
    with open_file(h5_filename, mode="r", title="", root_uep="/", filters=None) as h5_file:
        read_geometry_from_h5(model, h5_file, '/NASTRAN/INPUT/')
        read_result_from_h5(model, h5_file, '/NASTRAN/', '/INDEX/NASTRAN/')

def read_h5_result(model: OP2, h5_filename: str, root_path: str='/'):
    assert os.path.exists(h5_filename), print_bad_path(h5_filename)
    with open_file(h5_filename, mode="r", title="", root_uep="/", filters=None) as h5_file:
        read_result_from_h5(model, h5_file,
                            '/NASTRAN/', '/INDEX/NASTRAN/')

def h5py_to_dataframe(group: Table) -> pd.DataFrame:
    data = {}
    for key in group.dtype.names:
        data[key] = group[key]
    return pd.DataFrame(data)

def get_result_domains(h5_file: File, node: Node):
    data = node.read()
    #dtype([('ID', '<i8'), ('SUBCASE', '<i8'), ('STEP', '<i8'), ('ANALYSIS', '<i8'),
    # ('TIME_FREQ_EIGR', '<f8'), ('EIGI', '<f8'), ('MODE', '<i8'), ('DESIGN_CYCLE', '<i8'),
    # ('RANDOM', '<i8'), ('SE', '<i8'), ('AFPM', '<i8'), ('TRMC', '<i8'), ('INSTANCE', '<i8'),
    # ('MODULE', '<i8'), ('SUBSTEP', '<i8'), ('IMPFID', '<i8')])
    #z = np.zeros((2,2), dtype='U2')
    #o = np.ones((2,1), dtype='O')
    #np.hstack([o, z])

    if USE_PANDAS:
        domains = h5py_to_dataframe(data)
    else:
        domains = MyDataFrame(data, data.dtype.names)
    # domains =  rfn.merge_arrays([data[key] for key in data.dtype.names])
    #domains = np.hstack([idi, subcase, step, analysis, time_freq_eigr, eigi, mode, design_cycle,
                         #random, se, afpm, trmc, instance, module, substep, impfid])
    attributes = get_attributes(node)
    assert len(attributes) >= 1, attributes
    # version = attributes['version'][0]  # 20200
    return domains


def read_elemental_result(model: OP2, domains: np.ndarray,
                          elemental: Node, elemental_index: Node):
    for h5_node_ in elemental._f_iter_nodes():
        if isinstance(h5_node_, Group):
            name = get_group_name(h5_node_)
            if name == 'ELEMENT_FORCE':
                read_elemental_force(model, domains,
                                     elemental[name], elemental_index[name])
            elif name == 'ENERGY':
                read_elemental_energy(model, domains,
                                      elemental[name], elemental_index[name])
            elif name == 'STRAIN':
                read_elemental_strain(model, domains,
                                      elemental[name], elemental_index[name])
            elif name == 'STRESS':
                read_elemental_stress(model, domains,
                                      elemental[name], elemental_index[name])
            else:
                print(h5_node_)
                raise NotImplementedError(name)

        elif isinstance(h5_node_, Node):
            data = h5_node_.read()
            assert isinstance(data, np.ndarray), data
            name = h5_node_.name
            group = elemental[name].read()
            index = elemental_index[name].read()
            if name == 'APPLIED_LOAD_CPLX':
                fake
            else:
                print(h5_node_)
                raise NotImplementedError(name)
        else:
            print(h5_node_)
            raise NotImplementedError(h5_node_)
    x = 1

def _set_date(model: OP2) -> None:
    #'Tue Dec 29 13:07:02 2020 (UTC-8)'
    time = model.time

    base, utc = time[:-1].split('(')
    #base
    #'Tue Dec 29 13:07:02 2020 '
    #utc
    #'UTC-8'
    day_of_week, month_str, day_str, time, year_str = base.strip().split()
    year = int(year_str)
    day = int(day_str)
    month_str_to_int = {
        'Jan': 1,
        'Feb': 2,
        'Mar': 3,
        'Apr': 4,
        'May': 5,
        'Jun': 6,
        'Jul': 7,
        'Aug': 8,
        'Sep': 9,
        'Oct': 10,
        'Nov': 11,
        'Dec': 12,
    }
    month_int = month_str_to_int[month_str]
    model.date = (month_int, day, year)

def read_result_from_h5(model: OP2, h5_file: File,
                        nastran_path: str,
                        index_nastran_path: str, ):

    nastran = h5_file.get_node(nastran_path)
    attributes = get_attributes(nastran)
    assert len(attributes) >= 7, attributes
    model.bdf_filename = attributes['INPUT'].split('\n')[0].strip()# .decode('latin1')
    model.time = attributes['TIME']# .decode('latin1')
    model.nastran_format = attributes['VERSION'] # .decode('latin1')

    _set_date(model)

    result_path = nastran_path + 'RESULT/'
    index_result_path = index_nastran_path + 'RESULT/'
    index_result = h5_file.get_node(index_result_path)
    result = h5_file.get_node(result_path)

    domains_node = h5_file.get_node(result_path + '/DOMAINS')
    domains = get_result_domains(h5_file, domains_node)

    elemental_index = h5_file.get_node(index_result_path + '/ELEMENTAL')
    elemental = h5_file.get_node(result_path + '/ELEMENTAL')
    read_elemental_result(model, domains, elemental, elemental_index)

    nodal_index = h5_file.get_node(index_result_path + '/NODAL')
    nodal = h5_file.get_node(result_path + '/NODAL')
    read_nodal_result(model, domains, nodal, nodal_index)

    for h5_node_ in result._f_iter_nodes():
        if isinstance(h5_node_, Group):
            name = get_group_name(h5_node_)
            if name == 'ELEMENTAL':
                pass
                #read_elemental_result(model, domains, h5_node_)
            elif name == 'NODAL':
                pass
            elif name == 'SUMMARY':
                summary_index = index_result[name] if name in index_result else None
                read_summary_result(model, domains, result[name], summary_index)
            elif name in {'AERODYNAMIC', 'MATRIX', 'MONITOR'}:
                pass
                #read_nodal_result(model, domains, h5_node_)
            else:
                print(h5_node_)
                raise NotImplementedError(name)
        elif isinstance(h5_node_, Node):
            data = h5_node_.read()
            assert isinstance(data, np.ndarray), data
            name = h5_node_.name
            if name == 'DOMAINS':
                pass
                #get_result_domains(h5_file, h5_node_)
            else:
                print(h5_node_)
                raise NotImplementedError(name)
        else:
            print(h5_node_)
            raise NotImplementedError(h5_node_)
        print(f' - name {name!r}')
    x = 1


def _set_strain_energy_case(cls, data_code, is_sort1: bool, isubcase: int,
                            element: np.ndarray, data: np.ndarray, times: np.ndarray):
    ntimes, nelements = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element = element
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = nelements
    obj.nelements = nelements
    obj._times = times
    obj.etotpos = 0.0
    obj.etotneg = 0.0
    obj.thresh = 0.0
    obj.etotal = 0.0
    obj.cvalres = 0
    return obj


def _elname_to_strain_energy_name(elname: str) -> tuple[str, str]:
    el = elname.strip().upper()
    if el.startswith(('CONROD', 'CONM', 'GENEL', 'DMIG', 'RBE', 'DMIAX', 'PLOTEL')):
        elem_upper = el
    else:
        elem_upper = 'C' + el
    result_name = f'strain_energy.{elem_upper.lower()}_strain_energy'
    return elem_upper, result_name


def read_elemental_energy(model: OP2, domains_df,
                          energy: Group, energy_index: Group) -> None:
    if 'IDENT' not in energy or 'STRAIN_ELEM' not in energy:
        return
    ident_data = energy['IDENT'].read()
    strain_elem = energy['STRAIN_ELEM'].read()
    if len(strain_elem) == 0:
        return

    ident_to_elname = {
        int(row['IDENT']): row['ELNAME'].decode('latin1').strip()
        for row in ident_data
    }
    domain_id_to_idx = {int(d): idx for idx, d in zip(domains_df.index, domains_df['ID'].values)}
    mode = domains_df['MODE']
    eigr = domains_df['TIME_FREQ_EIGR']
    eigi = domains_df['EIGI']

    row_elnames = np.array([ident_to_elname[int(i)] for i in strain_elem['IDENT']])
    unique_elnames = sorted(set(row_elnames))

    for elname in unique_elnames:
        elem_upper, result_name = _elname_to_strain_energy_name(elname)
        mask = (row_elnames == elname)
        sub_rows = strain_elem[mask]

        # Group by (subcase, analysis_code, domain_id)
        data_by_group: dict[int, dict[int, dict[int, tuple[int, np.ndarray, np.ndarray]]]] = {}
        for dom_id in np.unique(sub_rows['DOMAIN_ID']):
            dom_int = int(dom_id)
            if dom_int not in domain_id_to_idx:
                continue
            df_idx = domain_id_to_idx[dom_int]
            subcasei = int(domains_df.loc[df_idx, 'SUBCASE'])
            analysis_codei = int(domains_df.loc[df_idx, 'ANALYSIS'])
            if subcasei == 0:
                continue
            dmask = (sub_rows['DOMAIN_ID'] == dom_id)
            drows = sub_rows[dmask]
            eids = drows['ID']
            vals = np.stack([drows['ENERGY'], drows['PCT'], drows['DEN']], axis=1)
            grp_dict = data_by_group.setdefault(subcasei, {}).setdefault(analysis_codei, {})
            grp_dict[len(grp_dict)] = (df_idx, eids, vals)

        for isubcase, data_analysis in sorted(data_by_group.items()):
            for analysis_code, grp in data_analysis.items():
                eids_list, datas, idomain, nelems = [], [], [], []
                for itime, (idomaini, eidi, datai) in grp.items():
                    idomain.append(idomaini)
                    eids_list.append(eidi)
                    datas.append(datai)
                    nelems.append(len(eidi))
                if max(nelems) != min(nelems):
                    # Pad with 0 if element counts differ across time steps (e.g. thresholded ESE)
                    all_eids = np.unique(np.concatenate(eids_list))
                    eid_to_pos = {int(e): i for i, e in enumerate(all_eids)}
                    ntimes = len(datas)
                    element = np.broadcast_to(all_eids, (ntimes, len(all_eids))).copy()
                    data = np.zeros((ntimes, len(all_eids), 3), dtype=datas[0].dtype)
                    for t_idx, (eidi, datai) in enumerate(zip(eids_list, datas)):
                        for r_idx, eid in enumerate(eidi):
                            data[t_idx, eid_to_pos[int(eid)], :] = datai[r_idx, :]
                else:
                    element = np.stack(eids_list, axis=0)
                    data = np.stack(datas, axis=0)

                (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
                 static_data, modes_data, freq_data, buckling_data,
                 transient_data, complex_modes) = get_analysis_code_times(
                    analysis_code, mode, eigr, eigi, idomain)

                data_code = oee_data_code(
                    'ONRGY1', analysis_code, is_sort1=True, is_random=False,
                    random_code=0, title='', subtitle='', label='', is_msc=True)
                data_code['element_name'] = elem_upper
                if is_static:
                    obj = set_static_case(
                        RealStrainEnergyArray, True, isubcase, data_code,
                        _set_strain_energy_case, (element, data))
                elif is_transient:
                    obj = set_transient_case(
                        RealStrainEnergyArray, True, isubcase, data_code,
                        _set_strain_energy_case, (element, data), transient_data)
                elif is_modes:
                    modes, eigenvalues, freqs = modes_data
                    obj = set_modal_case(
                        RealStrainEnergyArray, True, isubcase, data_code,
                        _set_strain_energy_case, (element, data), modes, eigenvalues, freqs)
                elif is_freq:
                    obj = set_freq_case(
                        RealStrainEnergyArray, True, isubcase, data_code,
                        _set_strain_energy_case, (element, data), freq_data)
                elif is_complex_modes:
                    modes, eigrs, eigis = complex_modes
                    obj = set_complex_modes_case(
                        RealStrainEnergyArray, True, isubcase, data_code,
                        _set_strain_energy_case, (element, data), modes, eigrs, eigis)
                elif is_post_buckling:
                    modes, eigrs, eigis = buckling_data
                    obj = set_post_buckling_case(
                        RealStrainEnergyArray, True, isubcase, data_code,
                        _set_strain_energy_case, (element, data), modes, eigrs, eigis)
                else:  # pragma: no cover
                    raise NotImplementedError(analysis_code)
                _store_result(model, result_name, isubcase, analysis_code, data_analysis, obj)


def read_summary_result(model: OP2, domains_df,
                        summary: Group, summary_index) -> None:
    for h5_node_ in summary._f_iter_nodes():
        if not isinstance(h5_node_, Node):
            continue
        name = h5_node_.name
        data = h5_node_.read()
        if len(data) == 0:
            continue
        if name == 'EIGENVALUE':
            nmodes = len(data)
            title = ''
            eig = RealEigenvalues(title, 'LAMA', nmodes=nmodes)
            eig.mode = data['MODE'].astype(np.int32)
            eig.extraction_order = data['ORDER'].astype(np.int32)
            eig.eigenvalues = data['EIGEN'].astype(np.float64)
            eig.radians = data['OMEGA'].astype(np.float64)
            eig.cycles = data['FREQ'].astype(np.float64)
            eig.generalized_mass = data['MASS'].astype(np.float64)
            eig.generalized_stiffness = data['STIFF'].astype(np.float64)
            model.eigenvalues[title] = eig
        elif name == 'EIGENVALUE_CPLX':
            nmodes = len(data)
            title = ''
            eig = ComplexEigenvalues(title, b'CLAMA', nmodes=nmodes)
            eig.mode = data['MODE'].astype(np.int32)
            eig.extraction_order = data['ORDER'].astype(np.int32)
            eig.eigr = data['REIGEN'].astype(np.float64)
            eig.eigi = data['IEIGEN'].astype(np.float64)
            eig.cycles = data['FREQ'].astype(np.float64)
            eig.damping = data['DAMP'].astype(np.float64)
            model.eigenvalues[title] = eig
        else:
            model.log.warning(f'skipping SUMMARY/{name}')
