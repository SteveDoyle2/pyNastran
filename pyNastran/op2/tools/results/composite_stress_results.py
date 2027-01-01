from __future__ import annotations
import numpy as np
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.femutils.utils import pivot_table, unique2d, get_rows, ElementRowMap
from pyNastran.op2.tools.results.vector_results import VectorResultsCommon
from pyNastran.op2.tools.results.nodal_averaging import (
    CompositeStressStrainData, COMPOSITE_DERIVED_RESULTS)
from pyNastran.op2.tools.result_transforms import (
    PLY, COMPOSITE_TRANSFORM_COLUMNS, ResultGeometry,
    is_transformable_result,
    AVERAGING_DOMAIN_ALL,
    AVERAGING_METHOD_DERIVE_AVERAGE, AVERAGING_METHOD_AVERAGE_DERIVE)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.tables.oes_stressStrain.real.oes_composite_plates import RealCompositePlateArray
    CaseTuple = tuple[int, int, str]

pcomp_stress = ['o11', 'o22', 't12', 't1z', 't2z', 'oangle', 'Max Principal', 'minor', 'ovm', 'omax_shear']
pcomp_strain = ['e11', 'e22', 'e12', 'e1z', 'e2z', 'eangle', 'Max Principal', 'minor', 'evm', 'emax_shear']
col_axis = 1


class CompositeStrainStressResults(VectorResultsCommon):
    """Pure OP2 composite plate stress/strain result (no GUI sidebar/legend/colormap bloat)."""
    def __init__(self,
                 subcase_id: int,
                 model: BDF,
                 element_id: np.ndarray,
                 case: RealCompositePlateArray,
                 result: dict[int, str],
                 uname: str='CompositeStrainStressResults',
                 geometry: Optional[ResultGeometry]=None,
                 element_rows: Optional[ElementRowMap]=None):
        self.geometry = geometry
        iresult_map = _get_iresult_map(case.is_stress)
        VectorResultsCommon.__init__(self, subcase_id, case, uname=uname)

        self.layer_indices = (-1, )  # All
        self.data = CompositeStressStrainData([case], element_id, geometry=geometry)
        self.transformed_data: dict[str, CompositeStressStrainData] = {PLY: self.data}
        self.ielement = get_rows(element_id, self.data.element_id, element_rows)

        self.averaging_method = AVERAGING_METHOD_DERIVE_AVERAGE
        self.min_max_method = 'Absolute Max'
        self.transform = PLY
        self.nodal_combine = 'Centroid'
        self.averaging_domain = AVERAGING_DOMAIN_ALL

        self.dim = case.data.ndim
        assert self.dim == 3, case.data.shape

        self.is_stress = case.is_stress
        self.iresult_map = iresult_map
        self.model = model
        self.element_id = element_id
        self.result = result

        self.layer_map = {0: 'All Layers'}
        self.layer_map.update({iply + 1: f'Layer {ply}'
                               for iply, ply in enumerate(self.data.ply_id)})

        self.data_type = self.case.data.dtype.str
        self.is_real = self.case.data.dtype.name in {'float32', 'float64'}
        self.is_complex = not self.is_real
        self.is_dense = (len(element_id) == len(self.data.element_id))
        self.location = 'centroid'

    def _get_default_tuple_indices(self):
        return tuple(np.array(self._get_default_layer_indicies()) - 1)

    def _get_default_layer_indicies(self):
        default_indices = list(self.layer_map.keys())
        default_indices.remove(0)
        return default_indices

    def _get_data(self, case_tuple: tuple) -> CompositeStressStrainData:
        """gets the data in the self.transform frame; invariant results use the original"""
        if (self.averaging_method != AVERAGING_METHOD_AVERAGE_DERIVE and
                not is_transformable_result(case_tuple, COMPOSITE_TRANSFORM_COLUMNS)):
            return self.data
        if self.transform not in self.transformed_data:
            self.transformed_data[self.transform] = self.data.transform_to_coord(
                self.transform, self.geometry)
        return self.transformed_data[self.transform]

    def get_case_flag(self, itime: int,
                      case_tuple: CaseTuple) -> tuple[int, tuple]:
        (itime, iresult, unused_header) = case_tuple
        return itime, (itime, iresult, self.layer_indices, self.min_max_method,
                       self.nodal_combine, self.transform, self.averaging_domain,
                       self.averaging_method)

    def _get_real_data(self, case_tuple: CaseTuple) -> np.ndarray:
        """gets the sparse (only elements/nodes with results) data"""
        (itime, iresult, unused_header) = case_tuple
        if self.layer_indices == (-1, ):
            self.layer_indices = self._get_default_tuple_indices()
        plies = self.data.ply_id[list(self.layer_indices)]
        if self.nodal_combine == 'Centroid':
            unused_eids, data = self._get_data(case_tuple).get_result(
                iresult, itime, ply=tuple(plies), derivation=self.min_max_method)
        else:
            unused_ids, data = self._get_data(case_tuple).get_result(
                iresult, itime, ply=tuple(plies), derivation=self.min_max_method,
                location='node', nodal_combine=self.nodal_combine,
                averaging_domain=self.averaging_domain, geometry=self.geometry,
                averaging_method=self.averaging_method)
        return data

    def get_domain_fringe_result(self, itime: int, case_tuple: CaseTuple,
                                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Gets (node_ids, domain_ids, values) for split-mesh nodal plotting."""
        (itime, iresult, unused_header) = case_tuple
        if self.layer_indices == (-1, ):
            self.layer_indices = self._get_default_tuple_indices()
        plies = self.data.ply_id[list(self.layer_indices)]
        ids, data = self._get_data(case_tuple).get_result(
            iresult, itime, ply=tuple(plies), derivation=self.min_max_method,
            location='node', nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain, geometry=self.geometry,
            averaging_method=self.averaging_method)
        return ids[:, 0], ids[:, 1], data

    def get_location_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        return self.element_id, np.unique(self.case.element_layer[:, 0])

    def get_fringe_result(self, itime: int, case_tuple: CaseTuple) -> np.ndarray:
        return self._get_fringe_data_dense(itime, case_tuple)

    def get_fringe_vector_result(self, itime: int,
                                 case_tuple: CaseTuple) -> tuple[np.ndarray, None]:
        return self.get_fringe_result(itime, case_tuple), None

    def _get_fringe_data_dense(self, itime: int, case_tuple: CaseTuple) -> np.ndarray:
        """gets the dense stress/strain result"""
        if self.nodal_combine != 'Centroid':
            if self.averaging_domain != AVERAGING_DOMAIN_ALL:
                return self._get_fringe_data_sparse(itime, case_tuple)
            (itime_c, iresult, unused_header) = case_tuple
            if self.layer_indices == (-1, ):
                self.layer_indices = self._get_default_tuple_indices()
            plies = self.data.ply_id[list(self.layer_indices)]
            nids, vals = self._get_data(case_tuple).get_result(
                iresult, itime_c, ply=tuple(plies), derivation=self.min_max_method,
                location='node', nodal_combine=self.nodal_combine,
                averaging_domain=AVERAGING_DOMAIN_ALL, geometry=self.geometry,
                averaging_method=self.averaging_method)
            all_nids = self.geometry.node_id
            result_out = np.full(len(all_nids), np.nan, dtype=vals.dtype)
            inodes = np.searchsorted(all_nids, nids)
            valid = (inodes < len(all_nids)) & (all_nids[np.minimum(inodes, len(all_nids) - 1)] == nids)
            result_out[inodes[valid]] = vals[valid]
            return result_out

        normi = self._get_fringe_data_sparse(itime, case_tuple)
        if self.is_dense:
            return normi

        result_out = np.full(len(self.element_id), np.nan, dtype=normi.dtype)
        result_out[self.ielement] = normi
        return result_out

    def _get_fringe_data_sparse(self, itime: int, case_tuple: CaseTuple) -> np.ndarray:
        assert self.is_real
        data = self._get_real_data(case_tuple)
        assert len(data.shape) == 1, data.shape
        return data

    def get_default_scale(self, itime: int, res_name: str) -> float:
        return None
    def get_scale(self, itime: int, res_name: str) -> float:
        return 0.0
    def set_scale(self, itime: int, res_name: str) -> None:
        return

    def get_default_phase(self, itime: int, res_name: str) -> float:
        return 0.0
    def get_phase(self, itime: int, res_name: str) -> float:
        return 0.0
    def set_phase(self, itime: int, res_name: str) -> None:
        return

    def get_location(self, unused_i: int, unused_res_name: str) -> str:
        if self.nodal_combine == 'Centroid':
            return 'centroid'
        return 'node'

    def write_h5(self, h5_group) -> None:
        """Writes this CompositeStrainStressResults to an HDF5 group."""
        from pyNastran.op2.tools.results.result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.attrs['averaging_domain'] = str(self.averaging_domain)
        h5_group.attrs['averaging_method'] = str(self.averaging_method)
        h5_group.create_dataset('result', data=dumps_tagged(self.result))
        h5_group.create_dataset('layer_indices', data=dumps_tagged(tuple(self.layer_indices)))
        write_op2_case_h5(h5_group.create_group('case'), self.case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'CompositeStrainStressResults':
        """Loads a CompositeStrainStressResults from an HDF5 group written by ``write_h5``."""
        from pyNastran.op2.tools.results.result_h5 import (
            attr_str, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        case = load_op2_case_h5(h5_group['case'])
        result = loads_tagged(h5_group['result'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            model=ctx.get('model', None),
            element_id=ctx['element_id'],
            case=case,
            result=result,
            uname=attr_str(h5_group, 'uname', 'CompositeStrainStressResults'),
            geometry=ctx.get('geometry', None),
            element_rows=ctx.get('element_rows', None),
        )
        restore_vector_common_h5(obj, h5_group)
        if 'transform' in h5_group.attrs:
            obj.transform = attr_str(h5_group, 'transform', obj.transform)
        if 'averaging_domain' in h5_group.attrs:
            obj.averaging_domain = attr_str(h5_group, 'averaging_domain', obj.averaging_domain)
        if 'averaging_method' in h5_group.attrs:
            obj.averaging_method = attr_str(h5_group, 'averaging_method', obj.averaging_method)
        if 'layer_indices' in h5_group:
            obj.layer_indices = tuple(loads_tagged(h5_group['layer_indices'][()]))
        return obj

    def __repr__(self) -> str:
        msg = 'CompositeStrainStressResults\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    location={self.location!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg


def get_composite_methods(key: int,
                          cases2: dict[int, Any],
                          is_stress: bool) -> tuple[Any, dict[str, str], list[str], str]:
    case = cases2[key]
    case_headers = case.get_headers()
    method_map, word = _composite_method_map(is_stress)
    methods = [method_map[headeri] for headeri in case_headers if headeri in method_map]

    _datai = case.data[0, :, 0]
    _eids = case.element_layer[:, 0]
    _layer = case.element_layer[:, 1]
    unused_mytable, unused_myrows = pivot_table(_datai, _eids, _layer, shape=1)
    utable = unique2d(case.element_layer)
    assert np.array_equal(case.element_layer, utable)
    return case, method_map, methods, word


def _composite_method_map(is_stress: bool) -> tuple[dict[str, str], str]:
    if is_stress:
        word = 'Stress'
        method_map = {
            'o11': 'Stress 11',
            'o22': 'Stress 22',
            't12': 'Stress 12',
            't1z': 'Stress 1Z',
            't2z': 'Stress 2Z',
            'angle': 'Theta',
            'major': 'Max Principal',
            'minor': 'Min Principal',
            'max_shear': 'Max Shear',
            'von_mises': 'von Mises',
            'abs_principal': 'Abs Principal',
        }
    else:
        word = 'Strain'
        method_map = {
            'e11': 'Strain 11',
            'e22': 'Strain 22',
            'e12': 'Strain 12',
            'e1z': 'Strain 1Z',
            'e2z': 'Strain 2Z',
            'angle': 'Theta',
            'major': 'Max Principal',
            'minor': 'Min Principal',
            'max_shear': 'Max Shear',
            'von_mises': 'von Mises',
            'abs_principal': 'Abs Principal',
        }
    return method_map, word


def _get_iresult_map(is_stress: bool) -> dict[int, str]:
    if is_stress:
        return {
            0: 'o11', 1: 'o22', 3: 't12', 4: 't1z', 5: 't2z',
            6: 'angle', 7: 'major', 8: 'minor', 9: 'von_mises',
            10: 'max_shear', 11: 'fiber_distance', 12: 'fiber_curvature',
        }
    return {
        0: 'e11', 1: 'e22', 3: 'e12', 4: 'e1z', 5: 'e2z',
        6: 'angle', 7: 'major', 8: 'minor', 9: 'von_mises',
        10: 'max_shear', 11: 'fiber_distance', 12: 'fiber_curvature',
    }
