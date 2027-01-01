from __future__ import annotations
import numpy as np
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.femutils.utils import get_rows, ElementRowMap
from pyNastran.op2.tools.results.vector_results import VectorResultsCommon
from pyNastran.op2.tools.results.nodal_averaging import (
    SolidStressStrainData, SOLID_DERIVED_RESULTS, get_solid_cases)
from pyNastran.op2.tools.result_transforms import (
    MATERIAL, SOLID_TRANSFORM_COLUMNS, ResultGeometry,
    is_transformable_result,
    AVERAGING_DOMAIN_ALL,
    normalize_averaging_domain,
    AVERAGING_METHOD_DERIVE_AVERAGE, AVERAGING_METHOD_AVERAGE_DERIVE,
    normalize_averaging_method)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import RealSolidArray
    CaseTuple = tuple[int, int, str]

SOLID_NODAL_COMBINE_METHODS = [
    'Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.']


class SolidStrainStressResults(VectorResultsCommon):
    """Pure OP2 solid stress/strain result (no GUI sidebar/legend/colormap bloat)."""
    def __init__(self,
                 subcase_id: int,
                 model: BDF,
                 node_id: np.ndarray,
                 element_id: np.ndarray,
                 cases: list[RealSolidArray],
                 result_dict: dict[int | str, Any],
                 uname: str='SolidStrainStressResults',
                 geometry: Optional[ResultGeometry]=None,
                 element_rows: Optional[ElementRowMap]=None):
        self.geometry = geometry
        VectorResultsCommon.__init__(self, subcase_id, cases, uname=uname)

        self.layer_indices = (-1, )  # Centroid default
        self.averaging_method = AVERAGING_METHOD_DERIVE_AVERAGE
        self.min_max_method = ''
        self.transform = MATERIAL
        self.nodal_combine = SOLID_NODAL_COMBINE_METHODS[0]
        self.averaging_domain = AVERAGING_DOMAIN_ALL

        self.dim = cases[0].data.ndim
        for case in cases:
            assert case.data.ndim == 3, case.data.shape

        self.is_stress = case.is_stress
        self.layer_map = {0: 'Centroid', 1: 'Corner'}

        self.model = model
        self.node_id = node_id
        self.element_id = element_id
        self.result_dict = result_dict

        self.data_type = case.data.dtype.str
        self.is_real = True if self.data_type in ['<f4', '<f8'] else False
        self.is_complex = not self.is_real

        self.data = SolidStressStrainData(cases, element_id, geometry=geometry)
        self.transformed_data: dict[str, SolidStressStrainData] = {MATERIAL: self.data}

        self.inode = np.searchsorted(node_id, self.data.node_id)
        self.ielement_centroid = get_rows(element_id, self.data.element_id, element_rows)
        assert np.array_equal(element_id[self.ielement_centroid], self.data.element_id)

        self.is_dense = (
            (len(element_id) == len(self.data.element_id)) and
            (len(node_id) == len(self.data.node_id)))

    @classmethod
    def add_stress(cls, subcase_id: int, model: BDF,
                   model_results: OP2, element_id: np.ndarray):
        return cls.load_from_code(
            subcase_id, model, model_results, element_id,
            is_stress=True, require_results=True)

    @classmethod
    def add_strain(cls, subcase_id: int, model: BDF,
                   model_results: OP2, element_id: np.ndarray):
        return cls.load_from_code(
            subcase_id, model, model_results, element_id,
            is_stress=False, require_results=True)

    @classmethod
    def load_from_code(cls,
                       subcase_id: int,
                       model: BDF,
                       model_results: OP2,
                       element_id: np.ndarray,
                       is_stress: bool,
                       require_results: bool=True):
        solid_cases = get_solid_cases(
            model_results, subcase_id, is_stress, element_id=element_id)
        if len(solid_cases) == 0 and require_results:
            raise RuntimeError('no results found')

        out = model.get_xyz_in_coord_array(cid=0, fdtype='float64', idtype='int64')
        node_id = out[0][:, 0]
        iresult_to_title_annotation_map, unused_word, unused_max_sheari = (
            solid_cases_to_iresult(solid_cases, is_stress))
        return cls(subcase_id, model, node_id, element_id, solid_cases,
                   iresult_to_title_annotation_map)

    def _get_default_tuple_indices(self) -> tuple[int, ...]:
        return tuple(np.array(self._get_default_layer_indicies()) - 1)

    def _get_default_layer_indicies(self) -> tuple[int, ...]:
        return (0, )

    def _method_keys_to_layer_indices(self,
                                      methods_keys: Optional[list[int]]=None,
                                      ) -> tuple[int, ...]:
        default_indices = self._get_default_layer_indicies()
        if methods_keys is None or len(methods_keys) == 0:
            indices = default_indices
        elif 1 in methods_keys:
            indices = (1, )
        else:
            indices = (0, )
        self.layer_indices = indices
        return indices

    def set_to_centroid(self):
        self.layer_indices = (0, )

    def set_to_node(self, nodal_combine: str,
                    averaging_domain: str=AVERAGING_DOMAIN_ALL,
                    averaging_method: str=AVERAGING_METHOD_DERIVE_AVERAGE):
        self.layer_indices = (1, )
        assert nodal_combine in SOLID_NODAL_COMBINE_METHODS, (
            f'nodal_combine={nodal_combine!r} is not allowed; allowed={SOLID_NODAL_COMBINE_METHODS}')
        self.nodal_combine = nodal_combine
        self.averaging_domain = normalize_averaging_domain(averaging_domain)
        self.averaging_method = normalize_averaging_method(averaging_method)

    def _get_data(self, case_tuple: tuple) -> SolidStressStrainData:
        """gets the data in the self.transform frame; invariant results use the original"""
        if (self.averaging_method != AVERAGING_METHOD_AVERAGE_DERIVE and
                not is_transformable_result(case_tuple, SOLID_TRANSFORM_COLUMNS)):
            return self.data
        if self.transform not in self.transformed_data:
            self.transformed_data[self.transform] = self.data.transform_to_coord(
                self.transform, self.geometry)
        return self.transformed_data[self.transform]

    def get_case_flag(self, i: int,
                      case_tuple: CaseTuple) -> tuple[int, tuple]:
        (itime, iresult, unused_header) = case_tuple
        return itime, (itime, iresult, self.layer_indices, self.min_max_method,
                       self.nodal_combine, self.transform, self.averaging_domain,
                       self.averaging_method)

    def _get_real_data(self, case_tuple: CaseTuple) -> np.ndarray:
        (itime, iresult, unused_header) = case_tuple
        if self.layer_indices == (-1, ):
            self.layer_indices = (0, )
        if self.layer_indices == (0, ):
            data = self._get_centroid_result(itime, iresult)
        elif self.layer_indices == (1, ):
            data = self._get_nodal_result(itime, iresult)
        else:  # pragma: no cover
            raise RuntimeError(self.nodal_combine)
        assert len(data.shape) == 1, data.shape
        return data

    def get_case_tuple(self, itime: int, result_name: str,
                       ) -> tuple[int, int | str, str]:
        assert itime <= self.data.ntimes
        result_name = result_name.lower()
        if result_name in self.result_dict:
            iresult = result_name
        elif result_name in (0, 'xx', 'normal xx'):
            iresult = 0
        elif result_name in (1, 'yy', 'normal yy'):
            iresult = 1
        elif result_name in (2, 'zz', 'normal zz'):
            iresult = 2
        elif result_name in (3, 'xy', 'shear xy'):
            iresult = 3
        elif result_name in (4, 'yz', 'shear yz'):
            iresult = 4
        elif result_name in (5, 'xz', 'shear xz'):
            iresult = 5
        elif result_name in {'von_mises', 'max_shear'}:
            iresult = result_name if result_name in self.result_dict else 9
        else:  # pragma: no cover
            raise RuntimeError(result_name)
        return (itime, iresult, '')

    def _get_centroid_result(self, itime: int, iresult: int | str) -> np.ndarray:
        unused_eids, data = self._get_data((itime, iresult)).get_result(
            iresult, itime, location='centroid')
        return data

    def _get_nodal_result(self, itime: int, iresult: int | str) -> np.ndarray:
        unused_nids, data = self._get_data((itime, iresult)).get_result(
            iresult, itime, location='node', nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain, geometry=self.geometry,
            averaging_method=self.averaging_method)
        return data

    def get_domain_fringe_result(self, itime: int, case_tuple: CaseTuple,
                                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Gets (node_ids, domain_ids, values) for split-mesh nodal plotting."""
        (itime, iresult, unused_header) = case_tuple
        ids, data = self._get_data((itime, iresult)).get_result(
            iresult, itime, location='node', nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain, geometry=self.geometry,
            averaging_method=self.averaging_method)
        return ids[:, 0], ids[:, 1], data

    def _get_fringe_data_sparse(self, itime: int, case_tuple: CaseTuple) -> np.ndarray:
        assert self.is_real
        data = self._get_real_data(case_tuple)
        assert len(data.shape) == 1, data.shape
        return data

    def _get_fringe_data_dense(self, itime: int, case_tuple: CaseTuple) -> np.ndarray:
        data = self._get_fringe_data_sparse(itime, case_tuple)
        location = self.get_location(0, 0)
        if location == 'node' and self.averaging_domain != AVERAGING_DOMAIN_ALL:
            return data
        if self.is_dense:
            return data
        if location == 'node':
            result_out = np.full(len(self.node_id), np.nan, dtype=data.dtype)
            result_out[self.inode] = data
        else:
            result_out = np.full(len(self.element_id), np.nan, dtype=data.dtype)
            result_out[self.ielement_centroid] = data
        return result_out

    def get_location_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        if self.layer_indices == (0, ):
            return self.element_id, np.unique(self.data.element_id)
        return self.node_id, self.data.node_id

    def get_fringe_result(self, itime: int, case_tuple: CaseTuple) -> np.ndarray:
        return self._get_fringe_data_dense(itime, case_tuple)

    def get_fringe_vector_result(self, itime: int,
                                 case_tuple: CaseTuple) -> tuple[np.ndarray, None]:
        return self.get_fringe_result(itime, case_tuple), None

    def get_default_scale(self, itime: int, res_name: str) -> float:
        return 0.0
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
        if self.layer_indices == (0, ):
            return 'centroid'
        return 'node'

    def write_h5(self, h5_group) -> None:
        """Writes this SolidStrainStressResults to an HDF5 group."""
        from pyNastran.op2.tools.results.result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.attrs['averaging_domain'] = str(self.averaging_domain)
        h5_group.attrs['averaging_method'] = str(self.averaging_method)
        h5_group.create_dataset('result_dict', data=dumps_tagged(self.result_dict))
        h5_group.create_dataset('layer_indices', data=dumps_tagged(tuple(self.layer_indices)))
        cases_grp = h5_group.create_group('cases')
        for idx, case in enumerate(self.cases):
            write_op2_case_h5(cases_grp.create_group(str(idx)), case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'SolidStrainStressResults':
        """Loads a SolidStrainStressResults from an HDF5 group written by ``write_h5``."""
        from pyNastran.op2.tools.results.result_h5 import (
            attr_str, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        cases_grp = h5_group['cases']
        cases = [
            load_op2_case_h5(cases_grp[k])
            for k in sorted(cases_grp.keys(), key=int)
        ]
        result_dict = loads_tagged(h5_group['result_dict'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            model=ctx.get('model', None),
            node_id=ctx['node_id'],
            element_id=ctx['element_id'],
            cases=cases,
            result_dict=result_dict,
            uname=attr_str(h5_group, 'uname', 'SolidStrainStressResults'),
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
        msg = 'SolidStrainStressResults\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg


def get_solid_result(result_dict: dict[int | str, Any],
                     iresult: int | str, index: int) -> str:
    """values: 0=title, 1=annotation"""
    assert index in (0, 1), index
    return result_dict[iresult][index]


def solid_cases_to_iresult(solid_cases: list,
                           is_stress: bool) -> tuple[dict[int | str, tuple[str, str]],
                                                     str, int | str]:
    solid_case = solid_cases[0]
    is_von_mises = solid_case.is_von_mises
    assert isinstance(is_von_mises, bool), is_von_mises
    von_misesi = 9 if is_von_mises else 'von_mises'
    max_sheari = 9 if not is_von_mises else 'max_shear'
    iresult_to_title_annotation_map = {
        0: ('Normal XX', 'XX'),
        1: ('Normal YY', 'YY'),
        2: ('Normal ZZ', 'ZZ'),
        3: ('Shear XY', 'XY'),
        4: ('Shear YZ', 'YZ'),
        5: ('Shear XZ', 'XZ'),
        6: ('Max Principal', 'Max Principal'),
        8: ('Min Principal', 'Min Principal'),
        7: ('Mid Principal', 'Mid Principal'),
        von_misesi: ('von Mises', 'von Mises'),
        max_sheari: ('Max Shear', 'Max Shear'),
    }
    word = 'Stress' if is_stress else 'Strain'
    return iresult_to_title_annotation_map, word, max_sheari
