from __future__ import annotations
import numpy as np
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.femutils.utils import get_rows, ElementRowMap
from pyNastran.op2.tools.results.vector_results import VectorResultsCommon
from pyNastran.op2.tools.results.nodal_averaging import (
    PlateStressStrainData, DERIVATION_METHODS, PLATE_DERIVED_RESULTS, get_plate_cases)
from pyNastran.op2.tools.result_transforms import (
    ELEMENT, PLATE_TRANSFORM_COLUMNS, ResultGeometry,
    is_transformable_result,
    AVERAGING_DOMAIN_ALL,
    normalize_averaging_domain,
    AVERAGING_METHOD_DERIVE_AVERAGE, AVERAGING_METHOD_AVERAGE_DERIVE,
    normalize_averaging_method)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateArray


NODAL_COMBINE_TRANSFORMS = [
    'Centroid', 'Absolute Max', 'Mean', 'Min', 'Max',
    'Std. Dev.', 'Difference']


class PlateStrainStressResults(VectorResultsCommon):
    """Pure OP2 plate stress/strain result (no GUI sidebar/legend/colormap bloat)."""
    def __init__(self,
                 subcase_id: int,
                 model: BDF,
                 node_id: np.ndarray,
                 element_id: np.ndarray,
                 cases: list[RealPlateArray],
                 result: dict[int | str, Any],
                 is_fiber_distance: bool,
                 uname: str='PlateStrainStressResults',
                 geometry: Optional[ResultGeometry]=None,
                 element_rows: Optional[ElementRowMap]=None):
        assert isinstance(is_fiber_distance, bool), is_fiber_distance
        self.geometry = geometry
        VectorResultsCommon.__init__(self, subcase_id, cases, uname=uname)
        self.layer_indices = (-1, )  # All
        self.is_fiber_distance = is_fiber_distance

        self.averaging_method = AVERAGING_METHOD_DERIVE_AVERAGE
        self.min_max_method = 'Absolute Max'
        self.transform = ELEMENT
        self.nodal_combine = NODAL_COMBINE_TRANSFORMS[0]
        self.averaging_domain = AVERAGING_DOMAIN_ALL

        self.dim = cases[0].data.ndim
        for case in cases:
            assert case.data.ndim == 3, case.data.shape

        self.is_stress = case.is_stress
        if self.is_stress:
            self.iresult_map = {
                0: 'FiberDistance',
                1: 'XX Stress',
                2: 'YY Stress',
                3: 'XY Stress',
                4: 'Theta',
                5: 'MaxPrincipal Stress',
                6: 'MinPrincipal Stress',
                7: 'AbsPrincipal Stress',
                8: 'von Mises Stress',
                9: 'Max Shear Stress',
            }
        else:
            self.iresult_map = {
                0: 'FiberDistance',
                1: 'XX Strain',
                2: 'YY Strain',
                3: 'XY Strain',
                4: 'Theta',
                5: 'MaxPrincipal Strain',
                6: 'MinPrincipal Strain',
                7: 'AbsPrincipal Strain',
                8: 'von Mises Strain',
                9: 'Max Shear Strain',
            }
        if self.is_fiber_distance:
            self.layer_map = {0: 'Both', 1: 'Bottom', 2: 'Top'}
        else:
            self.layer_map = {0: 'Both', 1: 'Membrane', 2: 'Curvature'}
            self.iresult_map[0] = 'FiberCurvature'

        self.model = model
        self.node_id = node_id
        self.element_id = element_id

        assert isinstance(result, dict), result
        self.result = result

        self.data_type = case.data.dtype.str
        self.is_real = True if self.data_type in ['<f4', '<f8'] else False
        self.is_complex = not self.is_real
        self.location = 'centroid'

        self.data = PlateStressStrainData(cases, geometry, element_id)
        self.transformed_data: dict[str, PlateStressStrainData] = {ELEMENT: self.data}

        self.ielement_centroid = get_rows(element_id, self.data.element_id, element_rows)
        self.inode = np.searchsorted(node_id, self.data.node_id)

        self.is_dense = (
            (len(element_id) == len(self.data.element_id)) and
            (len(node_id) == len(self.data.node_id))
        )

    @classmethod
    def load_from_code(cls,
                       subcase_id: int,
                       model: BDF,
                       model_results: OP2,
                       element_id: np.ndarray,
                       is_stress: bool,
                       geometry: Optional[ResultGeometry]=None,
                       node_id: Optional[np.ndarray]=None,
                       require_results: bool=True):
        """Builds the result object from a BDF and OP2."""
        plate_cases = get_plate_cases(
            model_results, subcase_id, is_stress, element_id=element_id)
        if len(plate_cases) == 0 and require_results:
            raise RuntimeError('no results found')
        if geometry is None:
            geometry = ResultGeometry.from_bdf(model)
        if node_id is None:
            node_id = geometry.node_id
        iresult_to_title_annotation_map, is_fiber_distance, unused_word, unused_max_sheari = (
            plate_cases_to_iresult(plate_cases, is_stress))
        return cls(
            subcase_id, model, node_id, element_id, plate_cases,
            iresult_to_title_annotation_map, is_fiber_distance,
            geometry=geometry)

    def set_centroid(self,
                     top_bottom_both: str='Both',
                     min_max_method: str='Absolute Max') -> None:
        """elemental"""
        self._set_top_bottom_both(top_bottom_both)
        self._set_derivation_method(min_max_method)
        self.transform = ELEMENT
        self.nodal_combine = 'Centroid'

    def set_corner(self,
                   top_bottom_both: str='Both',
                   min_max_method: str='Absolute Max',
                   nodal_combine_method: str='Mean',
                   averaging_domain: str=AVERAGING_DOMAIN_ALL,
                   averaging_method: str=AVERAGING_METHOD_DERIVE_AVERAGE) -> None:
        """elemental -> nodal"""
        self._set_top_bottom_both(top_bottom_both)
        self._set_derivation_method(min_max_method)
        assert nodal_combine_method.title() != 'Centroid', f'nodal_combine_method={nodal_combine_method}'
        self.transform = ELEMENT
        self._set_nodal_combine_method(nodal_combine_method)
        self.averaging_domain = normalize_averaging_domain(averaging_domain)
        self.averaging_method = normalize_averaging_method(averaging_method)

    def _set_top_bottom_both(self, top_bottom_both: str) -> None:
        top_bottom_both = top_bottom_both.lower()
        assert top_bottom_both in {'top', 'bottom', 'both'}, top_bottom_both
        if top_bottom_both == 'both':
            layer_indices = (0, 1)
        elif top_bottom_both == 'bottom':
            layer_indices = (0,)
        else:
            layer_indices = (1,)
        self.layer_indices = layer_indices

    def _set_nodal_combine_method(self, nodal_combine_method: str) -> None:
        nodal_combine_method = nodal_combine_method.title()
        assert nodal_combine_method in NODAL_COMBINE_TRANSFORMS, f'nodal_combine_method={nodal_combine_method!r}'
        self.nodal_combine = nodal_combine_method

    def _set_derivation_method(self, min_max_method: str) -> None:
        min_max_method = min_max_method.title()
        assert min_max_method in DERIVATION_METHODS, f'min_max_method={min_max_method!r}'
        self.min_max_method = min_max_method

    def _get_default_tuple_indices(self):
        return tuple(np.array(self._get_default_layer_indicies()) - 1)

    def _get_default_layer_indicies(self):
        default_indices = list(self.layer_map.keys())
        default_indices.remove(0)
        return default_indices

    def _get_data(self, case_tuple: tuple) -> PlateStressStrainData:
        """gets the data in the self.transform frame; invariant results use the original"""
        if (self.averaging_method != AVERAGING_METHOD_AVERAGE_DERIVE and
                not is_transformable_result(case_tuple, PLATE_TRANSFORM_COLUMNS)):
            return self.data
        if self.transform not in self.transformed_data:
            self.transformed_data[self.transform] = self.data.transform_to_coord(
                self.transform, self.geometry)
        return self.transformed_data[self.transform]

    def get_location(self, itime: int, case_tuple: str) -> str:
        if self.nodal_combine == 'Centroid':
            return 'centroid'
        return 'node'

    def get_case_flag(self, i,
                      case_tuple: tuple[int, int, str]) -> tuple[int, tuple]:
        (itime, iresult, unused_header) = case_tuple
        return itime, (itime, iresult, self.layer_indices, self.min_max_method,
                       self.nodal_combine, self.transform, self.averaging_domain,
                       self.averaging_method)

    def _get_layer_indices(self) -> tuple[int, ...]:
        """Gets the 0-based layers to use."""
        layer_indices = (0, 1) if self.layer_indices == (-1, ) else tuple(self.layer_indices)
        if not self.data.is_fiber_distance and len(layer_indices) > 1:
            layer_indices = (0, )
        return layer_indices

    def _get_real_data(self, case_tuple: tuple) -> np.ndarray:
        """gets the sparse (only elements/nodes with results) data"""
        (itime, iresult, unused_header) = case_tuple
        layer_indices = self._get_layer_indices()
        plate_data = self._get_data(case_tuple)
        if self.nodal_combine == 'Centroid':
            unused_ids, data = plate_data.get_result(
                iresult, itime, location='centroid', layer=layer_indices,
                derivation=self.min_max_method)
        else:
            unused_ids, data = plate_data.get_result(
                iresult, itime, location='node', layer=layer_indices,
                derivation=self.min_max_method, nodal_combine=self.nodal_combine,
                averaging_domain=self.averaging_domain, geometry=self.geometry,
                averaging_method=self.averaging_method)
        return data

    def get_domain_fringe_result(self, itime: int, case_tuple: tuple,
                                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Gets (node_ids, domain_ids, values) for split-mesh nodal plotting."""
        (itime, iresult, unused_header) = case_tuple
        layer_indices = self._get_layer_indices()
        plate_data = self._get_data(case_tuple)
        ids, data = plate_data.get_result(
            iresult, itime, location='node', layer=layer_indices,
            derivation=self.min_max_method, nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain, geometry=self.geometry,
            averaging_method=self.averaging_method)
        return ids[:, 0], ids[:, 1], data

    def _get_fringe_data_sparse(self, itime: int, case_tuple: tuple) -> np.ndarray:
        assert self.is_real
        data = self._get_real_data(case_tuple)
        assert len(data.shape) == 1, data.shape
        return data

    def _get_fringe_data_dense(self, itime: int, case_tuple: tuple) -> np.ndarray:
        data = self._get_fringe_data_sparse(itime, case_tuple)
        location = self.get_location(0, '')
        if location == 'node' and self.averaging_domain != AVERAGING_DOMAIN_ALL:
            return data
        if self.is_dense:
            return data

        if location == 'node':
            nnode = len(self.node_id)
            result_out = np.full(nnode, np.nan, dtype=data.dtype)
            result_out[self.inode] = data
        else:
            nelement = len(self.element_id)
            result_out = np.full(nelement, np.nan, dtype=data.dtype)
            result_out[self.ielement_centroid] = data
        return result_out

    def get_location_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        if self.nodal_combine == 'Centroid':
            all_ids = self.element_id
            ids = np.unique(self.data.element_id)
        else:
            all_ids = self.node_id
            ids = self.data.node_id
        return all_ids, ids

    def get_fringe_result(self, itime: int, res_name: Any) -> np.ndarray:
        return self._get_fringe_data_dense(itime, res_name)

    def get_fringe_vector_result(self, itime: int, res_name: Any) -> tuple[np.ndarray, None]:
        return self.get_fringe_result(itime, res_name), None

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

    def __repr__(self) -> str:
        msg = 'PlateStrainStressResults\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    location={self.location!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg

    def write_h5(self, h5_group) -> None:
        """Writes this PlateStrainStressResults to an HDF5 group."""
        from pyNastran.op2.tools.results.result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['is_fiber_distance'] = bool(self.is_fiber_distance)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.attrs['averaging_domain'] = str(self.averaging_domain)
        h5_group.attrs['averaging_method'] = str(self.averaging_method)
        h5_group.create_dataset('result', data=dumps_tagged(self.result))
        h5_group.create_dataset('layer_indices', data=dumps_tagged(tuple(self.layer_indices)))
        cases_grp = h5_group.create_group('cases')
        for idx, case in enumerate(self.cases):
            write_op2_case_h5(cases_grp.create_group(str(idx)), case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'PlateStrainStressResults':
        """Loads a PlateStrainStressResults from an HDF5 group written by ``write_h5``."""
        from pyNastran.op2.tools.results.result_h5 import (
            attr_str, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        cases_grp = h5_group['cases']
        cases = [
            load_op2_case_h5(cases_grp[k])
            for k in sorted(cases_grp.keys(), key=int)
        ]
        result = loads_tagged(h5_group['result'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            model=ctx.get('model', None),
            node_id=ctx['node_id'],
            element_id=ctx['element_id'],
            cases=cases,
            result=result,
            is_fiber_distance=bool(h5_group.attrs['is_fiber_distance']),
            uname=attr_str(h5_group, 'uname', 'PlateStrainStressResults'),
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


def get_plate_result(result: dict[str, Any],
                     iresult: int | str, index: int):
    """values: 0=title, 1=annotation"""
    assert index in (0, 1), index
    return result[iresult][index]


def _get_plates(model: OP2,
                key: tuple[int, int],
                is_stress: bool,
                prefix: str) -> tuple[list, str, int, int]:
    if isinstance(key, int):
        subcase_id = key
        analysis_code = -1
    else:
        subcase_id = key[0]
        analysis_code = key[1]

    assert isinstance(prefix, str), f'prefix={prefix}'
    if prefix == 'modal_contribution':
        results = model.op2_results.modal_contribution
        preword = 'Modal Contribution '
    elif prefix == '':
        results = model.op2_results.stress if is_stress else model.op2_results.strain
        preword = ''
    else:  # pragma: no cover
        raise NotImplementedError(f'prefix={prefix}')

    if is_stress:
        plates = [
            results.ctria3_stress, results.cquad4_stress,
            results.ctria6_stress, results.cquad8_stress,
            results.ctriar_stress, results.cquadr_stress,
        ]
        word = preword + 'Stress'
    else:
        plates = [
            results.ctria3_strain, results.cquad4_strain,
            results.ctria6_strain, results.cquad8_strain,
            results.ctriar_strain, results.cquadr_strain,
        ]
        word = preword + 'Strain'

    plates2 = [plate for plate in plates if len(plate)]
    return plates2, word, subcase_id, analysis_code


def plate_cases_to_iresult(plate_cases: list,
                           is_stress: bool) -> tuple[dict[int | str, tuple[str, str]],
                                                     bool, str, int | str]:
    plate_case = plate_cases[0]
    is_fiber_distance = plate_case.is_fiber_distance
    is_von_mises = plate_case.is_von_mises
    assert isinstance(is_von_mises, bool), is_von_mises
    von_misesi = 7 if is_von_mises else 'von_mises'
    max_sheari = 7 if not is_von_mises else 'max_shear'
    fiber = (('FiberDistance', 'Fiber Distance') if is_fiber_distance else
             ('FiberCurvature', 'Fiber Curvature'))
    iresult_to_title_annotation_map = {
        0: fiber,
        1: ('Normal XX', 'XX'),
        2: ('Normal YY', 'YY'),
        3: ('Shear XY', 'XY'),
        4: ('Theta', 'Theta'),
        5: ('Max Principal', 'Max Principal'),
        6: ('Min Principal', 'Min Principal'),
        'abs_principal': ('Abs Principal', 'Abs Principal'),
        von_misesi: ('von Mises', 'von Mises'),
        max_sheari: ('Max Shear', 'Max Shear'),
    }
    word = 'Stress' if is_stress else 'Strain'
    return iresult_to_title_annotation_map, is_fiber_distance, word, max_sheari
