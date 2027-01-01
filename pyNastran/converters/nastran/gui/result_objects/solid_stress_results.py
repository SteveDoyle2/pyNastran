"""GUI wrapper for pure OP2 ``SolidStrainStressResults``."""
from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.femutils.utils import ElementRowMap
from pyNastran.op2.tools.results.nodal_averaging import SOLID_DERIVED_RESULTS, get_solid_cases
from pyNastran.op2.tools.result_transforms import (
    MATERIAL, SOLID_TRANSFORM_COLUMNS, ResultGeometry, get_transform_names,
    is_transformable_result,
    AVERAGING_DOMAIN_ALL, AVERAGING_DOMAIN_NONE, AVERAGING_DOMAINS,
    normalize_averaging_domain,
    AVERAGING_METHOD_DERIVE_AVERAGE, AVERAGING_METHOD_AVERAGE_DERIVE,
    AVERAGING_METHODS, normalize_averaging_method)
from pyNastran.op2.tools.results.solid_stress_results import (
    SOLID_NODAL_COMBINE_METHODS,
    SolidStrainStressResults as Op2SolidStrainStressResults,
    get_solid_result,
    solid_cases_to_iresult,
)
from pyNastran.gui.gui_objects.vector_results import VectorResultsCommon

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import RealSolidArray
    CaseTuple = tuple[int, int, str]


class SolidStrainStressResultsGui(Op2SolidStrainStressResults, VectorResultsCommon):
    """GUI adapter for ``SolidStrainStressResults`` adding sidebar, legend, and colormap support."""
    def __init__(self,
                 subcase_id: int,
                 model: BDF,
                 node_id: np.ndarray,
                 element_id: np.ndarray,
                 cases: list[RealSolidArray],
                 result_dict: dict[int | str, Any],
                 title: str,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 set_max_min: bool=False,
                 uname: str='SolidStrainStressResults',
                 geometry: Optional[ResultGeometry]=None,
                 element_rows: Optional[ElementRowMap]=None):
        Op2SolidStrainStressResults.__init__(
            self,
            subcase_id=subcase_id,
            model=model,
            node_id=node_id,
            element_id=element_id,
            cases=cases,
            result_dict=result_dict,
            uname=uname,
            geometry=geometry,
            element_rows=element_rows)
        self._init_gui_state(
            title=title,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap)

    def _init_gui_state(self,
                        title: str='',
                        data_format: str='%g',
                        is_variable_data_format: bool=False,
                        nlabels=None, labelsize=None, ncolors=None,
                        colormap: str='') -> None:
        ntitles = 10
        ntimes = self.data.ntimes
        self._title = ''
        self.title = [''] * ntitles
        self.data_format = data_format
        self.data_format_default = data_format
        self.data_formats = [self.data_format]
        self.is_variable_data_format = is_variable_data_format
        self.nlabels = None
        self.labelsize = None
        self.ncolors = None
        self.colormap = colormap
        self.colormap_default = colormap
        self.headers = (['SolidStress2'] if self.is_stress else ['SolidStrain2']) * ntimes
        self.has_methods_table(0, 'test')
        self.has_coord_transform(0, 'test')
        self.has_derivation_transform(0, 'test')
        self.has_nodal_combine_transform(0, 'test')
        self.has_output_checks(0, 'test')

    @classmethod
    def from_result(cls,
                    result: Op2SolidStrainStressResults,
                    title: str='',
                    data_format: str='%g',
                    is_variable_data_format: bool=False,
                    nlabels=None, labelsize=None, ncolors=None,
                    colormap: str='') -> SolidStrainStressResultsGui:
        """Wraps an existing pure OP2 ``SolidStrainStressResults`` for GUI display."""
        obj = cls.__new__(cls)
        obj.__dict__.update(result.__dict__)
        obj.class_name = cls.__name__
        obj._init_gui_state(
            title=title,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap)
        return obj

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
        return cls(
            subcase_id, model, node_id, element_id, solid_cases,
            iresult_to_title_annotation_map, 'title',
            is_variable_data_format=False, set_max_min=False)

    def get_methods(self, itime: int, res_name: str) -> list[str]:
        return list(self.layer_map.values())

    def set_sidebar_args(self,
                         itime: str, res_name: str,
                         min_max_method: str='',
                         transform: str='',
                         methods_keys: Optional[list[int]]=None,
                         nodal_combine: str='',
                         averaging_domain: str='',
                         averaging_method: str='',
                         **kwargs) -> None:
        assert len(kwargs) == 0, kwargs
        avg_methods = self.has_averaging_method(itime, res_name)[1]
        if averaging_method:
            averaging_method = normalize_averaging_method(averaging_method)
        self.averaging_method = (
            averaging_method if averaging_method in avg_methods
            else AVERAGING_METHOD_DERIVE_AVERAGE
        )
        transforms = self.has_coord_transform(itime, res_name)[1]
        combine_methods = self.has_nodal_combine_transform(itime, res_name)[1]

        transform = transform if transform in transforms else transforms[0]
        nodal_combine = nodal_combine if nodal_combine else combine_methods[0]

        assert transform in transforms, transform
        assert nodal_combine in combine_methods, nodal_combine

        self._method_keys_to_layer_indices(methods_keys)
        self.nodal_combine = nodal_combine
        self.transform = transform
        domains = self.has_averaging_domain(itime, res_name)[1]
        if averaging_domain:
            averaging_domain = normalize_averaging_domain(averaging_domain)
        self.averaging_domain = (
            averaging_domain if averaging_domain in domains else AVERAGING_DOMAIN_ALL
        )

    def has_methods_table(self, i: int, res_name: str) -> bool:
        return True

    def has_coord_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        coord_ids = [] if self.geometry is None else self.geometry.coord_ids
        if not coord_ids or (
            getattr(self, 'averaging_method', AVERAGING_METHOD_DERIVE_AVERAGE) != AVERAGING_METHOD_AVERAGE_DERIVE and
            not is_transformable_result(res_name, SOLID_TRANSFORM_COLUMNS)
        ):
            return True, [MATERIAL]
        return True, get_transform_names(
            coord_ids, include_material=True, include_element=True, native=MATERIAL)

    def has_derivation_transform(self, i: int, case_tuple: CaseTuple,
                                 ) -> tuple[bool, dict[str, Any]]:
        return False, {}

    def has_nodal_combine_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        return True, list(SOLID_NODAL_COMBINE_METHODS)

    def has_averaging_domain(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        if self.geometry is None:
            return True, [AVERAGING_DOMAIN_ALL, AVERAGING_DOMAIN_NONE]
        return True, list(AVERAGING_DOMAINS)

    def get_averaging_domain(self, i: int, res_name: str) -> str:
        if self.get_location(i, res_name) != 'node':
            return AVERAGING_DOMAIN_ALL
        return self.averaging_domain

    def has_averaging_method(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """Patran-style nodal averaging method ('Derive/Average', 'Average/Derive')"""
        if isinstance(res_name, tuple) and res_name[1] in SOLID_DERIVED_RESULTS:
            return True, list(AVERAGING_METHODS)
        return False, []

    def get_averaging_method(self, i: int, res_name: str) -> str:
        if self.get_location(i, res_name) != 'node' or not self.has_averaging_method(i, res_name)[0]:
            return AVERAGING_METHOD_DERIVE_AVERAGE
        return self.averaging_method

    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        return (True, True, False, False, False, False)

    def get_annotation(self, itime: int, case_tuple: CaseTuple) -> str:
        (itime, iresult, header) = case_tuple
        itime, unused_case_flag = self.get_case_flag(itime, case_tuple)
        default_indices = self._get_default_tuple_indices()
        if self.layer_indices == default_indices:
            self.layer_indices = (0, )
        if self.layer_indices == (0, ):
            layer_str = self.layer_map[0]
        elif self.layer_indices == (1, ):
            layer_str = self.layer_map[1]
        else:  # pragma: no cover
            raise RuntimeError(self.layer_indices)

        result = get_solid_result(self.result_dict, iresult, index=1)
        title = self.get_legend_title(itime, case_tuple)
        transform = '' if self.transform == MATERIAL else f'{self.transform}, '
        if layer_str == 'Centroid':
            return f'Solid {title} ({layer_str}, {transform}{header}): {result}'
        domain = '' if self.averaging_domain == AVERAGING_DOMAIN_ALL else f'{self.averaging_domain}, '
        avg_method = (
            '' if self.get_averaging_method(itime, case_tuple) == AVERAGING_METHOD_DERIVE_AVERAGE
            else f'{self.averaging_method}, '
        )
        return f'Solid {title} ({layer_str}, {self.nodal_combine}, {avg_method}{domain}{transform}{header}): {result}'

    def get_legend_tuple(self, itime: int, case_tuple: CaseTuple) -> int:
        (itime, iresult, unused_header) = case_tuple
        return iresult

    def get_default_legend_title(self, itime: int, case_tuple: CaseTuple) -> str:
        (itime, iresult, unused_header) = case_tuple
        return get_solid_result(self.result_dict, iresult, index=0)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> SolidStrainStressResultsGui:
        """Loads a SolidStrainStressResultsGui from an HDF5 group written by ``write_h5``."""
        from pyNastran.op2.tools.results.result_h5 import (
            attr_str, attr_opt_int, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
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
            title=attr_str(h5_group, 'title_str', ''),
            data_format=attr_str(h5_group, 'data_format_default', '%g'),
            is_variable_data_format=bool(h5_group.attrs['is_variable_data_format']) if 'is_variable_data_format' in h5_group.attrs else False,
            nlabels=attr_opt_int(h5_group, 'nlabels'),
            labelsize=attr_opt_int(h5_group, 'labelsize'),
            ncolors=attr_opt_int(h5_group, 'ncolors'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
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


SolidStrainStressResults = SolidStrainStressResultsGui
SolidStrainStressResults2 = SolidStrainStressResultsGui
