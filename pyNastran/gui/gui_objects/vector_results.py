"""GUI vector result base classes (sidebar, legend, colormap, annotations)."""
from __future__ import annotations
import getpass
from abc import abstractmethod
from typing import Optional, Any

import numpy as np

from pyNastran.op2.result_objects.table_object import (
    RealTableArray, ComplexTableArray)
from pyNastran.op2.tools.result_transforms import (
    GLOBAL, get_transform_names)
from pyNastran.op2.tools.results.vector_results import (
    col_axis,
    IDX_REAL,
    IDX_IMAG,
    COMPLEX_DEFAULT_INDICES,
    Case,
    VectorResultsCommon as Op2VectorResultsCommon,
    DispForceVectorResults as Op2DispForceVectorResults,
    get_component_indices,
    get_fringe_value_array,
    _get_real_component_indices,
    _get_complex_component_indices,
    _to_dense_vector,
)
from pyNastran.gui.gui_objects.gui_result import GuiResultCommon


class VectorResultsCommon(Op2VectorResultsCommon, GuiResultCommon):
    """GUI vector result base class adding legend, colormap, data format, and sidebar interface."""
    @classmethod
    def from_dxyz(cls,
                  subcase_id: int,
                  title: str,
                  dxyz: np.ndarray,
                  ntitles: int,
                  data_format: str='%g',
                  is_variable_data_format: bool=False,
                  nlabels=None, labelsize=None, ncolors=None,
                  colormap: str='',
                  uname: str='VectorResults2'):
        case = Case(dxyz)
        obj = cls(
            subcase_id, title, case, ntitles,
            is_variable_data_format=is_variable_data_format,
            data_format=data_format, nlabels=nlabels,
            labelsize=labelsize, ncolors=ncolors, colormap=colormap,
            uname=uname)
        return obj

    def __init__(self,
                 subcase_id: int,
                 title: str,
                 case,
                 ntitles: int,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 linked_scale_factor: Optional[bool]=None,
                 uname: str='VectorResults2'):
        Op2VectorResultsCommon.__init__(
            self, subcase_id, case,
            linked_scale_factor=linked_scale_factor,
            uname=uname)
        self._title = title
        self.title = [''] * ntitles

        self.data_format = data_format
        self.data_format_default = data_format
        self.data_formats = [self.data_format]
        self.is_variable_data_format = is_variable_data_format
        case0 = self.cases[0] if isinstance(case, list) else self.case
        ntimes = case0.data.shape[0]
        self.headers = ['VectorResultsCommon'] * ntimes

        self.nlabels = None
        self.labelsize = None
        self.ncolors = None
        self.colormap = colormap
        self.colormap_default = colormap

        # Validate GUI sidebar interface (same check GuiResultCommon performs)
        self.has_methods_table(0, 'test')
        self.has_coord_transform(0, 'test')
        self.has_derivation_transform(0, 'test')
        self.has_nodal_combine_transform(0, 'test')
        self.has_output_checks(0, 'test')

    @abstractmethod
    def set_sidebar_args(self, itime: int, res_name: str, **kwargs) -> None:
        raise NotImplementedError(f'{self.class_name}.set_sidebar_args')

    @abstractmethod
    def has_methods_table(self, i: int, res_name: str) -> bool:
        raise NotImplementedError(f'{self.class_name}.has_methods_table')

    @abstractmethod
    def has_coord_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        raise NotImplementedError(f'{self.class_name}.has_coord_transform')

    @abstractmethod
    def has_derivation_transform(self, i: int, res_name: str,
                                 ) -> tuple[bool, dict[str, Any]]:
        raise NotImplementedError(f'{self.class_name}.has_derivation_transform')

    @abstractmethod
    def has_nodal_combine_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        raise NotImplementedError(f'{self.class_name}.has_nodal_combine_transform')

    @abstractmethod
    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        raise NotImplementedError(f'{self.class_name}.has_output_checks')

    @abstractmethod
    def get_legend_tuple(self, i: int, resname: str) -> Any:
        raise NotImplementedError(f'{self.class_name}.get_legend_tuple')

    def set_legend_title(self, i: int, name: str, title: str) -> None:
        """if legend is default or blank, use the default legend"""
        legend_tuple = self.get_legend_tuple(i, name)
        legend_default = self.get_default_legend_title(i, name)
        if title == legend_default:
            title = ''
        self.title[legend_tuple] = title

    def get_legend_title(self, itime: int, res_name: str):
        """Uses self.title if it's set; otherwise uses the default title."""
        legend_tuple = self.get_legend_tuple(itime, res_name)
        titlei = self.title[legend_tuple]
        return titlei if titlei else self.get_default_legend_title(itime, res_name)

    def get_data_format(self, itime: int, res_name: str) -> str:
        return self.data_format

    def set_data_format(self, itime: int, res_name: str, data_format: str) -> None:
        self.data_format = data_format

    def get_default_data_format(self, itime: int, res_name: str) -> str:
        return self.data_format_default

    def get_default_nlabels_labelsize_ncolors_colormap(self, itime: int, res_name: str,
                                                       ) -> tuple[None, None, None, str]:
        return None, None, None, self.colormap_default

    def get_nlabels_labelsize_ncolors_colormap(self, i: int, res_name: str):
        return self.nlabels, self.labelsize, self.ncolors, self.colormap

    def set_nlabels_labelsize_ncolors_colormap(self, i: int, res_name: str,
                                               nlabels, labelsize,
                                               ncolors, colormap: str) -> None:
        nlabels = -1 if nlabels is None else nlabels
        labelsize = -1 if labelsize is None else labelsize
        ncolors = -1 if ncolors is None else ncolors
        self.nlabels = nlabels
        self.labelsize = labelsize
        self.ncolors = ncolors
        self.colormap = colormap


class DispForceVectorResults(Op2DispForceVectorResults, VectorResultsCommon):
    """GUI nodal vector result adding sidebar options, legend titles, and annotations."""
    def __init__(self,
                 subcase_id: int,
                 title: str,
                 node_id: np.ndarray,
                 case: RealTableArray | ComplexTableArray,
                 t123_offset: int,
                 methods_txyz_rxyz: list[str],
                 index_to_base_title_annotation: dict[int, dict[str, str]],
                 dim_max: float,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 set_max_min: bool=False,
                 linked_scale_factor: Optional[bool]=None,
                 uname: str='VectorResults2',
                 coords: Optional[dict[int, Any]]=None):
        self.coords = {} if coords is None else coords
        self.transform = GLOBAL
        if linked_scale_factor is None:
            analysis_code = getattr(case, 'analysis_code', None)
            linked_scale_factor = analysis_code in {5, 6, 10}
        ntitles = 1 if linked_scale_factor else case.data.shape[0]
        Op2DispForceVectorResults.__init__(
            self, subcase_id, node_id, case, t123_offset,
            methods_txyz_rxyz, dim_max=dim_max,
            linked_scale_factor=linked_scale_factor,
            uname=uname, coords=coords)
        self._title = title
        self.title = [''] * ntitles
        self.data_format = data_format
        self.data_format_default = data_format
        self.data_formats = [self.data_format]
        self.is_variable_data_format = is_variable_data_format
        self.headers = ['VectorResultsCommon'] * case.data.shape[0]
        self.nlabels = None
        self.labelsize = None
        self.ncolors = None
        self.colormap = colormap
        self.colormap_default = colormap

        assert isinstance(index_to_base_title_annotation, dict), index_to_base_title_annotation
        assert isinstance(index_to_base_title_annotation[t123_offset]['title'], str)
        assert isinstance(index_to_base_title_annotation[t123_offset]['corner'], str)
        self.index_to_base_title_annotation = index_to_base_title_annotation

        self.has_methods_table(0, 'test')
        self.has_coord_transform(0, 'test')
        self.has_derivation_transform(0, 'test')
        self.has_nodal_combine_transform(0, 'test')
        self.has_output_checks(0, 'test')

    def set_sidebar_args(self,
                         itime: int, res_name: str,
                         min_max_method: str='',
                         transform: str='',
                         methods_keys: Optional[list[int]]=None,
                         nodal_combine: str='',
                         **kwargs) -> None:
        assert len(kwargs) == 0, kwargs
        transforms = self.has_coord_transform(itime, res_name)[1]
        min_max_methods = self.has_derivation_transform(itime, res_name)[1]['derivation']
        transform = transform if transform in transforms else transforms[0]
        min_max_method = min_max_method if min_max_method else min_max_methods[0]
        assert transform in transforms, transform
        self.component_indices = get_component_indices(methods_keys, self.is_real)

        if len(self.component_indices) > 1 and min_max_method == 'Value':
            min_max_method = 'Magnitude'

        self.transform = transform
        self.min_max_method = min_max_method
        str(self)

    def get_methods(self, itime: int, res_name: str) -> list[str]:
        out = self._get_component_names()
        if 'chL' in getpass.getuser():
            out[0] = 'Reluctant'
        return out

    def has_methods_table(self, i: int, res_name: str) -> bool:
        return True

    def has_coord_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """['Global', 'Coord 1', ...]; components are in the local (R, theta, Z/phi) axes"""
        return True, get_transform_names(list(self.coords), include_material=False)

    def has_derivation_transform(self, i: int, res_name: str,
                                 ) -> tuple[bool, dict[str, Any]]:
        """min/max/avg"""
        out = {
            'derivation': ['Magnitude', 'Value'],
            'tooltip': 'Magnitude is automatically selected if multiple components are selected',
        }
        return True, out

    def has_nodal_combine_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        return False, []

    def has_averaging_domain(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """Patran-style nodal averaging domain (All / By Property / By Material / ...)"""
        return False, []

    def get_averaging_domain(self, i: int, res_name: str) -> str:
        """Returns the active averaging domain ('All' when unsplit)."""
        return 'All'

    def get_annotation(self, itime: int, res_name: str) -> str:
        header = self.headers[itime]
        title = self.get_legend_title(itime, res_name)
        transform = '' if self.transform == GLOBAL else f'{self.transform}, '
        return f'{title} ({self.min_max_method}, {transform}{header})'

    def get_legend_tuple(self, itime: int, res_name: str) -> int:
        return 0 if self.linked_scale_factor else itime

    def get_default_legend_title(self, itime: int, res_name: str) -> str:
        title0 = self.index_to_base_title_annotation[self.t123_offset]['title']
        if self.is_real:
            method = title0 + ''.join(self.index_map[idx] for idx in self.component_indices)
        else:
            method = ''
            idxs = IDX_REAL
            if any(idi in self.component_indices for idi in idxs):
                method = 'r'
                for idx in self.component_indices:
                    if idx in idxs:
                        mapped_index = self.index_map[idx].split()[0]
                        method += mapped_index
            idxs = IDX_IMAG
            if any(idi in self.component_indices for idi in idxs):
                method += '_i'
                for idx in self.component_indices:
                    if idx in idxs:
                        mapped_index = self.index_map[idx].split()[0]
                        method += mapped_index
            method = method.replace('__', '_')
        return f'{self._title} {method}'
