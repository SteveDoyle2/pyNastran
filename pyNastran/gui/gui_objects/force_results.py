"""GUI wrapper for pure OP2 ``ForceResults``."""
from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.op2.tools.results.force_results import (
    translation,
    rotation,
    ForceResults as Op2ForceResults,
)
from pyNastran.gui.gui_objects.vector_results import DispForceVectorResults

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.cards.coordinate_systems import Coord
    from pyNastran.op2.result_objects.table_object import (
        RealTableArray, ComplexTableArray)


class ForceResultsGui(Op2ForceResults, DispForceVectorResults):
    """GUI adapter for ``ForceResults`` adding sidebar, legend, and colormap support."""
    def __init__(self,
                 subcase_id: int,
                 node_id: np.ndarray,
                 xyz: np.ndarray,
                 case: RealTableArray | ComplexTableArray | Any,
                 title: str,
                 t123_offset: int,
                 methods_txyz_rxyz: list[str],
                 index_to_base_title_annotation: dict[int, dict[str, str]],
                 dim_max: float=1.0,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 set_max_min: bool=False,
                 uname: str='ForceResults',
                 coords: Optional[dict[int, Coord]]=None):
        Op2ForceResults.__init__(
            self,
            subcase_id=subcase_id,
            node_id=node_id,
            xyz=xyz,
            case=case,
            t123_offset=t123_offset,
            methods_txyz_rxyz=methods_txyz_rxyz,
            dim_max=dim_max,
            uname=uname,
            coords=coords)
        self._init_gui_state(
            title=title,
            index_to_base_title_annotation=index_to_base_title_annotation,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap)

    def _init_gui_state(self,
                        title: str,
                        index_to_base_title_annotation: dict[int, dict[str, str]],
                        data_format: str='%g',
                        is_variable_data_format: bool=False,
                        nlabels=None, labelsize=None, ncolors=None,
                        colormap: str='') -> None:
        ntimes = self.case.data.shape[0]
        ntitles = 1 if self.linked_scale_factor else ntimes
        self._title = title
        self.title = [''] * ntitles
        self.data_format = data_format
        self.data_format_default = data_format
        self.data_formats = [self.data_format]
        self.is_variable_data_format = is_variable_data_format
        self.headers = ['VectorResultsCommon'] * ntimes
        self.nlabels = None
        self.labelsize = None
        self.ncolors = None
        self.colormap = colormap
        self.colormap_default = colormap
        self.index_to_base_title_annotation = index_to_base_title_annotation
        self.has_methods_table(0, 'test')
        self.has_coord_transform(0, 'test')
        self.has_derivation_transform(0, 'test')
        self.has_nodal_combine_transform(0, 'test')
        self.has_output_checks(0, 'test')

    @classmethod
    def from_result(cls,
                    result: Op2ForceResults,
                    title: str='',
                    index_to_base_title_annotation: Optional[dict[int, dict[str, str]]]=None,
                    data_format: str='%g',
                    is_variable_data_format: bool=False,
                    nlabels=None, labelsize=None, ncolors=None,
                    colormap: str='') -> ForceResultsGui:
        """Wraps an existing pure OP2 ``ForceResults`` for GUI display."""
        if index_to_base_title_annotation is None:
            index_to_base_title_annotation = {
                0: {'title': 'F_', 'corner': 'F_'},
                3: {'title': 'M_', 'corner': 'M_'},
            }
        obj = cls.__new__(cls)
        obj.__dict__.update(result.__dict__)
        obj.class_name = cls.__name__
        obj._init_gui_state(
            title=title,
            index_to_base_title_annotation=index_to_base_title_annotation,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap)
        return obj

    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        return (True, True, False, False, True, True)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> ForceResultsGui:
        """Loads a ForceResultsGui from an HDF5 group written by ``write_h5``."""
        from pyNastran.op2.tools.results.result_h5 import (
            attr_str, attr_opt_int, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        case = load_op2_case_h5(h5_group['case'])
        methods_txyz_rxyz = loads_tagged(h5_group['methods_txyz_rxyz'][()])
        index_to_base_title_annotation = loads_tagged(h5_group['index_to_base_title_annotation'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            node_id=ctx['node_id'],
            xyz=ctx['xyz'],
            case=case,
            title=attr_str(h5_group, 'title_str', ''),
            t123_offset=int(h5_group.attrs['t123_offset']),
            methods_txyz_rxyz=methods_txyz_rxyz,
            index_to_base_title_annotation=index_to_base_title_annotation,
            dim_max=float(h5_group.attrs['dim_max']) if 'dim_max' in h5_group.attrs else 1.0,
            data_format=attr_str(h5_group, 'data_format_default', '%g'),
            is_variable_data_format=bool(h5_group.attrs['is_variable_data_format']) if 'is_variable_data_format' in h5_group.attrs else False,
            nlabels=attr_opt_int(h5_group, 'nlabels'),
            labelsize=attr_opt_int(h5_group, 'labelsize'),
            ncolors=attr_opt_int(h5_group, 'ncolors'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
            uname=attr_str(h5_group, 'uname', 'ForceResults'),
            coords=ctx.get('coords', None),
        )
        restore_vector_common_h5(obj, h5_group)
        if 'transform' in h5_group.attrs:
            obj.transform = attr_str(h5_group, 'transform', obj.transform)
        if 'component_indices' in h5_group:
            obj.component_indices = tuple(loads_tagged(h5_group['component_indices'][()]))
        return obj


ForceResults = ForceResultsGui
ForceResults2 = ForceResultsGui
