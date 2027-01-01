"""GUI wrapper for pure OP2 ``DisplacementResults``."""
from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.op2.tools.results.displacement_results import (
    DisplacementResults as Op2DisplacementResults)
from pyNastran.gui.gui_objects.vector_results import DispForceVectorResults

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.cards.coordinate_systems import Coord
    from pyNastran.op2.result_objects.table_object import (
        RealTableArray, ComplexTableArray)


class DisplacementResultsGui(Op2DisplacementResults, DispForceVectorResults):
    """GUI adapter for ``DisplacementResults`` adding sidebar, legend, and colormap support."""
    def __init__(self,
                 subcase_id: int,
                 node_id: np.ndarray,
                 xyz: np.ndarray,
                 dxyz: RealTableArray | ComplexTableArray | Any,
                 title: str,
                 t123_offset: int,
                 dim_max: float=1.0,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 set_max_min: bool=False,
                 linked_scale_factor: Optional[bool]=None,
                 uname: str='DisplacementResults',
                 coords: Optional[dict[int, Coord]]=None):
        index_to_base_title_annotation = {
            0: {'title': 'T_', 'corner': 'T_'},
            3: {'title': 'R_', 'corner': 'R_'},
        }
        Op2DisplacementResults.__init__(
            self,
            subcase_id=subcase_id,
            node_id=node_id,
            xyz=xyz,
            dxyz=dxyz,
            t123_offset=t123_offset,
            dim_max=dim_max,
            linked_scale_factor=linked_scale_factor,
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
                    result: Op2DisplacementResults,
                    title: str='',
                    data_format: str='%g',
                    is_variable_data_format: bool=False,
                    nlabels=None, labelsize=None, ncolors=None,
                    colormap: str='') -> DisplacementResultsGui:
        """Wraps an existing pure OP2 ``DisplacementResults`` for GUI display."""
        obj = cls.__new__(cls)
        obj.__dict__.update(result.__dict__)
        obj.class_name = cls.__name__
        index_to_base_title_annotation = {
            0: {'title': 'T_', 'corner': 'T_'},
            3: {'title': 'R_', 'corner': 'R_'},
        }
        obj._init_gui_state(
            title=title,
            index_to_base_title_annotation=index_to_base_title_annotation,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap)
        return obj

    @classmethod
    def add_from_displacements(cls, displacements: dict,
                               subcase_id: int, node_id, xyz):
        case = displacements[subcase_id]
        out = cls(subcase_id, node_id, xyz, dxyz=case, title='title', t123_offset=0)
        out.inode_result = np.searchsorted(case.node_gridtype[:, 0], node_id)
        return out

    def deflects(self, unused_i: int, unused_res_name: str) -> bool:
        """deflection is opt-in"""
        return True

    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        return (True, True, True, True, False, False)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> DisplacementResultsGui:
        """Loads a DisplacementResultsGui from an HDF5 group written by ``write_h5``."""
        from pyNastran.op2.tools.results.result_h5 import (
            attr_str, attr_opt_int, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        case = load_op2_case_h5(h5_group['case'])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            node_id=ctx['node_id'],
            xyz=ctx['xyz'],
            dxyz=case,
            title=attr_str(h5_group, 'title_str', ''),
            t123_offset=int(h5_group.attrs['t123_offset']),
            dim_max=float(h5_group.attrs['dim_max']) if 'dim_max' in h5_group.attrs else 1.0,
            data_format=attr_str(h5_group, 'data_format_default', '%g'),
            is_variable_data_format=bool(h5_group.attrs['is_variable_data_format']) if 'is_variable_data_format' in h5_group.attrs else False,
            nlabels=attr_opt_int(h5_group, 'nlabels'),
            labelsize=attr_opt_int(h5_group, 'labelsize'),
            ncolors=attr_opt_int(h5_group, 'ncolors'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
            linked_scale_factor=bool(h5_group.attrs['linked_scale_factor']) if 'linked_scale_factor' in h5_group.attrs else None,
            uname=attr_str(h5_group, 'uname', 'DisplacementResults'),
            coords=ctx.get('coords', None),
        )
        restore_vector_common_h5(obj, h5_group)
        if 'transform' in h5_group.attrs:
            obj.transform = attr_str(h5_group, 'transform', obj.transform)
        if 'component_indices' in h5_group:
            obj.component_indices = tuple(loads_tagged(h5_group['component_indices'][()]))
        return obj


DisplacementResults = DisplacementResultsGui
DisplacementResults2 = DisplacementResultsGui
