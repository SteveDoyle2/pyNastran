from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np

#from pyNastran.femutils.utils import hypot_norm
from pyNastran.gui.gui_objects.vector_results import (
    DispForceVectorResults)  # _to_dense_vector

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.cards.coordinate_systems import Coord
    from pyNastran.op2.result_objects.table_object import (
        RealTableArray, ComplexTableArray)
    from pyNastran.converters.nastran.gui.nastran_io import Case2D

translation = ['Magnitude', 'Fx', 'Fy', 'Fz']
rotation = ['Magnitude', 'Mx', 'My', 'Mz']


class ForceResults2(DispForceVectorResults):
    def __init__(self,
                 subcase_id: int,
                 node_id: np.ndarray,
                 xyz: np.ndarray,
                 case: RealTableArray | ComplexTableArray | Case2D,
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
                 uname: str='ForceResults2',
                 coords: Optional[dict[int, Coord]]=None):
        """
        Defines an SPC Force/MPC Force/Applied Load result

        Parameters
        ----------
        subcase_id : int
            the flag that points to self.subcases for a message
        headers : list[str]
            the sidebar word
        titles : list[str]
            the legend title
        xyz : (nnodes, 3)
            the nominal xyz locations
        dxyz : (nnodes, 3)
            the delta xyz values
        scalars : (nnodes,n) float ndarray
            #the data to make a contour plot with
            does nothing
        scales : list[float]
            the deflection scale factors
            nominally, this starts as an empty list and is filled later
        data_formats : str
            the type of data result (e.g. '%i', '%.2f', '%.3f')
        ncolors : int; default=None
            sets the default for reverting the legend ncolors
        set_max_min : bool; default=False
            set default_mins and default_maxs
        uname : str
            some unique name for ...
        coords : dict[int, Coord]; default=None
            the coordinate systems for the 'Transform' pulldown;
            None -> only 'Global'
        """
        self.methods_txyz_rxyz = methods_txyz_rxyz
        DispForceVectorResults.__init__(
            self,
            subcase_id,
            title,
            node_id,
            case,
            t123_offset,
            methods_txyz_rxyz,
            index_to_base_title_annotation,
            dim_max,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap,
            set_max_min=set_max_min,
            uname=uname,
            coords=coords)

        #linked_scale_factor = False
        #location = 'node'

        # setup the node mapping
        case_node_ids = case.node_gridtype[:, 0]  # local node id
        assert case_node_ids.max() > 0, case_node_ids

        self.common_nodes = np.intersect1d(node_id, case_node_ids)
        self.inode_common = np.searchsorted(node_id, self.common_nodes)
        self.inode_result = np.searchsorted(case_node_ids, self.common_nodes)
        assert len(self.inode_result) > 0, self.inode_result

        # dense -> no missing nodes in the results set
        self.is_dense = (len(node_id) == len(case_node_ids))

        self.xyz = xyz
        assert len(self.xyz.shape) == 2, self.xyz.shape
        assert isinstance(t123_offset, int), t123_offset
        self.location = 'node'
        str(self)

    #-------------------------------------
    def _calculate_scale(self, i: int, resname: str) -> float:
        return 1.0

    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        is_enabled_fringe = True
        is_checked_fringe = True
        is_enabled_disp = False
        is_checked_disp = False
        is_enabled_vector = True
        is_checked_vector = True
        out = (
            is_enabled_fringe, is_checked_fringe,
            is_enabled_disp, is_checked_disp,
            is_enabled_vector, is_checked_vector)
        return out

    def get_force_vector_result(self, itime: int, res_name: str,
                                ) -> tuple[np.ndarray, np.ndarray]:
        dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
        #scale = 1.
        assert dxyz.ndim == 2, dxyz.shape
        return self.xyz, dxyz  # * scale

    def get_vector_result(self, itime: int, res_name: str,
                          ) -> tuple[np.ndarray, np.ndarray]:
        scale = self.get_scale(itime, res_name)
        if self.is_real:
            dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
            assert dxyz.ndim == 2, dxyz.shape
            xyz = self.xyz
            deflected_xyz = dxyz * scale
            #deflected_xyz = self.xyz + scale * dxyz
            #return self.xyz, deflected_xyz
        else:
            phase = self.get_phase(itime, res_name)
            xyz, deflected_xyz = self.get_vector_result_by_scale_phase(
                itime, res_name, scale, phase)
        return xyz, deflected_xyz

    def _get_complex_displacements_by_phase(self, itime: int, res_name: str,
                                            phase: float=0.) -> np.ndarray:
        """
        Get force for a complex result.

        e^(i*theta) = cos(theta) + 1j*sin(theta)
        """
        dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
        assert dxyz.ndim == 2, dxyz

        theta = np.radians(phase)
        if self.is_real:
            dxyz_out = dxyz * np.cos(theta)
        else:
            dxyz_out = dxyz.real * np.cos(theta) + dxyz.imag * np.sin(theta)
        return dxyz_out

    def get_vector_result_by_scale_phase(self, itime: int, res_name: str,
                                         scale: float,
                                         phase: float=0.) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets the real/complex deflection result

        Parameters
        ----------
        itime : int
            mode/time/loadstep number
        name : str
            unused; useful for debugging
        scale : float
            deflection scale factor; true scale
        phase : float; default=0.0
            phase angle (degrees); unused for real results

        Returns
        -------
        xyz : (nnodes, 3) float ndarray
            the nominal state
        deflected_xyz : (nnodes, 3) float ndarray
            the deflected state

        """
        assert isinstance(itime, int), (itime, phase)
        assert self.dim == 3, self.dim
        assert len(self.xyz.shape) == 2, self.xyz.shape
        if self.is_real:
            dxyz, itime, case_flag = self.get_vector_data_dense(itime, res_name)
            deflected_xyz = self.xyz + scale * dxyz
        else:
            assert isinstance(phase, float), (itime, phase)
            dxyz = self._get_complex_displacements_by_phase(
                itime, res_name, phase)
            deflected_xyz = self.xyz + scale * dxyz.real
        assert len(deflected_xyz.shape) == 2, deflected_xyz.shape
        return self.xyz, deflected_xyz

    def write_h5(self, h5_group) -> None:
        """Writes this ForceResults2 to an HDF5 group."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['t123_offset'] = int(self.t123_offset)
        h5_group.attrs['dim_max'] = float(self.dim_max)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.create_dataset('methods_txyz_rxyz', data=dumps_tagged(list(self.methods_txyz_rxyz)))
        h5_group.create_dataset('index_to_base_title_annotation',
                                data=dumps_tagged(self.index_to_base_title_annotation))
        h5_group.create_dataset('component_indices', data=dumps_tagged(tuple(self.component_indices)))
        write_op2_case_h5(h5_group.create_group('case'), self.case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'ForceResults2':
        """Loads a ForceResults2 from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            attr_str, attr_opt_int, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        node_id = ctx['node_id']
        xyz = ctx['xyz']
        coords = ctx.get('coords', None)
        case = load_op2_case_h5(h5_group['case'])
        methods_txyz_rxyz = loads_tagged(h5_group['methods_txyz_rxyz'][()])
        index_to_base_title_annotation = loads_tagged(h5_group['index_to_base_title_annotation'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            node_id=node_id,
            xyz=xyz,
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
            uname=attr_str(h5_group, 'uname', 'ForceResults2'),
            coords=coords,
        )
        restore_vector_common_h5(obj, h5_group)
        if 'transform' in h5_group.attrs:
            obj.transform = attr_str(h5_group, 'transform', obj.transform)
        if 'component_indices' in h5_group:
            obj.component_indices = tuple(loads_tagged(h5_group['component_indices'][()]))
        return obj

    def __repr__(self) -> str:
        """defines str(self)"""
        msg = 'ForceResults2\n'
        #msg += f'    titles={self.titles!r}\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    location={self.location!r}\n'
        msg += f'    header={self.headers!r}\n'
        msg += f'    data_format={self.data_formats!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg
