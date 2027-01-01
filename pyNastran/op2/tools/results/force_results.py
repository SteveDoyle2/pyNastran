from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.op2.tools.results.vector_results import DispForceVectorResults

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.cards.coordinate_systems import Coord
    from pyNastran.op2.result_objects.table_object import (
        RealTableArray, ComplexTableArray)

translation = ['Magnitude', 'Fx', 'Fy', 'Fz']
rotation = ['Magnitude', 'Mx', 'My', 'Mz']


class ForceResults(DispForceVectorResults):
    """Pure OP2 SPC/MPC/applied load vector result (no GUI sidebar/legend/colormap bloat)."""
    def __init__(self,
                 subcase_id: int,
                 node_id: np.ndarray,
                 xyz: np.ndarray,
                 case: RealTableArray | ComplexTableArray | Any,
                 t123_offset: int=0,
                 methods_txyz_rxyz: Optional[list[str]]=None,
                 dim_max: float=1.0,
                 uname: str='ForceResults',
                 coords: Optional[dict[int, Coord]]=None):
        if methods_txyz_rxyz is None:
            methods_txyz_rxyz = ['Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz']
        self.methods_txyz_rxyz = methods_txyz_rxyz
        DispForceVectorResults.__init__(
            self,
            subcase_id,
            node_id,
            case,
            t123_offset,
            methods_txyz_rxyz,
            dim_max=dim_max,
            uname=uname,
            coords=coords)

        case_node_ids = case.node_gridtype[:, 0]
        assert case_node_ids.max() > 0, case_node_ids

        self.common_nodes = np.intersect1d(node_id, case_node_ids)
        self.inode_common = np.searchsorted(node_id, self.common_nodes)
        self.inode_result = np.searchsorted(case_node_ids, self.common_nodes)
        assert len(self.inode_result) > 0, self.inode_result

        self.is_dense = (len(node_id) == len(case_node_ids))
        self.xyz = xyz
        assert len(self.xyz.shape) == 2, self.xyz.shape
        assert isinstance(t123_offset, int), t123_offset
        self.location = 'node'

    def _calculate_scale(self, i: int, resname: str) -> float:
        return 1.0

    def get_force_vector_result(self, itime: int, res_name: str,
                                ) -> tuple[np.ndarray, np.ndarray]:
        dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
        assert dxyz.ndim == 2, dxyz.shape
        return self.xyz, dxyz

    def get_vector_result(self, itime: int, res_name: str,
                          ) -> tuple[np.ndarray, np.ndarray]:
        scale = self.get_scale(itime, res_name)
        if self.is_real:
            dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
            assert dxyz.ndim == 2, dxyz.shape
            return self.xyz, dxyz * scale
        phase = self.get_phase(itime, res_name)
        return self.get_vector_result_by_scale_phase(itime, res_name, scale, phase)

    def _get_complex_displacements_by_phase(self, itime: int, res_name: str,
                                            phase: float=0.) -> np.ndarray:
        """e^(i*theta) = cos(theta) + 1j*sin(theta)"""
        dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
        assert dxyz.ndim == 2, dxyz
        theta = np.radians(phase)
        if self.is_real:
            return dxyz * np.cos(theta)
        return dxyz.real * np.cos(theta) + dxyz.imag * np.sin(theta)

    def get_vector_result_by_scale_phase(self, itime: int, res_name: str,
                                         scale: float,
                                         phase: float=0.) -> tuple[np.ndarray, np.ndarray]:
        assert isinstance(itime, int), (itime, phase)
        assert self.dim == 3, self.dim
        assert len(self.xyz.shape) == 2, self.xyz.shape
        if self.is_real:
            dxyz, unused_itime, unused_case_flag = self.get_vector_data_dense(itime, res_name)
            deflected_xyz = self.xyz + scale * dxyz
        else:
            assert isinstance(phase, float), (itime, phase)
            dxyz = self._get_complex_displacements_by_phase(itime, res_name, phase)
            deflected_xyz = self.xyz + scale * dxyz.real
        assert len(deflected_xyz.shape) == 2, deflected_xyz.shape
        return self.xyz, deflected_xyz

    def write_h5(self, h5_group) -> None:
        """Writes this ForceResults to an HDF5 group."""
        from pyNastran.op2.tools.results.result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['t123_offset'] = int(self.t123_offset)
        h5_group.attrs['dim_max'] = float(self.dim_max)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.create_dataset('methods_txyz_rxyz', data=dumps_tagged(list(self.methods_txyz_rxyz)))
        if hasattr(self, 'index_to_base_title_annotation'):
            h5_group.create_dataset('index_to_base_title_annotation',
                                    data=dumps_tagged(self.index_to_base_title_annotation))
        h5_group.create_dataset('component_indices', data=dumps_tagged(tuple(self.component_indices)))
        write_op2_case_h5(h5_group.create_group('case'), self.case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'ForceResults':
        """Loads a ForceResults from an HDF5 group written by ``write_h5``."""
        from pyNastran.op2.tools.results.result_h5 import (
            attr_str, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        case = load_op2_case_h5(h5_group['case'])
        methods_txyz_rxyz = loads_tagged(h5_group['methods_txyz_rxyz'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            node_id=ctx['node_id'],
            xyz=ctx['xyz'],
            case=case,
            t123_offset=int(h5_group.attrs['t123_offset']),
            methods_txyz_rxyz=methods_txyz_rxyz,
            dim_max=float(h5_group.attrs['dim_max']) if 'dim_max' in h5_group.attrs else 1.0,
            uname=attr_str(h5_group, 'uname', 'ForceResults'),
            coords=ctx.get('coords', None),
        )
        restore_vector_common_h5(obj, h5_group)
        if 'transform' in h5_group.attrs:
            obj.transform = attr_str(h5_group, 'transform', obj.transform)
        if 'component_indices' in h5_group:
            obj.component_indices = tuple(loads_tagged(h5_group['component_indices'][()]))
        return obj

    def __repr__(self) -> str:
        msg = 'ForceResults\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    location={self.location!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg
