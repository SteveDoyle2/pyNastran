from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.op2.tools.results.vector_results import DispForceVectorResults

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.cards.coordinate_systems import Coord
    from pyNastran.op2.result_objects.table_object import (
        RealTableArray, ComplexTableArray)


class DisplacementResults(DispForceVectorResults):
    """Pure OP2 displacement/eigenvector result (no GUI sidebar/legend/colormap bloat)."""
    def __init__(self,
                 subcase_id: int,
                 node_id: np.ndarray,
                 xyz: np.ndarray,
                 dxyz: RealTableArray | ComplexTableArray | Any,
                 t123_offset: int=0,
                 dim_max: float=1.0,
                 linked_scale_factor: Optional[bool]=None,
                 uname: str='DisplacementResults',
                 coords: Optional[dict[int, Coord]]=None):
        methods_txyz_rxyz = ['Tx', 'Ty', 'Tz', 'Rx', 'Ry', 'Rz']
        DispForceVectorResults.__init__(
            self,
            subcase_id,
            node_id,
            dxyz,
            t123_offset,
            methods_txyz_rxyz,
            dim_max=dim_max,
            linked_scale_factor=linked_scale_factor,
            uname=uname,
            coords=coords)

        case_node_ids = dxyz.node_gridtype[:, 0]
        assert case_node_ids.max() > 0, case_node_ids
        assert len(case_node_ids) > 0, case_node_ids

        self.common_nodes = np.intersect1d(node_id, case_node_ids)
        self.inode_common = np.searchsorted(node_id, self.common_nodes)
        self.inode_result = np.searchsorted(case_node_ids, self.common_nodes)
        if len(self.inode_result) == 0:
            raise RuntimeError(f'No common nodes\ncase_node_ids={case_node_ids}; node_id={node_id}')

        self.is_dense = (len(node_id) == len(case_node_ids))
        self.xyz = xyz
        assert len(self.xyz.shape) == 2, self.xyz.shape
        assert isinstance(t123_offset, int), t123_offset
        self.location = 'node'

    @classmethod
    def add_from_displacements(cls, displacements: dict,
                               subcase_id: int, node_id, xyz):
        case = displacements[subcase_id]
        out = cls(subcase_id, node_id, xyz, dxyz=case, t123_offset=0)
        out.inode_result = np.searchsorted(case.node_gridtype[:, 0], node_id)
        return out

    def set_translations(self, translations, value_str: str='Magnitude'):
        """Selects translation components (e.g. [0, 1, 2]) and 'Magnitude' or 'Value'."""
        self.component_indices = tuple(translations)
        assert len(translations) <= 3, translations
        min_max_method = value_str.title()
        min_max_methods = ['Magnitude', 'Value']
        assert min_max_method in min_max_methods, min_max_methods
        self.min_max_method = min_max_method

    def _calculate_scale(self, itime: int, res_name: str) -> float:
        if self.linked_scale_factor:
            ntimes = self.case.data.shape[0]
            abs_maximax = max(
                float(np.nanmax(np.abs(self._get_fringe_data_sparse(it, res_name))))
                for it in range(ntimes)
            )
        else:
            fringe_data = self._get_fringe_data_sparse(itime, res_name)
            abs_maximax = float(np.nanmax(np.abs(fringe_data)))
        if abs_maximax > 0.0:
            return self.dim_max / abs_maximax * 0.10
        return 1.0

    def get_force_vector_result(self, itime: int, res_name: str,
                                ) -> tuple[np.ndarray, np.ndarray]:
        dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
        assert dxyz.ndim == 2, dxyz
        return self.xyz, dxyz

    def get_vector_result(self, itime: int, res_name: str,
                          scale: Optional[float]=None,
                          return_dense: bool=True) -> tuple[np.ndarray, np.ndarray]:
        """returns dense deflected coordinates"""
        if scale is None:
            scale = self.get_scale(itime, res_name)
        if self.is_real:
            dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
            assert dxyz.ndim == 2, dxyz
            return self.xyz, self.xyz + scale * dxyz
        phase = self.get_phase(itime, res_name)
        return self.get_vector_result_by_scale_phase(itime, res_name, scale, phase)

    def get_vector_result_by_scale_phase(self, itime: int, res_name: str,
                                         scale: float,
                                         phase: float=0.) -> tuple[np.ndarray, np.ndarray]:
        """Gets the real/complex deflection result."""
        assert self.dim == 3, self.dim
        assert len(self.xyz.shape) == 2, self.xyz.shape
        assert isinstance(itime, int), (itime, phase)
        assert isinstance(phase, float), (itime, phase)
        dxyz = self._get_complex_displacements_by_phase(itime, res_name, phase)
        deflected_xyz = self.xyz + scale * dxyz
        assert len(deflected_xyz.shape) == 2, deflected_xyz.shape
        return self.xyz, deflected_xyz

    def _get_complex_displacements_by_phase(self, itime: int, res_name: str,
                                            phase: float=0.) -> np.ndarray:
        """e^(i*theta) = cos(theta) + 1j*sin(theta)"""
        dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
        assert dxyz.ndim == 2, dxyz
        theta = np.radians(phase)
        if self.is_real:
            return dxyz * np.cos(theta)
        return dxyz.real * np.cos(theta) + dxyz.imag * np.sin(theta)

    def write_h5(self, h5_group) -> None:
        """Writes this DisplacementResults to an HDF5 group."""
        from pyNastran.op2.tools.results.result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['t123_offset'] = int(self.t123_offset)
        h5_group.attrs['dim_max'] = float(self.dim_max)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.create_dataset('component_indices', data=dumps_tagged(tuple(self.component_indices)))
        write_op2_case_h5(h5_group.create_group('case'), self.case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'DisplacementResults':
        """Loads a DisplacementResults from an HDF5 group written by ``write_h5``."""
        from pyNastran.op2.tools.results.result_h5 import (
            attr_str, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        case = load_op2_case_h5(h5_group['case'])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            node_id=ctx['node_id'],
            xyz=ctx['xyz'],
            dxyz=case,
            t123_offset=int(h5_group.attrs['t123_offset']),
            dim_max=float(h5_group.attrs['dim_max']) if 'dim_max' in h5_group.attrs else 1.0,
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

    def __repr__(self) -> str:
        msg = 'DisplacementResults\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    location={self.location!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg
