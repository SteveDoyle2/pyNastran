from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np

from pyNastran.gui.gui_objects.vector_results import (
    DispForceVectorResults)  # get_component_indices

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.cards.coordinate_systems import Coord
    from pyNastran.op2.result_objects.table_object import (
        RealTableArray, ComplexTableArray)
    from pyNastran.converters.nastran.gui.nastran_io import DisplacementReduced


## default legend button (on Legend menu) should go back to OG legend
class DisplacementResults2(DispForceVectorResults):
    def __init__(self,
                 subcase_id: int,
                 node_id: np.ndarray,
                 xyz: np.ndarray,
                 dxyz: RealTableArray | ComplexTableArray | DisplacementReduced,
                 title: str,
                 t123_offset: int,
                 dim_max: float=1.0,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 set_max_min: bool=False,
                 linked_scale_factor: Optional[bool]=None,
                 uname: str='DisplacementResults2',
                 coords: Optional[dict[int, Coord]]=None):
        """
        Defines a Displacement/Eigenvector result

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
        case : RealTableArray, ComplexTableArray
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
        methods_txyz_rxyz = ['Tx', 'Ty', 'Tz', 'Rx', 'Ry', 'Rz']
        index_to_base_title_annotation = {
            0: {'title': 'T_', 'corner': 'T_'},
            3: {'title': 'R_', 'corner': 'R_'},
        }
        DispForceVectorResults.__init__(
            self,
            subcase_id,
            title,
            node_id,
            dxyz,
            t123_offset,
            methods_txyz_rxyz,
            index_to_base_title_annotation,
            dim_max,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap,
            set_max_min=set_max_min,
            linked_scale_factor=linked_scale_factor,
            uname=uname,
            coords=coords)

        # setup the node mapping
        #node_id # the nodes in the bdf
        case_node_ids = dxyz.node_gridtype[:, 0]  # local node id
        assert case_node_ids.max() > 0, case_node_ids
        assert len(case_node_ids) > 0, case_node_ids

        self.common_nodes = np.intersect1d(node_id, case_node_ids)
        self.inode_common = np.searchsorted(node_id, self.common_nodes)
        self.inode_result = np.searchsorted(case_node_ids, self.common_nodes)
        assert case_node_ids.max() > 0, case_node_ids
        try:
            assert len(self.inode_result) > 0, self.inode_result
        except:
            raise RuntimeError(f'No common nodes\ncase_node_ids={case_node_ids}; node_id={node_id}')


        # dense -> no missing nodes in the results set
        self.is_dense = (len(node_id) == len(case_node_ids))

        self.xyz = xyz
        assert len(self.xyz.shape) == 2, self.xyz.shape
        assert isinstance(t123_offset, int), t123_offset
        self.location = 'node'
        str(self)

    @classmethod
    def add_from_displacements(cls, displacements: dict,
                               subcase_id: int, node_id, xyz):
        case = displacements[subcase_id]
        t123_offset = 0
        out = DisplacementResults2(
            subcase_id, node_id, xyz, dxyz=case,
            title='title', t123_offset=t123_offset)
        out.inode_result = np.searchsorted(
            case.node_gridtype[:, 0], node_id)
        assert len(out.inode_result) == 72, out.inode_result
        return out

    def set_translations(self, translations, value_str: str='Magnitude'):
        """
        translations:
        [0, 1, 2]
        """
        self.component_indices = tuple(translations)
        assert len(translations) <= 3, translations
        #self.component_indices = np.array(translations, dtype='int32')
        min_max_method = value_str.title()
        #method_keys = []
        # is_real = self.is_real
        # self.component_indices = get_component_indices(method_keys, is_real)

        min_max_methods = ['Magnitude', 'Value']
        assert min_max_method in min_max_methods, (min_max_methods, min_max_methods)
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
            # Fringe is typically a 'Magnitude' and therefore positive.
            # if 'Value' is used, it can be negative.
            abs_maximax = float(np.nanmax(np.abs(fringe_data)))
        if abs_maximax > 0.0:
            scale = self.dim_max / abs_maximax * 0.10
        else:
            scale = 1.0
        return scale

    #-------------------------------------
    # unmodifyable getters

    def deflects(self, unused_i: int, unused_res_name: str) -> bool:
        """deflection is opt-in"""
        return True

    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        is_enabled_fringe = True
        is_checked_fringe = True
        is_enabled_disp = True
        is_checked_disp = True
        is_enabled_vector = False
        is_checked_vector = False
        out = (
            is_enabled_fringe, is_checked_fringe,
            is_enabled_disp, is_checked_disp,
            is_enabled_vector, is_checked_vector)
        return out

    def get_force_vector_result(self, itime: int, res_name: str,
                                ) -> tuple[np.ndarray, np.ndarray]:
        dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
        assert dxyz.ndim == 2, dxyz
        scale = 1.
        return self.xyz, dxyz * scale

    def get_vector_result(self, itime: int, res_name: str,
                          scale: Optional[float]=None,
                          return_dense: bool=True) -> tuple[np.ndarray, np.ndarray]:
        """returns dense data"""
        if scale is None:
            scale = self.get_scale(itime, res_name)

        if self.is_real:
            dxyz, *unused_junk = self.get_vector_data_dense(itime, res_name)
            assert dxyz.ndim == 2, dxyz
            xyz = self.xyz
            deflected_xyz = self.xyz + scale * dxyz
        else:
            phase = self.get_phase(itime, res_name)
            xyz, deflected_xyz = self.get_vector_result_by_scale_phase(
                itime, res_name, scale, phase)
        return xyz, deflected_xyz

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
        """
        Get displacements for a complex eigenvector result.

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

    def write_h5(self, h5_group) -> None:
        """Writes this DisplacementResults2 to an HDF5 group."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['t123_offset'] = int(self.t123_offset)
        h5_group.attrs['dim_max'] = float(self.dim_max)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.create_dataset('component_indices', data=dumps_tagged(tuple(self.component_indices)))
        write_op2_case_h5(h5_group.create_group('case'), self.case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'DisplacementResults2':
        """Loads a DisplacementResults2 from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            attr_str, attr_opt_int, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        node_id = ctx['node_id']
        xyz = ctx['xyz']
        coords = ctx.get('coords', None)
        case = load_op2_case_h5(h5_group['case'])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            node_id=node_id,
            xyz=xyz,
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
            uname=attr_str(h5_group, 'uname', 'DisplacementResults2'),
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
        msg = 'DisplacementResults2\n'
        #msg += f'    titles={self.titles!r}\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    location={self.location!r}\n'
        msg += f'    header={self.headers!r}\n'
        msg += f'    data_format={self.data_formats!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg
