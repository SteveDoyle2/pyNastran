from __future__ import annotations
from abc import abstractmethod
from collections import defaultdict
from typing import DefaultDict, Optional, Any

import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.femutils.utils import hypot_norm
from pyNastran.op2.result_objects.table_object import (
    RealTableArray, ComplexTableArray)
from pyNastran.op2.tools.result_transforms import (
    GLOBAL, transform_name_to_cid, get_coord_axes,
    transform_vectors_to_coord, transform_vectors_to_basic)
from pyNastran.op2.tools.results.result_common import ResultCommon, is_blank, is_value


col_axis = 1
IDX_REAL = (0, 1, 2)
IDX_IMAG = (3, 4, 5)
COMPLEX_DEFAULT_INDICES = tuple(list(IDX_REAL) + list(IDX_IMAG))


class Case:
    def __init__(self, data: np.ndarray):
        self.data = data


class VectorResultsCommon(ResultCommon):
    """Pure OP2 result base class (data, min/max caching, scales, phases; no GUI methods)."""
    def __init__(self,
                 subcase_id: int,
                 case,
                 linked_scale_factor: Optional[bool]=None,
                 uname: str='VectorResults2'):
        ResultCommon.__init__(self)
        self.is_dense = False
        self.subcase_id = subcase_id

        # local case object
        if isinstance(case, list):
            self.cases = case
            case = case[0]
        else:
            self.case = case

        if linked_scale_factor is None:
            analysis_code = getattr(case, 'analysis_code', None)
            # 5=frequency, 6=transient, 10=nonlinear statics -> linked across steps;
            # 2=real modes, 9=complex modes, 7/8=buckling, 1=statics -> independent
            linked_scale_factor = analysis_code in {5, 6, 10}
        self.linked_scale_factor = bool(linked_scale_factor)
        ntimes = case.data.shape[0]
        nscale = 1 if self.linked_scale_factor else ntimes

        def fscales() -> list[float]:
            return [np.nan] * nscale
        def ftimes() -> list[float]:
            return [np.nan] * ntimes
        def fphases() -> np.ndarray:
            return np.zeros(ntimes, dtype='float64')
        def findex() -> np.ndarray:
            # -1 -> nan
            # -2 -> default
            return np.ones(ntimes, dtype='int32') * -2

        # floats
        self.default_arrow_scales: DefaultDict[Any, list[float]] = defaultdict(fscales)
        self.arrow_scales:         DefaultDict[Any, list[float]] = defaultdict(fscales)

        self.default_scales: DefaultDict[Any, list[float]] = defaultdict(fscales)
        self.scales:         DefaultDict[Any, list[float]] = defaultdict(fscales)

        self.default_mins: DefaultDict[Any, list[float]] = defaultdict(ftimes)
        self.default_maxs: DefaultDict[Any, list[float]] = defaultdict(ftimes)
        self.mins:         DefaultDict[Any, list[float]] = defaultdict(ftimes)
        self.maxs:         DefaultDict[Any, list[float]] = defaultdict(ftimes)
        self.phases: DefaultDict[Any, np.ndarray] = defaultdict(fphases)

        # ints
        self.imins: DefaultDict[Any, np.ndarray] = defaultdict(findex)
        self.imaxs: DefaultDict[Any, np.ndarray] = defaultdict(findex)

        self.uname = uname
        self.location = ''
        self.min_max_method = ''
        self.nodal_combine = ''
        self.is_method_array = True

    # --------------------------------------------------------------------------
    # abstractmethods - results access
    @abstractmethod
    def _get_fringe_data_sparse(self, itime: int, res_name) -> np.ndarray:
        raise NotImplementedError(f'{self.class_name}._get_fringe_data_sparse')

    @abstractmethod
    def get_case_flag(self, itime: int, res_name):
        raise NotImplementedError(f'{self.class_name}.get_case_flag')

    # --------------------------------------------------------------------------
    # min/max caching
    def set_min_max(self, itime: int, res_name,
                    min_value: float, max_value: float) -> None:
        itime, case_flag = self.get_case_flag(itime, res_name)
        mins = self.mins[case_flag]
        maxs = self.maxs[case_flag]
        mins[itime] = min_value
        maxs[itime] = max_value

    def get_default_min_max(self, itime: int,
                            res_name) -> tuple[float, float]:
        """Calculates the default min/max dynamically"""
        itime, case_flag = self.get_case_flag(itime, res_name)
        mins = self.default_mins[case_flag]
        maxs = self.default_maxs[case_flag]
        if is_value(mins[itime]) and is_value(maxs[itime]):
            return mins[itime], maxs[itime]

        fringe_result = self._get_fringe_data_sparse(itime, res_name)
        mini, maxi = self._set_default_from_fringe(
            itime, case_flag, fringe_result, is_sparse=True)
        return mini, maxi

    def get_imin_imax(self, itime: int, res_name) -> tuple[int, int]:
        itime, case_flag = self.get_case_flag(itime, res_name)
        imins = self.imins[case_flag]
        imaxs = self.imaxs[case_flag]
        imin = imins[itime]
        imax = imaxs[itime]
        if imin == -2:
            self.get_default_min_max(itime, res_name)
        assert imins[itime] != -2, imins
        assert isinstance(imin, integer_types), imin
        assert isinstance(imax, integer_types), imax
        return imins[itime], imaxs[itime]

    def get_min_max(self, itime: int, res_name) -> tuple[float, float]:
        itime, case_flag = self.get_case_flag(itime, res_name)
        mins = self.mins[case_flag]
        maxs = self.maxs[case_flag]
        if is_value(mins[itime]) and is_value(maxs[itime]):
            return mins[itime], maxs[itime]

        mini2, maxi2 = self.get_default_min_max(itime, res_name)
        if is_blank(mins[itime]):
            mins[itime] = mini2
        if is_blank(maxs[itime]):
            maxs[itime] = maxi2
        return mins[itime], maxs[itime]

    def get_location_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        """used for _set_default_from_fringe"""
        raise NotImplementedError(f'{self.class_name}.get_location_arrays')

    def _set_default_from_fringe(self, itime: int, case_flag,
                                 fringe_result: np.ndarray,
                                 is_sparse: bool) -> tuple[float, float]:
        """
        set the min/max if they're not set
        also sets node_id imin/imax flags
        """
        default_mins = self.default_mins[case_flag]
        default_maxs = self.default_maxs[case_flag]

        if is_blank(default_mins[itime]) and is_blank(default_maxs[itime]):
            imins = self.imins[case_flag]
            imaxs = self.imaxs[case_flag]
            mins = self.mins[case_flag]
            maxs = self.maxs[case_flag]
            try:
                imin = np.nanargmin(fringe_result)
                imax = np.nanargmax(fringe_result)
                assert isinstance(imin, integer_types), imin
                assert isinstance(imax, integer_types), imax

                mini1 = np.nanmin(fringe_result)
                maxi1 = np.nanmax(fringe_result)

                mini2 = fringe_result[imin]
                maxi2 = fringe_result[imax]
                try:
                    assert np.allclose(mini1, mini2)
                    assert np.allclose(maxi1, maxi2)
                except FloatingPointError:  # pragma: no cover
                    pass

                default_mins[itime] = mini2
                default_maxs[itime] = maxi2
                mins[itime] = mini2
                maxs[itime] = maxi2

                if is_sparse:
                    node_id, nids = self.get_location_arrays()
                    iimin, iimax = np.searchsorted(node_id, nids[[imin, imax]])
                    imins[itime] = iimin
                    imaxs[itime] = iimax
                else:
                    imins[itime] = imin
                    imaxs[itime] = imax
            except ValueError:
                # All NaN
                default_mins[itime] = np.nan
                default_maxs[itime] = np.nan
                mins[itime] = np.nan
                maxs[itime] = np.nan
                imins[itime] = 0
                imaxs[itime] = 0
        return default_mins[itime], default_maxs[itime]

    # --------------------------------------------------------------------------
    # scales and phases
    def get_default_arrow_scale(self, itime: int, res_name: str) -> float:
        if not hasattr(self, 'dim_max'):
            return 0.
        if self.linked_scale_factor:
            itime = 0
        itime, case_flag = self.get_case_flag(itime, res_name)
        scales = self.default_arrow_scales[case_flag]
        if is_value(scales[itime]):
            return scales[itime]

        fringe_data = self._get_fringe_data_sparse(itime, res_name)
        abs_maximax = np.abs(fringe_data).max()
        if abs_maximax > 0.0:
            scale = self.dim_max / abs_maximax * 0.10
        else:
            scale = 1.0
        scales[itime] = scale
        return scale

    def get_default_scale(self, itime: int, res_name: str) -> float:
        if not hasattr(self, 'dim_max'):
            return 0.
        if self.linked_scale_factor:
            itime = 0
        itime, case_flag = self.get_case_flag(itime, res_name)
        scales = self.default_scales[case_flag]
        if is_value(scales[itime]):
            return scales[itime]

        scale = self._calculate_scale(itime, res_name)
        scales[itime] = scale
        return scale

    def _calculate_scale(self, i: int, resname: str) -> float:
        raise NotImplementedError(self.class_name)

    def get_scale(self, itime: int, res_name: str) -> float:
        if not hasattr(self, 'dim_max'):
            return 0.
        itime, case_flag = self.get_case_flag(itime, res_name)
        if self.linked_scale_factor:
            itime = 0
        scales = self.scales[case_flag]
        scale = scales[itime]
        if is_blank(scale):
            scale = self.get_default_scale(itime, res_name)
            scales[itime] = scale
        return scale

    def get_arrow_scale(self, itime: int, res_name: str) -> float:
        if not hasattr(self, 'dim_max'):
            return 0.
        itime, case_flag = self.get_case_flag(itime, res_name)
        if self.linked_scale_factor:
            itime = 0
        scales = self.arrow_scales[case_flag]
        scale = scales[itime]
        if is_blank(scale):
            scale = self.get_default_arrow_scale(itime, res_name)
            scales[itime] = scale
        return scale

    def set_scale(self, itime: int, res_name: str, scale: float) -> None:
        if not hasattr(self, 'dim_max'):
            return
        itime, case_flag = self.get_case_flag(itime, res_name)
        if self.linked_scale_factor:
            itime = 0
        scales = self.scales[case_flag]
        scales[itime] = scale

    def set_arrow_scale(self, itime: int, res_name: str, scale: float) -> None:
        if not hasattr(self, 'dim_max'):
            return
        itime, case_flag = self.get_case_flag(itime, res_name)
        if self.linked_scale_factor:
            itime = 0
        scales = self.arrow_scales[case_flag]
        scales[itime] = scale

    def get_default_phase(self, itime: int, res_name: str) -> float:
        return 0.0

    def get_phase(self, itime: int, res_name: str) -> float:
        if self.is_real:
            return 0.0
        itime, case_flag = self.get_case_flag(itime, res_name)
        phases = self.phases[case_flag]
        return phases[itime]

    def set_phase(self, itime: int, res_name: str, phase: float) -> None:
        if self.is_real:
            return
        itime, case_flag = self.get_case_flag(itime, res_name)
        phases = self.phases[case_flag]
        phases[itime] = phase


class DispForceVectorResults(VectorResultsCommon):
    """Pure OP2 nodal vector result (displacement / force / load; no GUI methods)."""
    def __init__(self,
                 subcase_id: int,
                 node_id: np.ndarray,
                 case: RealTableArray | ComplexTableArray,
                 t123_offset: int,
                 methods_txyz_rxyz: list[str],
                 dim_max: float=1.0,
                 linked_scale_factor: Optional[bool]=None,
                 uname: str='VectorResults2',
                 coords: Optional[dict[int, Any]]=None):
        self.coords = {} if coords is None else coords
        self.transform = GLOBAL
        # cid -> (nnode_common, 3, 3) local axes at the common nodes
        self._coord_axes: dict[int, np.ndarray] = {}
        VectorResultsCommon.__init__(
            self, subcase_id, case,
            linked_scale_factor=linked_scale_factor,
            uname=uname)
        self.component_indices: tuple[int, ...] = (0, )
        self.dim = case.data.ndim
        assert self.dim == 3, case.data.shape
        assert case.data.shape[2] in {3, 6}, case.data.shape

        self.t123_offset = t123_offset
        self.methods_txyz_rxyz = methods_txyz_rxyz

        if dim_max == 0.0:
            dim_max = 1.0
        self.dim_max = dim_max

        # global node ids
        self.node_id = node_id

        self.data_type = self.case.data.dtype.str  # '<c8', '<f4'
        self.is_real = True if self.data_type in ['<f4', '<f8'] else False
        self.is_complex = not self.is_real

        if self.is_real:
            self.component_indices = (0, 1, 2)
            self.index_map = {0: 'X', 1: 'Y', 2: 'Z'}
        else:
            self.component_indices = COMPLEX_DEFAULT_INDICES
            self.index_map = {
                0: 'X Real', 1: 'Y Real', 2: 'Z Real',
                3: 'X Imaginary', 4: 'Y Imaginary', 5: 'Z Imaginary',
            }
        self.min_max_method = 'Magnitude'
        self.inode_common = np.array([], dtype='int32')
        self.inode_result = np.array([], dtype='int32')

    def get_location(self, unused_i: int, unused_res_name: str) -> str:
        """the result location (node/centroid)"""
        assert self.location, self.location
        return self.location

    def get_case_flag(self, itime: int, res_name) -> tuple[int, Any]:
        case_flag = (self.component_indices, self.min_max_method, self.transform)
        return itime, case_flag

    def get_vector_size(self, itime: int, res_name: str) -> int:
        """vector_size=1 is the default and displacement has 3 components"""
        return 3

    def _get_component_names(self) -> list[str]:
        if self.is_real:
            i0 = self.t123_offset
            return ['Magnitude'] + self.methods_txyz_rxyz[i0:i0+3]
        return [
            'Magnitude',
            'X Real', 'Y Real', 'Z Real',
            'X Imaginary', 'Y Imaginary', 'Z Imaginary',
        ]

    def _get_data(self, itime: int) -> tuple[np.ndarray, list[int]]:
        """Gets the real/complex sparse vector data in the active transform frame."""
        datai = self.case.data
        i0 = self.t123_offset
        if i0 == 1:
            assert datai.shape[2] == 6, datai.shape
        else:
            assert datai.shape[2] in {3, 6}, datai.shape

        assert len(self.inode_result) > 0, self.inode_result
        data = datai[itime, self.inode_result, i0:i0+3].copy()
        assert data.shape[1] == 3, data.shape
        axes = self._get_coord_axes()
        if axes is not None:
            data = transform_vectors_to_coord(data, axes)
        assert len(self.component_indices) > 0, self.component_indices

        idxs = []
        if self.is_real:
            for idx in [0, 1, 2]:
                if idx not in self.component_indices:
                    data[:, idx] = 0.0
                    idxs.append(idx)
        else:
            real = data.real
            imag = data.imag
            for idx in IDX_REAL:
                if idx not in self.component_indices:
                    idxi = idx - IDX_REAL[0]
                    real[:, idxi] = 0.0
                    idxs.append(idx)
            for idx in IDX_IMAG:
                if idx not in self.component_indices:
                    idxi = idx - IDX_IMAG[0]
                    imag[:, idxi] = 0.0
                    idxs.append(idx)
        return data, idxs

    def _get_coord_axes(self) -> Optional[np.ndarray]:
        """gets the local axes at the common nodes; None for the basic frame"""
        cid = transform_name_to_cid(self.transform)
        if cid in {None, 0}:
            return None
        if cid not in self._coord_axes:
            xyz = self.xyz[self.inode_common, :]
            self._coord_axes[cid] = get_coord_axes(self.coords[cid], xyz)
        return self._coord_axes[cid]

    def _get_vector_data_sparse(self, itime: int,
                                res_name: str) -> tuple[np.ndarray, list[int]]:
        if self.min_max_method == 'Value':
            assert len(self.component_indices) == 1, self.component_indices
        dxyz, idxs = self._get_data(itime)
        assert len(dxyz.shape) == 2, dxyz.shape
        assert len(dxyz) > 0, dxyz
        return dxyz, idxs

    def get_vector_data_dense(self, itime: int,
                              res_name: str) -> tuple[np.ndarray, int, Any]:
        """
        calculates a dense vector in the basic frame (for deflections/arrows)
        """
        dxyz_local, itime, case_flag = self._get_vector_data_dense_local(itime, res_name)
        axes = self._get_coord_axes()
        if axes is None:
            return dxyz_local, itime, case_flag
        dxyz = np.full(dxyz_local.shape, np.nan, dtype=dxyz_local.dtype)
        dxyz[self.inode_common, :] = transform_vectors_to_basic(
            dxyz_local[self.inode_common, :], axes)
        return dxyz, itime, case_flag

    def _get_vector_data_dense_local(self, itime: int,
                                     res_name: str) -> tuple[np.ndarray, int, Any]:
        """calculates a dense vector in the transform frame"""
        itime, case_flag = self.get_case_flag(itime, res_name)
        dxyz_sparse, unused_idx = self._get_vector_data_sparse(itime, res_name)
        if self.is_dense:
            return dxyz_sparse, itime, case_flag
        nnodes = len(self.node_id)
        dxyz = np.full((nnodes, 3), np.nan, dtype=dxyz_sparse.dtype)
        dxyz[self.inode_common, :] = dxyz_sparse
        return dxyz, itime, case_flag

    def _get_fringe_data_sparse(self, itime: int, res_name: str) -> np.ndarray:
        vector_result_sparse, *unused_junk = self._get_vector_data_sparse(itime, res_name)
        if self.min_max_method == 'Value':
            fringe_result_sparse = get_fringe_value_array(
                self.component_indices, vector_result_sparse,
                self.is_real, self.is_complex)
        else:
            fringe_result_sparse = hypot_norm(vector_result_sparse, axis=1)
        assert len(fringe_result_sparse), fringe_result_sparse
        return fringe_result_sparse

    def get_fringe_result_dense(self, itime: int, res_name: str) -> np.ndarray:
        """get_fringe_value"""
        fringe_result_sparse = self._get_fringe_data_sparse(itime, res_name)
        if self.is_dense:
            return fringe_result_sparse
        fringe_result_dense = np.full(len(self.node_id), np.nan, dtype=fringe_result_sparse.dtype)
        fringe_result_dense[self.inode_common] = fringe_result_sparse
        return fringe_result_dense

    def get_location_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        return self.node_id, self.case.node_gridtype[:, 0]

    def get_component_result_dense(self, itime: int,
                                   res_name: str) -> tuple[list[str], np.ndarray]:
        """Gets the selected components in the transform frame."""
        vector, *unused_junk = self._get_vector_data_dense_local(itime, res_name)
        methods = self._get_component_names()
        names = []
        components = np.full((vector.shape[0], len(self.component_indices)), np.nan)
        for jcol, idx in enumerate(self.component_indices):
            names.append(str(methods[idx + 1]))
            if self.is_real or idx in IDX_REAL:
                components[:, jcol] = vector[:, idx].real
            else:
                components[:, jcol] = vector[:, idx - IDX_IMAG[0]].imag
        return names, components

    def get_fringe_result(self, itime: int, res_name: str) -> np.ndarray:
        fringe, unused_vector = self.get_fringe_vector_result(itime, res_name)
        return fringe

    def get_fringe_vector_result(self, itime: int,
                                 res_name: str) -> tuple[np.ndarray, np.ndarray]:
        vector_result, itime, case_flag = self._get_vector_data_dense_local(itime, res_name)
        if self.min_max_method == 'Value':
            fringe_result = get_fringe_value_array(
                self.component_indices, vector_result,
                self.is_real, self.is_complex)
        else:
            fringe_result = hypot_norm(vector_result, axis=1)

        self._set_default_from_fringe(itime, case_flag, fringe_result,
                                      is_sparse=False)

        if self._get_coord_axes() is not None:
            vector_result, *unused_junk = self.get_vector_data_dense(itime, res_name)
        inan = np.isnan(fringe_result)
        if len(inan):
            vector_result[inan, :] = 0.
        return fringe_result, vector_result


def get_component_indices(methods_keys: list[int],
                          is_real: bool) -> tuple[int, ...]:
    if is_real:
        return _get_real_component_indices(methods_keys)
    return _get_complex_component_indices(methods_keys)


def get_fringe_value_array(component_indices: tuple[int, ...],
                           vector_result: np.ndarray,
                           is_real: bool, is_complex: bool) -> np.ndarray:
    """doesn't support magnitude/phase"""
    assert len(component_indices) == 1, component_indices
    component = component_indices[0]
    if is_real or is_complex and component <= 2:
        return vector_result[:, component].real
    return vector_result[:, component - 3].imag


def _get_real_component_indices(methods_keys: Optional[list[int]]) -> tuple[int, ...]:
    default_indices = [1, 2, 3]
    if methods_keys is None or len(methods_keys) == 0:
        indices = default_indices
    elif 0 in methods_keys:
        indices = default_indices
    else:
        indices = methods_keys
    return tuple(np.array(indices, dtype='int32') - 1)


def _get_complex_component_indices(methods_keys: list[int]) -> tuple[int, ...]:
    default_indices = COMPLEX_DEFAULT_INDICES
    if methods_keys is None or len(methods_keys) == 0:
        return default_indices
    elif 0 in methods_keys:
        return default_indices
    else:
        for key in methods_keys:
            assert isinstance(key, int), key
        indices = methods_keys
    return tuple(np.array(indices, dtype='int32') - 1)


def _to_dense_vector(dxyz: np.ndarray,
                     inode: np.ndarray,
                     nnodes: int,
                     return_dense: bool,
                     is_dense: bool) -> np.ndarray:
    """map vectored data to dense"""
    if (not return_dense) or is_dense:
        return dxyz
    dxyz2 = np.full((nnodes, 3), np.nan, dtype=dxyz.dtype)
    dxyz2[inode, :] = dxyz
    return dxyz2
