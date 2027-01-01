"""
GUI-independent stress/strain derivation and nodal averaging.

The Nastran GUI lets you reduce plate (top/bottom) and solid (corner)
stress/strain results to a single fringe value.  This module exposes the
same machinery for scripts::

    from pyNastran.op2.tools.results.nodal_averaging import PlateStressStrainData

    plates = PlateStressStrainData.from_op2(op2_model, subcase_id=1,
                                            is_stress=True, bdf_model=bdf_model)
    # raw top/bottom values at the centroid; shape=(nelement, 2)
    eids, top_bottom = plates.get_result('von_mises', derivation=None)

    # max top/bottom von Mises, nodally averaged
    nids, ovm = plates.get_result('von_mises', location='node',
                                  derivation='Max', nodal_combine='Mean')

STRAIN(STRCUR) output (membrane strain + curvature) can be converted to
bottom/top fiber strains (validated against NX 2412)::

    plates = PlateStressStrainData.from_op2(op2_model, 1, is_stress=False, bdf_model=bdf_model)
    fiber = plates.curvature_to_fiber(bdf_model)   # strain(z) = membrane - z * curvature
    nids, evm = fiber.get_result('von_mises', location='node', derivation='Max')

Composites (PCOMP/PCOMPG) are per ply at the centroid, so they only have
the derivation step; plies are selected by ply id::

    comp = CompositeStressStrainData.from_op2(op2_model, subcase_id=1)
    eids, table = comp.get_result('o11', derivation=None)   # (nelement, nply)
    eids, o11 = comp.get_result('o11', ply=(1, 3), derivation='Absolute Max')

There are two independent reduction steps:

 - derivation : reduce multiple layers (plate bottom/top) to one value
   ('Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.')
 - nodal_combine : reduce the values of all elements touching a node to one
   value (same methods); only used for location='node'

Derived quantities (e.g., von Mises, Abs Principal) are calculated per
layer/corner first, and are then derived/combined ("derive, then average").
"""
from __future__ import annotations
import copy
import warnings
from typing import Any, Callable, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.utils.mathematics import get_abs_max
from pyNastran.femutils.utils import abs_nan_min_max, hypot_nanstd
from pyNastran.op2.stress_reduction import (
    von_mises_2d, von_mises_3d, max_shear, principal_2d,
    octahedral_shear_3d, principal_components_3d)
from pyNastran.op2.tools.result_transforms import (
    PLY, MATERIAL, ELEMENT,
    AVERAGING_DOMAIN_ALL, AVERAGING_DOMAIN_NONE, AVERAGING_DOMAINS,
    normalize_averaging_domain,
    AVERAGING_METHOD_DERIVE_AVERAGE, AVERAGING_METHOD_AVERAGE_DERIVE,
    AVERAGING_METHODS, normalize_averaging_method,
    PLATE_NCORNER_BY_ELEMENT_TYPE, COMPOSITE_NCORNER_BY_ELEMENT_TYPE,
    ResultGeometry, get_coord_axes, normalize_transform_target,
    get_plate_element_axes_from_geometry, get_plate_material_axes,
    get_plate_axes_rotation, get_plate_transform,
    transform_composite_data,
    transform_plate_stress_data,
    get_solid_element_axes, get_solid_material_axes, transform_solid_stress_data)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateArray
    from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import RealSolidArray
    from pyNastran.op2.tables.oes_stressStrain.real.oes_composite_plates import RealCompositePlateArray


def nan_difference(x: np.ndarray, axis: int) -> np.ndarray:
    """max - min, ignoring nan"""
    return np.nanmax(x, axis=axis) - np.nanmin(x, axis=axis)


# reduce an array along an axis; used to reduce layers
DERIVATION_MAP: dict[str, Callable[[np.ndarray, int], np.ndarray]] = {
    'Absolute Max': abs_nan_min_max,
    'Mean': np.nanmean,
    'Max': np.nanmax,
    'Min': np.nanmin,
    'Difference': nan_difference,
    'Std. Dev.': hypot_nanstd,
}
DERIVATION_METHODS = tuple(DERIVATION_MAP)
NODAL_COMBINE_METHODS = DERIVATION_METHODS

# canonical result name -> column in the OP2 plate data
#   [fiber_distance/fiber_curvature, oxx, oyy, txy, angle, omax, omin, ovm/max_shear]
# column 0 is 'fiber_distance' (STRESS/STRAIN(FIBER)) or 'fiber_curvature'
# (STRAIN(STRCUR)); see PlateStressStrainData
PLATE_RESULTS = {
    'xx': 1, 'yy': 2, 'xy': 3, 'theta': 4,
    'max_principal': 5, 'min_principal': 6,
}
# canonical result name -> column in the OP2 solid data
#   [oxx, oyy, ozz, txy, tyz, txz, omax, omid, omin, ovm/max_shear]
SOLID_RESULTS = {
    'xx': 0, 'yy': 1, 'zz': 2, 'xy': 3, 'yz': 4, 'xz': 5,
    'max_principal': 6, 'mid_principal': 7, 'min_principal': 8,
}
# canonical result name -> column in the OP2 composite plate data (material axes)
#   [o11, o22, t12, t1z, t2z, angle, major, minor, ovm/max_shear]
COMPOSITE_RESULTS = {
    '11': 0, '22': 1, '12': 2, '1z': 3, '2z': 4, 'theta': 5,
    'max_principal': 6, 'min_principal': 7,
}
# derived result columns/names that support Average/Derive vs Derive/Average
PLATE_DERIVED_RESULTS = frozenset({
    4, 5, 6, 7, 'abs_principal', 'von_mises', 'max_shear'})
SOLID_DERIVED_RESULTS = frozenset({
    6, 7, 8, 9, 'abs_principal', 'von_mises', 'max_shear'})
COMPOSITE_DERIVED_RESULTS = frozenset({
    5, 6, 7, 8, 'abs_principal', 'von_mises', 'max_shear'})
_ALIASES = {
    'o11': '11', 'o22': '22', 't12': '12', 't1z': '1z', 't2z': '2z',
    'e11': '11', 'e22': '22', 'e12': '12', 'e1z': '1z', 'e2z': '2z',
    'oxx': 'xx', 'oyy': 'yy', 'ozz': 'zz', 'txy': 'xy', 'tyz': 'yz', 'txz': 'xz',
    'exx': 'xx', 'eyy': 'yy', 'ezz': 'zz', 'exy': 'xy', 'eyz': 'yz', 'exz': 'xz',
    'angle': 'theta', 'omax': 'max_principal', 'omin': 'min_principal',
    'omid': 'mid_principal', 'emax': 'max_principal', 'emin': 'min_principal',
    'emid': 'mid_principal', 'major': 'max_principal', 'minor': 'min_principal',
    'ovm': 'von_mises', 'evm': 'von_mises', 'abs_max_principal': 'abs_principal',
}
# element name -> number of corner nodes; used to spoof nodal data from centroidal-only output
_NCORNER = {'CTRIA3': 3, 'CTRIA6': 3, 'CTRIAR': 3,
            'CQUAD4': 4, 'CQUAD8': 4, 'CQUADR': 4, 'CQUAD': 4}


def _check_method(method: str, allowed: tuple[str, ...], name: str) -> str:
    """case insensitive method check; returns the canonical name"""
    lower_map = {key.lower(): key for key in allowed}
    try:
        return lower_map[method.lower()]
    except KeyError:
        raise ValueError(f'{name}={method!r} is not supported; allowed={list(allowed)}')


def derive_layers(data: np.ndarray, method: str, axis: int=-1) -> np.ndarray:
    """
    Reduces multiple layers (e.g., plate bottom/top) into a single value.

    Parameters
    ----------
    data : (..., nlayer, ...) float np.ndarray
        the data to reduce
    method : str
        'Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.'
    axis : int; default=-1
        the layer axis

    Returns
    -------
    data2 : np.ndarray
        data with the layer axis removed

    Notes
    -----
    NaN values are ignored.  A single layer gives 0.0 for
    'Difference' and 'Std. Dev.'.
    """
    method = _check_method(method, DERIVATION_METHODS, 'derivation')
    if axis < 0:
        axis += data.ndim
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='All-NaN slice encountered',
                                category=RuntimeWarning)
        warnings.filterwarnings('ignore', message='Mean of empty slice',
                                category=RuntimeWarning)
        if method == 'Absolute Max':
            # abs_nan_min_max has a single-column shortcut that assumes axis=1
            data = np.moveaxis(data, axis, -1)
            if data.shape[-1] == 1:
                return data[..., 0].copy()
            return get_abs_max(np.nanmin(data, axis=-1), np.nanmax(data, axis=-1),
                               dtype=data.dtype)
        return DERIVATION_MAP[method](data, axis)


def _reduce_groups(vals: np.ndarray, istart: np.ndarray, counts: np.ndarray,
                   method: str, dtype: np.dtype) -> np.ndarray:
    """Vectorized group reduction shared by combine_at_nodes and combine_at_node_domains."""
    with np.errstate(invalid='ignore', divide='ignore'):
        if method in {'Max', 'Min', 'Absolute Max', 'Difference'}:
            # fmax/fmin ignore nan
            maxi = np.fmax.reduceat(vals, istart, axis=0)
            mini = np.fmin.reduceat(vals, istart, axis=0)
            if method == 'Max':
                out = maxi
            elif method == 'Min':
                out = mini
            elif method == 'Difference':
                out = maxi - mini
            else:
                out = get_abs_max(mini, maxi, dtype=dtype)
        else:
            # stays in the input precision: std = hypot(dev) / sqrt(n) has no
            # squares to underflow (see hypot_nanstd); the divisions can round
            # a ~1e-38 value to a subnormal, which is a correct result
            with np.errstate(under='ignore'):
                is_nan = np.isnan(vals)
                vals0 = np.where(is_nan, 0.0, vals)
                nvalid = np.add.reduceat(~is_nan, istart, axis=0).astype(vals.dtype)
                mean = np.add.reduceat(vals0, istart, axis=0) / nvalid
                if method == 'Mean':
                    out = mean
                else:  # Std. Dev.
                    dev = np.where(is_nan, 0.0, vals - np.repeat(mean, counts, axis=0))
                    out = np.hypot.reduceat(dev, istart, axis=0) / np.sqrt(nvalid)
    return out.astype(dtype, copy=False)


def combine_at_nodes(node_id: np.ndarray, values: np.ndarray,
                     method: str) -> tuple[np.ndarray, np.ndarray]:
    """
    Combines the element-corner values at each node into a single value
    (e.g., nodal averaging).

    Parameters
    ----------
    node_id : (n,) int np.ndarray
        the node id of each element-corner value (e.g., element_node[:, 1])
    values : (n,) or (n, m) float np.ndarray
        the element-corner values; each column is combined independently
    method : str
        'Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.'

    Returns
    -------
    nids : (nnode,) int np.ndarray
        the sorted unique node ids
    nodal_values : (nnode,) or (nnode, m) float np.ndarray
        the combined values

    Notes
    -----
    Vectorized with ``ufunc.reduceat``, so it's O(n log n) instead of the
    previous dict-of-lists loop.  NaN values are ignored; an all-NaN node
    gives NaN.  'Std. Dev.' is the population standard deviation (ddof=0),
    which matches ``np.nanstd``.
    """
    method = _check_method(method, NODAL_COMBINE_METHODS, 'nodal_combine')
    node_id = np.asarray(node_id)
    values = np.asarray(values)
    assert len(node_id) == len(values), (len(node_id), values.shape)
    dtype = values.dtype

    isort = np.argsort(node_id, kind='stable')
    nids, istart, counts = np.unique(node_id[isort], return_index=True, return_counts=True)
    if len(nids) == 0:
        return nids, values[:0].copy()
    vals = values[isort]
    return nids, _reduce_groups(vals, istart, counts, method, dtype)


def combine_at_node_domains(node_id: np.ndarray,
                            domain_id: np.ndarray,
                            values: np.ndarray,
                            method: str,
                            ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Combines element-corner values at each (node_id, domain_id) pair without
    averaging across domain boundaries (Patran-style averaging domain).

    Parameters
    ----------
    node_id : (n,) int np.ndarray
        node id of each element-corner value
    domain_id : (n,) int np.ndarray
        averaging domain id of each element-corner value (e.g., PID, MID,
        element type index, or EID for unaveraged)
    values : (n,) or (n, m) float np.ndarray
        the element-corner values
    method : str
        'Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.'

    Returns
    -------
    nids : (k,) int np.ndarray
        node id for each unique (node_id, domain_id) group (sorted by node, domain)
    dids : (k,) int np.ndarray
        domain id for each unique (node_id, domain_id) group
    nodal_values : (k,) or (k, m) float np.ndarray
        the combined values
    """
    method = _check_method(method, NODAL_COMBINE_METHODS, 'nodal_combine')
    node_id = np.asarray(node_id, dtype='int64')
    domain_id = np.asarray(domain_id, dtype='int64')
    values = np.asarray(values)
    assert len(node_id) == len(domain_id) == len(values), (
        len(node_id), len(domain_id), values.shape)
    dtype = values.dtype
    if len(node_id) == 0:
        return node_id.copy(), domain_id.copy(), values[:0].copy()

    isort = np.lexsort((domain_id, node_id))
    n_sorted = node_id[isort]
    d_sorted = domain_id[isort]
    vals = values[isort]

    is_new = np.empty(len(n_sorted), dtype=bool)
    is_new[0] = True
    is_new[1:] = (n_sorted[1:] != n_sorted[:-1]) | (d_sorted[1:] != d_sorted[:-1])
    istart = np.flatnonzero(is_new)
    counts = np.diff(np.append(istart, len(n_sorted)))
    return n_sorted[istart], d_sorted[istart], _reduce_groups(vals, istart, counts, method, dtype)


def _derive_2d(xx: np.ndarray, yy: np.ndarray, xy: np.ndarray,
               iresult: int | str,
               is_stress: bool, is_von_mises: bool,
               col_angle: int, col_max: int, col_min: int, col_vm: int,
               ) -> np.ndarray:
    """Derives angle/principal/max_shear/von_mises from 2D tensor components (xx, yy, xy)."""
    out = np.full(xx.shape, np.nan, dtype=xx.dtype)
    is_valid = np.isfinite(xx) & np.isfinite(yy) & np.isfinite(xy)
    if not np.any(is_valid):
        return out
    xx_v = xx[is_valid]
    yy_v = yy[is_valid]
    xy_v = xy[is_valid]
    if iresult == col_angle:
        shear_2 = 2.0 * xy_v if is_stress else xy_v
        out[is_valid] = np.degrees(0.5 * np.arctan2(shear_2, xx_v - yy_v))
    elif iresult == col_max:
        omax, _ = principal_2d(xx_v, yy_v, xy_v, is_stress)
        out[is_valid] = omax
    elif iresult == col_min:
        _, omin = principal_2d(xx_v, yy_v, xy_v, is_stress)
        out[is_valid] = omin
    elif iresult == 'abs_principal':
        omax, omin = principal_2d(xx_v, yy_v, xy_v, is_stress)
        out[is_valid] = get_abs_max(omin, omax, dtype=xx.dtype)
    elif iresult == 'von_mises' or (iresult == col_vm and is_von_mises):
        out[is_valid] = von_mises_2d(xx_v, yy_v, xy_v, is_stress)
    elif iresult == 'max_shear' or (iresult == col_vm and not is_von_mises):
        omax, omin = principal_2d(xx_v, yy_v, xy_v, is_stress)
        out[is_valid] = max_shear(omax, omin, is_stress)
    else:  # pragma: no cover
        raise RuntimeError(iresult)
    return out


def _derive_3d(tensor: np.ndarray,
               iresult: int | str,
               is_stress: bool, is_von_mises: bool) -> np.ndarray:
    """Derives principal/max_shear/von_mises from 3D tensor components (xx, yy, zz, xy, yz, xz)."""
    out = np.full(len(tensor), np.nan, dtype=tensor.dtype)
    is_valid = np.all(np.isfinite(tensor), axis=1)
    if not np.any(is_valid):
        return out
    t = tensor[is_valid]
    oxx, oyy, ozz, txy, tyz, txz = t[:, 0], t[:, 1], t[:, 2], t[:, 3], t[:, 4], t[:, 5]
    if iresult == 'von_mises' or (iresult == 9 and is_von_mises):
        out[is_valid] = von_mises_3d(oxx, oyy, ozz, txy, tyz, txz, is_stress)
    elif iresult == 9 and not is_von_mises:
        out[is_valid] = octahedral_shear_3d(oxx, oyy, ozz, txy, tyz, txz, is_stress)
    elif iresult in {6, 7, 8, 'abs_principal', 'max_shear'}:
        omax, omid, omin = principal_components_3d(
            1, len(t), oxx, oyy, ozz, txy, tyz, txz, is_stress)
        if iresult == 6:
            out[is_valid] = omax
        elif iresult == 7:
            out[is_valid] = omid
        elif iresult == 8:
            out[is_valid] = omin
        elif iresult == 'abs_principal':
            out[is_valid] = get_abs_max(omin, omax, dtype=tensor.dtype)
        else:  # 'max_shear'
            out[is_valid] = max_shear(omax, omin, is_stress)
    else:  # pragma: no cover
        raise RuntimeError(iresult)
    return out


def _resolve_domain_ids(eids: np.ndarray,
                        averaging_domain: str,
                        geometry: Optional[ResultGeometry]) -> np.ndarray:
    """Computes per-row domain IDs for element IDs."""
    domain = normalize_averaging_domain(averaging_domain)
    if domain == AVERAGING_DOMAIN_ALL:
        return np.zeros(len(eids), dtype='int64')
    if domain == AVERAGING_DOMAIN_NONE:
        return np.asarray(eids, dtype='int64')
    if geometry is None:
        raise ValueError(
            f'geometry is required for averaging_domain={averaging_domain!r}; '
            'pass geometry=ResultGeometry.from_bdf(bdf_model)')
    return geometry.get_element_domain_id(eids, domain)


def _expand_element_values_to_nodes(eids: np.ndarray,
                                    values: np.ndarray,
                                    geometry: ResultGeometry,
                                    ncorner: Optional[np.ndarray]=None,
                                    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Expands elemental values to (element_id, node_id, value) rows using
    ResultGeometry connectivity (skipping blank/zero midside slots).
    """
    ielement = geometry.element_index(eids, allow_missing=True)
    valid = ielement >= 0
    if not np.all(valid):
        ielement = ielement[valid]
        eids = eids[valid]
        values = values[valid]
        if ncorner is not None:
            ncorner = ncorner[valid]
    if len(eids) == 0:
        return (np.zeros(0, dtype='int64'), np.zeros(0, dtype='int64'),
                values[:0].copy())

    start = geometry.element_node_offset[ielement]
    nnode_all = geometry.element_node_offset[ielement + 1] - start
    if ncorner is not None:
        nnode = np.minimum(ncorner, nnode_all)
    else:
        nnode = nnode_all
    total = int(nnode.sum())
    if total == 0:
        return (np.zeros(0, dtype='int64'), np.zeros(0, dtype='int64'),
                values[:0].copy())

    offsets = np.cumsum(nnode) - nnode
    inode = np.repeat(start - offsets, nnode) + np.arange(total)
    nids = geometry.element_node_id[inode]
    elem_idx = np.repeat(np.arange(len(eids)), nnode)
    used = nids > 0
    elem_idx = elem_idx[used]
    return eids[elem_idx], nids[used], values[elem_idx]


def filter_ids(all_element_id: np.ndarray,
               eids: np.ndarray) -> tuple[np.ndarray, np.ndarray, int, bool]:
    """
    Filters a set of element ids to the ones in all_element_id.

    Returns
    -------
    intersect_eids : (n,) int np.ndarray
        the kept element ids
    ieid_filter : (n,) int np.ndarray
        the index into eids of the kept ids (empty if not is_filter)
    nelement_filtered : int
        the number of kept ids
    is_filter : bool
        True if any ids were removed

    Notes
    -----
    eids must be sorted.
    """
    neids = len(eids)
    is_filter = False
    intersect_eids = np.intersect1d(all_element_id, eids)
    if neids == len(intersect_eids):
        return intersect_eids, np.array([], dtype='int32'), neids, is_filter

    is_filter = True
    ieid_filter = np.searchsorted(eids, intersect_eids)
    nelement_filtered = len(intersect_eids)
    return intersect_eids, ieid_filter, nelement_filtered, is_filter


def _subcase_id(key: int | tuple) -> int:
    return key if isinstance(key, int) else key[0]


def _get_results_object(op2_model: OP2, is_stress: bool, prefix: str):
    if prefix == 'modal_contribution':
        return op2_model.op2_results.modal_contribution
    if prefix == '':
        return op2_model.op2_results.stress if is_stress else op2_model.op2_results.strain
    raise NotImplementedError(f'prefix={prefix!r}')  # pragma: no cover


def get_plate_cases(op2_model: OP2, key: int | tuple,
                    is_stress: bool, prefix: str='',
                    element_id: Optional[np.ndarray]=None) -> list[RealPlateArray]:
    """
    Gets the real CTRIA3/CQUAD4/CTRIA6/CQUAD8/CTRIAR/CQUADR stress/strain
    results for a subcase.

    Parameters
    ----------
    op2_model : OP2
        the results
    key : int | tuple
        the subcase id or full OP2 results key
    is_stress : bool
        stress or strain
    prefix : str; default=''
        ''                   : stress/strain
        'modal_contribution' : modal_contribution.stress/strain
    element_id : (n,) int np.ndarray; default=None -> all
        only keep cases that have at least one of these elements
    """
    results = _get_results_object(op2_model, is_stress, prefix)
    word = 'stress' if is_stress else 'strain'
    names = ['ctria3', 'cquad4', 'ctria6', 'cquad8', 'ctriar', 'cquadr']
    cases = []
    for name in names:
        result_dict = getattr(results, f'{name}_{word}')
        if key not in result_dict:
            continue
        case = result_dict[key]
        if case.is_complex:
            continue
        if element_id is not None:
            eids = np.unique(case.element_node[:, 0])
            if len(np.intersect1d(element_id, eids)) == 0:
                continue
        cases.append(case)
    return cases


def get_solid_cases(op2_model: OP2, key: int | tuple,
                    is_stress: bool, prefix: str='',
                    element_id: Optional[np.ndarray]=None) -> list[RealSolidArray]:
    """
    Gets the real CTETRA/CPENTA/CHEXA stress/strain results for a subcase.

    See get_plate_cases for the parameters.
    """
    results = _get_results_object(op2_model, is_stress, prefix)
    word = 'stress' if is_stress else 'strain'
    cases = []
    for name in ['ctetra', 'cpenta', 'chexa']:
        result_dict = getattr(results, f'{name}_{word}')
        if key not in result_dict:
            continue
        case = result_dict[key]
        if case.is_complex:
            continue
        if element_id is not None:
            eids = np.unique(case.element_node[:, 0])
            if len(np.intersect1d(element_id, eids)) == 0:
                continue
        cases.append(case)
    return cases


def get_composite_cases(op2_model: OP2, key: int | tuple,
                        is_stress: bool,
                        element_id: Optional[np.ndarray]=None) -> list[RealCompositePlateArray]:
    """
    Gets the real CTRIA3/CQUAD4/... composite (PCOMP/PCOMPG) stress/strain
    results for a subcase.

    Notes
    -----
    Strength ratio tables (OESCP/OESTRCP) are skipped.
    See get_plate_cases for the parameters.
    """
    results = _get_results_object(op2_model, is_stress, '')
    word = 'stress' if is_stress else 'strain'
    names = ['ctria3', 'cquad4', 'ctria6', 'cquad8', 'ctriar', 'cquadr']
    cases = []
    for name in names:
        result_dict = getattr(results, f'{name}_composite_{word}')
        if key not in result_dict:
            continue
        case = result_dict[key]
        if case.is_complex or case.table_name_str in {'OESCP', 'OESTRCP'}:
            continue
        if element_id is not None:
            eids = np.unique(case.element_layer[:, 0])
            if len(np.intersect1d(element_id, eids)) == 0:
                continue
        cases.append(case)
    return cases


class _StressStrainData:
    """common methods for PlateStressStrainData and SolidStressStrainData"""
    _results: dict[str, int] = {}

    def __init__(self) -> None:
        self.is_stress = True
        self.is_von_mises = True
        self.times = np.zeros(0)
        # centroidal element ids; (nelement,)
        self.element_id = np.zeros(0, dtype='int32')
        # (nelement_node, 2) [eid, nid] for each corner value; no centroid rows
        self.element_node = np.zeros((0, 2), dtype='int32')
        self.node_id = np.zeros(0, dtype='int32')
        self.centroid_data = np.zeros(0, dtype='float32')
        self.node_data = np.zeros(0, dtype='float32')

    @property
    def result_names(self) -> list[str]:
        """the supported result names for get_result"""
        return list(self._results) + ['abs_principal', 'von_mises', 'max_shear']

    @property
    def ntimes(self) -> int:
        return self.centroid_data.shape[0]

    def _result_name(self, result: int | str) -> int | str:
        """gets the column (int) or derived result name (str)"""
        if isinstance(result, (int, np.integer)):
            return int(result)
        name = result.strip().lower().replace(' ', '_').replace('.', '')
        name = _ALIASES.get(name, name)
        if name in self._results:
            return self._results[name]
        if name in {'fiber_distance', 'fiber_curvature'}:
            raise ValueError(f'result={result!r} is not available; the plate output is '
                             f'{[key for key in self._results if key.startswith("fiber")][0]!r} '
                             '(STRAIN(FIBER) vs STRAIN(STRCUR) are different quantities)')
        stored_column = self.centroid_data.shape[-1] - 1
        if name == 'von_mises' and self.is_von_mises:
            return stored_column
        if name == 'max_shear' and not self.is_von_mises:
            return stored_column
        if name in {'abs_principal', 'von_mises', 'max_shear'}:
            return name
        raise ValueError(f'result={result!r} is not supported; allowed={self.result_names}')

    def _element_mask(self, eids: np.ndarray,
                      element_id: Optional[np.ndarray]) -> Optional[np.ndarray]:
        if element_id is None:
            return None
        return np.isin(eids, element_id)


class PlateStressStrainData(_StressStrainData):
    """
    Plate (CTRIA3/CQUAD4/...) stress/strain with layer derivation and
    nodal averaging.

    Attributes
    ----------
    element_id : (nelement,) int np.ndarray
        the element ids of centroid_data; ordered by result type
        (CTRIA3, CQUAD4, ...), so not necessarily sorted
    centroid_data : (ntime, nelement, 2, 8) float np.ndarray
        the centroidal data; [bottom/top, result]
    element_node : (nelement_node, 2) int np.ndarray
        the [element id, node id] of each corner value in node_data
    node_data : (ntime, nelement_node, 2, 8) float np.ndarray
        the corner data; centroidal-only elements (e.g., CQUAD4 w/o BILIN)
        use the centroidal value at each corner
    layer_names : tuple[str, str]
        ('bottom', 'top') for fiber distance output
        ('membrane', 'curvature') for strain curvature output

    Notes
    -----
    STRAIN(FIBER) gives the strains at the bottom/top fibers (Z1/Z2) and
    column 0 is the fiber distance.  STRAIN(STRCUR) gives two different
    quantities: row 0 is the membrane strain (column 0 = 0.0) and row 1 is
    the curvature (column 0 = -1.0), so column 0 is 'fiber_curvature' and
    the rows can't be derived together (different units).  The angle,
    principal, and von Mises values of the curvature row are of the
    curvatures.  Use curvature_to_fiber to get the fiber strains.
    """

    def __init__(self, cases: list[RealPlateArray],
                 geometry: Optional[ResultGeometry]=None,
                 element_id: Optional[np.ndarray]=None):
        """
        Parameters
        ----------
        cases : list[RealPlateArray]
            the plate stress or strain results for a single subcase
        geometry : ResultGeometry; default=None
            the element connectivity; required for nodal results of
            centroidal-only output (e.g., CTRIA3); see ResultGeometry.from_bdf
        element_id : (n,) int np.ndarray; default=None -> all
            the elements to keep (must be sorted)
        """
        super().__init__()
        assert len(cases) > 0, 'no plate cases found'
        case0 = cases[0]
        self.is_stress = case0.is_stress
        self.is_fiber_distance = case0.is_fiber_distance
        self.is_von_mises = case0.is_von_mises
        self.times = case0._times
        if self.is_fiber_distance:
            self.layer_names = ('bottom', 'top')
            self._results = {'fiber_distance': 0, **PLATE_RESULTS}
        else:
            self.layer_names = ('membrane', 'curvature')
            self._results = {'fiber_curvature': 0, **PLATE_RESULTS}
        self.geometry = geometry
        out = setup_plate_centroid_node_data(cases, geometry, element_id)
        (self.element_id, self.centroid_data, self.element_node, self.node_data,
         self.is_corner_output) = out
        self.node_id = np.unique(self.element_node[:, 1])
        assert len(np.unique(self.element_id)) == len(self.element_id)
        # 3 (tri) or 4 (quad) for each element in element_id
        self.element_ncorner = _get_plate_ncorner(cases, self.element_id)

    @classmethod
    def from_op2(cls, op2_model: OP2, subcase_id: int | tuple,
                 is_stress: bool=True,
                 bdf_model: Optional[BDF]=None,
                 geometry: Optional[ResultGeometry]=None,
                 element_id: Optional[np.ndarray]=None,
                 prefix: str='') -> PlateStressStrainData:
        """
        Loads the plate stress/strain from an OP2.

        Parameters
        ----------
        op2_model : OP2
            the results
        subcase_id : int | tuple
            the subcase id or full OP2 results key
        is_stress : bool; default=True
            stress or strain
        bdf_model / geometry : BDF / ResultGeometry; default=None
            the element connectivity; needed for location='node' when
            elements only have centroidal output (e.g., CTRIA3); the
            standard or vectorized BDF (see ResultGeometry.from_bdf)
        element_id : (n,) int np.ndarray; default=None -> all
            the elements to keep
        prefix : str; default=''
            '' or 'modal_contribution'
        """
        if element_id is not None:
            element_id = np.unique(element_id)
        if geometry is None and bdf_model is not None:
            geometry = ResultGeometry.from_bdf(bdf_model)
        cases = get_plate_cases(op2_model, subcase_id, is_stress, prefix=prefix,
                                element_id=element_id)
        if len(cases) == 0:
            word = 'stress' if is_stress else 'strain'
            raise RuntimeError(f'no real plate {word} results found for subcase={subcase_id}')
        return cls(cases, geometry, element_id=element_id)

    def curvature_to_fiber(self, bdf_model: Optional[BDF]=None,
                           fiber_distance: Optional[tuple[np.ndarray, np.ndarray]]=None,
                           ) -> PlateStressStrainData:
        """
        Converts STRAIN(STRCUR) output to STRAIN(FIBER) output.

        Parameters
        ----------
        bdf_model : BDF; default=None
            the model; used to calculate the fiber distances (see
            get_plate_fiber_distances)
        fiber_distance : (z_centroid, z_node); default=None
            the fiber distances, if bdf_model isn't given
            z_centroid : (nelement, 2) float np.ndarray; [bottom, top]
            z_node : (nelement_node, 2) float np.ndarray; [bottom, top]

        Returns
        -------
        fiber : PlateStressStrainData
            a copy with is_fiber_distance=True; layers are bottom/top

        Notes
        -----
        Validated against NX 2412 (FIBER vs STRCUR of the same model) to
        float32 precision for CQUAD4 (BILIN centroid + corners) and CTRIA3,
        von Mises and MAXS, default and explicit Z1/Z2, ZOFFS, and corner
        thicknesses (T1-T4):

         - strain(z) = membrane - z * curvature; for exx, eyy, and exy
           (engineering shear strain/curvature).  The -1.0 in column 0 of
           the curvature row is this sign.
         - z is the fiber distance from the element mid-surface; ZOFFS
           doesn't change it
         - the angle, principal, and von Mises/max shear columns are
           recalculated from the fiber strains
        """
        assert not self.is_stress, 'STRCUR is only for strain'
        assert not self.is_fiber_distance, 'the plate output is already at the fibers'
        if fiber_distance is None:
            if bdf_model is None:
                raise ValueError('bdf_model or fiber_distance is required')
            fiber_distance = get_plate_fiber_distances(
                bdf_model, self.element_id, self.element_node, self.is_corner_output)
        z_centroid, z_node = fiber_distance
        assert z_centroid.shape == (len(self.element_id), 2), z_centroid.shape
        assert z_node.shape == (len(self.element_node), 2), z_node.shape

        fiber = copy.copy(self)
        fiber.is_fiber_distance = True
        fiber.layer_names = ('bottom', 'top')
        fiber._results = {'fiber_distance': 0, **PLATE_RESULTS}
        fiber.centroid_data = curvature_to_fiber_data(self.centroid_data, z_centroid, self.is_von_mises)
        fiber.node_data = curvature_to_fiber_data(self.node_data, z_node, self.is_von_mises)
        return fiber

    def transform_to_material(self, geometry: ResultGeometry) -> PlateStressStrainData:
        """Transforms xx, yy, xy, and theta from the element frame to the shell material frame."""
        return self.transform_to_coord(MATERIAL, geometry)

    def transform_to_coord(self, cid: int | str,
                           geometry: ResultGeometry) -> PlateStressStrainData:
        """
        Transforms the xx, yy, xy, and theta results from the element frame
        into the material frame ('Material'), element frame ('Element'), or
        coordinate system cid (projected onto each element).

        Parameters
        ----------
        cid : int | str
            the target frame: an int cid (0=basic), 'Global', 'Coord N',
            'Material' (shell THETA/MCID frame), or 'Element' (native OP2 frame)
        geometry : ResultGeometry
            the coords/nodes/connectivity/THETA/MCID

        Returns
        -------
        transformed : PlateStressStrainData
            a copy; for coordinate system targets, centroidal values use the
            target axes at the element centroid and corner values use the
            target axes at the node

        Notes
        -----
        STRAIN(STRCUR) curvatures are rotated like the strains
        (engineering shear/twist).  See result_transforms for the
        projection rules.

        The rotation is in-plane about the element normal; a shell never
        gets out-of-plane stress.  Elements where the target x-axis is
        (nearly) normal to the element are NaN.  Principal values, von
        Mises, and max shear are invariant; get them from the original
        object (a derived von Mises of a NaN row isn't defined).
        """
        target = normalize_transform_target(cid)
        if target == ELEMENT:
            return copy.copy(self)
        element_axes, centroid = get_plate_element_axes_from_geometry(
            geometry, self.element_id, self.element_ncorner)
        if target == MATERIAL:
            material_axes, _centroid = get_plate_material_axes(
                geometry, self.element_id, self.element_ncorner)
            cos, sin = get_plate_axes_rotation(element_axes, material_axes)
            transformed = copy.copy(self)
            transformed.centroid_data = transform_plate_stress_data(
                self.centroid_data, cos, sin, self.is_stress)
            if len(self.element_node):
                ielement = _index_of(self.element_id, self.element_node[:, 0])
                transformed.node_data = transform_plate_stress_data(
                    self.node_data, cos[ielement], sin[ielement], self.is_stress)
            return transformed
        if not isinstance(target, int):
            raise ValueError(f'unsupported plate transform target={cid!r}; '
                             "expected an int cid, 'Element', 'Material', 'Global', or 'Coord N'")

        coord = geometry.coords[target]
        cos, sin, flip = get_plate_transform(element_axes, coord, centroid)
        transformed = copy.copy(self)
        transformed.centroid_data = transform_plate_stress_data(
            self.centroid_data, cos, sin, self.is_stress, flip)

        if len(self.element_node):
            ielement = _index_of(self.element_id, self.element_node[:, 0])
            node_xyz = geometry.node_xyz(self.element_node[:, 1])
            cos, sin, flip = get_plate_transform(element_axes[ielement, :, :], coord, node_xyz)
            transformed.node_data = transform_plate_stress_data(
                self.node_data, cos, sin, self.is_stress, flip)
        return transformed

    def _layer_index(self, layer: str | int | tuple[int, ...]) -> list[int]:
        if isinstance(layer, (tuple, list)):
            ilayer = [int(i) for i in layer]
        elif isinstance(layer, (int, np.integer)):
            ilayer = [int(layer)]
        else:
            layer_lower = layer.lower()
            if layer_lower in {'both', 'all'}:
                ilayer = [0, 1]
            elif layer_lower in self.layer_names:
                ilayer = [self.layer_names.index(layer_lower)]
            else:
                raise ValueError(f'layer={layer!r} is not supported; '
                                 f'allowed={["both"] + list(self.layer_names)}')
        assert all(i in (0, 1) for i in ilayer), ilayer
        return ilayer

    def _compute(self, data: np.ndarray, iresult: int | str) -> np.ndarray:
        """data : (n, nlayer, nresult) -> (n, nlayer)"""
        if isinstance(iresult, int):
            return data[..., iresult].copy()
        if iresult == 'abs_principal':
            omax = data[..., 5]
            omin = data[..., 6]
            return get_abs_max(omin, omax, dtype=omin.dtype)
        if iresult == 'von_mises':
            return von_mises_2d(data[..., 1], data[..., 2], data[..., 3], self.is_stress)
        if iresult == 'max_shear':
            return max_shear(data[..., 5], data[..., 6], self.is_stress)
        raise RuntimeError(iresult)  # pragma: no cover

    def get_result(self, result: str | int,
                   itime: int=0,
                   location: str='centroid',
                   layer: str | int | tuple[int, ...]='both',
                   derivation: Optional[str]='Absolute Max',
                   nodal_combine: str='Mean',
                   element_id: Optional[np.ndarray]=None,
                   averaging_domain: str=AVERAGING_DOMAIN_ALL,
                   geometry: Optional[ResultGeometry]=None,
                   averaging_method: str=AVERAGING_METHOD_DERIVE_AVERAGE,
                   ) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets a derived/averaged plate stress/strain.

        Parameters
        ----------
        result : str | int
            'xx', 'yy', 'xy', 'theta', 'max_principal', 'min_principal',
            'abs_principal', 'von_mises', 'max_shear', and
            'fiber_distance' (FIBER) or 'fiber_curvature' (STRCUR)
            (see result_names) or a raw column index
        itime : int; default=0
            the time/mode/load step index
        location : str; default='centroid'
            'centroid' : elemental values
            'node'     : the corner values are combined using nodal_combine
        layer : str | int | tuple[int]; default='both'
            'both', 'bottom', 'top'
            ('membrane'/'curvature' for STRAIN(STRCUR); 'both' requires
            derivation=None since they have different units)
        derivation : str | None; default='Absolute Max'
            how the selected layers are reduced to one value
            ('Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.')
            None: don't reduce; the layer axis is kept
        nodal_combine : str; default='Mean'
            how the element corner values at a node are combined
            (same methods as derivation); only used for location='node'
        element_id : (n,) int np.ndarray; default=None -> all
            subset of elements to use; for location='node', only the nodes
            on these elements are returned and only these elements are
            averaged
        averaging_domain : str; default='All'
            Patran-style averaging domain for location='node':
            'All', 'By Property', 'By Material', 'By Element Type', 'None'
        geometry : ResultGeometry; default=None
            geometry providing PID/MID/element type; defaults to self.geometry
        averaging_method : str; default='Derive/Average'
            'Derive/Average' : derive invariant per element corner, then average at nodes
            'Average/Derive' : average (xx, yy, xy) tensor components at nodes, then derive
                               (applies to angle/maxp/minp/abs_principal/max_shear/von_mises)

        Returns
        -------
        ids : (n,) or (n, 2) int np.ndarray
            element ids (centroid), node ids (node with averaging_domain='All'),
            or [node_id, domain_id] pairs (node with averaging_domain!='All')
        values : (n,) or (n, nlayer) float np.ndarray
            the values; (n, nlayer) if derivation is None
        """
        iresult = self._result_name(result)
        avg_method = normalize_averaging_method(averaging_method)
        ilayer = self._layer_index(layer)
        if not self.is_fiber_distance and len(ilayer) > 1 and derivation is not None:
            raise ValueError('the membrane strain and curvature have different units; '
                             "use layer='membrane', layer='curvature', or derivation=None")
        location = location.lower()
        if location in {'centroid', 'element'}:
            ids = self.element_id
            eids = self.element_id
            data = self.centroid_data[itime][:, ilayer, :]
        elif location in {'node', 'corner'}:
            ids = self.element_node[:, 1]
            eids = self.element_node[:, 0]
            data = self.node_data[itime][:, ilayer, :]
        else:
            raise ValueError(f'location={location!r} is not supported; allowed=[centroid, node]')

        mask = self._element_mask(eids, element_id)
        if mask is not None:
            ids = ids[mask]
            eids = eids[mask]
            data = data[mask, :, :]

        if (location in {'node', 'corner'} and
                avg_method == AVERAGING_METHOD_AVERAGE_DERIVE and
                iresult in PLATE_DERIVED_RESULTS):
            tensor = data[:, :, 1:4]  # (n, nlayer, 3): [xx, yy, xy]
            domain = normalize_averaging_domain(averaging_domain)
            if domain == AVERAGING_DOMAIN_ALL:
                ids, avg_tensor = combine_at_nodes(ids, tensor, nodal_combine)
            else:
                geom = self.geometry if geometry is None else geometry
                dids = _resolve_domain_ids(eids, domain, geom)
                unids, udids, avg_tensor = combine_at_node_domains(
                    ids, dids, tensor, nodal_combine)
                ids = np.column_stack([unids, udids])
            values = _derive_2d(
                avg_tensor[..., 0], avg_tensor[..., 1], avg_tensor[..., 2],
                iresult, self.is_stress, self.is_von_mises,
                col_angle=4, col_max=5, col_min=6, col_vm=7)
            if derivation is not None:
                values = derive_layers(values, derivation, axis=1)
            return ids, values

        # derive (per layer)
        values = self._compute(data, iresult)
        assert values.ndim == 2, values.shape
        if derivation is not None:
            values = derive_layers(values, derivation, axis=1)

        if location in {'node', 'corner'}:
            domain = normalize_averaging_domain(averaging_domain)
            if domain == AVERAGING_DOMAIN_ALL:
                ids, values = combine_at_nodes(ids, values, nodal_combine)
            else:
                geom = self.geometry if geometry is None else geometry
                dids = _resolve_domain_ids(eids, domain, geom)
                unids, udids, values = combine_at_node_domains(
                    ids, dids, values, nodal_combine)
                ids = np.column_stack([unids, udids])
        return ids, values


class SolidStressStrainData(_StressStrainData):
    """
    Solid (CTETRA/CPENTA/CHEXA) stress/strain with nodal averaging.

    Attributes
    ----------
    element_id : (nelement,) int np.ndarray
        the element ids of centroid_data; ordered by result type
        (CTETRA, CPENTA, CHEXA), so not necessarily sorted
    centroid_data : (ntime, nelement, 10) float np.ndarray
    element_node : (nelement_node, 2) int np.ndarray
        the [element id, node id] of each corner value in node_data
    node_data : (ntime, nelement_node, 10) float np.ndarray
    """
    _results = SOLID_RESULTS

    def __init__(self, cases: list[RealSolidArray],
                 element_id: Optional[np.ndarray]=None,
                 geometry: Optional[ResultGeometry]=None):
        super().__init__()
        assert len(cases) > 0, 'no solid cases found'
        case0 = cases[0]
        self.is_stress = case0.is_stress
        self.is_von_mises = case0.is_von_mises
        self.times = case0._times
        self.geometry = geometry
        out = setup_solid_centroid_node_data(cases, element_id)
        self.element_id, self.centroid_data, self.element_node, self.node_data = out
        self.node_id = np.unique(self.element_node[:, 1])

    @classmethod
    def from_op2(cls, op2_model: OP2, subcase_id: int | tuple,
                 is_stress: bool=True,
                 bdf_model: Optional[BDF]=None,
                 geometry: Optional[ResultGeometry]=None,
                 element_id: Optional[np.ndarray]=None,
                 prefix: str='') -> SolidStressStrainData:
        """
        Loads the solid stress/strain from an OP2.

        See PlateStressStrainData.from_op2 for the parameters.
        """
        if geometry is None and bdf_model is not None:
            geometry = ResultGeometry.from_bdf(bdf_model)
        if element_id is not None:
            element_id = np.unique(element_id)
        cases = get_solid_cases(op2_model, subcase_id, is_stress, prefix=prefix,
                                element_id=element_id)
        if len(cases) == 0:
            word = 'stress' if is_stress else 'strain'
            raise RuntimeError(f'no real solid {word} results found for subcase={subcase_id}')
        return cls(cases, element_id=element_id, geometry=geometry)

    def transform_to_element(self, geometry: ResultGeometry) -> SolidStressStrainData:
        """Transforms xx..xz from the PSOLID CORDM frame into the solid element frame."""
        return self.transform_to_coord(ELEMENT, geometry)

    def transform_to_coord(self, cid: int | str,
                           geometry: ResultGeometry) -> SolidStressStrainData:
        """
        Transforms the xx, yy, zz, xy, yz, and xz results from the PSOLID
        CORDM frame into the solid element frame ('Element'), material frame
        ('Material'), or coordinate system cid.

        Parameters
        ----------
        cid : int | str
            the target frame: an int cid (0=basic), 'Global', 'Coord N',
            'Element' (solid element frame), or 'Material' (native CORDM frame)
        geometry : ResultGeometry
            the coords/nodes/connectivity/CORDM

        Returns
        -------
        transformed : SolidStressStrainData
            a copy; centroidal values use the frames at the element
            centroid (mean of the element nodes) and the corner values use
            the frames at the node

        Notes
        -----
        Principal values, von Mises, and max shear are invariant; get them
        from the original object.
        """
        target = normalize_transform_target(cid)
        if target == MATERIAL:
            return copy.copy(self)
        centroid = geometry.element_centroid(self.element_id)
        transformed = copy.copy(self)
        if target == ELEMENT:
            target_axes, target_valid = get_solid_element_axes(geometry, self.element_id)
            transformed.centroid_data = _transform_solid_to_axes(
                self.centroid_data, geometry, target_axes, target_valid,
                self.element_id, centroid, self.is_stress)
            if len(self.element_node):
                node_target_axes, node_target_valid = get_solid_element_axes(
                    geometry, self.element_node[:, 0])
                transformed.node_data = _transform_solid_to_axes(
                    self.node_data, geometry, node_target_axes, node_target_valid,
                    self.element_node[:, 0], geometry.node_xyz(self.element_node[:, 1]),
                    self.is_stress)
            return transformed
        if not isinstance(target, int):
            raise ValueError(f'unsupported solid transform target={cid!r}; '
                             "expected an int cid, 'Material', 'Element', 'Global', or 'Coord N'")

        coord = geometry.coords[target]
        transformed.centroid_data = _transform_solid(
            self.centroid_data, geometry, coord, self.element_id, centroid, self.is_stress)
        if len(self.element_node):
            transformed.node_data = _transform_solid(
                self.node_data, geometry, coord, self.element_node[:, 0],
                geometry.node_xyz(self.element_node[:, 1]), self.is_stress)
        return transformed

    def _compute(self, data: np.ndarray, iresult: int | str) -> np.ndarray:
        """data : (n, nresult) -> (n,)"""
        if isinstance(iresult, int):
            return data[:, iresult].copy()
        if iresult == 'abs_principal':
            return get_abs_max(data[:, 8], data[:, 6], dtype=data.dtype)
        if iresult == 'von_mises':
            # oxx, oyy, ozz, txy, tyz, txz
            return von_mises_3d(data[:, 0], data[:, 1], data[:, 2],
                                data[:, 3], data[:, 4], data[:, 5], self.is_stress)
        if iresult == 'max_shear':
            return max_shear(data[:, 6], data[:, 8], self.is_stress)
        raise RuntimeError(iresult)  # pragma: no cover

    def get_result(self, result: str | int,
                   itime: int=0,
                   location: str='centroid',
                   nodal_combine: str='Mean',
                   element_id: Optional[np.ndarray]=None,
                   averaging_domain: str=AVERAGING_DOMAIN_ALL,
                   geometry: Optional[ResultGeometry]=None,
                   averaging_method: str=AVERAGING_METHOD_DERIVE_AVERAGE,
                   ) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets a derived/averaged solid stress/strain.

        Parameters
        ----------
        result : str | int
            'xx', 'yy', 'zz', 'xy', 'yz', 'xz', 'max_principal',
            'mid_principal', 'min_principal', 'abs_principal', 'von_mises',
            'max_shear' (see result_names) or a raw column index
        itime : int; default=0
            the time/mode/load step index
        location : str; default='centroid'
            'centroid' : elemental values
            'node'     : the corner values are combined using nodal_combine
        nodal_combine : str; default='Mean'
            'Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.'
        element_id : (n,) int np.ndarray; default=None -> all
            subset of elements to use
        averaging_domain : str; default='All'
            Patran-style averaging domain for location='node':
            'All', 'By Property', 'By Material', 'By Element Type', 'None'
        geometry : ResultGeometry; default=None
            geometry providing PID/MID/element type; defaults to self.geometry
        averaging_method : str; default='Derive/Average'
            'Derive/Average' : derive invariant per element corner, then average at nodes
            'Average/Derive' : average 6D tensor components at nodes, then derive
                               (applies to principals/max_shear/von_mises)

        Returns
        -------
        ids : (n,) or (n, 2) int np.ndarray
            element ids (centroid), node ids (node with averaging_domain='All'),
            or [node_id, domain_id] pairs (node with averaging_domain!='All')
        values : (n,) float np.ndarray
        """
        iresult = self._result_name(result)
        avg_method = normalize_averaging_method(averaging_method)
        location = location.lower()
        if location in {'centroid', 'element'}:
            ids = self.element_id
            eids = self.element_id
            data = self.centroid_data[itime]
        elif location in {'node', 'corner'}:
            ids = self.element_node[:, 1]
            eids = self.element_node[:, 0]
            data = self.node_data[itime]
        else:
            raise ValueError(f'location={location!r} is not supported; allowed=[centroid, node]')

        mask = self._element_mask(eids, element_id)
        if mask is not None:
            ids = ids[mask]
            eids = eids[mask]
            data = data[mask, :]

        if (location in {'node', 'corner'} and
                avg_method == AVERAGING_METHOD_AVERAGE_DERIVE and
                iresult in SOLID_DERIVED_RESULTS):
            tensor = data[:, :6]  # (n, 6): [xx, yy, zz, xy, yz, xz]
            domain = normalize_averaging_domain(averaging_domain)
            if domain == AVERAGING_DOMAIN_ALL:
                ids, avg_tensor = combine_at_nodes(ids, tensor, nodal_combine)
            else:
                geom = self.geometry if geometry is None else geometry
                dids = _resolve_domain_ids(eids, domain, geom)
                unids, udids, avg_tensor = combine_at_node_domains(
                    ids, dids, tensor, nodal_combine)
                ids = np.column_stack([unids, udids])
            values = _derive_3d(avg_tensor, iresult, self.is_stress, self.is_von_mises)
            return ids, values

        values = self._compute(data, iresult)
        if location in {'node', 'corner'}:
            domain = normalize_averaging_domain(averaging_domain)
            if domain == AVERAGING_DOMAIN_ALL:
                ids, values = combine_at_nodes(ids, values, nodal_combine)
            else:
                geom = self.geometry if geometry is None else geometry
                dids = _resolve_domain_ids(eids, domain, geom)
                unids, udids, values = combine_at_node_domains(
                    ids, dids, values, nodal_combine)
                ids = np.column_stack([unids, udids])
        return ids, values


class CompositeStressStrainData(_StressStrainData):
    """
    Composite plate (PCOMP/PCOMPG) stress/strain with ply derivation.

    Composite output is per ply at the element centroid, so there is no
    nodal averaging.

    Attributes
    ----------
    element_id : (nelement,) int np.ndarray
        the sorted element ids
    ply_id : (nply,) int np.ndarray
        the sorted unique ply ids over all elements (PCOMP: 1, 2, ...;
        PCOMPG: the global ply ids)
    centroid_data : (ntime, nelement, nply, 9) float np.ndarray
        [o11, o22, t12, t1z, t2z, angle, major, minor, ovm/max_shear];
        NaN where an element doesn't have that ply
    """
    _results = COMPOSITE_RESULTS

    def __init__(self, cases: list[RealCompositePlateArray],
                 element_id: Optional[np.ndarray]=None,
                 geometry: Optional[ResultGeometry]=None):
        """
        Parameters
        ----------
        cases : list[RealCompositePlateArray]
            the composite stress or strain results for a single subcase
            (e.g., CTRIA3 and CQUAD4)
        element_id : (n,) int np.ndarray; default=None -> all
            the elements to keep
        geometry : ResultGeometry; default=None
            element connectivity/PID/MID for optional nodal averaging
        """
        super().__init__()
        assert len(cases) > 0, 'no composite cases found'
        case0 = cases[0]
        self.is_stress = case0.is_stress
        self.is_von_mises = case0.is_von_mises
        self.times = case0._times
        self.geometry = geometry
        out = setup_composite_data(cases, element_id)
        self.element_id, self.ply_id, self.centroid_data = out
        # 3 (tri) or 4 (quad) for each element in element_id
        self.element_ncorner = np.zeros(len(self.element_id), dtype='int32')
        for case in cases:
            is_case = np.isin(self.element_id, case.element_layer[:, 0])
            self.element_ncorner[is_case] = COMPOSITE_NCORNER_BY_ELEMENT_TYPE[case.element_type]
        self.element_node = np.zeros((0, 2), dtype=self.element_id.dtype)
        self.node_id = np.zeros(0, dtype=self.element_id.dtype)
        self.node_data = np.zeros((self.ntimes, 0) + self.centroid_data.shape[2:],
                                  dtype=self.centroid_data.dtype)

    @classmethod
    def from_op2(cls, op2_model: OP2, subcase_id: int | tuple,
                 is_stress: bool=True,
                 bdf_model: Optional[BDF]=None,
                 geometry: Optional[ResultGeometry]=None,
                 element_id: Optional[np.ndarray]=None) -> CompositeStressStrainData:
        """
        Loads the composite plate stress/strain from an OP2.

        See PlateStressStrainData.from_op2 for the parameters.
        """
        if geometry is None and bdf_model is not None:
            geometry = ResultGeometry.from_bdf(bdf_model)
        if element_id is not None:
            element_id = np.unique(element_id)
        cases = get_composite_cases(op2_model, subcase_id, is_stress, element_id=element_id)
        if len(cases) == 0:
            word = 'stress' if is_stress else 'strain'
            raise RuntimeError(f'no real composite {word} results found for subcase={subcase_id}')
        return cls(cases, element_id=element_id, geometry=geometry)

    def transform_to_material(self, geometry: ResultGeometry) -> CompositeStressStrainData:
        """Transforms ply results from each ply frame into the laminate 0-deg material frame."""
        return self.transform_to_coord(MATERIAL, geometry)

    def transform_to_element(self, geometry: ResultGeometry) -> CompositeStressStrainData:
        """Transforms ply results from each ply frame into the shell element frame."""
        return self.transform_to_coord(ELEMENT, geometry)

    def transform_to_coord(self, cid: int | str,
                           geometry: ResultGeometry) -> CompositeStressStrainData:
        """
        Transforms the ply results from the ply frame into the laminate
        material frame ('Material'), shell element frame ('Element'), ply
        frame ('Ply'), or coordinate system cid projected onto each element.

        The target x-axis replaces the ply 1-axis: o11/o22/t12 become the
        target xx/yy/xy, t1z/t2z become xz/yz, and the angle is measured
        from the target x-axis.

        Parameters
        ----------
        cid : int | str
            the target frame: an int cid (0=basic), 'Global', 'Coord N',
            'Ply' (native ply frame), 'Material' (laminate 0-deg THETA/MCID
            frame), or 'Element' (shell element frame)
        geometry : ResultGeometry
            needs the element THETA/MCID, property ids, and ply angles

        Returns
        -------
        transformed : CompositeStressStrainData
            a copy

        Notes
        -----
        The ply frame is the material axis (THETA from the projected G1->G2
        edge, or the projected MCID x-axis) rotated by the ply THETA
        (validated against NX 2412).  Elements where the projection is
        singular, or without ply angle data, are NaN.

        The rotation is in-plane about the element normal; t1z/t2z (the
        existing transverse shears) only rotate into each other, so no
        out-of-plane stress is created.  Principal values, von Mises, and
        max shear are invariant; get them from the original object.
        """
        target = normalize_transform_target(cid)
        if target == PLY:
            return copy.copy(self)
        ply_theta = self.get_ply_theta(geometry)
        if target == MATERIAL:
            cos = np.ones(len(self.element_id), dtype='float64')
            sin = np.zeros(len(self.element_id), dtype='float64')
            flip = None
        elif target == ELEMENT:
            element_axes, _centroid = get_plate_element_axes_from_geometry(
                geometry, self.element_id, self.element_ncorner)
            material_axes, _centroid = get_plate_material_axes(
                geometry, self.element_id, self.element_ncorner)
            cos, sin = get_plate_axes_rotation(material_axes, element_axes)
            flip = None
        elif isinstance(target, int):
            material_axes, centroid = get_plate_material_axes(
                geometry, self.element_id, self.element_ncorner)
            cos, sin, flip = get_plate_transform(material_axes, geometry.coords[target], centroid)
        else:  # pragma: no cover
            raise ValueError(f'unsupported composite transform target={cid!r}')

        transformed = copy.copy(self)
        transformed.centroid_data = transform_composite_data(
            self.centroid_data, cos, sin, ply_theta, self.is_stress, flip)
        return transformed

    def get_ply_theta(self, geometry: ResultGeometry) -> np.ndarray:
        """
        Gets the ply angles of every element/ply

        Parameters
        ----------
        geometry : ResultGeometry
            needs the element property ids and the PCOMP/PCOMPG ply angles

        Returns
        -------
        ply_theta : (nelement, nply) float np.ndarray
            the ply THETA (degrees) from the material x-axis, about the
            element normal; NaN where an element doesn't have the ply or
            its property has no ply angles
        """
        ply_theta = np.full((len(self.element_id), len(self.ply_id)), np.nan)
        ply_ids = self.ply_id.tolist()
        ielement = geometry.element_index(self.element_id, allow_missing=True)
        pids = np.where(ielement >= 0, geometry.element_pid[ielement], -1)
        for pid in np.unique(pids).tolist():
            thetas = geometry.property_ply_theta.get(pid)
            if thetas is None:
                continue
            ply_theta[pids == pid, :] = [thetas.get(ply_id, np.nan) for ply_id in ply_ids]
        return ply_theta

    def _ply_index(self, ply: str | int | tuple[int, ...]) -> np.ndarray:
        """ply ids -> column index"""
        if isinstance(ply, str):
            if ply.lower() not in {'all', 'both'}:
                raise ValueError(f'ply={ply!r} is not supported; use "all" or ply ids')
            return np.arange(len(self.ply_id))
        ply_ids = np.atleast_1d(np.asarray(ply, dtype=self.ply_id.dtype))
        iply = np.searchsorted(self.ply_id, ply_ids)
        iply_clip = np.minimum(iply, len(self.ply_id) - 1)
        is_missing = self.ply_id[iply_clip] != ply_ids
        if is_missing.any():
            raise ValueError(f'ply ids={ply_ids[is_missing].tolist()} were not found; '
                             f'available ply ids={self.ply_id.tolist()}')
        return iply

    def _compute(self, data: np.ndarray, iresult: int | str) -> np.ndarray:
        """
        data : (n, nply, nresult) -> (n, nply)

        Missing plies are NaN; derived results are only calculated for the
        plies that exist (von_mises_2d rejects NaN).
        """
        if isinstance(iresult, int):
            return data[..., iresult].copy()
        out = np.full(data.shape[:2], np.nan, dtype=data.dtype)
        is_ply = np.isfinite(data[..., 0])
        datai = data[is_ply]  # (nply_valid, nresult)
        if iresult == 'abs_principal':
            out[is_ply] = get_abs_max(datai[:, 7], datai[:, 6], dtype=data.dtype)
        elif iresult == 'von_mises':
            out[is_ply] = von_mises_2d(datai[:, 0], datai[:, 1], datai[:, 2], self.is_stress)
        elif iresult == 'max_shear':
            out[is_ply] = max_shear(datai[:, 6], datai[:, 7], self.is_stress)
        else:  # pragma: no cover
            raise RuntimeError(iresult)
        return out

    def get_result(self, result: str | int,
                   itime: int=0,
                   ply: str | int | tuple[int, ...]='all',
                   derivation: Optional[str]='Absolute Max',
                   element_id: Optional[np.ndarray]=None,
                   location: str='centroid',
                   nodal_combine: str='Mean',
                   averaging_domain: str=AVERAGING_DOMAIN_ALL,
                   geometry: Optional[ResultGeometry]=None,
                   averaging_method: str=AVERAGING_METHOD_DERIVE_AVERAGE,
                   ) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets a derived composite stress/strain at element centroids or nodes.

        Parameters
        ----------
        result : str | int
            '11', '22', '12', '1z', '2z', 'theta', 'max_principal',
            'min_principal', 'abs_principal', 'von_mises', 'max_shear'
            (aliases: 'o11', 't12', 'e11', 'major', ...) or a raw column index
        itime : int; default=0
            the time/mode/load step index
        ply : str | int | tuple[int]; default='all'
            'all' or the ply id(s) to use (not 0-based indices)
        derivation : str | None; default='Absolute Max'
            how the selected plies are reduced to one value
            ('Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.')
            None: don't reduce; returns one column per selected ply
        element_id : (n,) int np.ndarray; default=None -> all
            subset of elements to use
        location : str; default='centroid'
            'centroid' : elemental values
            'node'     : centroidal values expanded to element nodes and combined
        nodal_combine : str; default='Mean'
            how element values at a node are combined (location='node')
        averaging_domain : str; default='All'
            Patran-style averaging domain for location='node':
            'All', 'By Property', 'By Material', 'By Element Type', 'None'
        geometry : ResultGeometry; default=None
            geometry providing connectivity/PID/MID; defaults to self.geometry
        averaging_method : str; default='Derive/Average'
            'Derive/Average' : derive invariant per element/ply, then average at nodes
            'Average/Derive' : average (11, 22, 12) tensor components per ply at nodes, then derive
                               (applies to angle/maxp/minp/abs_principal/max_shear/von_mises)

        Returns
        -------
        ids : (n,) or (n, 2) int np.ndarray
            element ids (centroid), node ids (node with averaging_domain='All'),
            or [node_id, domain_id] pairs (node with averaging_domain!='All')
        values : (n,) or (n, nply) float np.ndarray
            the values; (n, nply) if derivation is None

        Notes
        -----
        A ply id that no element has raises a ValueError.  Elements with
        fewer plies are NaN for the missing plies; the derivation ignores
        NaN, so each element is reduced over the selected plies it has.  An
        element with none of the selected plies gives NaN.
        """
        iresult = self._result_name(result)
        avg_method = normalize_averaging_method(averaging_method)
        iply = self._ply_index(ply)
        eids = self.element_id
        data = self.centroid_data[itime][:, iply, :]
        mask = self._element_mask(eids, element_id)
        if mask is not None:
            eids = eids[mask]
            data = data[mask, :, :]

        location = location.lower()
        if location in {'node', 'corner'} and (
                avg_method == AVERAGING_METHOD_AVERAGE_DERIVE and
                iresult in COMPOSITE_DERIVED_RESULTS):
            geom = self.geometry if geometry is None else geometry
            if geom is None:
                raise ValueError(
                    'geometry is required for composite nodal averaging; '
                    'pass geometry=ResultGeometry.from_bdf(bdf_model)')
            tensor = data[:, :, :3]  # (nelement, nply, 3): [11, 22, 12]
            exp_eids, exp_nids, exp_tensor = _expand_element_values_to_nodes(
                eids, tensor, geom)
            domain = normalize_averaging_domain(averaging_domain)
            if domain == AVERAGING_DOMAIN_ALL:
                ids, avg_tensor = combine_at_nodes(exp_nids, exp_tensor, nodal_combine)
            else:
                dids = _resolve_domain_ids(exp_eids, domain, geom)
                unids, udids, avg_tensor = combine_at_node_domains(
                    exp_nids, dids, exp_tensor, nodal_combine)
                ids = np.column_stack([unids, udids])
            values = _derive_2d(
                avg_tensor[..., 0], avg_tensor[..., 1], avg_tensor[..., 2],
                iresult, self.is_stress, self.is_von_mises,
                col_angle=5, col_max=6, col_min=7, col_vm=8)
            if derivation is not None:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', RuntimeWarning)
                    values = derive_layers(values, derivation, axis=1)
            return ids, values

        values = self._compute(data, iresult)
        if derivation is not None:
            # an element with none of the selected plies is all NaN -> NaN
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                values = derive_layers(values, derivation, axis=1)

        if location in {'centroid', 'element'}:
            return eids, values
        if location not in {'node', 'corner'}:
            raise ValueError(f'location={location!r} is not supported; allowed=[centroid, node]')

        geom = self.geometry if geometry is None else geometry
        if geom is None:
            raise ValueError(
                'geometry is required for composite nodal averaging; '
                'pass geometry=ResultGeometry.from_bdf(bdf_model)')
        exp_eids, exp_nids, exp_vals = _expand_element_values_to_nodes(
            eids, values, geom)
        domain = normalize_averaging_domain(averaging_domain)
        if domain == AVERAGING_DOMAIN_ALL:
            return combine_at_nodes(exp_nids, exp_vals, nodal_combine)
        dids = _resolve_domain_ids(exp_eids, domain, geom)
        unids, udids, combined = combine_at_node_domains(
            exp_nids, dids, exp_vals, nodal_combine)
        return np.column_stack([unids, udids]), combined


class ElementScalarData:
    """
    Centroidal element scalar data (e.g., Element Strain Energy, Kinetic Energy,
    Strain Energy Density) with optional Patran-style domain-aware nodal averaging.

    Example
    -------
    >>> ese = ElementEnergyData.from_op2(op2_model, subcase_id=1, bdf_model=bdf_model)
    >>> eids, val = ese.get_result('energy')
    >>> nid_pid, val = ese.get_result('density', location='node',
    ...                               nodal_combine='Mean',
    ...                               averaging_domain='By Property')
    """
    def __init__(self,
                 element_id: np.ndarray,
                 values: np.ndarray,
                 geometry: Optional[ResultGeometry]=None):
        """
        Parameters
        ----------
        element_id : (nelement,) int np.ndarray
            element ids corresponding to values
        values : (nelement,) or (ntime, nelement) float np.ndarray
            centroidal scalar value per element
        geometry : ResultGeometry; default=None
            element connectivity, PID, MID, and element type for nodal averaging
        """
        element_id = np.asarray(element_id, dtype='int64')
        values = np.asarray(values)
        if values.ndim == 1:
            assert len(values) == len(element_id), (len(values), len(element_id))
            values = values[np.newaxis, :]
        elif values.ndim == 2:
            assert values.shape[1] == len(element_id), (values.shape, len(element_id))
        else:
            raise ValueError(f'values.ndim={values.ndim}; expected 1 or 2')
        self.element_id = element_id
        self.centroid_data = values
        self.geometry = geometry

    @property
    def ntimes(self) -> int:
        return self.centroid_data.shape[0]

    def get_result(self,
                   itime: int=0,
                   location: str='centroid',
                   nodal_combine: str='Mean',
                   averaging_domain: str=AVERAGING_DOMAIN_ALL,
                   element_id: Optional[np.ndarray]=None,
                   geometry: Optional[ResultGeometry]=None,
                   ) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets centroidal or nodally-averaged element scalar values.

        Returns
        -------
        ids : (n,) or (n, 2) int np.ndarray
            element ids (centroid), node ids (node + 'All'), or
            [node_id, domain_id] pairs (node + domain != 'All')
        values : (n,) float np.ndarray
        """
        eids = self.element_id
        values = self.centroid_data[itime]
        if element_id is not None:
            mask = np.isin(eids, element_id)
            eids = eids[mask]
            values = values[mask]

        location = location.lower()
        if location in {'centroid', 'element'}:
            return eids, values
        if location not in {'node', 'corner'}:
            raise ValueError(f'location={location!r} is not supported; allowed=[centroid, node]')

        geom = self.geometry if geometry is None else geometry
        if geom is None:
            raise ValueError(
                'geometry is required for elemental->nodal averaging; '
                'pass geometry=ResultGeometry.from_bdf(bdf_model)')
        exp_eids, exp_nids, exp_vals = _expand_element_values_to_nodes(
            eids, values, geom)
        domain = normalize_averaging_domain(averaging_domain)
        if domain == AVERAGING_DOMAIN_ALL:
            return combine_at_nodes(exp_nids, exp_vals, nodal_combine)
        dids = _resolve_domain_ids(exp_eids, domain, geom)
        unids, udids, combined = combine_at_node_domains(
            exp_nids, dids, exp_vals, nodal_combine)
        return np.column_stack([unids, udids]), combined


ENERGY_RESULTS = {
    'energy': 0,
    'percent': 1,
    'density': 2,
}
_ENERGY_ALIASES = {
    'ese': 'energy',
    'strain_energy': 'energy',
    'kinetic_energy': 'energy',
    'percent_of_total': 'percent',
    'sed': 'density',
    'strain_energy_density': 'density',
    'energy_density': 'density',
}


def get_energy_cases(op2_model: OP2, key: int | tuple,
                     energy_type: str='strain') -> list[Any]:
    """
    Gets the real element strain/kinetic/unit-kinetic energy tables for a subcase.
    """
    energy_type = energy_type.lower()
    attr_map = {
        'strain': ('strain_energy', 'strain_energy'),
        'kinetic': ('kinetic_energy', 'kinetic_energy'),
        'unit_kinetic': ('unit_kinetic_energy', 'kinetic_energy'),
    }
    if energy_type not in attr_map:
        raise ValueError(f'energy_type={energy_type!r} not supported; allowed={list(attr_map)}')
    container_attr, suffix = attr_map[energy_type]
    container = getattr(op2_model.op2_results, container_attr)
    subcase_id = _subcase_id(key)
    cases = []
    for attr in dir(container):
        if not attr.endswith(f'_{suffix}'):
            continue
        res_dict = getattr(container, attr, None)
        if not isinstance(res_dict, dict):
            continue
        if key in res_dict:
            case = res_dict[key]
        else:
            matches = [v for k, v in res_dict.items() if _subcase_id(k) == subcase_id]
            if not matches:
                continue
            case = matches[0]
        if not case.is_complex:
            cases.append(case)
    return cases


class ElementEnergyData:
    """
    Element Strain Energy (ESE) / Kinetic Energy / Unit Kinetic Energy with
    Patran-style domain-aware nodal averaging.

    Example
    -------
    >>> ese = ElementEnergyData.from_op2(op2_model, subcase_id=1, bdf_model=bdf_model)
    >>> eids, val = ese.get_result('energy')
    >>> nids, val = ese.get_result('energy', location='node', nodal_combine='Mean')
    >>> nid_pid, val = ese.get_result('energy', location='node',
    ...                               nodal_combine='Mean',
    ...                               averaging_domain='By Property')
    """
    _results = ENERGY_RESULTS

    def __init__(self,
                 element_id: np.ndarray,
                 centroid_data: np.ndarray,
                 times: Optional[np.ndarray]=None,
                 geometry: Optional[ResultGeometry]=None):
        """
        Parameters
        ----------
        element_id : (nelement,) int np.ndarray
            sorted unique element ids
        centroid_data : (ntime, nelement, 3) float np.ndarray
            [energy, percent, density]
        times : (ntime,) np.ndarray; default=None
        geometry : ResultGeometry; default=None
        """
        element_id = np.asarray(element_id, dtype='int64')
        centroid_data = np.asarray(centroid_data)
        assert centroid_data.ndim == 3 and centroid_data.shape[2] == 3, centroid_data.shape
        assert centroid_data.shape[1] == len(element_id), (centroid_data.shape, len(element_id))
        self.element_id = element_id
        self.centroid_data = centroid_data
        self.times = np.arange(centroid_data.shape[0]) if times is None else times
        self.geometry = geometry

    @property
    def ntimes(self) -> int:
        return self.centroid_data.shape[0]

    @property
    def result_names(self) -> list[str]:
        return list(ENERGY_RESULTS)

    @classmethod
    def from_op2(cls, op2_model: OP2, subcase_id: int | tuple,
                 energy_type: str='strain',
                 bdf_model: Optional[BDF]=None,
                 geometry: Optional[ResultGeometry]=None,
                 element_id: Optional[np.ndarray]=None) -> ElementEnergyData:
        """
        Loads element strain/kinetic/unit-kinetic energy from an OP2.

        Parameters
        ----------
        op2_model : OP2
            the results
        subcase_id : int | tuple
            subcase id or full OP2 results key
        energy_type : str; default='strain'
            'strain', 'kinetic', or 'unit_kinetic'
        bdf_model : BDF; default=None
            optional BDF model to build ResultGeometry (for nodal averaging / domains)
        geometry : ResultGeometry; default=None
            pre-built ResultGeometry
        element_id : (n,) int np.ndarray; default=None -> all
            optional subset of element ids to keep
        """
        if geometry is None and bdf_model is not None:
            geometry = ResultGeometry.from_bdf(bdf_model)
        cases = get_energy_cases(op2_model, subcase_id, energy_type=energy_type)
        if len(cases) == 0:
            raise RuntimeError(
                f'no real {energy_type} energy results found for subcase={subcase_id}')

        ntimes = cases[0].data.shape[0]
        times = cases[0]._times
        # collect all unique element ids across all element-type tables
        all_eids_list = []
        per_case_slices = []
        for case in cases:
            eids_case = []
            for itime in range(ntimes):
                itotals = np.where(case.element[itime, :] == 100000000)[0]
                itotal = int(itotals[0]) if len(itotals) else case.element.shape[1]
                eids_t = case.element[itime, :itotal]
                eids_case.append((itotal, eids_t))
                all_eids_list.append(eids_t)
            per_case_slices.append((case, eids_case))

        all_eids = np.unique(np.hstack(all_eids_list)).astype('int64')
        if element_id is not None:
            all_eids = np.intersect1d(all_eids, np.asarray(element_id, dtype='int64'))

        dtype = cases[0].data.dtype
        centroid_data = np.full((ntimes, len(all_eids), 3), np.nan, dtype=dtype)
        for case, eids_case in per_case_slices:
            for itime, (itotal, eids_t) in enumerate(eids_case):
                if itotal == 0:
                    continue
                idx = np.searchsorted(all_eids, eids_t)
                valid = (idx < len(all_eids)) & (all_eids[np.minimum(idx, len(all_eids) - 1)] == eids_t)
                if np.any(valid):
                    centroid_data[itime, idx[valid], :] = case.data[itime, :itotal, :][valid, :]

        return cls(all_eids, centroid_data, times=times, geometry=geometry)

    def _result_col(self, result: str | int) -> int:
        if isinstance(result, (int, np.integer)):
            col = int(result)
            if 0 <= col < 3:
                return col
            raise ValueError(f'result={result!r} out of range [0, 2]')
        key = _ENERGY_ALIASES.get(result.lower(), result.lower())
        if key in ENERGY_RESULTS:
            return ENERGY_RESULTS[key]
        raise ValueError(f'result={result!r} is not supported; allowed={list(ENERGY_RESULTS)}')

    def get_result(self, result: str | int='energy',
                   itime: int=0,
                   location: str='centroid',
                   nodal_combine: str='Mean',
                   averaging_domain: str=AVERAGING_DOMAIN_ALL,
                   element_id: Optional[np.ndarray]=None,
                   geometry: Optional[ResultGeometry]=None,
                   ) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets centroidal or nodally-averaged element energy / percent / density.

        Parameters
        ----------
        result : str | int; default='energy'
            'energy' (or 'ese'), 'percent', 'density' (or 'sed'), or 0/1/2
        itime : int; default=0
            time/mode/load step index
        location : str; default='centroid'
            'centroid' or 'node'
        nodal_combine : str; default='Mean'
            'Absolute Max', 'Mean', 'Max', 'Min', 'Difference', 'Std. Dev.'
        averaging_domain : str; default='All'
            Patran-style averaging domain for location='node':
            'All', 'By Property', 'By Material', 'By Element Type', 'None'
        element_id : (n,) int np.ndarray; default=None -> all
            optional subset of elements
        geometry : ResultGeometry; default=None
            defaults to self.geometry

        Returns
        -------
        ids : (n,) or (n, 2) int np.ndarray
            element ids (centroid), node ids (node + 'All'), or
            [node_id, domain_id] pairs (node + domain != 'All')
        values : (n,) float np.ndarray
        """
        col = self._result_col(result)
        geom = self.geometry if geometry is None else geometry
        scalar = ElementScalarData(self.element_id, self.centroid_data[itime, :, col],
                                   geometry=geom)
        return scalar.get_result(
            itime=0, location=location, nodal_combine=nodal_combine,
            averaging_domain=averaging_domain, element_id=element_id,
            geometry=geom)


def curvature_to_fiber_data(data: np.ndarray, z: np.ndarray,
                             is_von_mises: bool) -> np.ndarray:
    """
    Converts STRAIN(STRCUR) data to STRAIN(FIBER) data.

    Parameters
    ----------
    data : (ntime, n, 2, 8) float np.ndarray
        [membrane/curvature, (fiber_curvature, exx, eyy, exy, angle, emax, emin, evm/max_shear)]
    z : (n, 2) float np.ndarray
        the bottom/top fiber distances
    is_von_mises : bool
        the last column is von Mises (True) or max shear (False)

    Returns
    -------
    fiber_data : (ntime, n, 2, 8) float np.ndarray
        [bottom/top, (fiber_distance, exx, eyy, exy, angle, emax, emin, evm/max_shear)]

    Notes
    -----
    strain(z) = membrane - z * curvature (validated against NX 2412)
    """
    ntime, n, nlayer, nresult = data.shape
    assert nlayer == 2 and nresult == 8, data.shape
    membrane = data[:, :, 0, 1:4].astype('float64')   # (ntime, n, 3)
    curvature = data[:, :, 1, 1:4].astype('float64')
    fiber_data = np.zeros(data.shape, dtype='float64')
    for ilayer in range(2):
        zi = z[np.newaxis, :, ilayer, np.newaxis]     # (1, n, 1)
        strain = membrane - zi * curvature
        exx, eyy, exy = strain[..., 0], strain[..., 1], strain[..., 2]
        emax, emin = principal_2d(exx, eyy, exy, is_stress=False)
        out = fiber_data[:, :, ilayer, :]
        out[..., 0] = z[np.newaxis, :, ilayer]
        out[..., 1:4] = strain
        # engineering shear strain -> tan(2 theta) = exy / (exx - eyy)
        out[..., 4] = np.degrees(0.5 * np.arctan2(exy, exx - eyy))
        out[..., 5] = emax
        out[..., 6] = emin
        if is_von_mises:
            out[..., 7] = von_mises_2d(exx, eyy, exy, is_stress=False)
        else:
            out[..., 7] = max_shear(emax, emin, is_stress=False)
    return fiber_data.astype(data.dtype)


def get_plate_fiber_distances(bdf_model: BDF,
                              element_id: np.ndarray,
                              element_node: np.ndarray,
                              is_corner_output: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the bottom/top fiber distances used by Nastran for plate output.

    Parameters
    ----------
    bdf_model : BDF
        the model (PSHELL properties)
    element_id : (nelement,) int np.ndarray
        the centroid element ids
    element_node : (nelement_node, 2) int np.ndarray
        the [eid, nid] corner rows
    is_corner_output : (nelement_node,) bool np.ndarray
        False: the corner row is a copy of the centroid (uses the centroid z)

    Returns
    -------
    z_centroid : (nelement, 2) float np.ndarray
    z_node : (nelement_node, 2) float np.ndarray

    Notes
    -----
    Validated against NX 2412:
     - PSHELL Z1/Z2 are used if given
     - blank Z1/Z2 -> -t/2, t/2 where t is the local thickness: the corner
       thickness (T1-T4) at a corner and the mean corner thickness at the
       centroid; blank Ti -> PSHELL T
     - ZOFFS doesn't change the fiber distances

    pyNastran fills a blank Z1/Z2 with -T/2, T/2 when the PSHELL is read, so
    an explicit Z1=-T/2, Z2=T/2 is treated as blank.  That's only different
    when the element has corner thicknesses.

    TODO: not validated: TFLAG=1 (Ti = Ti * T), explicit Z1/Z2 with corner
          thicknesses, CQUAD8/CTRIA6/CQUADR/CTRIAR; PCOMP is not supported
    """
    def element_z(eid: int) -> tuple[np.ndarray, dict[int, np.ndarray]]:
        elem = bdf_model.elements[eid]
        prop = bdf_model.properties[elem.pid]
        if prop.type != 'PSHELL':
            raise NotImplementedError(f'fiber distances for eid={eid} with {prop.type}')
        t = prop.t
        ncorner = _NCORNER[elem.type]
        node_ids = elem.node_ids[:ncorner]
        thicknesses = []
        for icorner in range(ncorner):
            ti = getattr(elem, f'T{icorner+1}')
            if ti is None:
                ti = t
            elif elem.tflag == 1:
                ti = ti * t
            thicknesses.append(ti)
        thicknesses = np.array(thicknesses, dtype='float64')
        is_default = (t is not None and np.isclose(prop.z1, -t / 2) and np.isclose(prop.z2, t / 2))
        if is_default:
            tmean = thicknesses.mean()
            zc = np.array([-tmean / 2, tmean / 2])
            znodes = {nid: np.array([-ti / 2, ti / 2]) for nid, ti in zip(node_ids, thicknesses)}
        else:
            zc = np.array([prop.z1, prop.z2], dtype='float64')
            znodes = {nid: zc for nid in node_ids}
        return zc, znodes

    cache = {}
    z_centroid = np.zeros((len(element_id), 2), dtype='float64')
    for i, eid in enumerate(element_id.tolist()):
        cache[eid] = element_z(eid)
        z_centroid[i] = cache[eid][0]

    z_node = np.zeros((len(element_node), 2), dtype='float64')
    for i, ((eid, nid), is_corner) in enumerate(zip(element_node.tolist(), is_corner_output)):
        zc, znodes = cache[eid]
        z_node[i] = znodes[nid] if is_corner else zc
    return z_centroid, z_node


def setup_composite_data(cases: list[RealCompositePlateArray],
                         all_element_id: Optional[np.ndarray]=None,
                         ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Stacks the composite results into an (element, ply) grid.

    Returns
    -------
    element_id : (nelement,) int np.ndarray
        the sorted element ids
    ply_id : (nply,) int np.ndarray
        the sorted unique ply ids
    data : (ntime, nelement, nply, nresult) float np.ndarray
        NaN where an element doesn't have that ply

    Notes
    -----
    Unlike femutils.utils.pivot_table, this doesn't assume element_layer
    is sorted, so stacked CTRIA3/CQUAD4 results are safe.
    """
    element_layer = np.vstack([case.element_layer for case in cases])
    data = np.hstack([case.data for case in cases])
    if all_element_id is not None:
        mask = np.isin(element_layer[:, 0], all_element_id)
        element_layer = element_layer[mask, :]
        data = data[:, mask, :]
    if len(element_layer) == 0:
        raise IndexError('no composite elements found')
    element_id, ieid = np.unique(element_layer[:, 0], return_inverse=True)
    ply_id, iply = np.unique(element_layer[:, 1], return_inverse=True)
    ntime, unused_nrow, nresult = data.shape
    data2 = np.full((ntime, len(element_id), len(ply_id), nresult), np.nan, dtype=data.dtype)
    data2[:, ieid, iply, :] = data
    return element_id, ply_id, data2


def setup_plate_centroid_node_data(cases: list[RealPlateArray],
                                   geometry: Optional[ResultGeometry],
                                   all_element_id: Optional[np.ndarray]=None,
                                   ) -> tuple[np.ndarray, np.ndarray,
                                              np.ndarray, np.ndarray, np.ndarray]:
    """
    Splits the plate results into centroidal and corner data.

    Parameters
    ----------
    cases : list[RealPlateArray]
        the plate results
    geometry : ResultGeometry | None
        the connectivity; needed for centroidal-only output (e.g., CTRIA3)
    all_element_id : (nelement_all,) int array; default=None -> all
        the element ids to keep

    Returns
    -------
    centroid_eids : (nelement, ) int array
        the element ids
    centroid_data : (ntime, nelement, nlayer, nresult) float array
        nlayer = 2
    element_node : (nelement_node, 2) int array
        [eid, nid] for each corner; the centroid rows are removed
    node_data : (ntime, nelement_node, nlayer, nresult) float array
    is_corner_output : (nelement_node, ) bool array
        True: Nastran corner output (BILIN)
        False: the centroidal value copied to the corner

    Notes
    -----
    Centroidal-only output (CTRIA3 or CQUAD4 without BILIN) is spoofed as
    corner data by using the centroidal value at each corner node.  Only
    the corner nodes (3 for trias, 4 for quads) are used.
    """
    centroid_elements_list = []
    centroid_data_list = []
    element_node_list = []
    node_data_list = []
    is_corner_list = []
    nlayer = 2
    for case in cases:
        ntime, nelement_nnode_nlayer, nresult = case.data.shape
        if case.is_bilinear():
            nnode = case.nnodes_per_element
            nelement = len(case.element_node) // (nlayer * nnode)
            eids_og = case.element_node[0::nlayer*nnode, 0]
            if all_element_id is None:
                eids, nelement_filtered, is_filter = eids_og, nelement, False
            else:
                eids, ieid_filter, nelement_filtered, is_filter = filter_ids(all_element_id, eids_og)
            if nelement_filtered == 0:
                continue

            # [nelement, nnode, nlayer, 2]; the layers have the same (eid, nid)
            element_node_4d = case.element_node.reshape(nelement, nnode, nlayer, 2)
            data_5d = case.data.reshape(ntime, nelement, nnode, nlayer, nresult)
            if is_filter:
                element_node_4d = element_node_4d[ieid_filter, ...]
                data_5d = data_5d[:, ieid_filter, ...]
            element_nodei = element_node_4d[:, 1:, 0, :].reshape(nelement_filtered*(nnode-1), 2)
            centroid_datai = data_5d[:, :, 0, :, :].copy()
            node_datai = data_5d[:, :, 1:, :, :].reshape(
                ntime, nelement_filtered*(nnode-1), nlayer, nresult)
        else:
            # centroidal-only output
            nelement = nelement_nnode_nlayer // nlayer
            eids_og = case.element_node[::nlayer, 0]
            if all_element_id is None:
                eids, nelement_filtered, is_filter = eids_og, nelement, False
            else:
                eids, ieid_filter, nelement_filtered, is_filter = filter_ids(all_element_id, eids_og)
            if nelement_filtered == 0:
                continue
            centroid_datai = case.data.reshape(ntime, nelement, nlayer, nresult)
            if is_filter:
                centroid_datai = centroid_datai[:, ieid_filter, :, :]
            centroid_datai = centroid_datai.copy()

            if geometry is None:
                # no connectivity -> no nodal results for this element type
                element_nodei = np.zeros((0, 2), dtype=case.element_node.dtype)
                node_datai = np.zeros((ntime, 0, nlayer, nresult), dtype=case.data.dtype)
            else:
                ncorner = _NCORNER.get(case.element_name)
                if ncorner is None:
                    # unknown name -> all the nodes of the first element
                    ielement = geometry.element_index(eids[:1])[0]
                    ncorner = int(geometry.element_node_offset[ielement + 1] -
                                  geometry.element_node_offset[ielement])
                nids = geometry.element_nodes(eids, np.full(len(eids), ncorner))
                element_nodei = np.column_stack([np.repeat(eids, ncorner), nids.ravel()])
                node_datai = np.repeat(centroid_datai, ncorner, axis=1)

        centroid_elements_list.append(eids)
        centroid_data_list.append(centroid_datai)
        element_node_list.append(element_nodei)
        node_data_list.append(node_datai)
        is_corner_list.append(np.full(len(element_nodei), case.is_bilinear()))

    if len(centroid_elements_list) == 0:
        raise IndexError('no plate elements found')
    centroid_eids = np.hstack(centroid_elements_list)
    centroid_data = np.hstack(centroid_data_list)
    element_node = np.vstack(element_node_list)
    node_data = np.hstack(node_data_list)
    is_corner_output = np.hstack(is_corner_list)
    return centroid_eids, centroid_data, element_node, node_data, is_corner_output


def setup_solid_centroid_node_data(cases: list[RealSolidArray],
                                   all_element_id: Optional[np.ndarray]=None,
                                   ) -> tuple[np.ndarray, np.ndarray,
                                              np.ndarray, np.ndarray]:
    """
    Splits the solid results into centroidal and corner data.

    Returns
    -------
    centroid_eids : (nelement, ) int array
    centroid_data : (ntime, nelement, nresult) float array
    element_node : (nelement_node, 2) int array
        [eid, nid] for each corner; the centroid rows are removed
    node_data : (ntime, nelement_node, nresult) float array
    """
    centroid_data_list = []
    centroid_elements_list = []
    node_data_list = []
    element_node_list = []
    for case in cases:
        ntime, unused_nelement_nnode, nresult = case.data.shape
        nnode = case.nnodes_per_element
        if nnode == 1:
            # TODO: centroidal-only solid output
            raise NotImplementedError('centroidal solid elements')
        nelement = len(case.element_node) // nnode
        eids_og = case.element_node[0::nnode, 0]
        if all_element_id is None:
            nelement_filtered, is_filter = nelement, False
        else:
            unused_eids, ifilter, nelement_filtered, is_filter = filter_ids(all_element_id, eids_og)
        if nelement_filtered == 0:
            continue
        element_node_3d = case.element_node.reshape(nelement, nnode, 2)
        data = case.data.reshape(ntime, nelement, nnode, nresult)
        if is_filter:
            element_node_3d = element_node_3d[ifilter, :, :]
            data = data[:, ifilter, :, :]
        nnodal_node = nelement_filtered * (nnode - 1)
        centroid_elements_list.append(element_node_3d[:, 0, 0])
        centroid_data_list.append(data[:, :, 0, :].copy())
        element_node_list.append(element_node_3d[:, 1:, :].reshape(nnodal_node, 2))
        node_data_list.append(data[:, :, 1:, :].reshape(ntime, nnodal_node, nresult))

    if len(centroid_elements_list) == 0:
        raise IndexError('no solid elements found')
    centroid_eids = np.hstack(centroid_elements_list)
    centroid_data = np.hstack(centroid_data_list)
    element_node = np.vstack(element_node_list)
    node_data = np.hstack(node_data_list)
    return centroid_eids, centroid_data, element_node, node_data


def _get_plate_ncorner(cases: list[RealPlateArray], element_id: np.ndarray) -> np.ndarray:
    """gets the number of corners (3/4) for each element in element_id"""
    ncorner = np.zeros(len(element_id), dtype='int32')
    for case in cases:
        eids = np.unique(case.element_node[:, 0])
        ncorner[np.isin(element_id, eids)] = PLATE_NCORNER_BY_ELEMENT_TYPE[case.element_type]
    assert ncorner.min() > 0, 'unknown plate element type'
    return ncorner


def _index_of(ids: np.ndarray, values: np.ndarray) -> np.ndarray:
    """index of each value in an unsorted array of unique ids"""
    isort = np.argsort(ids)
    return isort[np.searchsorted(ids, values, sorter=isort)]


def _transform_solid_to_axes(data: np.ndarray, geometry: ResultGeometry,
                             target_axes: np.ndarray, target_valid: np.ndarray,
                             row_eids: np.ndarray, row_xyz: np.ndarray,
                             is_stress: bool) -> np.ndarray:
    """helper for SolidStressStrainData.transform_to_coord"""
    material_axes, is_valid = get_solid_material_axes(geometry, row_eids, row_xyz)
    valid = is_valid & target_valid
    data2 = transform_solid_stress_data(
        data, material_axes, target_axes, is_stress)
    if not valid.all():
        warnings.warn('solid element frame is unavailable for some elements')
        data2[:, ~valid, :6] = np.nan
    return data2


def _transform_solid(data: np.ndarray, geometry: ResultGeometry, coord,
                     row_eids: np.ndarray, row_xyz: np.ndarray,
                     is_stress: bool) -> np.ndarray:
    """helper for SolidStressStrainData.transform_to_coord"""
    target_axes = get_coord_axes(coord, row_xyz)
    target_valid = np.ones(len(row_eids), dtype='bool')
    return _transform_solid_to_axes(
        data, geometry, target_axes, target_valid, row_eids, row_xyz, is_stress)
