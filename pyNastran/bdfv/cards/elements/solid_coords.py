"""Vectorized element and material coordinate systems for solid elements.

Reference: Nastran Quick Reference Guide (CHEXA, CPENTA, CTETRA element descriptions)
"""
from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np

if TYPE_CHECKING:
    from pyNastran.bdfv.bdf import BDF


# Linear combination weight matrices mapping element corner nodes (nnode_base, N, 3)
# to (centroid, xe_unnorm, v_unnorm) via a single BLAS dgemm: W @ b.reshape(nnode, -1).
_W_CHEXA = np.array([
    [0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125],
    [-1.0,   1.0,   1.0,  -1.0,  -1.0,   1.0,   1.0,  -1.0 ],
    [-1.0,  -1.0,   1.0,   1.0,  -1.0,  -1.0,   1.0,   1.0 ],
], dtype=np.float64)

_W_CPENTA = np.array([
    [1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0],
    [-2.0,       1.0,       1.0,      -2.0,       1.0,       1.0     ],
    [ 0.0,      -1.0,       1.0,       0.0,      -1.0,       1.0     ],
], dtype=np.float64)

_W_CTETRA = np.array([
    [0.25, 0.25, 0.25, 0.25],
    [-3.0,  1.0,  1.0,  1.0],
    [ 0.0, -1.0,  1.0,  0.0],
], dtype=np.float64)

_W_CPYRAM = np.array([
    [0.2,  0.2,  0.2,  0.2, 0.2],
    [-1.0, 1.0,  1.0, -1.0, 0.0],
    [-1.0,-1.0, -1.0, -1.0, 4.0],
], dtype=np.float64)


def _cross3(a: np.ndarray, b: np.ndarray, out: np.ndarray | None = None) -> np.ndarray:
    """Fast 3D cross product for (N, 3) arrays without np.cross dispatch overhead."""
    if out is None:
        out = np.empty_like(a)
    ax, ay, az = a[:, 0], a[:, 1], a[:, 2]
    bx, by, bz = b[:, 0], b[:, 1], b[:, 2]
    np.multiply(ay, bz, out=out[:, 0])
    out[:, 0] -= az * by
    np.multiply(az, bx, out=out[:, 1])
    out[:, 1] -= ax * bz
    np.multiply(ax, by, out=out[:, 2])
    out[:, 2] -= ay * bx
    return out


def _normalize_inplace(a: np.ndarray) -> np.ndarray:
    """Normalize (N, 3) array rows in-place using einsum + reciprocal multiply."""
    inv = np.einsum('ij,ij->i', a, a)
    np.sqrt(inv, out=inv)
    np.reciprocal(inv, out=inv)
    a *= inv[:, np.newaxis]
    return a


def _is_contiguous_ids(ids: np.ndarray) -> bool:
    """Return True if a sorted 1D ID array is strictly contiguous (step == 1)."""
    n = ids.size
    if n == 0:
        return False
    if int(ids[-1]) - int(ids[0]) != n - 1:
        return False
    if n <= 1:
        return True
    return bool(np.all(ids[1:] > ids[:-1]))


def _node_indices_T(nid: np.ndarray, nodes: np.ndarray) -> np.ndarray:
    """Map (N, nnode) node IDs to transposed contiguous (nnode, N) grid indices."""
    nodes_T = np.ascontiguousarray(nodes.T)
    if _is_contiguous_ids(nid):
        if nodes_T.dtype == nid.dtype and not np.shares_memory(nodes_T, nodes):
            nodes_T -= nid[0]
            return nodes_T
        return nodes_T - nid[0]
    return np.searchsorted(nid, nodes_T)


def _finalize_axes(
        centroid: np.ndarray,
        xe: np.ndarray,
        v: np.ndarray,
        is_pyram: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Orthonormalize (xe, v) into (centroid, xe, ye, ze), reusing v's buffer."""
    _normalize_inplace(xe)
    if is_pyram:
        # xe x (v x xe) = v - (v . xe) * xe since |xe| == 1
        dot = np.einsum('ij,ij->i', v, xe)
        v -= dot[:, np.newaxis] * xe
        ze = v
        _normalize_inplace(ze)
        ye = _cross3(ze, xe)
    else:
        ze = _cross3(xe, v)
        _normalize_inplace(ze)
        # ze and xe are already orthonormal unit vectors, so |ze x xe| == 1
        ye = _cross3(ze, xe, out=v)
    return centroid, xe, ye, ze


def _solid_element_coordinate_system_from_nodes(
        xyz: np.ndarray,
        nid: np.ndarray,
        base_nodes: np.ndarray,
        weights: np.ndarray,
        is_pyram: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute (centroid, xe, ye, ze) directly from grid xyz and element base_nodes."""
    n = base_nodes.shape[0]
    fdtype = xyz.dtype if np.issubdtype(xyz.dtype, np.floating) else np.float64
    if n == 0:
        empty = np.empty((0, 3), dtype=fdtype)
        return empty, empty.copy(), empty.copy(), empty.copy()

    inode_T = _node_indices_T(nid, base_nodes)
    b = np.take(xyz, inode_T, axis=0)  # (nnode_base, n, 3) C-contiguous
    w = weights if fdtype == np.float64 else weights.astype(fdtype)
    cv = (w @ b.reshape(w.shape[1], -1)).reshape(3, n, 3)
    return _finalize_axes(cv[0], cv[1], cv[2], is_pyram=is_pyram)


def _solid_centroid_from_nodes(
        xyz: np.ndarray,
        nid: np.ndarray,
        base_nodes: np.ndarray,
        weights: np.ndarray,
) -> np.ndarray:
    """Compute element centroids (N, 3) directly from grid xyz and element base_nodes."""
    n = base_nodes.shape[0]
    fdtype = xyz.dtype if np.issubdtype(xyz.dtype, np.floating) else np.float64
    if n == 0:
        return np.empty((0, 3), dtype=fdtype)

    inode_T = _node_indices_T(nid, base_nodes)
    b = np.take(xyz, inode_T, axis=0)
    w0 = weights[0:1] if fdtype == np.float64 else weights[0:1].astype(fdtype)
    return (w0 @ b.reshape(w0.shape[1], -1)).reshape(n, 3)


def chexa_element_coordinate_system(
        n1: np.ndarray, n2: np.ndarray, n3: np.ndarray, n4: np.ndarray,
        n5: np.ndarray, n6: np.ndarray, n7: np.ndarray, n8: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute the element coordinate system for CHEXA elements.

    Returns (centroid, xe, ye, ze) where each is (nelements, 3).
    xe is along the 1-2/4-3/5-6/8-7 face direction.
    """
    n15 = n1 + n5
    n26 = n2 + n6
    n37 = n3 + n7
    n48 = n4 + n8

    s_xpos = n26 + n37
    s_xneg = n15 + n48

    centroid = s_xpos + s_xneg
    centroid *= 0.125

    xe = s_xpos
    xe -= s_xneg

    v = n37
    v += n48
    v -= n15
    v -= n26
    return _finalize_axes(centroid, xe, v)


def cpenta_element_coordinate_system(
        n1: np.ndarray, n2: np.ndarray, n3: np.ndarray,
        n4: np.ndarray, n5: np.ndarray, n6: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute the element coordinate system for CPENTA elements.

    Returns (centroid, xe, ye, ze) where each is (nelements, 3).
    """
    n14 = n1 + n4
    n25 = n2 + n5
    n36 = n3 + n6

    s2356 = n25 + n36
    centroid = n14 + s2356
    centroid *= (1.0 / 6.0)

    xe = s2356
    xe -= n14
    xe -= n14

    v = n36
    v -= n25
    return _finalize_axes(centroid, xe, v)


def ctetra_element_coordinate_system(
        n1: np.ndarray, n2: np.ndarray,
        n3: np.ndarray, n4: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute the element coordinate system for CTETRA elements.

    Returns (centroid, xe, ye, ze) where each is (nelements, 3).
    """
    s234 = n2 + n3
    s234 += n4

    centroid = s234 + n1
    centroid *= 0.25

    xe = s234
    xe -= 3.0 * n1

    v = n3 - n2
    return _finalize_axes(centroid, xe, v)


def cpyram_element_coordinate_system(
        n1: np.ndarray, n2: np.ndarray, n3: np.ndarray,
        n4: np.ndarray, n5: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute the element coordinate system for CPYRAM elements.

    Returns (centroid, xe, ye, ze) where each is (nelements, 3).
    xe is along the 1-2/4-3 direction, ze from base toward apex.
    """
    n14 = n1 + n4
    n23 = n2 + n3
    s1234 = n14 + n23

    centroid = s1234 + n5
    centroid *= 0.2

    xe = n23
    xe -= n14

    v = 4.0 * n5
    v -= s1234
    return _finalize_axes(centroid, xe, v, is_pyram=True)


def _lookup_psolid_cordm(
        model: BDF,
        property_id: np.ndarray,
) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    """Resolve PSOLID CORDM > 0 property indices and mask for each element.

    Returns (iprop, has_cordm, prop_cordm, prop_has_cordm), or all None when
    no elements have CORDM > 0.
    """
    psolid = model.psolid
    if psolid.n == 0 or len(property_id) == 0:
        return None, None, None, None

    prop_cordm = psolid.coord_id
    prop_has_cordm = prop_cordm > 0
    if not np.any(prop_has_cordm):
        return None, None, None, None

    pid_arr = psolid.property_id
    if psolid.n == 1:
        has_cordm = (property_id == pid_arr[0])
        if not np.any(has_cordm):
            return None, None, None, None
        iprop = np.zeros(len(property_id), dtype=np.intp)
        return iprop, has_cordm, prop_cordm, prop_has_cordm

    if _is_contiguous_ids(pid_arr):
        iprop = property_id - pid_arr[0]
        valid = (iprop >= 0) & (iprop < psolid.n)
        np.clip(iprop, 0, psolid.n - 1, out=iprop)
    else:
        iprop = np.searchsorted(pid_arr, property_id)
        np.clip(iprop, 0, psolid.n - 1, out=iprop)
        valid = (pid_arr[iprop] == property_id)

    has_cordm = valid & prop_has_cordm[iprop]
    if not np.any(has_cordm):
        return None, None, None, None
    return iprop, has_cordm, prop_cordm, prop_has_cordm


def _build_prop_axes(
        model: BDF,
        prop_cordm: np.ndarray,
        prop_has_cordm: np.ndarray,
        dtype: np.dtype,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build (nprop, 3) material axis lookup tables for PSOLIDs with CORDM > 0."""
    nprop = len(prop_cordm)
    coord_map = model.coord.xyz_to_global_transform
    prop_x = np.empty((nprop, 3), dtype=dtype)
    prop_y = np.empty((nprop, 3), dtype=dtype)
    prop_z = np.empty((nprop, 3), dtype=dtype)
    for i_prop in np.flatnonzero(prop_has_cordm):
        T = coord_map[int(prop_cordm[i_prop])]
        prop_x[i_prop] = T[0, :]
        prop_y[i_prop] = T[1, :]
        prop_z[i_prop] = T[2, :]
    return prop_x, prop_y, prop_z


def solid_material_coordinate_system(
        model: BDF,
        element_id: np.ndarray,
        property_id: np.ndarray,
        centroid: np.ndarray,
        xe: np.ndarray,
        ye: np.ndarray,
        ze: np.ndarray,
        inplace: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Transform element coordinate system to material coordinate system
    based on PSOLID CORDM field.

    CORDM values:
        -1: use basic coordinate system (default for blank)
         0: use basic coordinate system
        >0: use referenced CORDx coordinate system

    Returns (xm, ym, zm) in global coordinates, each (nelements, 3).
    When CORDM specifies a coordinate system, the material axes are the
    axes of that system evaluated at the element centroid.
    When CORDM is 0 or -1, the element coordinate system IS the material system.
    """
    iprop, has_cordm, prop_cordm, prop_has_cordm = _lookup_psolid_cordm(model, property_id)
    if has_cordm is None:
        if inplace:
            return xe, ye, ze
        return xe.copy(), ye.copy(), ze.copy()

    if len(prop_cordm) == 1:
        T = model.coord.xyz_to_global_transform[int(prop_cordm[0])]
        if np.all(has_cordm):
            xm = np.empty_like(xe)
            ym = np.empty_like(ye)
            zm = np.empty_like(ze)
            xm[:] = T[0, :]
            ym[:] = T[1, :]
            zm[:] = T[2, :]
            return xm, ym, zm
        xm = xe if inplace else xe.copy()
        ym = ye if inplace else ye.copy()
        zm = ze if inplace else ze.copy()
        xm[has_cordm] = T[0, :]
        ym[has_cordm] = T[1, :]
        zm[has_cordm] = T[2, :]
        return xm, ym, zm

    prop_x, prop_y, prop_z = _build_prop_axes(model, prop_cordm, prop_has_cordm, xe.dtype)

    if np.all(has_cordm):
        return prop_x[iprop], prop_y[iprop], prop_z[iprop]

    xm = xe if inplace else xe.copy()
    ym = ye if inplace else ye.copy()
    zm = ze if inplace else ze.copy()
    ip = iprop[has_cordm]
    xm[has_cordm] = prop_x[ip]
    ym[has_cordm] = prop_y[ip]
    zm[has_cordm] = prop_z[ip]
    return xm, ym, zm


def _solid_material_coordinate_system_from_nodes(
        model: BDF,
        element_id: np.ndarray,
        property_id: np.ndarray,
        base_nodes: np.ndarray,
        weights: np.ndarray,
        is_pyram: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute (centroid, xm, ym, zm) directly, skipping element axes when all CORDM > 0."""
    xyz = model.grid.xyz_cid0()
    nid = model.grid.node_id
    iprop, has_cordm, prop_cordm, prop_has_cordm = _lookup_psolid_cordm(model, property_id)

    if has_cordm is None:
        return _solid_element_coordinate_system_from_nodes(
            xyz, nid, base_nodes, weights, is_pyram=is_pyram)

    if np.all(has_cordm):
        centroid = _solid_centroid_from_nodes(xyz, nid, base_nodes, weights)
        fdtype = centroid.dtype
        if len(prop_cordm) == 1:
            T = model.coord.xyz_to_global_transform[int(prop_cordm[0])]
            n = len(property_id)
            xm = np.empty((n, 3), dtype=fdtype)
            ym = np.empty((n, 3), dtype=fdtype)
            zm = np.empty((n, 3), dtype=fdtype)
            xm[:] = T[0, :]
            ym[:] = T[1, :]
            zm[:] = T[2, :]
            return centroid, xm, ym, zm
        prop_x, prop_y, prop_z = _build_prop_axes(model, prop_cordm, prop_has_cordm, fdtype)
        return centroid, prop_x[iprop], prop_y[iprop], prop_z[iprop]

    centroid, xe, ye, ze = _solid_element_coordinate_system_from_nodes(
        xyz, nid, base_nodes, weights, is_pyram=is_pyram)
    if len(prop_cordm) == 1:
        T = model.coord.xyz_to_global_transform[int(prop_cordm[0])]
        xe[has_cordm] = T[0, :]
        ye[has_cordm] = T[1, :]
        ze[has_cordm] = T[2, :]
        return centroid, xe, ye, ze

    prop_x, prop_y, prop_z = _build_prop_axes(model, prop_cordm, prop_has_cordm, xe.dtype)
    ip = iprop[has_cordm]
    xe[has_cordm] = prop_x[ip]
    ye[has_cordm] = prop_y[ip]
    ze[has_cordm] = prop_z[ip]
    return centroid, xe, ye, ze
