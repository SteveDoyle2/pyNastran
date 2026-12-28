from __future__ import annotations
import warnings
from typing import TYPE_CHECKING
import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    #from pyNastran.bdfv.bdf import BDF
    #from pyNastran.bdf.cards.materials import MAT1, MAT8
    from pyNastran.bdfv.cards.grid import GRID


Quality = tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray,
                np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray,
                np.ndarray, np.ndarray, np.ndarray]


def _cross3(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cross product returning separate x,y,z components (avoids column_stack)."""
    return (a[:, 1]*b[:, 2] - a[:, 2]*b[:, 1],
            a[:, 2]*b[:, 0] - a[:, 0]*b[:, 2],
            a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0])


def _norm3(cx: np.ndarray, cy: np.ndarray, cz: np.ndarray) -> np.ndarray:
    """Norm of vector given as separate x,y,z components."""
    return np.sqrt(cx*cx + cy*cy + cz*cz)


def _cross_norm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """||a x b|| without allocating the full cross product array."""
    cx, cy, cz = _cross3(a, b)
    return _norm3(cx, cy, cz)


def _vec_norm(v: np.ndarray) -> np.ndarray:
    """Row-wise norm of (n,3) array — 2x faster than np.linalg.norm(axis=1)."""
    return np.sqrt(np.einsum('ij,ij->i', v, v))


def _dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Row-wise dot product of (n,3) arrays."""
    return np.einsum('ij,ij->i', a, b)


def _fast_searchsorted(nid: np.ndarray, nodes: np.ndarray) -> np.ndarray:
    """Map node IDs to indices; fast path when nid = 1..N (contiguous)."""
    n = len(nid)
    if n > 0 and nid[0] == 1 and nid[-1] == n:
        # Contiguous 1-based IDs — direct index
        inode = nodes - 1
    else:
        inode = np.searchsorted(nid, nodes)
        assert np.array_equal(nid[inode], nodes)
    return inode


def tri_quality_nodes(grid: GRID, nodes: np.ndarray) -> Quality:
    """
    gets the quality metrics for a tri

    area, max_skew, aspect_ratio, min_theta, max_theta, dideal_theta, min_edge_length
    """
    xyz = grid.xyz_cid0()
    nid = grid.node_id
    inode = _fast_searchsorted(nid, nodes)
    return tri_quality_xyz(xyz, inode)

def tri_quality_xyz(xyz: np.ndarray, inode: np.ndarray) -> Quality:
    """
    gets the quality metrics for a tri

    area, max_skew, aspect_ratio, min_theta, max_theta, dideal_theta, min_edge_length
    """
    nelements, nnodes = inode.shape
    assert nnodes == 3, inode.shape
    in1 = inode[:, 0]
    in2 = inode[:, 1]
    in3 = inode[:, 2]
    p1 = xyz[in1, :]
    p2 = xyz[in2, :]
    p3 = xyz[in3, :]
    return tri_quality_xyz0(p1, p2, p3)
    # ---------------------------------------------------------

def tri_quality_xyz0(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> Quality:
    """
    gets the quality metrics for a tri

    area, max_skew, aspect_ratio, min_theta, max_theta, dideal_theta, min_edge_length
    """
    nelements = len(p1)
    RAD_TO_DEG = 180.0 / np.pi
    PIOVER3 = np.pi / 3.0

    v21 = p2 - p1
    v32 = p3 - p2
    v13 = p1 - p3
    length21 = _vec_norm(v21)
    length32 = _vec_norm(v32)
    length13 = _vec_norm(v13)
    min_edge_length = np.minimum(np.minimum(length21, length32), length13)
    length_max = np.maximum(np.maximum(length21, length32), length13)
    area = 0.5 * _cross_norm(v21, v13)

    # Medians (2x scaled) and opposite-edge vectors (2x scaled):
    # e2 - p1 = 0.5*(v21 - v13), e3 - e1 = 0.5*v32  (factor 0.5 cancels in cosine)
    m1 = v21 - v13
    m2 = v32 - v21
    m3 = v13 - v32
    nm1 = _vec_norm(m1)
    nm2 = _vec_norm(m2)
    nm3 = _vec_norm(m3)

    with np.errstate(divide='ignore', invalid='ignore'):
        abs_cos_skew1 = np.abs(_dot(m1, v32) / (nm1 * length32))
        abs_cos_skew3 = np.abs(_dot(m2, v13) / (nm2 * length13))
        abs_cos_skew5 = np.abs(_dot(m3, v21) / (nm3 * length21))

    # pi/2 - min(arccos(c), arccos(-c)) == arcsin(|c|), and arcsin is monotonic
    max_abs_cos_skew = np.maximum(np.maximum(abs_cos_skew1, abs_cos_skew3), abs_cos_skew5)
    max_skew_deg = np.arcsin(np.clip(max_abs_cos_skew, 0.0, 1.0)) * RAD_TO_DEG

    all_pos = bool(nelements == 0 or min_edge_length.min() > 0.0)
    if all_pos:
        aspect_ratio = length_max / min_edge_length
        cos_theta1 = -_dot(v21, v13) / (length21 * length13)
        cos_theta2 = -_dot(v32, v21) / (length32 * length21)
        cos_theta3 = -_dot(v13, v32) / (length13 * length32)
        # arccos is monotonically decreasing
        cos_max = np.maximum(np.maximum(cos_theta1, cos_theta2), cos_theta3)
        cos_min = np.minimum(np.minimum(cos_theta1, cos_theta2), cos_theta3)
        min_theta = np.arccos(np.clip(cos_max, -1.0, 1.0))
        max_theta = np.arccos(np.clip(cos_min, -1.0, 1.0))
        dideal_theta = np.maximum(max_theta - PIOVER3, PIOVER3 - min_theta)
    else:
        ipos = min_edge_length > 0.0
        aspect_ratio = np.full(nelements, np.nan, dtype='float64')
        min_theta = np.full(nelements, np.nan, dtype='float64')
        max_theta = np.full(nelements, np.nan, dtype='float64')
        dideal_theta = np.full(nelements, np.nan, dtype='float64')
        aspect_ratio[ipos] = length_max[ipos] / min_edge_length[ipos]

        with np.errstate(divide='ignore', invalid='ignore'):
            cos_theta1 = -_dot(v21, v13) / (length21 * length13)
            cos_theta2 = -_dot(v32, v21) / (length32 * length21)
            cos_theta3 = -_dot(v13, v32) / (length13 * length32)
        cos_max = np.maximum(np.maximum(cos_theta1, cos_theta2), cos_theta3)
        cos_min = np.minimum(np.minimum(cos_theta1, cos_theta2), cos_theta3)
        min_theta[ipos] = np.arccos(np.clip(cos_max[ipos], -1.0, 1.0))
        max_theta[ipos] = np.arccos(np.clip(cos_min[ipos], -1.0, 1.0))
        dideal_theta[ipos] = np.maximum(max_theta[ipos] - PIOVER3, PIOVER3 - min_theta[ipos])

    nan_arr = np.full(nelements, np.nan, dtype=area.dtype)
    min_theta_deg = min_theta * RAD_TO_DEG
    out = (area, nan_arr, nan_arr.copy(), max_skew_deg, aspect_ratio,
           min_theta_deg, max_theta * RAD_TO_DEG, dideal_theta * RAD_TO_DEG,
           min_edge_length, nan_arr.copy(),
           min_theta_deg.copy(), nan_arr.copy(), nan_arr.copy())
    return out


def quad_quality_nodes(grid: GRID, nodes: np.ndarray) -> Quality:
    """
    gets the quality metrics for a quad

    area, max_skew, aspect_ratio, min_theta, max_theta, dideal_theta, min_edge_length
    """
    xyz = grid.xyz_cid0()
    nid = grid.node_id
    nelements, nnodes = nodes.shape
    assert nnodes == 4, nodes.shape
    inode = _fast_searchsorted(nid, nodes)
    in1 = inode[:, 0]
    in2 = inode[:, 1]
    in3 = inode[:, 2]
    in4 = inode[:, 3]
    p1 = xyz[in1, :]
    p2 = xyz[in2, :]
    p3 = xyz[in3, :]
    p4 = xyz[in4, :]
    out = quad_quality_xyz(p1, p2, p3, p4)
    return out

def quad_quality_xyz(p1: np.ndarray, p2: np.ndarray,
                     p3: np.ndarray, p4: np.ndarray) -> Quality:
    nelement = p1.shape[0]
    RAD_TO_DEG = 180.0 / np.pi
    PIOVER2 = np.pi / 2.0

    v21 = p2 - p1
    v32 = p3 - p2
    v43 = p4 - p3
    v14 = p1 - p4
    length21 = _vec_norm(v21)
    length32 = _vec_norm(v32)
    length43 = _vec_norm(v43)
    length14 = _vec_norm(v14)
    min_edge_length = np.minimum(np.minimum(length21, length32), np.minimum(length43, length14))
    length_max = np.maximum(np.maximum(length21, length32), np.maximum(length43, length14))

    v31 = p3 - p1
    v42 = p4 - p2
    nx, ny, nz = _cross3(v31, v42)
    pk_norm = _norm3(nx, ny, nz)
    area = 0.5 * pk_norm

    # Compute the 4 corner cross products ONCE and reuse for:
    #   area_ratio, taper_ratio, corner winding sign, warp, and nastran_taper
    c1x, c1y, c1z = _cross3(v14, v21)  # == v21 x v41 (corner 1 / tri 1-2-4)
    c2x, c2y, c2z = _cross3(v21, v32)  # == v21 x v31 (corner 2 / tri 1-2-3)
    c3x, c3y, c3z = _cross3(v32, v43)  # == v32 x v42 (corner 3 / tri 2-3-4)
    c4x, c4y, c4z = _cross3(v43, v14)  # == v31 x v41 (corner 4 / tri 1-3-4)
    cn1 = _norm3(c1x, c1y, c1z)
    cn2 = _norm3(c2x, c2y, c2z)
    cn3 = _norm3(c3x, c3y, c3z)
    cn4 = _norm3(c4x, c4y, c4z)

    # area_ratio
    max_area = np.maximum(np.maximum(cn1, cn2), np.maximum(cn3, cn4))
    min_area = np.minimum(np.minimum(cn1, cn2), np.minimum(cn3, cn4))

    is_nan_area_ratio = False
    if nelement == 0 or min_area.min() > 0.0:
        area_ratioi1 = area / min_area
    else:
        area_ratioi1 = np.full(nelement, np.nan, dtype=area.dtype)
        iarea = min_area != 0.0
        area_ratioi1[iarea] = area[iarea] / min_area[iarea]
        is_nan_area_ratio = True
        warnings.warn('invalid area_ratio for a quad/hexa/penta because min_area=0')

    area_all_pos = bool(nelement == 0 or area.min() > 0.0)
    if area_all_pos:
        area_ratioi2 = max_area / area
    else:
        area_ratioi2 = np.full(nelement, np.nan, dtype=area.dtype)
        iarea = area != 0.0
        area_ratioi2[iarea] = max_area[iarea] / area[iarea]
        is_nan_area_ratio = True
        warnings.warn('invalid area_ratio for a quad/hexa/penta because area=0')

    area_ratio = np.maximum(area_ratioi1, area_ratioi2)
    if is_nan_area_ratio:
        inan = np.isnan(area_ratio)
        inot_nan = ~inan
        if inot_nan.any():
            area_ratio[inan] = area_ratio[inot_nan].max() * 2.0

    # taper_ratio — factor 0.5 cancels in num / aavg
    cn_avg = 0.25 * (cn1 + cn2 + cn3 + cn4)
    num = (np.abs(cn1 - cn_avg) + np.abs(cn2 - cn_avg) +
           np.abs(cn3 - cn_avg) + np.abs(cn4 - cn_avg))
    if nelement == 0 or cn_avg.min() > 0.0:
        taper_ratio = num / cn_avg
    else:
        taper_ratio = np.full(nelement, np.nan, dtype=area.dtype)
        itaper = cn_avg != 0.0
        taper_ratio[itaper] = num[itaper] / cn_avg[itaper]

    # skew: p34 - p12 = 0.5*(v31 + v42), p23 - p14 = 0.5*(v31 - v42) (factor 0.5 cancels)
    e13 = v31 + v42
    e42 = v31 - v42
    ne13_ne42 = _vec_norm(e13) * _vec_norm(e42)
    if nelement == 0 or ne13_ne42.min() > 0.0:
        abs_cos_skew = np.abs(_dot(e13, e42) / ne13_ne42)
    else:
        ine = ne13_ne42 != 0.0
        abs_cos_skew = np.full(nelement, np.nan, dtype=area.dtype)
        abs_cos_skew[ine] = np.abs(_dot(e13[ine], e42[ine]) / ne13_ne42[ine])
        warnings.warn('invalid skew for a quad/hexa/penta because there are collapsed edges')

    max_skew = np.arcsin(np.clip(abs_cos_skew, 0.0, 1.0))

    # aspect ratio & corner angles
    all_edges_pos = bool(nelement == 0 or min_edge_length.min() > 0.0)
    if all_edges_pos:
        aspect_ratio = length_max / min_edge_length
        cos_theta1 = -_dot(v21, v14) / (length21 * length14)
        cos_theta2 = -_dot(v32, v21) / (length32 * length21)
        cos_theta3 = -_dot(v43, v32) / (length43 * length32)
        cos_theta4 = -_dot(v14, v43) / (length14 * length43)
    else:
        aspect_ratio = np.full(nelement, np.nan, dtype=area.dtype)
        iaspect = min_edge_length > 0.0
        aspect_ratio[iaspect] = length_max[iaspect] / min_edge_length[iaspect]
        cos_theta1 = np.full(nelement, np.nan, dtype=area.dtype)
        cos_theta2 = np.full(nelement, np.nan, dtype=area.dtype)
        cos_theta3 = np.full(nelement, np.nan, dtype=area.dtype)
        cos_theta4 = np.full(nelement, np.nan, dtype=area.dtype)
        d1 = length21 * length14
        icos = d1 > 0.0
        cos_theta1[icos] = -_dot(v21[icos], v14[icos]) / d1[icos]
        d2 = length32 * length21
        icos = d2 > 0.0
        cos_theta2[icos] = -_dot(v32[icos], v21[icos]) / d2[icos]
        d3 = length43 * length32
        icos = d3 > 0.0
        cos_theta3[icos] = -_dot(v43[icos], v32[icos]) / d3[icos]
        d4 = length14 * length43
        icos = d4 > 0.0
        cos_theta4[icos] = -_dot(v14[icos], v43[icos]) / d4[icos]

    # Winding sign at each corner (reusing c1..c4)
    dot_n1 = c1x*nx + c1y*ny + c1z*nz
    dot_n2 = c2x*nx + c2y*ny + c2z*nz
    dot_n3 = c3x*nx + c3y*ny + c3z*nz
    dot_n4 = c4x*nx + c4y*ny + c4z*nz
    if (nelement == 0 or
            (dot_n1.min() > 0.0 and dot_n2.min() > 0.0 and
             dot_n3.min() > 0.0 and dot_n4.min() > 0.0)):
        # All quads strictly convex: arccos is monotonically decreasing
        cos_max = np.maximum(np.maximum(cos_theta1, cos_theta2), np.maximum(cos_theta3, cos_theta4))
        cos_min = np.minimum(np.minimum(cos_theta1, cos_theta2), np.minimum(cos_theta3, cos_theta4))
        min_theta = np.arccos(np.clip(cos_max, -1.0, 1.0))
        max_theta = np.arccos(np.clip(cos_min, -1.0, 1.0))
    else:
        n = np.array([np.sign(dot_n1), np.sign(dot_n2), np.sign(dot_n3), np.sign(dot_n4)])
        theta_additional = np.where(n < 0.0, 2.0 * np.pi, 0.0)
        cos_thetas = np.array([cos_theta1, cos_theta2, cos_theta3, cos_theta4])
        theta = n * np.arccos(np.clip(cos_thetas, -1.0, 1.0)) + theta_additional
        min_theta = theta.min(axis=0)
        max_theta = theta.max(axis=0)
    dideal_theta = np.maximum(max_theta - PIOVER2, PIOVER2 - min_theta)

    # warp angle (reusing c1..c4 and cn1..cn4)
    length_warp1 = cn2 * cn4
    if nelement == 0 or length_warp1.min() > 0.0:
        cos_warp1 = (c2x*c4x + c2y*c4y + c2z*c4z) / length_warp1
    else:
        cos_warp1 = np.full(nelement, np.nan, dtype=area.dtype)
        iwarp = length_warp1 != 0.0
        cos_warp1[iwarp] = (c2x[iwarp]*c4x[iwarp] + c2y[iwarp]*c4y[iwarp] +
                            c2z[iwarp]*c4z[iwarp]) / length_warp1[iwarp]

    length_warp2 = cn1 * cn3
    if nelement == 0 or length_warp2.min() > 0.0:
        cos_warp2 = (c1x*c3x + c1y*c3y + c1z*c3z) / length_warp2
    else:
        cos_warp2 = np.full(nelement, np.nan, dtype=area.dtype)
        iwarp2 = length_warp2 != 0.0
        cos_warp2[iwarp2] = (c1x[iwarp2]*c3x[iwarp2] + c1y[iwarp2]*c3y[iwarp2] +
                             c1z[iwarp2]*c3z[iwarp2]) / length_warp2[iwarp2]

    max_warp = np.arccos(np.clip(np.minimum(cos_warp1, cos_warp2), -1.0, 1.0))

    # --- NX Nastran GEOMCHECK metrics ---
    nastran_skew = PIOVER2 - max_skew

    # Taper (Q4_TAPER): (A_max - Q) / Q == (max_area - area) / area (factor 0.5 cancels)
    if area_all_pos:
        nastran_taper = (max_area - area) / area
    else:
        nastran_taper = np.full(nelement, np.nan, dtype=area.dtype)
        iq = area > 0.0
        nastran_taper[iq] = (max_area[iq] - area[iq]) / area[iq]

    # Warp (Q4_WARP): W = |AB . PK| / (D_AC + D_BD), reusing nx, ny, nz and pk_norm
    denom_warp = _vec_norm(v31) + _vec_norm(v42)
    denom_full = pk_norm * denom_warp
    if nelement == 0 or denom_full.min() > 0.0:
        hh = v21[:, 0]*nx + v21[:, 1]*ny + v21[:, 2]*nz
        nastran_warp = np.abs(hh) / denom_full
    else:
        nastran_warp = np.zeros(nelement, dtype=area.dtype)
        iwarp_nx = (pk_norm > 0.0) & (denom_warp > 0.0)
        if iwarp_nx.any():
            ab = v21[iwarp_nx]
            hh = ab[:, 0]*nx[iwarp_nx] + ab[:, 1]*ny[iwarp_nx] + ab[:, 2]*nz[iwarp_nx]
            nastran_warp[iwarp_nx] = np.abs(hh) / denom_full[iwarp_nx]

    out = (area, taper_ratio, area_ratio, max_skew * RAD_TO_DEG, aspect_ratio,
           min_theta * RAD_TO_DEG, max_theta * RAD_TO_DEG, dideal_theta * RAD_TO_DEG,
           min_edge_length, max_warp * RAD_TO_DEG,
           nastran_skew * RAD_TO_DEG, nastran_taper, nastran_warp)
    return out
