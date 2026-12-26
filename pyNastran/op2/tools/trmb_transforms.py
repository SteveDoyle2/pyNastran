"""
Axis-angle rotation and stress/strain tensor transformation utilities for
NX Nastran TRMBU, TRMBD, and CSTM OP2 tables.

Convention (verified against NX Nastran / Simcenter 3D in pyNastran#684)
------------------------------------------------------------------------
Although NX documentation refers to the TRMBU/TRMBD entries as "Euler angles"
(AX, AY, AZ), they are actually a 3-component axis-angle rotation vector
``r = [rx, ry, rz]`` in radians where:

- ``theta = ||r||`` is the rotation angle in radians
- ``u = r / theta`` is the unit rotation axis
- ``T = axis_angle_to_matrix(r)`` is the basic-to-material rotation matrix
- ``R_mat_to_basic = T.T = axis_angle_to_matrix(-r)`` is the material-to-basic
  rotation matrix (matching CSTM for the undeformed state TRMBU)
- A 3x3 stress or strain tensor in the material frame transforms to basic via:
  ``S_basic = R_mat_to_basic @ S_mat @ R_mat_to_basic.T = T.T @ S_mat @ T``
"""
from __future__ import annotations
import numpy as np


def axis_angle_to_matrix(rotvec: np.ndarray) -> np.ndarray:
    """
    Converts axis-angle rotation vector(s) (radians) to 3x3 rotation matrix(es)
    using Rodrigues' formula.

    Parameters
    ----------
    rotvec : (..., 3) float ndarray
        Axis-angle rotation vector(s) ``r = theta * u`` in radians.

    Returns
    -------
    T : (..., 3, 3) float64 ndarray
        Proper orthogonal rotation matrix(es) ``exp([r]_x)``.
    """
    r = np.asarray(rotvec, dtype=np.float64)
    if r.shape[-1] != 3:
        raise ValueError(f'Expected rotvec last dimension 3, got shape {r.shape}')

    lead_shape = r.shape[:-1]
    theta2 = np.sum(r * r, axis=-1)
    theta = np.sqrt(theta2)

    # Smooth Taylor series near theta = 0 avoids 0/0 division.
    small = theta < 1e-8
    safe_theta = np.where(small, 1.0, theta)
    safe_theta2 = np.where(small, 1.0, theta2)

    # A = sin(theta) / theta, B = (1 - cos(theta)) / theta^2
    A = np.where(small, 1.0 - theta2 / 6.0, np.sin(safe_theta) / safe_theta)
    B = np.where(small, 0.5 - theta2 / 24.0, (1.0 - np.cos(safe_theta)) / safe_theta2)

    rx = r[..., 0]
    ry = r[..., 1]
    rz = r[..., 2]

    T = np.empty(lead_shape + (3, 3), dtype=np.float64)
    T[..., 0, 0] = 1.0 - B * (ry * ry + rz * rz)
    T[..., 0, 1] = B * rx * ry - A * rz
    T[..., 0, 2] = B * rx * rz + A * ry
    T[..., 1, 0] = B * rx * ry + A * rz
    T[..., 1, 1] = 1.0 - B * (rx * rx + rz * rz)
    T[..., 1, 2] = B * ry * rz - A * rx
    T[..., 2, 0] = B * rx * rz - A * ry
    T[..., 2, 1] = B * ry * rz + A * rx
    T[..., 2, 2] = 1.0 - B * (rx * rx + ry * ry)
    return T


def matrix_to_axis_angle(R: np.ndarray) -> np.ndarray:
    """
    Converts 3x3 proper orthogonal rotation matrix(es) to axis-angle rotation
    vector(s) ``r = theta * u`` in radians (``theta in [0, pi]``).

    Parameters
    ----------
    R : (..., 3, 3) float ndarray
        Rotation matrix(es).

    Returns
    -------
    rotvec : (..., 3) float64 ndarray
        Axis-angle rotation vector(s) in radians such that
        ``axis_angle_to_matrix(rotvec) == R``.
    """
    R_arr = np.asarray(R, dtype=np.float64)
    if R_arr.shape[-2:] != (3, 3):
        raise ValueError(f'Expected R trailing shape (3, 3), got {R_arr.shape}')

    lead_shape = R_arr.shape[:-2]
    R_flat = R_arr.reshape(-1, 3, 3)
    n = R_flat.shape[0]
    out = np.zeros((n, 3), dtype=np.float64)

    for i in range(n):
        Ri = R_flat[i]
        tr = float(Ri[0, 0] + Ri[1, 1] + Ri[2, 2])
        cos_theta = np.clip(0.5 * (tr - 1.0), -1.0, 1.0)
        theta = float(np.arccos(cos_theta))

        if theta < 1e-8:
            # R ~ I + [r]_x => r ~ 0.5 * vee(R - R^T)
            out[i, 0] = 0.5 * (Ri[2, 1] - Ri[1, 2])
            out[i, 1] = 0.5 * (Ri[0, 2] - Ri[2, 0])
            out[i, 2] = 0.5 * (Ri[1, 0] - Ri[0, 1])
        elif np.pi - theta < 1e-6:
            # Near pi: extract unit axis from largest diagonal of (R + I) / 2
            diag = np.array([
                max(0.0, 0.5 * (Ri[0, 0] + 1.0)),
                max(0.0, 0.5 * (Ri[1, 1] + 1.0)),
                max(0.0, 0.5 * (Ri[2, 2] + 1.0)),
            ])
            k = int(np.argmax(diag))
            axis = np.zeros(3, dtype=np.float64)
            axis[k] = np.sqrt(diag[k])
            if axis[k] > 1e-12:
                for j in range(3):
                    if j != k:
                        axis[j] = 0.5 * (Ri[j, k] + Ri[k, j]) / (2.0 * axis[k])
            norm = float(np.linalg.norm(axis))
            if norm > 0.0:
                axis /= norm
            # Pick sign consistent with skew-symmetric part if nonzero
            skew = np.array([
                Ri[2, 1] - Ri[1, 2],
                Ri[0, 2] - Ri[2, 0],
                Ri[1, 0] - Ri[0, 1],
            ])
            if float(np.dot(axis, skew)) < 0.0:
                axis = -axis
            out[i] = theta * axis
        else:
            scale = theta / (2.0 * np.sin(theta))
            out[i, 0] = scale * (Ri[2, 1] - Ri[1, 2])
            out[i, 1] = scale * (Ri[0, 2] - Ri[2, 0])
            out[i, 2] = scale * (Ri[1, 0] - Ri[0, 1])

    return out.reshape(lead_shape + (3,))


def trmb_rotvec_to_material_to_basic(rotvec: np.ndarray) -> np.ndarray:
    """
    Converts NX TRMBU/TRMBD axis-angle vector(s) to material-to-basic 3x3
    rotation matrix(es) ``R_mat_to_basic``.
    """
    T = axis_angle_to_matrix(rotvec)
    return np.swapaxes(T, -1, -2)


def material_to_basic_to_trmb_rotvec(R_mat_to_basic: np.ndarray) -> np.ndarray:
    """
    Converts material-to-basic 3x3 rotation matrix(es) ``R_mat_to_basic``
    (columns = material basis vectors expressed in basic) into NX TRMBU/TRMBD
    axis-angle vector(s) in radians.
    """
    R_arr = np.asarray(R_mat_to_basic, dtype=np.float64)
    return matrix_to_axis_angle(np.swapaxes(R_arr, -1, -2))


def transform_tensor_3x3(tensor: np.ndarray, R: np.ndarray) -> np.ndarray:
    """
    Transforms 3x3 second-order tensor(s) via ``R @ tensor @ R.T``.

    If ``tensor`` is in frame A and ``R`` maps vectors from frame A to frame B
    (e.g. ``R_mat_to_basic``), the result is in frame B.
    """
    S = np.asarray(tensor, dtype=np.float64)
    R_arr = np.asarray(R, dtype=np.float64)
    return R_arr @ S @ np.swapaxes(R_arr, -1, -2)


def voigt_to_tensor_3x3(voigt: np.ndarray, is_strain: bool = False) -> np.ndarray:
    """
    Converts Nastran 6-component Voigt stress/strain ``[xx, yy, zz, xy, yz, xz]``
    to symmetric 3x3 tensor(s).

    If ``is_strain=True``, engineering shear strains ``[gxy, gyz, gxz]`` are
    halved to tensor shear strains ``[exy, eyz, exz]``.
    """
    v = np.asarray(voigt, dtype=np.float64)
    if v.shape[-1] != 6:
        raise ValueError(f'Expected Voigt last dimension 6, got shape {v.shape}')
    shear_scale = 0.5 if is_strain else 1.0
    S = np.empty(v.shape[:-1] + (3, 3), dtype=np.float64)
    S[..., 0, 0] = v[..., 0]
    S[..., 1, 1] = v[..., 1]
    S[..., 2, 2] = v[..., 2]
    S[..., 0, 1] = S[..., 1, 0] = shear_scale * v[..., 3]
    S[..., 1, 2] = S[..., 2, 1] = shear_scale * v[..., 4]
    S[..., 0, 2] = S[..., 2, 0] = shear_scale * v[..., 5]
    return S


def tensor_3x3_to_voigt(tensor: np.ndarray, is_strain: bool = False) -> np.ndarray:
    """
    Converts symmetric 3x3 tensor(s) to Nastran 6-component Voigt order
    ``[xx, yy, zz, xy, yz, xz]``.

    If ``is_strain=True``, tensor shear strains are doubled to engineering
    shear strains.
    """
    S = np.asarray(tensor, dtype=np.float64)
    if S.shape[-2:] != (3, 3):
        raise ValueError(f'Expected tensor trailing shape (3, 3), got {S.shape}')
    shear_scale = 2.0 if is_strain else 1.0
    v = np.empty(S.shape[:-2] + (6,), dtype=np.float64)
    v[..., 0] = S[..., 0, 0]
    v[..., 1] = S[..., 1, 1]
    v[..., 2] = S[..., 2, 2]
    v[..., 3] = shear_scale * S[..., 0, 1]
    v[..., 4] = shear_scale * S[..., 1, 2]
    v[..., 5] = shear_scale * S[..., 0, 2]
    return v


def transform_voigt_stress(stress: np.ndarray, R: np.ndarray) -> np.ndarray:
    """
    Transforms 6-component Voigt stress ``[sxx, syy, szz, sxy, syz, sxz]``
    using rotation matrix ``R`` (``R_src_to_dst``).
    """
    S = voigt_to_tensor_3x3(stress, is_strain=False)
    S_out = transform_tensor_3x3(S, R)
    return tensor_3x3_to_voigt(S_out, is_strain=False)


def transform_voigt_strain(strain: np.ndarray, R: np.ndarray) -> np.ndarray:
    """
    Transforms 6-component Voigt engineering strain ``[exx, eyy, ezz, gxy, gyz, gxz]``
    using rotation matrix ``R`` (``R_src_to_dst``).
    """
    E = voigt_to_tensor_3x3(strain, is_strain=True)
    E_out = transform_tensor_3x3(E, R)
    return tensor_3x3_to_voigt(E_out, is_strain=True)


def coord_to_local_to_basic(
    coord,
    xyz: np.ndarray | None = None,
) -> np.ndarray:
    """
    Returns the 3x3 local-to-basic rotation matrix ``R_local_to_basic``
    (columns = local basis vectors expressed in basic) for a coordinate system.

    Parameters
    ----------
    coord : Coord | np.ndarray | None
        - ``None``: returns identity (basic, CID=0).
        - ``(3, 3)`` ndarray: returned directly as float64.
        - pyNastran ``CORD2R`` / ``CORD1R``: returns ``coord.beta().T``.
        - pyNastran ``CORD2C`` / ``CORD1C`` / ``CORD2S`` / ``CORD1S``: if ``xyz``
          (basic point) is provided, returns the local tangent basis at ``xyz``;
          otherwise returns the reference rectangular basis ``coord.beta().T``.
    xyz : (3,) float ndarray | None
        Optional basic-frame point for cylindrical/spherical tangent axes.
    """
    if coord is None:
        return np.eye(3, dtype=np.float64)
    if isinstance(coord, np.ndarray):
        R = np.asarray(coord, dtype=np.float64)
        if R.shape[-2:] != (3, 3):
            raise ValueError(f'Expected (..., 3, 3) rotation matrix, got {R.shape}')
        return R

    ctype = getattr(coord, 'type', '')
    R_ref = np.asarray(coord.beta(), dtype=np.float64).T
    if xyz is None or ctype in ('CORD2R', 'CORD1R', ''):
        return R_ref

    p_basic = np.asarray(xyz, dtype=np.float64)
    p_local = R_ref.T @ (p_basic - np.asarray(coord.origin, dtype=np.float64))
    if ctype in ('CORD2C', 'CORD1C'):
        theta = float(np.arctan2(p_local[1], p_local[0]))
        c, s = np.cos(theta), np.sin(theta)
        R_cyl = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)
        return R_ref @ R_cyl
    if ctype in ('CORD2S', 'CORD1S'):
        r = float(np.linalg.norm(p_local))
        if r < 1e-15:
            return R_ref
        theta = float(np.arccos(np.clip(p_local[2] / r, -1.0, 1.0)))
        phi = float(np.arctan2(p_local[1], p_local[0]))
        st, ct = np.sin(theta), np.cos(theta)
        sp, cp = np.sin(phi), np.cos(phi)
        # Columns: [e_r, e_theta, e_phi] in coord's reference rectangular frame
        R_sph = np.array([
            [st * cp, ct * cp, -sp],
            [st * sp, ct * sp,  cp],
            [ct,      -st,     0.0],
        ], dtype=np.float64)
        return R_ref @ R_sph
    return R_ref


def rotation_between_coords(
    coord_from,
    coord_to=None,
    xyz: np.ndarray | None = None,
) -> np.ndarray:
    """
    Computes the 3x3 rotation matrix ``R_from_to`` mapping vectors and tensors
    from ``coord_from`` into ``coord_to``:

    - ``v_to = R_from_to @ v_from``
    - ``S_to = R_from_to @ S_from @ R_from_to.T``

    Swapping ``(coord_from, coord_to)`` gives the exact inverse ``R_from_to.T``.
    When ``coord_to is None``, ``coord_to`` is the basic frame (CID=0).
    """
    R_from = coord_to_local_to_basic(coord_from, xyz=xyz)
    R_to = coord_to_local_to_basic(coord_to, xyz=xyz)
    return np.swapaxes(R_to, -1, -2) @ R_from


def coords_to_trmb_rotvec(
    coord_from,
    coord_to=None,
    xyz: np.ndarray | None = None,
) -> np.ndarray:
    """
    Computes the NX TRMBU/TRMBD axis-angle rotation vector (radians) for
    transforming from ``coord_from`` (material/local) to ``coord_to``
    (default: basic, CID=0).

    Round-trip::

        rv = coords_to_trmb_rotvec(coord_a, coord_b)
        R_a_to_b = trmb_rotvec_to_material_to_basic(rv)
        # R_a_to_b == rotation_between_coords(coord_a, coord_b)
    """
    R_from_to = rotation_between_coords(coord_from, coord_to=coord_to, xyz=xyz)
    return material_to_basic_to_trmb_rotvec(R_from_to)


def trmb_rotvec_to_cord2r(
    rotvec: np.ndarray,
    cid: int,
    origin: np.ndarray | list[float] | None = None,
    rid: int = 0,
):
    """
    Builds a pyNastran ``CORD2R`` representing the material frame encoded by a
    TRMBU/TRMBD axis-angle rotation vector (relative to ``rid``, default basic).

    ``origin`` may be ``None`` (``[0, 0, 0]``), a 3-vector, or a ``Coord``
    (uses ``origin.origin``).
    """
    from pyNastran.bdf.cards.coordinate_systems import CORD2R
    R_mat_to_ref = trmb_rotvec_to_material_to_basic(rotvec)
    if origin is None:
        orig = np.zeros(3, dtype=np.float64)
    elif hasattr(origin, 'origin'):
        orig = np.asarray(origin.origin, dtype=np.float64)
    else:
        orig = np.asarray(origin, dtype=np.float64)
    xzplane = orig + R_mat_to_ref[:, 0]
    zaxis = orig + R_mat_to_ref[:, 2]
    return CORD2R(cid, origin=orig, zaxis=zaxis, xzplane=xzplane, rid=rid)


def trmbd_from_trmbu_and_rotation(
    trmbu_or_coord1,
    rotation_or_coord2,
    in_basic: bool = True,
) -> np.ndarray:
    """
    Computes a ``TRMBD`` axis-angle vector from an undeformed material frame
    (``TRMBU`` rotvec or ``Coord``) and a deformation rotation ``Q`` (3x3
    matrix or ``Coord``).

    Parameters
    ----------
    trmbu_or_coord1 : (..., 3) rotvec | Coord | (..., 3, 3) ndarray
        Undeformed material frame (associated with ``TRMBU``).
    rotation_or_coord2 : (..., 3, 3) ndarray | Coord
        Incremental deformation rotation ``Q``.
    in_basic : bool, default=True
        - ``True``: ``Q`` is expressed in basic, so ``R_d = Q @ R_0``.
        - ``False``: ``Q`` is expressed in ``coord1`` (undeformed material
          frame), so ``R_d = R_0 @ Q``.
    """
    if isinstance(trmbu_or_coord1, np.ndarray) and trmbu_or_coord1.shape[-1] == 3 and (
        trmbu_or_coord1.ndim == 1 or trmbu_or_coord1.shape[-2] != 3
    ):
        R0 = trmb_rotvec_to_material_to_basic(trmbu_or_coord1)
    else:
        R0 = coord_to_local_to_basic(trmbu_or_coord1)
    Q = coord_to_local_to_basic(rotation_or_coord2)
    Rd = (Q @ R0) if in_basic else (R0 @ Q)
    return material_to_basic_to_trmb_rotvec(Rd)


def deformation_rotation_from_trmb(
    trmbu_rotvec: np.ndarray,
    trmbd_rotvec: np.ndarray,
    in_basic: bool = True,
) -> np.ndarray:
    """
    Inverse of ``trmbd_from_trmbu_and_rotation``: recovers the 3x3 deformation
    rotation ``Q`` between ``TRMBU`` (undeformed) and ``TRMBD`` (deformed).

    - ``in_basic=True``: returns ``Q_basic = R_d @ R_0.T`` (so ``R_d = Q_basic @ R_0``).
    - ``in_basic=False``: returns ``Q_mat = R_0.T @ R_d`` (so ``R_d = R_0 @ Q_mat``).
    """
    R0 = trmb_rotvec_to_material_to_basic(trmbu_rotvec)
    Rd = trmb_rotvec_to_material_to_basic(trmbd_rotvec)
    if in_basic:
        return Rd @ np.swapaxes(R0, -1, -2)
    return np.swapaxes(R0, -1, -2) @ Rd
