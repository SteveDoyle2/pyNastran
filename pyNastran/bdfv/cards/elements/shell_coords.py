from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


def _nelements(element_cards: list[Any]) -> tuple[int, str]:
    ncards = 0
    idtype = 'int32'
    for elem in element_cards:
        ncards += elem.n
        if elem.element_id.dtype.name == 'int64':
            idtype = 'int64'
    return ncards, idtype


def get_shell_element_coordinate_system(
    model: BDF,
    stop_on_failure: bool = True) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                           np.ndarray, np.ndarray]:
    fdtype = model.grid.xyz.dtype
    shell_element_cards = [card for card in model.shell_element_cards
                           if card.n > 0]
    if len(shell_element_cards) == 0:
        element_id = np.array([], dtype='int32')
        length = np.array([], dtype=fdtype)
        centroid = np.zeros((0, 3), dtype=fdtype)
        ielement = np.zeros((0, 3), dtype=fdtype)
        jelement = np.zeros((0, 3), dtype=fdtype)
        return element_id, length, centroid, ielement, jelement

    ncards, dtype = _nelements(shell_element_cards)
    element_id = np.zeros(ncards, dtype=dtype)
    length = np.full(ncards, np.nan, dtype=fdtype)
    centroid = np.full((ncards, 3), np.nan, dtype=fdtype)
    ielement = np.full((ncards, 3), np.nan, dtype=fdtype)
    jelement = np.full((ncards, 3), np.nan, dtype=fdtype)
    #normal = np.full((n, 3), np.nan, dtype=fdtype)
    n1 = 0
    for elem in shell_element_cards:
        n2 = n1 + elem.n
        dxyzi, centroidi, ielementi, jelementi, normali = elem.element_coordinate_system(
            stop_on_failure=stop_on_failure)
        element_id[n1:n2] = elem.element_id
        length[n1:n2] = dxyzi
        centroid[n1:n2, :] = centroidi
        ielement[n1:n2, :] = ielementi
        jelement[n1:n2, :] = jelementi
        #normal[n1:n2, :] = normali
        n1 = n2
    return element_id, length, centroid, ielement, jelement

def get_shell_material_coordinate_system(
    model: BDF,
    stop_on_failure: bool = True) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                           np.ndarray, np.ndarray]:
    fdtype = model.grid.xyz.dtype
    shell_element_cards = [card for card in model.shell_element_cards
                           if card.n > 0]
    if len(shell_element_cards) == 0:
        element_id = np.array([], dtype='int32')
        length = np.array([], dtype=fdtype)
        centroid = np.zeros((0, 3), dtype=fdtype)
        ielement = np.zeros((0, 3), dtype=fdtype)
        jelement = np.zeros((0, 3), dtype=fdtype)
        return element_id, length, centroid, ielement, jelement

    ncards, dtype = _nelements(shell_element_cards)
    element_id = np.zeros(ncards, dtype=dtype)
    length = np.full(ncards, np.nan, dtype=fdtype)
    centroid = np.full((ncards, 3), np.nan, dtype=fdtype)
    ielement = np.full((ncards, 3), np.nan, dtype=fdtype)
    jelement = np.full((ncards, 3), np.nan, dtype=fdtype)
    #normal = np.full((ncards, 3), np.nan, dtype=fdtype)
    n1 = 0
    for elem in shell_element_cards:
        n2 = n1 + elem.n
        dxyzi, centroidi, ielementi, jelementi, normali = elem.material_coordinate_system(
            stop_on_failure=stop_on_failure)
        eids = elem.element_id
        #assert eids.min() > 0, elem.get_stats()

        neid = len(eids)
        assert neid == elem.n
        element_id[n1:n2] = eids
        length[n1:n2] = dxyzi
        centroid[n1:n2, :] = centroidi
        ielement[n1:n2, :] = ielementi
        jelement[n1:n2, :] = jelementi
        #normal[n1:n2, :] = normali
        n1 = n2
    assert element_id.min() > 0, element_id.min()
    return element_id, length, centroid, ielement, jelement

def material_coordinate_system(element,
                               normal: np.ndarray,
                               xyz1: np.ndarray,
                               xyz2: np.ndarray,
                               centroid: np.ndarray | None = None,
                               stop_on_failure: bool = True) -> tuple[np.ndarray,
                                                                      np.ndarray]:
    """helper function for material_coordinate_system"""
    #is_theta
    theta = element.theta
    mcid = element.mcid
    itheta = (mcid == -1)
    imcid = ~itheta
    ntheta = itheta.sum()
    nmcid = imcid.sum()
    neid = ntheta + nmcid # element.n
    #nmcid = len(itheta) - ntheta

    if ntheta + nmcid == 0:  # pragma: no cover
        raise NotImplementedError((ntheta, nmcid))

    out_dtype = np.result_type(normal.dtype, xyz1.dtype, xyz2.dtype)
    imat = np.full((neid, 3), np.nan, dtype=out_dtype)
    jmat = np.full((neid, 3), np.nan, dtype=out_dtype)
    if nmcid:
        normali = np.asarray(normal[imcid, :], dtype=np.float64)
        cids = mcid[imcid]
        mcid_ref = element.model.coord.slice_card_by_id(cids)
        ctypes = np.asarray(mcid_ref.coord_type)
        i = np.asarray(mcid_ref.i, dtype=np.float64).copy()
        valid = np.ones(nmcid, dtype=bool)
        if np.any((ctypes == 'C') | (ctypes == 'S')):
            centroid_all = element.centroid() if centroid is None else centroid
            dp = np.asarray(centroid_all[imcid, :], dtype=np.float64) - np.asarray(mcid_ref.origin, dtype=np.float64)

            is_c = (ctypes == 'C')
            if np.any(is_c):
                i_c = np.asarray(mcid_ref.i[is_c], dtype=np.float64)
                j_c = np.asarray(mcid_ref.j[is_c], dtype=np.float64)
                x_loc = np.einsum('ij,ij->i', i_c, dp[is_c])
                y_loc = np.einsum('ij,ij->i', j_c, dp[is_c])
                r = np.hypot(x_loc, y_loc)
                bad_c = (r < 1e-12)
                if np.any(bad_c):
                    if stop_on_failure:
                        raise ValueError(
                            f'Cannot project cylindrical MCID radial axis onto element plane '
                            f'(centroid lies on cylindrical z-axis)\n{element}'
                        )
                    c_idx = np.flatnonzero(is_c)
                    valid[c_idx[bad_c]] = False
                    good_c = ~bad_c
                    i[c_idx[good_c]] = (
                        (x_loc[good_c] / r[good_c])[:, np.newaxis] * i_c[good_c]
                        + (y_loc[good_c] / r[good_c])[:, np.newaxis] * j_c[good_c]
                    )
                else:
                    i[is_c] = (x_loc / r)[:, np.newaxis] * i_c + (y_loc / r)[:, np.newaxis] * j_c

            is_s = (ctypes == 'S')
            if np.any(is_s):
                R = np.linalg.norm(dp[is_s], axis=1)
                bad_s = (R < 1e-12)
                if np.any(bad_s):
                    if stop_on_failure:
                        raise ValueError(
                            f'Cannot project spherical MCID radial axis onto element plane '
                            f'(centroid lies at spherical origin)\n{element}'
                        )
                    s_idx = np.flatnonzero(is_s)
                    valid[s_idx[bad_s]] = False
                    good_s = ~bad_s
                    i[s_idx[good_s]] = dp[s_idx[good_s]] / R[good_s, np.newaxis]
                else:
                    i[is_s] = dp[is_s] / R[:, np.newaxis]

        jmati = np.cross(normali, i, axis=1) # k x i
        jnorm = np.linalg.norm(jmati, axis=1)
        bad_j = valid & (jnorm < 1e-12)
        if np.any(bad_j):
            if stop_on_failure:
                raise ValueError(f'Cannot project i-axis onto element normal i={i} normal={normali}\n{element}')
            valid[bad_j] = False
        imcid_idx = np.flatnonzero(imcid)
        ok_idx = imcid_idx[valid]
        if len(ok_idx):
            j_ok = jmati[valid] / jnorm[valid, np.newaxis]
            i_ok = np.cross(j_ok, normali[valid], axis=1)
            if out_dtype != np.float64:
                i_ok = i_ok.astype(out_dtype)
                j_ok = j_ok.astype(out_dtype)
            imat[ok_idx, :] = i_ok
            jmat[ok_idx, :] = j_ok
        del normali, jnorm, i, mcid_ref

    if ntheta:
        # rotate by the angle theta
        thetai = theta[itheta]
        #imati = imat[itheta, :, :]
        #jmati = jmat[itheta, :, :]
        normali = normal[itheta, :]
        xyz1i = xyz1[itheta, :]
        xyz2i = xyz2[itheta, :]

        imati, jmati = element_coordinate_system(
            element, normali, xyz1i, xyz2i, stop_on_failure=stop_on_failure)
        assert imati.shape == (ntheta, 3)
        assert jmati.shape == (ntheta, 3)
        assert jmat.shape == (neid, 3)
        imat[itheta, :] = imati
        jmat[itheta, :] = jmati
        if np.all(thetai == 0.):
            pass
        else:
            itheta2 = itheta & (theta != 0.)
            if itheta2.sum():
                theta2 = theta[itheta2]
                imat2 = imat[itheta2, :]
                jmat2 = jmat[itheta2, :]
                normal2 = normal[itheta2, :]
                imati, jmati = rotate_by_thetad(theta2, imat2, jmat2, normal2)
                imat[itheta2, :] = imati
                jmat[itheta2, :] = jmati

    #if np.isnan(imat.max()) or np.isnan(jmat.max()):
        #raise RuntimeError('imat/jmat is nan')
    return imat, jmat


def quad_element_coordinate_system(element,
                                   normal: np.ndarray,
                                   xyz1: np.ndarray,
                                   xyz2: np.ndarray,
                                   xyz3: np.ndarray,
                                   xyz4: np.ndarray,
                                   stop_on_failure: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the in-plane axes of the quad element coordinate system.

    The x-axis bisects the diagonals projected onto the mean plane
    perpendicular to ``normal`` (Simcenter Nastran QRG, CQUAD4, Figure 12-81):
      d1 = unit(proj_n(G3 - G1)), d2 = unit(proj_n(G4 - G2))
      i = unit(d1 - d2), j = unit(n x i), i = j x n
    """
    out_dtype = np.result_type(normal.dtype, xyz1.dtype, xyz2.dtype, xyz3.dtype, xyz4.dtype)
    neid = len(normal)
    imat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
    jmat_out = np.full((neid, 3), np.nan, dtype=out_dtype)

    n = np.asarray(normal, dtype=np.float64)
    d1 = np.asarray(xyz3, dtype=np.float64) - np.asarray(xyz1, dtype=np.float64)
    d2 = np.asarray(xyz4, dtype=np.float64) - np.asarray(xyz2, dtype=np.float64)
    # Project diagonals onto the mean plane perpendicular to normal (handles warped quads)
    d1 = d1 - np.einsum('ij,ij->i', d1, n)[:, np.newaxis] * n
    d2 = d2 - np.einsum('ij,ij->i', d2, n)[:, np.newaxis] * n
    n1 = np.linalg.norm(d1, axis=1)
    n2 = np.linalg.norm(d2, axis=1)
    valid = (n1 >= 1e-12) & (n2 >= 1e-12)
    if not np.all(valid) and stop_on_failure:
        raise ValueError(f'Degenerate quad diagonal(s) min|d1|={n1.min()}, min|d2|={n2.min()}\n{element}')

    if np.any(valid):
        idx = np.flatnonzero(valid)
        d1_v = d1[idx] / n1[idx, np.newaxis]
        d2_v = d2[idx] / n2[idx, np.newaxis]
        imat_v = d1_v - d2_v
        inorm = np.linalg.norm(imat_v, axis=1)
        ok_i = (inorm >= 1e-12)
        if not np.all(ok_i) and stop_on_failure:
            raise ValueError(f'Degenerate quad diagonal bisector min|d1-d2|={inorm.min()}\n{element}')
        if np.any(ok_i):
            idx2 = idx[ok_i]
            imat_v2 = imat_v[ok_i] / inorm[ok_i, np.newaxis]
            jmat_v2 = np.cross(n[idx2], imat_v2, axis=1)  # k x i
            jnorm = np.linalg.norm(jmat_v2, axis=1)
            ok_j = (jnorm >= 1e-12)
            if not np.all(ok_j) and stop_on_failure:
                raise ValueError(f'Cannot project i-axis onto element normal i={imat_v2} normal={normal[idx2]}\n{element}')
            if np.any(ok_j):
                idx3 = idx2[ok_j]
                j_ok = jmat_v2[ok_j] / jnorm[ok_j, np.newaxis]
                i_ok = np.cross(j_ok, n[idx3], axis=1)
                if out_dtype != np.float64:
                    i_ok = i_ok.astype(out_dtype)
                    j_ok = j_ok.astype(out_dtype)
                imat_out[idx3] = i_ok
                jmat_out[idx3] = j_ok

    assert xyz1.shape == imat_out.shape
    assert xyz1.shape == jmat_out.shape
    return imat_out, jmat_out


def element_coordinate_system(element,
                              normal: np.ndarray,
                              xyz1: np.ndarray,
                              xyz2: np.ndarray,
                              stop_on_failure: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the G1->G2 in-plane axes (projected onto the plane perpendicular to ``normal``).

    This is the element coordinate system for triangles and the THETA=0
    material reference for both triangles and quads.  For quads, see
    ``quad_element_coordinate_system``.
    """
    out_dtype = np.result_type(normal.dtype, xyz1.dtype, xyz2.dtype)
    neid = len(normal)
    imat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
    jmat_out = np.full((neid, 3), np.nan, dtype=out_dtype)

    n = np.asarray(normal, dtype=np.float64)
    imat = np.asarray(xyz2, dtype=np.float64) - np.asarray(xyz1, dtype=np.float64)
    normi = np.linalg.norm(imat, axis=1)
    valid = (normi >= 1e-12)
    if not np.all(valid) and stop_on_failure:
        raise ValueError(f'Degenerate G1->G2 edge min|xyz2-xyz1|={normi.min()}\n{element}')

    if np.any(valid):
        idx = np.flatnonzero(valid)
        imat_v = imat[idx] / normi[idx, np.newaxis]
        jmat_v = np.cross(n[idx], imat_v, axis=1)  # k x i
        jnorm = np.linalg.norm(jmat_v, axis=1)
        ok_j = (jnorm >= 1e-12)
        if not np.all(ok_j) and stop_on_failure:
            raise ValueError(f'Cannot project i-axis onto element normal i={imat_v} normal={normal[idx]}\n{element}')
        if np.any(ok_j):
            idx2 = idx[ok_j]
            j_ok = jmat_v[ok_j] / jnorm[ok_j, np.newaxis]
            # Re-project imat into the plane orthogonal to normal (required for warped quads)
            i_ok = np.cross(j_ok, n[idx2], axis=1)
            if out_dtype != np.float64:
                i_ok = i_ok.astype(out_dtype)
                j_ok = j_ok.astype(out_dtype)
            imat_out[idx2] = i_ok
            jmat_out[idx2] = j_ok

    assert xyz1.shape == imat_out.shape
    assert xyz1.shape == jmat_out.shape
    return imat_out, jmat_out

def rotate_by_thetad(thetad: np.ndarray,
                     imat: np.ndarray,
                     jmat: np.ndarray,
                     normal: np.ndarray):
    out_dtype = np.result_type(imat.dtype, jmat.dtype, normal.dtype)
    theta = np.radians(np.asarray(thetad, dtype=np.float64))
    cos = np.cos(theta)
    sin = np.sin(theta)

    # (n, 3, 3)
    ncoord = len(theta)
    theta_rotation = np.zeros((ncoord, 3, 3), dtype='float64')
    theta_rotation[:, 0, 0] = cos
    theta_rotation[:, 1, 1] = cos
    theta_rotation[:, 0, 1] = sin
    theta_rotation[:, 1, 0] = -sin
    theta_rotation[:, 2, 2] = 1
    #theta_rotation = np.array([
        #[cos, sin, 0.],
        #[-sin, cos, 0.],
        #[0., 0., 1.],
    #], dtype='float64')

    element_axes = np.stack([
        np.asarray(imat, dtype=np.float64),
        np.asarray(jmat, dtype=np.float64),
        np.asarray(normal, dtype=np.float64),
    ], axis=1)
    assert element_axes.shape == theta_rotation.shape

    rotated_axes = theta_rotation @ element_axes
    assert rotated_axes.shape == theta_rotation.shape
    imat2 = rotated_axes[:, 0, :]
    jmat2 = rotated_axes[:, 1, :]
    if out_dtype != np.float64:
        imat2 = imat2.astype(out_dtype)
        jmat2 = jmat2.astype(out_dtype)
    return imat2, jmat2
