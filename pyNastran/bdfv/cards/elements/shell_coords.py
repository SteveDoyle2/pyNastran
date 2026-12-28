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


def _norm3(a: np.ndarray) -> np.ndarray:
    """Fast Euclidean row norm for (N, 3) arrays."""
    sq = np.einsum('ij,ij->i', a, a)
    np.sqrt(sq, out=sq)
    return sq


def _lookup_coord_indices(coord_ids: np.ndarray, cids: np.ndarray) -> np.ndarray:
    """Map coordinate IDs to indices in sorted coord.coord_id."""
    n = coord_ids.size
    if n > 0 and (int(coord_ids[-1]) - int(coord_ids[0]) == n - 1):
        if n <= 1 or bool(np.all(coord_ids[1:] > coord_ids[:-1])):
            return cids - coord_ids[0]
    return np.searchsorted(coord_ids, cids)


def _project_i_to_plane(
        element,
        normali: np.ndarray,
        i_vec: np.ndarray,
        valid: np.ndarray | None,
        out_dtype: np.dtype,
        stop_on_failure: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Project i_vec onto the plane perpendicular to unit normali."""
    jmati = _cross3(normali, i_vec)  # k x i
    jnorm = _norm3(jmati)
    ok_j = (jnorm >= 1e-12)
    if valid is None:
        if np.all(ok_j):
            inv = np.reciprocal(jnorm)
            jmati *= inv[:, np.newaxis]
            i_ok = _cross3(jmati, normali)
            if out_dtype != np.float64:
                i_ok = i_ok.astype(out_dtype)
                jmati = jmati.astype(out_dtype)
            return i_ok, jmati
        if stop_on_failure:
            raise ValueError(f'Cannot project i-axis onto element normal i={i_vec} normal={normali}\n{element}')
        valid_mask = ok_j
    else:
        bad_j = valid & ~ok_j
        if np.any(bad_j):
            if stop_on_failure:
                raise ValueError(f'Cannot project i-axis onto element normal i={i_vec} normal={normali}\n{element}')
            valid = valid & ok_j
        if np.all(valid):
            inv = np.reciprocal(jnorm)
            jmati *= inv[:, np.newaxis]
            i_ok = _cross3(jmati, normali)
            if out_dtype != np.float64:
                i_ok = i_ok.astype(out_dtype)
                jmati = jmati.astype(out_dtype)
            return i_ok, jmati
        valid_mask = valid

    neid = len(normali)
    imat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
    jmat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
    if np.any(valid_mask):
        j_ok = jmati[valid_mask] / jnorm[valid_mask, np.newaxis]
        i_ok = _cross3(j_ok, normali[valid_mask])
        if out_dtype != np.float64:
            i_ok = i_ok.astype(out_dtype)
            j_ok = j_ok.astype(out_dtype)
        imat_out[valid_mask] = i_ok
        jmat_out[valid_mask] = j_ok
    return imat_out, jmat_out


def material_coordinate_system(element,
                               normal: np.ndarray,
                               xyz1: np.ndarray,
                               xyz2: np.ndarray,
                               centroid: np.ndarray | None = None,
                               stop_on_failure: bool = True) -> tuple[np.ndarray,
                                                                      np.ndarray]:
    """helper function for material_coordinate_system"""
    theta = element.theta
    mcid = element.mcid
    itheta = (mcid == -1)
    ntheta = int(np.count_nonzero(itheta))
    neid = len(mcid)
    nmcid = neid - ntheta

    if neid == 0:  # pragma: no cover
        raise NotImplementedError((ntheta, nmcid))

    out_dtype = np.result_type(normal.dtype, xyz1.dtype, xyz2.dtype)

    # Fast path 1: all elements use theta (no MCID)
    if nmcid == 0:
        imat, jmat = element_coordinate_system(
            element, normal, xyz1, xyz2, stop_on_failure=stop_on_failure)
        if np.all(theta == 0.):
            return imat, jmat
        nonzero = (theta != 0.)
        if np.all(nonzero):
            return rotate_by_thetad(theta, imat, jmat, normal)
        imati, jmati = rotate_by_thetad(
            theta[nonzero], imat[nonzero], jmat[nonzero], normal[nonzero])
        imat[nonzero] = imati
        jmat[nonzero] = jmati
        return imat, jmat

    def _compute_mcid_axes(normali: np.ndarray, cids: np.ndarray,
                           imcid_mask: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
        coord = element.model.coord
        icoord = _lookup_coord_indices(coord.coord_id, cids)
        # Check at the coord-card level whether any C/S coords exist in the model
        coord_types_all = coord.coord_type
        has_curvilinear = bool(np.any((coord_types_all == 'C') | (coord_types_all == 'S')))

        if not has_curvilinear:
            i_vec = np.asarray(coord.i[icoord], dtype=np.float64)
            return _project_i_to_plane(
                element, normali, i_vec, None, out_dtype, stop_on_failure)

        ctypes = coord_types_all[icoord]
        is_c = (ctypes == 'C')
        is_s = (ctypes == 'S')
        any_c = bool(np.any(is_c))
        any_s = bool(np.any(is_s))
        if not (any_c or any_s):
            i_vec = np.asarray(coord.i[icoord], dtype=np.float64)
            return _project_i_to_plane(
                element, normali, i_vec, None, out_dtype, stop_on_failure)

        i_vec = np.array(coord.i[icoord], dtype=np.float64, copy=True)
        valid = np.ones(len(cids), dtype=bool)
        centroid_all = element.centroid() if centroid is None else centroid
        cent_sub = centroid_all if imcid_mask is None else centroid_all[imcid_mask]
        dp = np.asarray(cent_sub, dtype=np.float64) - np.asarray(coord.origin[icoord], dtype=np.float64)

        if any_c:
            all_c = bool(np.all(is_c))
            if all_c:
                i_c = np.asarray(coord.i[icoord], dtype=np.float64)
                j_c = np.asarray(coord.j[icoord], dtype=np.float64)
                dp_c = dp
            else:
                icoord_c = icoord[is_c]
                i_c = np.asarray(coord.i[icoord_c], dtype=np.float64)
                j_c = np.asarray(coord.j[icoord_c], dtype=np.float64)
                dp_c = dp[is_c]
            x_loc = np.einsum('ij,ij->i', i_c, dp_c)
            y_loc = np.einsum('ij,ij->i', j_c, dp_c)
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
                inv_r = np.reciprocal(r[good_c])
                i_vec[c_idx[good_c]] = (
                    (x_loc[good_c] * inv_r)[:, np.newaxis] * i_c[good_c]
                    + (y_loc[good_c] * inv_r)[:, np.newaxis] * j_c[good_c]
                )
            else:
                inv_r = np.reciprocal(r)
                res_c = (x_loc * inv_r)[:, np.newaxis] * i_c
                res_c += (y_loc * inv_r)[:, np.newaxis] * j_c
                if all_c:
                    i_vec = res_c
                else:
                    i_vec[is_c] = res_c

        if any_s:
            all_s = bool(np.all(is_s))
            dp_s = dp if all_s else dp[is_s]
            R = _norm3(dp_s)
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
                i_vec[s_idx[good_s]] = dp_s[good_s] / R[good_s, np.newaxis]
            else:
                res_s = dp_s / R[:, np.newaxis]
                if all_s:
                    i_vec = res_s
                else:
                    i_vec[is_s] = res_s

        return _project_i_to_plane(
            element, normali, i_vec, valid, out_dtype, stop_on_failure)

    # Fast path 2: all elements use MCID (no theta)
    if ntheta == 0:
        normali = np.asarray(normal, dtype=np.float64)
        return _compute_mcid_axes(normali, mcid, None)

    # Mixed path: some MCID, some theta
    imcid = ~itheta
    imat = np.full((neid, 3), np.nan, dtype=out_dtype)
    jmat = np.full((neid, 3), np.nan, dtype=out_dtype)

    normali_m = np.asarray(normal[imcid], dtype=np.float64)
    im_m, jm_m = _compute_mcid_axes(normali_m, mcid[imcid], imcid)
    imat[imcid] = im_m
    jmat[imcid] = jm_m

    thetai = theta[itheta]
    normali_t = normal[itheta]
    imati, jmati = element_coordinate_system(
        element, normali_t, xyz1[itheta], xyz2[itheta], stop_on_failure=stop_on_failure)
    if not np.all(thetai == 0.):
        nz = (thetai != 0.)
        if np.all(nz):
            imati, jmati = rotate_by_thetad(thetai, imati, jmati, normali_t)
        else:
            ir, jr = rotate_by_thetad(thetai[nz], imati[nz], jmati[nz], normali_t[nz])
            imati[nz] = ir
            jmati[nz] = jr
    imat[itheta] = imati
    jmat[itheta] = jmati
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

    n = np.asarray(normal, dtype=np.float64)
    d1 = np.subtract(xyz3, xyz1, dtype=np.float64)
    d2 = np.subtract(xyz4, xyz2, dtype=np.float64)
    # Project diagonals onto the mean plane perpendicular to normal (handles warped quads)
    d1 -= np.einsum('ij,ij->i', d1, n)[:, np.newaxis] * n
    d2 -= np.einsum('ij,ij->i', d2, n)[:, np.newaxis] * n
    n1 = _norm3(d1)
    n2 = _norm3(d2)
    valid = (n1 >= 1e-12) & (n2 >= 1e-12)

    if np.all(valid):
        inv1 = np.reciprocal(n1)
        inv2 = np.reciprocal(n2)
        d1 *= inv1[:, np.newaxis]
        d2 *= inv2[:, np.newaxis]
        d1 -= d2
        inorm = _norm3(d1)
        ok_i = (inorm >= 1e-12)
        if np.all(ok_i):
            d1 *= np.reciprocal(inorm)[:, np.newaxis]
            jmat = _cross3(n, d1, out=d2)  # k x i, reusing d2
            jnorm = _norm3(jmat)
            ok_j = (jnorm >= 1e-12)
            if np.all(ok_j):
                jmat *= np.reciprocal(jnorm)[:, np.newaxis]
                imat = _cross3(jmat, n, out=d1)  # reusing d1
                if out_dtype != np.float64:
                    imat = imat.astype(out_dtype)
                    jmat = jmat.astype(out_dtype)
                return imat, jmat
            if stop_on_failure:
                raise ValueError(f'Cannot project i-axis onto element normal i={d1} normal={normal}\n{element}')
            imat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
            jmat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
            if np.any(ok_j):
                j_ok = jmat[ok_j] / jnorm[ok_j, np.newaxis]
                i_ok = _cross3(j_ok, n[ok_j])
                if out_dtype != np.float64:
                    i_ok = i_ok.astype(out_dtype)
                    j_ok = j_ok.astype(out_dtype)
                imat_out[ok_j] = i_ok
                jmat_out[ok_j] = j_ok
            return imat_out, jmat_out
        if stop_on_failure:
            raise ValueError(f'Degenerate quad diagonal bisector min|d1-d2|={inorm.min()}\n{element}')
        imat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
        jmat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
        if np.any(ok_i):
            idx2 = np.flatnonzero(ok_i)
            imat_v2 = d1[idx2] / inorm[idx2, np.newaxis]
            jmat_v2 = _cross3(n[idx2], imat_v2)
            jnorm = _norm3(jmat_v2)
            ok_j = (jnorm >= 1e-12)
            if not np.all(ok_j) and stop_on_failure:
                raise ValueError(f'Cannot project i-axis onto element normal i={imat_v2} normal={normal[idx2]}\n{element}')
            if np.any(ok_j):
                idx3 = idx2[ok_j]
                j_ok = jmat_v2[ok_j] / jnorm[ok_j, np.newaxis]
                i_ok = _cross3(j_ok, n[idx3])
                if out_dtype != np.float64:
                    i_ok = i_ok.astype(out_dtype)
                    j_ok = j_ok.astype(out_dtype)
                imat_out[idx3] = i_ok
                jmat_out[idx3] = j_ok
        return imat_out, jmat_out

    if stop_on_failure:
        raise ValueError(f'Degenerate quad diagonal(s) min|d1|={n1.min()}, min|d2|={n2.min()}\n{element}')

    imat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
    jmat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
    if np.any(valid):
        idx = np.flatnonzero(valid)
        d1_v = d1[idx] / n1[idx, np.newaxis]
        d2_v = d2[idx] / n2[idx, np.newaxis]
        imat_v = d1_v - d2_v
        inorm = _norm3(imat_v)
        ok_i = (inorm >= 1e-12)
        if np.any(ok_i):
            idx2 = idx[ok_i]
            imat_v2 = imat_v[ok_i] / inorm[ok_i, np.newaxis]
            jmat_v2 = _cross3(n[idx2], imat_v2)
            jnorm = _norm3(jmat_v2)
            ok_j = (jnorm >= 1e-12)
            if np.any(ok_j):
                idx3 = idx2[ok_j]
                j_ok = jmat_v2[ok_j] / jnorm[ok_j, np.newaxis]
                i_ok = _cross3(j_ok, n[idx3])
                if out_dtype != np.float64:
                    i_ok = i_ok.astype(out_dtype)
                    j_ok = j_ok.astype(out_dtype)
                imat_out[idx3] = i_ok
                jmat_out[idx3] = j_ok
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

    n = np.asarray(normal, dtype=np.float64)
    imat = np.subtract(xyz2, xyz1, dtype=np.float64)
    normi = _norm3(imat)
    valid = (normi >= 1e-12)

    if np.all(valid):
        imat *= np.reciprocal(normi)[:, np.newaxis]
        jmat = _cross3(n, imat)  # k x i
        jnorm = _norm3(jmat)
        ok_j = (jnorm >= 1e-12)
        if np.all(ok_j):
            jmat *= np.reciprocal(jnorm)[:, np.newaxis]
            # Re-project imat into the plane orthogonal to normal (required for warped quads)
            imat = _cross3(jmat, n, out=imat)
            if out_dtype != np.float64:
                imat = imat.astype(out_dtype)
                jmat = jmat.astype(out_dtype)
            return imat, jmat
        if stop_on_failure:
            raise ValueError(f'Cannot project i-axis onto element normal i={imat} normal={normal}\n{element}')
        imat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
        jmat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
        if np.any(ok_j):
            j_ok = jmat[ok_j] / jnorm[ok_j, np.newaxis]
            i_ok = _cross3(j_ok, n[ok_j])
            if out_dtype != np.float64:
                i_ok = i_ok.astype(out_dtype)
                j_ok = j_ok.astype(out_dtype)
            imat_out[ok_j] = i_ok
            jmat_out[ok_j] = j_ok
        return imat_out, jmat_out

    if stop_on_failure:
        raise ValueError(f'Degenerate G1->G2 edge min|xyz2-xyz1|={normi.min()}\n{element}')

    imat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
    jmat_out = np.full((neid, 3), np.nan, dtype=out_dtype)
    if np.any(valid):
        idx = np.flatnonzero(valid)
        imat_v = imat[idx] / normi[idx, np.newaxis]
        jmat_v = _cross3(n[idx], imat_v)
        jnorm = _norm3(jmat_v)
        ok_j = (jnorm >= 1e-12)
        if np.any(ok_j):
            idx2 = idx[ok_j]
            j_ok = jmat_v[ok_j] / jnorm[ok_j, np.newaxis]
            i_ok = _cross3(j_ok, n[idx2])
            if out_dtype != np.float64:
                i_ok = i_ok.astype(out_dtype)
                j_ok = j_ok.astype(out_dtype)
            imat_out[idx2] = i_ok
            jmat_out[idx2] = j_ok
    return imat_out, jmat_out

def rotate_by_thetad(thetad: np.ndarray,
                     imat: np.ndarray,
                     jmat: np.ndarray,
                     normal: np.ndarray):
    out_dtype = np.result_type(imat.dtype, jmat.dtype, normal.dtype)
    theta = np.radians(np.asarray(thetad, dtype=np.float64))
    cos = np.cos(theta)[:, np.newaxis]
    sin = np.sin(theta)[:, np.newaxis]

    im = np.asarray(imat, dtype=np.float64)
    jm = np.asarray(jmat, dtype=np.float64)
    imat2 = cos * im
    imat2 += sin * jm
    jmat2 = cos * jm
    jmat2 -= sin * im
    if out_dtype != np.float64:
        imat2 = imat2.astype(out_dtype)
        jmat2 = jmat2.astype(out_dtype)
    return imat2, jmat2
