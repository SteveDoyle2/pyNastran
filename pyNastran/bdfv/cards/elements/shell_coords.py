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


def get_shell_element_coordinate_system(model: BDF) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                                             np.ndarray, np.ndarray]:
    shell_element_cards = [card for card in model.shell_element_cards
                           if card.n > 0]
    if len(shell_element_cards) == 0:
        element_id = np.array([], dtype='int32')
        length = np.array([], dtype='int32')
        centroid = np.zeros((0, 3), dtype='float32')
        ielement = np.zeros((0, 3), dtype='float32')
        jelement = np.zeros((0, 3), dtype='float32')
        return element_id, length, centroid, ielement, jelement

    ncards, dtype = _nelements(shell_element_cards)
    element_id = np.zeros(ncards, dtype=dtype)
    length = np.full(ncards, np.nan, dtype='float32')
    centroid = np.full((ncards, 3), np.nan, dtype='float32')
    ielement = np.full((ncards, 3), np.nan, dtype='float32')
    jelement = np.full((ncards, 3), np.nan, dtype='float32')
    #normal = np.full((n, 3), np.nan, dtype='float32')
    n1 = 0
    for elem in shell_element_cards:
        n2 = n1 + elem.n
        dxyzi, centroidi, ielementi, jelementi, normali = elem.element_coordinate_system()
        element_id[n1:n2] = elem.element_id
        length[n1:n2] = dxyzi
        centroid[n1:n2, :] = centroidi
        ielement[n1:n2, :] = ielementi
        jelement[n1:n2, :] = jelementi
        #normal[n1:n2, :] = normali
        n1 = n2
    return element_id, length, centroid, ielement, jelement

def get_shell_material_coordinate_system(model: BDF) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                                              np.ndarray, np.ndarray]:

    shell_element_cards = [card for card in model.shell_element_cards
                           if card.n > 0]
    if len(shell_element_cards) == 0:
        element_id = np.array([], dtype='int32')
        length = np.array([], dtype='int32')
        centroid = np.zeros((0, 3), dtype='float32')
        ielement = np.zeros((0, 3), dtype='float32')
        jelement = np.zeros((0, 3), dtype='float32')
        return element_id, length, centroid, ielement, jelement

    ncards, dtype = _nelements(shell_element_cards)
    element_id = np.zeros(ncards, dtype=dtype)
    length = np.full(ncards, np.nan, dtype='float32')
    centroid = np.full((ncards, 3), np.nan, dtype='float32')
    ielement = np.full((ncards, 3), np.nan, dtype='float32')
    jelement = np.full((ncards, 3), np.nan, dtype='float32')
    #normal = np.full((ncards, 3), np.nan, dtype='float32')
    n1 = 0
    for elem in shell_element_cards:
        n2 = n1 + elem.n
        dxyzi, centroidi, ielementi, jelementi, normali = elem.material_coordinate_system()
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
                               centroid: np.ndarray | None = None) -> tuple[np.ndarray,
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

    imat = np.full((neid, 3), np.nan, dtype=normal.dtype)
    jmat = np.full((neid, 3), np.nan, dtype=normal.dtype)
    if nmcid:
        normali = normal[imcid, :]
        cids = mcid[imcid]
        mcid_ref = element.model.coord.slice_card_by_id(cids)
        ctypes = np.asarray(mcid_ref.coord_type)
        i = np.asarray(mcid_ref.i, dtype=normal.dtype).copy()
        if np.any((ctypes == 'C') | (ctypes == 'S')):
            centroid_all = element.centroid() if centroid is None else centroid
            dp = np.asarray(centroid_all[imcid, :], dtype=normal.dtype) - np.asarray(mcid_ref.origin, dtype=normal.dtype)

            is_c = (ctypes == 'C')
            if np.any(is_c):
                i_c = np.asarray(mcid_ref.i[is_c], dtype=normal.dtype)
                j_c = np.asarray(mcid_ref.j[is_c], dtype=normal.dtype)
                x_loc = np.einsum('ij,ij->i', i_c, dp[is_c])
                y_loc = np.einsum('ij,ij->i', j_c, dp[is_c])
                r = np.hypot(x_loc, y_loc)
                if np.any(r < 1e-12):
                    raise ValueError(
                        f'Cannot project cylindrical MCID radial axis onto element plane '
                        f'(centroid lies on cylindrical z-axis)\n{element}'
                    )
                i[is_c] = (x_loc / r)[:, np.newaxis] * i_c + (y_loc / r)[:, np.newaxis] * j_c

            is_s = (ctypes == 'S')
            if np.any(is_s):
                R = np.linalg.norm(dp[is_s], axis=1)
                if np.any(R < 1e-12):
                    raise ValueError(
                        f'Cannot project spherical MCID radial axis onto element plane '
                        f'(centroid lies at spherical origin)\n{element}'
                    )
                i[is_s] = dp[is_s] / R[:, np.newaxis]

        jmati = np.cross(normali, i, axis=1) # k x i
        jnorm = np.linalg.norm(jmati, axis=1)
        if np.any(jnorm < 1e-12):
            raise ValueError(f'Cannot project i-axis onto element normal i={i} normal={normali}\n{element}')
        jmati /= jnorm[:, np.newaxis]
        # we do an extra normalization here because
        # we had to project i onto the elemental plane
        # unlike in the next block
        imat[imcid, :] = np.cross(jmati, normali, axis=1)
        jmat[imcid, :] = jmati
        del normali, jnorm, i, mcid_ref

    if ntheta:
        # rotate by the angle theta
        thetai = theta[itheta]
        #imati = imat[itheta, :, :]
        #jmati = jmat[itheta, :, :]
        normali = normal[itheta, :]
        xyz1i = xyz1[itheta, :]
        xyz2i = xyz2[itheta, :]

        imati, jmati = element_coordinate_system(element, normali, xyz1i, xyz2i)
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


def element_coordinate_system(element,
                              normal: np.ndarray,
                              xyz1: np.ndarray,
                              xyz2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """helper function for material_coordinate_system"""
    imat = xyz2 - xyz1
    normi = np.linalg.norm(imat, axis=1)
    imat /= normi[:, np.newaxis]
    jmat = np.cross(normal, imat, axis=1) # k x i
    jnorm = np.linalg.norm(jmat, axis=1)
    try:
        jmat /= jnorm[:, np.newaxis]
    except FloatingPointError:  # pragma: no cover
        raise ValueError(f'Cannot project i-axis onto element normal i={imat} normal={normal}\n{element}')
    assert xyz1.shape == imat.shape
    assert xyz1.shape == jmat.shape
    return imat, jmat

def rotate_by_thetad(thetad: np.ndarray,
                     imat: np.ndarray,
                     jmat: np.ndarray,
                     normal: np.ndarray):
    theta = np.radians(thetad)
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

    element_axes = np.stack([imat, jmat, normal], axis=1)
    assert element_axes.shape == theta_rotation.shape

    rotated_axes = theta_rotation @ element_axes
    assert rotated_axes.shape == theta_rotation.shape
    imat2 = rotated_axes[:, 0, :]
    jmat2 = rotated_axes[:, 1, :]
    return imat2, jmat2
