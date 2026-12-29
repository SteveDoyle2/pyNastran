import numpy as np
import numpy.typing as npt


def _hypot(*terms: np.ndarray) -> np.ndarray:
    """
    sqrt(sum(term**2)) without squaring, so float32 doesn't underflow

    Notes
    -----
    The stress functions below are written as hypot of linear terms instead
    of sqrt of squares (e.g., oxx**2 + oyy**2 - oxx*oyy =
    ((oxx - oyy)**2 + oxx**2 + oyy**2) / 2).  Squaring a float32 below ~1e-19
    underflows; hypot doesn't, so the results stay in the input precision
    without upcasting.  The remaining scaling (e.g., / 2) can still round
    a ~1e-38 result to a subnormal float32, which is a correct result, so
    callers ignore that underflow.
    """
    out = terms[0]
    for term in terms[1:]:
        out = np.hypot(out, term)
    return out


def max_shear_2d(oxx: np.ndarray,
                 oyy: np.ndarray,
                 txy: np.ndarray,
                 is_stress: bool) -> np.ndarray:
    """
    per nastran elements.pdf

    not verified for stress/strain
    same as Tresca?
    """
    with np.errstate(under='ignore'):  # subnormal rounding; see _hypot
        if is_stress:
            # sqrt((oxx - oyy) ** 2 / 4 + txy ** 2)
            max_sheari = 0.5 * _hypot(oxx - oyy, 2. * txy)
        else:
            # sqrt((oxx - oyy) ** 2 + txy ** 2)
            max_sheari = _hypot(oxx - oyy, txy)
    return max_sheari

def max_shear(omax: np.ndarray,
              omin: np.ndarray, is_stress: bool) -> np.ndarray:
    """
    not verified for stress/strain
    same as Tresca?
    """
    with np.errstate(under='ignore'):  # subnormal rounding of / 2
        if is_stress:
            max_sheari = np.abs(omax - omin) / 2.
        else:
            max_sheari = np.abs(omax - omin)
    return max_sheari


def von_mises_2d(oxx: np.ndarray,
                 oyy: np.ndarray,
                 txy: np.ndarray,
                 is_stress: bool) -> np.ndarray:
    """verified for stress/strain"""
    # oxx**2 + oyy**2 - oxx*oyy = ((oxx - oyy)**2 + oxx**2 + oyy**2) / 2
    if is_stress:
        # sqrt(oxx**2 + oyy**2 - oxx*oyy + 3*txy**2)
        with np.errstate(under='ignore'):  # subnormal rounding; see _hypot
            ovm = _hypot(oxx - oyy, oxx, oyy, 6. ** 0.5 * txy) / 2. ** 0.5
    else:
        # center = (oxx + oyy) / 2
        # radius = np.sqrt((oxx - oyy) ** 2 / 4 + txy ** 2 / 4)
        # eig_max = center + radius
        # eig_min = center - radius
        # return von_mises_2d(eig_max, eig_min, txy*0, is_stress=True)
        # sqrt(4/9 * (oxx**2 + oyy**2 - oxx*oyy) + txy**2 / 3)
        with np.errstate(under='ignore'):  # subnormal rounding; see _hypot
            ovm = _hypot(oxx - oyy, oxx, oyy, 1.5 ** 0.5 * txy) * (2. ** 0.5 / 3.)
        assert np.all(np.isfinite(ovm))
    return ovm


def ovm_shear_2d(oxx: npt.NDArray,
                 oyy: npt.NDArray,
                 txy: npt.NDArray,
                 o1: npt.NDArray,
                 o2: npt.NDArray,
                 is_von_mises: bool,
                 is_stress: bool):
    if is_von_mises:
        ovm_shear = von_mises_2d(oxx, oyy, txy, is_stress)
    else:
        # max shear
        ovm_shear = max_shear_2d(oxx, oyy, txy, is_stress)
    return ovm_shear

def principal_2d(oxx: npt.NDArray,
                 oyy: npt.NDArray,
                 txy: npt.NDArray,
                 is_stress: bool) -> tuple[npt.NDArray, npt.NDArray]:
    """
    https://www.simscale.com/docs/simwiki/fea-finite-element-analysis/principal-stress-and-principal-strain/
    """
    with np.errstate(under='ignore'):  # subnormal rounding; see _hypot
        center = (oxx + oyy) / 2
        if is_stress:
            # sqrt((oxx - oyy) ** 2 / 4 + txy ** 2)
            radius = 0.5 * _hypot(oxx - oyy, 2. * txy)
        else:
            # 0.5 * sqrt((oxx - oyy) ** 2 + txy ** 2)
            radius = 0.5 * _hypot(oxx - oyy, txy)
        eig_max = center + radius
        eig_min = center - radius
    return eig_max, eig_min


def von_mises_3d(oxx: npt.NDArray,
                 oyy: npt.NDArray,
                 ozz: npt.NDArray,
                 txy: npt.NDArray,
                 tyz: npt.NDArray,
                 txz: npt.NDArray,
                 is_stress: bool) -> npt.NDArray:
    """
    verified for von mises stress/strain
    """
    if is_stress:
        # octehedral = 1 / 3 * np.sqrt(
        #     (oxx - oyy) ** 2 + (oyy - ozz) ** 2 + (oxx - ozz) ** 2 +
        #     6. * (txy ** 2 + tyz ** 2 + txz ** 2))
        # ovm_shear = 3 * octehedral / 2 ** 0.5
        # ovm_shear = 1 / 2 ** 0.5 * np.sqrt(
        #     (oxx - oyy) ** 2 + (oyy - ozz) ** 2 + (oxx - ozz) ** 2 +
        #     6. * (txy ** 2 + tyz ** 2 + txz ** 2))

        # sqrt(0.5 * ((oxx - oyy)**2 + (oyy - ozz)**2 + (oxx - ozz)**2) +
        #      3 * (txy**2 + tyz**2 + txz**2))
        s6 = 6. ** 0.5
        with np.errstate(under='ignore'):  # subnormal rounding; see _hypot
            vm = _hypot(oxx - oyy, oyy - ozz, oxx - ozz,
                        s6 * txy, s6 * tyz, s6 * txz) / 2. ** 0.5
    else:
        # octaedral = np.sqrt(
        #     1/9 * ((oxx - oyy) ** 2 + (oyy - ozz) ** 2 + (oxx - ozz) ** 2) +
        #     1/6 * (txy ** 2 + tyz ** 2 + txz ** 2))
        # sqrt(2/9 * ((oxx - oyy)**2 + (oyy - ozz)**2 + (oxx - ozz)**2) +
        #      1/3 * (txy**2 + tyz**2 + txz**2))
        s15 = 1.5 ** 0.5
        with np.errstate(under='ignore'):  # subnormal rounding; see _hypot
            vm = _hypot(oxx - oyy, oyy - ozz, oxx - ozz,
                        s15 * txy, s15 * tyz, s15 * txz) * (2. ** 0.5 / 3.)
        # vm = np.sqrt(
        #     0.5 * ((oxx - oyy) ** 2 + (oyy - ozz) ** 2 + (oxx - ozz) ** 2) +
        #     3 * (txy ** 2 + tyz ** 2 + txz ** 2))
    return vm


def octahedral_shear_3d(oxx: npt.NDArray,
                        oyy: npt.NDArray,
                        ozz: npt.NDArray,
                        txy: npt.NDArray,
                        tyz: npt.NDArray,
                        txz: npt.NDArray,
                        is_stress: bool) -> npt.NDArray:
    """
    verified for octahedral shear stress/strain against NX Nastran 2412
    """
    if is_stress:
        # tau_oct = 1/3 * sqrt((oxx - oyy)**2 + (oyy - ozz)**2 + (oxx - ozz)**2 +
        #                      6 * (txy**2 + tyz**2 + txz**2))
        s6 = 6. ** 0.5
        with np.errstate(under='ignore'):  # subnormal rounding; see _hypot
            oct_shear = _hypot(oxx - oyy, oyy - ozz, oxx - ozz,
                               s6 * txy, s6 * tyz, s6 * txz) / 3.
    else:
        # eps_oct = 1/3 * sqrt((exx - eyy)**2 + (eyy - ezz)**2 + (exx - ezz)**2 +
        #                      3/2 * (gxy**2 + gyz**2 + gzx**2))
        s15 = 1.5 ** 0.5
        with np.errstate(under='ignore'):  # subnormal rounding; see _hypot
            oct_shear = _hypot(oxx - oyy, oyy - ozz, oxx - ozz,
                               s15 * txy, s15 * tyz, s15 * txz) / 3.
    return oct_shear


def ovm_shear_3d(oxx: npt.NDArray, oyy: npt.NDArray, ozz: npt.NDArray,
                 txy: npt.NDArray, tyz: npt.NDArray, txz: npt.NDArray,
                 o1: npt.NDArray, o3: npt.NDArray,
                 is_von_mises: bool,
                 is_stress: bool):
    """
    verified for von mises and octahedral shear stress/strain against NX Nastran 2412
    """
    if is_von_mises:
        ovm_shear = von_mises_3d(oxx, oyy, ozz, txy, tyz, txz, is_stress)
    else:
        # Nastran outputs octahedral shear for solid STRESS(SHEAR) / STRAIN(SHEAR)
        ovm_shear = octahedral_shear_3d(oxx, oyy, ozz, txy, tyz, txz, is_stress)
    return ovm_shear

def max_shear_3d(omax: np.ndarray, omin: np.ndarray,
                 is_stress: bool) -> np.ndarray:
    if is_stress:
        ovm_shear = (omax - omin) / 2.
    else:
        ovm_shear = (omax - omin) / 2.
    return ovm_shear


def principal_components_3d(ntimes: int, nelements_nnodes: int,
                            oxx: np.ndarray, oyy: np.ndarray, ozz: np.ndarray,
                            txy: np.ndarray, tyz: np.ndarray, txz: np.ndarray,
                            is_stress: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    verified for principal stress and strain against NX Nastran 2412

    # seems we should use no negative signs on the cross terms
    https://www.engapplets.vt.edu/Mohr/java/nsfapplets/MohrCircles2-3D/Theory/theory.htm
    """
    # if self.is_stress:
    #     a = oxx + oyy + ozz
    #     b = oxx*oyy + oyy*ozz + oxx*ozz - (txy**2 + tyz**2 + txz**2)
    #     c = oxx*oyy*ozz + 2*txy*tyz*txz - oxx*tyz**2 - oyy*txz**2 - ozz*txy**2

    a_matrix = np.full((ntimes * nelements_nnodes, 3, 3), np.nan, dtype='float64')
    #print(a_matrix.shape, oxx.shape)
    a_matrix[:, 0, 0] = oxx
    a_matrix[:, 1, 1] = oyy
    a_matrix[:, 2, 2] = ozz

    # we're only filling the lower part of the A matrix
    if is_stress:
        a_matrix[:, 1, 0] = txy
        a_matrix[:, 2, 0] = txz
        a_matrix[:, 2, 1] = tyz
    else:
        a_matrix[:, 1, 0] = txy / 2.
        a_matrix[:, 2, 0] = txz / 2.
        a_matrix[:, 2, 1] = tyz / 2.

    eigs = np.linalg.eigvalsh(a_matrix, UPLO='L')  # array = (..., M, M) array

    dtype = oxx.dtype
    omax = eigs[:, 2].astype(dtype)  # max
    omid = eigs[:, 1].astype(dtype)  # mid
    omin = eigs[:, 0].astype(dtype)  # min
    return omax, omid, omin
