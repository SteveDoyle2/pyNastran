import numpy as np


def validate_region_rotations(rotations: list[tuple[list[int], np.ndarray, np.ndarray,
                                                     str, float]],
                              region: np.ndarray,
                              ortho_tol: float=1e-6) -> list[tuple[np.ndarray, np.ndarray,
                                                                   np.ndarray, str, float]]:
    """
    Checks the rotate_regions sets (shared by Fluent and Cart3D)

    Parameters
    ----------
    rotations : list[(region_ids, origin, axes, axis, angle)]
        see Fluent.rotate_regions
    region : (nelements,) int ndarray
        the region of every element in the model
    ortho_tol : float; default=1e-6
        tolerance on axes @ axes.T == I and det(axes) == 1

    Returns
    -------
    sets : list[(region_ids, origin, rotation_matrix, axis, angle)]
        rotation_matrix : (3, 3) float ndarray
            the basic-frame rotation; xyz_new = origin + (xyz - origin) @ R.T
    """
    all_regions = np.unique(region)
    sets = []
    used_regions = {}
    for iset, rotation in enumerate(rotations):
        if len(rotation) != 5:
            raise ValueError(f'set {iset}: expected (region_ids, origin, axes, axis, angle); '
                             f'got {len(rotation)} values')
        region_ids, origin, axes, axis, angle = rotation
        region_ids = np.unique(np.asarray(region_ids).ravel())
        origin = np.asarray(origin, dtype='float64')
        axes = np.asarray(axes, dtype='float64')
        if axis not in ('x', 'y', 'z'):
            raise ValueError(f'set {iset}: axis must be x, y, or z; axis={axis!r}')
        if not np.isfinite(angle):
            raise ValueError(f'set {iset}: angle must be finite; angle={angle}')

        missing = np.setdiff1d(region_ids, all_regions)
        if len(missing):
            raise KeyError(f'set {iset}: region ids not found: {missing.tolist()}; '
                           f'regions={all_regions.tolist()}')
        for region_id in region_ids.tolist():
            if region_id in used_regions:
                raise ValueError(f'set {iset}: region {region_id} is also in '
                                 f'set {used_regions[region_id]}')
            used_regions[region_id] = iset
        if origin.shape != (3,):
            raise ValueError(f'set {iset}: origin must be (3,); shape={origin.shape}')
        if axes.shape != (3, 3):
            raise ValueError(f'set {iset}: axes must be (3, 3); shape={axes.shape}')
        ortho_error = np.abs(axes @ axes.T - np.eye(3)).max()
        det = np.linalg.det(axes)
        if ortho_error > ortho_tol or abs(det - 1.) > ortho_tol:
            raise ValueError(f'set {iset}: axes must be orthonormal and right-handed; '
                             f'max|axes @ axes.T - I|={ortho_error:g}; det={det:g}\n'
                             f'axes=\n{axes}')
        rotation_matrix = axes.T @ _axis_rotation_matrix(axis, angle) @ axes
        sets.append((region_ids, origin, rotation_matrix, axis, angle))
    return sets

def check_rotation_origin(log, iset: int, region_ids: np.ndarray,
                          origin: np.ndarray, xyz: np.ndarray) -> float:
    """
    Warns if the rotation origin is far from the rotated regions.

    A hinge line normally lies on or inside the surface's bounding box,
    so an origin more than one bounding-box diagonal away from the box
    is likely a typo or a units mixup and would fling the surface away.

    Parameters
    ----------
    log : SimpleLogger
        the log
    iset : int
        the set index (for the message)
    region_ids : (nregions,) int ndarray
        the regions in the set (for the message)
    origin : (3,) float ndarray
        the rotation origin
    xyz : (nnodes, 3) float ndarray
        the nodes of the set before rotation

    Returns
    -------
    distance : float
        distance from the origin to the set's bounding box (0 if inside)
    """
    xyz_min = xyz.min(axis=0)
    xyz_max = xyz.max(axis=0)
    diagonal = np.linalg.norm(xyz_max - xyz_min)
    # distance from the origin to the nearest point of the box
    distance = np.linalg.norm(origin - np.clip(origin, xyz_min, xyz_max))
    if distance > diagonal:
        log.warning(f'set {iset}: regions={region_ids.tolist()} origin={origin.tolist()} '
                    f'is {distance:g} from the regions, which are {diagonal:g} across '
                    f'(bounding box min={xyz_min.tolist()} max={xyz_max.tolist()}); '
                    f'the regions will rotate far away; is the origin correct?')
    return distance


def _axis_rotation_matrix(axis: str, angle_deg: float) -> np.ndarray:
    """right-hand rotation matrix about x, y, or z (active; v_new = R @ v)"""
    theta = np.radians(angle_deg)
    c, s = np.cos(theta), np.sin(theta)
    if axis == 'x':
        return np.array([[1., 0., 0.], [0., c, -s], [0., s, c]])
    if axis == 'y':
        return np.array([[c, 0., s], [0., 1., 0.], [-s, 0., c]])
    assert axis == 'z', axis
    return np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])


def get_visible_region_index(region: np.ndarray,
                             regions_to_include=(),
                             regions_to_remove=()) -> np.ndarray:
    """
    Gets the 0-based element indices that are shown (shared by Fluent and Cart3D)

    Parameters
    ----------
    region : (nelements,) int ndarray
        the region of every element in the model
    regions_to_include : list[int]; default=()
        if non-empty, only these regions are shown
    regions_to_remove : list[int]; default=()
        these regions are hidden

    Returns
    -------
    ielement : (nshown,) int ndarray
        the sorted 0-based element (vtk cell) indices to show

    Notes
    -----
    If both are defined, the include list is applied first and the remove
    list is then subtracted from it (the preferences menu warns about this).
    """
    region = np.asarray(region)
    is_shown = np.ones(len(region), dtype='bool')
    if len(regions_to_include):
        is_shown = np.isin(region, np.asarray(regions_to_include))
    if len(regions_to_remove):
        is_shown &= ~np.isin(region, np.asarray(regions_to_remove))
    return np.where(is_shown)[0]


def sum_region_forces_moments(pressure: np.ndarray,
                              area: np.ndarray,
                              centroid: np.ndarray,
                              normal: np.ndarray,
                              region: np.ndarray,
                              region_ids,
                              xyz_sum,
                              scale: float=1.0) -> tuple[np.ndarray, np.ndarray, int]:
    """
    Sums the pressure loads of multiple regions about a point
    (shared by Fluent and Cart3D)

    f_i = scale * p_i * A_i * n_i
    F   = sum(f_i)
    M   = sum((c_i - xyz_sum) x f_i)

    Parameters
    ----------
    pressure : (nelements,) float ndarray
        the centroidal pressure (e.g., Pressure or Cp)
    area : (nelements,) float ndarray
        the element area
    centroid : (nelements, 3) float ndarray
        the element centroid in the global (basic) frame
    normal : (nelements, 3) float ndarray
        the element unit normal in the global (basic) frame
    region : (nelements,) int ndarray
        the region of every element
    region_ids : list[int]
        the regions to sum
    xyz_sum : (3,) float ndarray
        the summation point in the global (basic) frame
    scale : float; default=1.0
        scales the pressure (e.g., use q to turn Cp into a pressure)

    Returns
    -------
    force : (3,) float ndarray
        Fx, Fy, Fz in the global (basic) frame
    moment : (3,) float ndarray
        Mx, My, Mz about xyz_sum in the global (basic) frame
    nelements : int
        the number of summed elements

    Notes
    -----
    - The sign convention matches compute_cp_force_moment_coefficients
      (f = +p*A*n), so the normal must point into the body (e.g., Fluent
      wall normals point out of the fluid). Flip the sign of scale if the
      normals point out of the body.
    - Units are consistent: force = [pressure]*[length]^2 and
      moment = [force]*[length] in the units of the inputs.
    - NaN pressures (e.g., Cart3D nodes with rho=0) are skipped.
    """
    xyz_sum = np.asarray(xyz_sum, dtype='float64').ravel()
    assert xyz_sum.shape == (3,), xyz_sum.shape
    is_summed = np.isin(region, np.asarray(list(region_ids)))
    pressure = np.asarray(pressure, dtype='float64')[is_summed]
    is_summed_finite = np.isfinite(pressure)
    pressure = pressure[is_summed_finite]
    area = np.asarray(area, dtype='float64')[is_summed][is_summed_finite]
    centroid = np.asarray(centroid, dtype='float64')[is_summed, :][is_summed_finite, :]
    normal = np.asarray(normal, dtype='float64')[is_summed, :][is_summed_finite, :]

    forces = (scale * pressure * area)[:, np.newaxis] * normal
    force = forces.sum(axis=0)
    moment = np.cross(centroid - xyz_sum, forces).sum(axis=0)
    return force, moment, len(pressure)


def rotate_forces_moments(force: np.ndarray,
                          moment: np.ndarray,
                          axis: str,
                          angle_deg: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Transforms a summed force/moment into a frame that is the global frame
    rotated about one of its axes (shared by Fluent and Cart3D)

    Parameters
    ----------
    force / moment : (3,) float ndarray
        the force/moment in the global frame (about the summation point)
    axis : str
        x, y, or z; the global axis to rotate about
    angle_deg : float
        the right-hand rotation angle in degrees

    Returns
    -------
    force_rotated / moment_rotated : (3,) float ndarray
        the force/moment in the rotated frame
    rotation_matrix : (3, 3) float ndarray
        the columns are the rotated x', y', z' axes in the global frame

    Notes
    -----
    F' = R^T @ F and M' = R^T @ M.  The moment is about the same point,
    so rotating after summing is exact (no r x F term).
    e.g., axis='z', angle=90: x' = +Y, so F=(0, 1, 0) -> F'=(1, 0, 0)
    """
    if axis not in ('x', 'y', 'z'):
        raise ValueError(f'axis must be x, y, or z; axis={axis!r}')
    if not np.isfinite(angle_deg):
        raise ValueError(f'angle must be finite; angle={angle_deg}')
    rotation_matrix = _axis_rotation_matrix(axis, angle_deg)
    force_rotated = rotation_matrix.T @ np.asarray(force, dtype='float64')
    moment_rotated = rotation_matrix.T @ np.asarray(moment, dtype='float64')
    return force_rotated, moment_rotated, rotation_matrix
