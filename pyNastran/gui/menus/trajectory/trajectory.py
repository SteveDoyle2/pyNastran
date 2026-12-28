"""
Flight trajectories for the Animation menu (numpy only; no Qt/vtk)

defines:
 - Trajectory
 - TrajectoryFrames
 - read_trajectory_csv(csv_filename, frame='ENU')
 - make_trajectory(time, xyz, euler_deg, frame='ENU')
 - build_frames(trajectory, times, vehicle_axes, rotation_point, ...)
 - auto_path_scale(trajectory, units_scale, vehicle_size)

The vehicle is moved as a rigid body (a 4x4 matrix per frame), so the
results (deflection/fringe) are unchanged::

    p_display = Rw @ (p_model - cg) + cg + path_scale * units_scale * (P(t) - P(t0))
    Rw = W @ R_nb(roll, pitch, yaw) @ C

 - C : model axes -> body axes (x forward, y right, z down)
 - R_nb : body -> NED; aerospace 3-2-1 (yaw, pitch, roll) Euler angles
 - W : NED -> the display frame (z up)

"""
from __future__ import annotations
import os
import re
from typing import Optional

import numpy as np

# the input frame of the x, y, z columns
#   ENU : x east, y north, z up (altitude = z); displayed as is
#   NED : x north, y east, z down (altitude = -z); displayed as (x, -y, -z)
FRAMES = ('ENU', 'NED')

# model axes -> body axes (x forward, y right, z down); all are rotations
VEHICLE_AXES: dict[str, np.ndarray] = {
    'x aft, y right, z up': np.diag([-1., 1., -1.]),
    'x forward, y left, z up': np.diag([1., -1., -1.]),
    'x forward, y right, z down': np.eye(3),
}

# NED -> display
_NED_TO_DISPLAY = {
    'ENU': np.array([[0., 1., 0.],
                     [1., 0., 0.],
                     [0., 0., -1.]]),
    'NED': np.diag([1., -1., -1.]),
}
# input positions -> display
_XYZ_TO_DISPLAY = {
    'ENU': np.eye(3),
    'NED': np.diag([1., -1., -1.]),
}

# Fixed : the camera doesn't move (it's zoomed to fit the flight at the start)
# Track : the camera doesn't move, but it looks at the vehicle
# Chase : the camera follows behind and above the vehicle (heading only; no roll)
CAMERA_MODES = ('Fixed', 'Track', 'Chase')

# csv header names (lower case) -> column
COLUMN_ALIASES = {
    'time': ('time', 't'),
    'x': ('x',),
    'y': ('y',),
    'z': ('z',),
    'roll': ('roll', 'phi'),
    'pitch': ('pitch', 'theta'),
    'yaw': ('yaw', 'psi', 'heading'),
}


class Trajectory:
    """
    A rigid-body flight path (sorted by time; no altitude < 0)

    Parameters
    ----------
    time : (n,) float ndarray
        time (sec); strictly increasing
    xyz : (n, 3) float ndarray
        position in ``frame`` (trajectory units)
    euler_deg : (n, 3) float ndarray
        roll, pitch, yaw (deg); body (x forward, y right, z down) relative
        to the local NED frame (3-2-1 order)
    frame : str
        'ENU' or 'NED' (see ``FRAMES``)
    ndropped : int
        the number of input points that were removed (altitude < 0)
    """
    def __init__(self, time: np.ndarray, xyz: np.ndarray, euler_deg: np.ndarray,
                 frame: str, ndropped: int=0, filename: str=''):
        self.time = time
        self.xyz = xyz
        self.euler_deg = euler_deg
        self.frame = frame
        self.ndropped = ndropped
        self.filename = filename

    @property
    def npoints(self) -> int:
        return len(self.time)

    @property
    def tmin(self) -> float:
        return float(self.time[0])

    @property
    def tmax(self) -> float:
        return float(self.time[-1])

    @property
    def altitude(self) -> np.ndarray:
        return get_altitude(self.xyz, self.frame)

    def display_xyz(self) -> np.ndarray:
        """the positions in the (z up) display frame"""
        return self.xyz @ _XYZ_TO_DISPLAY[self.frame].T

    def __repr__(self) -> str:
        return (f'Trajectory(npoints={self.npoints}, t=[{self.tmin:g}, {self.tmax:g}], '
                f'frame={self.frame!r}, ndropped={self.ndropped})')


class TrajectoryFrames:
    """
    The per-frame rigid-body motion of the vehicle

    Parameters
    ----------
    times : (nframes,) float ndarray
        the trajectory time of each frame
    matrices : (nframes, 4, 4) float ndarray
        model -> display transform of each frame
    cg_xyz : (nframes, 3) float ndarray
        the display location of the rotation point
    forward : (nframes, 3) float ndarray
        the horizontal unit vector of the vehicle heading (display frame)
    path_xyz : (npoints, 3) float ndarray
        the (scaled) display location of every trajectory point
    """
    def __init__(self, times: np.ndarray, matrices: np.ndarray, cg_xyz: np.ndarray,
                 forward: np.ndarray, path_xyz: np.ndarray):
        self.times = times
        self.matrices = matrices
        self.cg_xyz = cg_xyz
        self.forward = forward
        self.path_xyz = path_xyz

    @property
    def nframes(self) -> int:
        return len(self.times)


def get_altitude(xyz: np.ndarray, frame: str) -> np.ndarray:
    """altitude of the trajectory points (z for ENU; -z for NED)"""
    _check_frame(frame)
    return xyz[:, 2] if frame == 'ENU' else -xyz[:, 2]


def _check_frame(frame: str) -> None:
    if frame not in FRAMES:
        raise ValueError(f'frame={frame!r} must be in {FRAMES}')


def read_trajectory_csv(csv_filename: str, frame: str='ENU') -> Trajectory:
    """
    Reads a trajectory file

    The file has a header line with (in any order; case insensitive):
    ``time, x, y, z, roll, pitch, yaw`` (aliases: t; phi, theta, psi/heading).
    Values are comma, semicolon, tab or space delimited.  Lines starting
    with # are skipped.  Angles are in degrees.

    Notes
    -----
    Points with an altitude < 0 are removed (see ``make_trajectory``).
    """
    if not os.path.exists(csv_filename):
        raise FileNotFoundError(f'csv_filename={csv_filename!r} does not exist')
    splitter = re.compile(r'[,;\s]+')
    header = None
    rows = []
    with open(csv_filename, 'r') as csv_file:
        for line in csv_file:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            words = [word for word in splitter.split(line) if word]
            if header is None:
                header = [word.lower() for word in words]
                continue
            if len(words) != len(header):
                raise ValueError(f'expected {len(header)} values; found {len(words)} in {line!r}')
            rows.append([float(word) for word in words])

    if header is None:
        raise ValueError(f'{csv_filename!r} is empty')
    icols = {}
    for key, aliases in COLUMN_ALIASES.items():
        matches = [header.index(alias) for alias in aliases if alias in header]
        if not matches:
            raise ValueError(f'{csv_filename!r} is missing the {key!r} column '
                             f'(names={aliases}); header={header}')
        icols[key] = matches[0]
    data = np.array(rows, dtype='float64').reshape(len(rows), len(header))
    time = data[:, icols['time']]
    xyz = data[:, [icols['x'], icols['y'], icols['z']]]
    euler_deg = data[:, [icols['roll'], icols['pitch'], icols['yaw']]]
    trajectory = make_trajectory(time, xyz, euler_deg, frame=frame)
    trajectory.filename = csv_filename
    return trajectory


def make_trajectory(time: np.ndarray, xyz: np.ndarray, euler_deg: np.ndarray,
                    frame: str='ENU') -> Trajectory:
    """
    Creates a Trajectory: sorts by time and removes the points with an
    altitude < 0 (never plotted) and duplicate times (the first is kept)
    """
    _check_frame(frame)
    time = np.asarray(time, dtype='float64').ravel()
    xyz = np.asarray(xyz, dtype='float64').reshape(-1, 3)
    euler_deg = np.asarray(euler_deg, dtype='float64').reshape(-1, 3)
    if not (len(time) == len(xyz) == len(euler_deg)):
        raise ValueError(f'ntime={len(time)} nxyz={len(xyz)} neuler={len(euler_deg)} must match')
    if not (np.all(np.isfinite(time)) and np.all(np.isfinite(xyz)) and
            np.all(np.isfinite(euler_deg))):
        raise ValueError('the trajectory has nan/inf values')

    nin = len(time)
    is_above = get_altitude(xyz, frame) >= 0.
    time = time[is_above]
    xyz = xyz[is_above]
    euler_deg = euler_deg[is_above]

    isort = np.argsort(time, kind='stable')
    time, ifirst = np.unique(time[isort], return_index=True)
    xyz = xyz[isort][ifirst]
    euler_deg = euler_deg[isort][ifirst]
    if len(time) < 2:
        raise ValueError(f'the trajectory needs at least 2 points with altitude >= 0; '
                         f'found {len(time)} of {nin}')
    return Trajectory(time, xyz, euler_deg, frame, ndropped=int((~is_above).sum()))


def euler321_to_quat(euler_deg: np.ndarray) -> np.ndarray:
    """
    Aerospace 3-2-1 Euler angles -> unit quaternions

    Parameters
    ----------
    euler_deg : (n, 3) float ndarray
        roll, pitch, yaw (deg)

    Returns
    -------
    quat : (n, 4) float ndarray
        (w, x, y, z); body -> NED (same rotation as Rz(yaw) @ Ry(pitch) @ Rx(roll))
    """
    half = np.radians(np.asarray(euler_deg, dtype='float64').reshape(-1, 3)) / 2.
    cr, cp, cy = np.cos(half).T
    sr, sp, sy = np.sin(half).T
    quat = np.column_stack([
        cr * cp * cy + sr * sp * sy,
        sr * cp * cy - cr * sp * sy,
        cr * sp * cy + sr * cp * sy,
        cr * cp * sy - sr * sp * cy,
    ])
    return quat


def quat_to_matrix(quat: np.ndarray) -> np.ndarray:
    """(n, 4) unit quaternions (w, x, y, z) -> (n, 3, 3) rotation matrices"""
    w, x, y, z = np.asarray(quat, dtype='float64').reshape(-1, 4).T
    matrices = np.empty((len(w), 3, 3))
    matrices[:, 0, 0] = 1. - 2. * (y * y + z * z)
    matrices[:, 0, 1] = 2. * (x * y - w * z)
    matrices[:, 0, 2] = 2. * (x * z + w * y)
    matrices[:, 1, 0] = 2. * (x * y + w * z)
    matrices[:, 1, 1] = 1. - 2. * (x * x + z * z)
    matrices[:, 1, 2] = 2. * (y * z - w * x)
    matrices[:, 2, 0] = 2. * (x * z - w * y)
    matrices[:, 2, 1] = 2. * (y * z + w * x)
    matrices[:, 2, 2] = 1. - 2. * (x * x + y * y)
    return matrices


def interp_quat(time: np.ndarray, quat: np.ndarray, times: np.ndarray) -> np.ndarray:
    """
    Spherical linear interpolation (slerp) of unit quaternions

    Notes
    -----
    Interpolating the Euler angles directly flips at +/-180 deg of yaw and
    is singular at +/-90 deg of pitch; slerp has neither problem.  The
    shorter arc is used (q and -q are the same rotation).  Times outside
    the data are clamped to the end points.
    """
    times = np.clip(np.asarray(times, dtype='float64'), time[0], time[-1])
    i = np.clip(np.searchsorted(time, times, side='right') - 1, 0, len(time) - 2)
    alpha = (times - time[i]) / (time[i + 1] - time[i])
    q0 = quat[i]
    q1 = quat[i + 1].copy()
    dot = np.einsum('ij,ij->i', q0, q1)
    q1[dot < 0.] *= -1.
    dot = np.abs(dot)

    theta = np.arccos(np.clip(dot, -1., 1.))
    sin_theta = np.sin(theta)
    is_small = sin_theta < 1e-8
    safe_sin = np.where(is_small, 1., sin_theta)
    w0 = np.where(is_small, 1. - alpha, np.sin((1. - alpha) * theta) / safe_sin)
    w1 = np.where(is_small, alpha, np.sin(alpha * theta) / safe_sin)
    out = w0[:, np.newaxis] * q0 + w1[:, np.newaxis] * q1
    return out / np.linalg.norm(out, axis=1)[:, np.newaxis]


def interp_xyz(time: np.ndarray, xyz: np.ndarray, times: np.ndarray) -> np.ndarray:
    """linear interpolation of positions (clamped at the ends)"""
    return np.column_stack([np.interp(times, time, xyz[:, i]) for i in range(3)])


def build_frames(trajectory: Trajectory, times: np.ndarray,
                 vehicle_axes: str, rotation_point: np.ndarray,
                 units_scale: float=1.0, path_scale: float=1.0) -> TrajectoryFrames:
    """
    Builds the model -> display transform of each frame

    Parameters
    ----------
    trajectory : Trajectory
        the flight path
    times : (nframes,) float ndarray
        the trajectory times to show
    vehicle_axes : str
        the model axes (see ``VEHICLE_AXES``)
    rotation_point : (3,) float ndarray
        the point (model coordinates) that follows the path; the CG
    units_scale : float; default=1.0
        trajectory units -> model units (e.g., ft -> in = 12.)
    path_scale : float; default=1.0
        scales the path (not the vehicle); < 1 shrinks the path, so the
        vehicle looks bigger

    Notes
    -----
    The path is shifted to start at the rotation point before it's scaled,
    so the vehicle starts where it is in the model and large (far from the
    origin) trajectory coordinates don't lose precision in vtk's float32.
    The vehicle is never scaled.
    """
    if vehicle_axes not in VEHICLE_AXES:
        raise ValueError(f'vehicle_axes={vehicle_axes!r} must be in {list(VEHICLE_AXES)}')
    if units_scale <= 0. or path_scale <= 0.:
        raise ValueError(f'units_scale={units_scale} and path_scale={path_scale} must be > 0')
    times = np.asarray(times, dtype='float64').ravel()
    cg = np.asarray(rotation_point, dtype='float64').reshape(3)
    frame = trajectory.frame
    to_display = _NED_TO_DISPLAY[frame]
    model_to_body = VEHICLE_AXES[vehicle_axes]

    # (n, 3, 3): body -> display; display = W @ R_nb
    quat = interp_quat(trajectory.time, euler321_to_quat(trajectory.euler_deg), times)
    body_to_display = to_display @ quat_to_matrix(quat)
    rotation = body_to_display @ model_to_body

    # positions relative to the first point (float64) before scaling
    xyz_display = trajectory.display_xyz()
    xyz0 = xyz_display[0]
    scale = path_scale * units_scale
    path_xyz = cg + scale * (xyz_display - xyz0)
    cg_xyz = cg + scale * (interp_xyz(trajectory.time, xyz_display, times) - xyz0)

    nframes = len(times)
    matrices = np.zeros((nframes, 4, 4))
    matrices[:, :3, :3] = rotation
    matrices[:, :3, 3] = cg_xyz - rotation @ cg
    matrices[:, 3, 3] = 1.

    # the horizontal heading; straight up/down keeps the last heading
    forward = body_to_display[:, :, 0].copy()
    forward[:, 2] = 0.
    norm = np.linalg.norm(forward, axis=1)
    last = np.array([1., 0., 0.])
    for i in range(nframes):
        if norm[i] > 1e-6:
            last = forward[i] / norm[i]
        forward[i] = last
    return TrajectoryFrames(times, matrices, cg_xyz, forward, path_xyz)


def frame_times(trajectory: Trajectory, nframes: int,
                tstart: Optional[float]=None, tend: Optional[float]=None) -> np.ndarray:
    """
    Evenly spaced frame times from tstart to tend (default: the whole
    trajectory; clipped to it)
    """
    tstart = trajectory.tmin if tstart is None else max(tstart, trajectory.tmin)
    tend = trajectory.tmax if tend is None else min(tend, trajectory.tmax)
    if tend <= tstart:
        raise ValueError(f'tend={tend:g} must be greater than tstart={tstart:g} '
                         f'(trajectory: {trajectory.tmin:g} to {trajectory.tmax:g})')
    if nframes < 2:
        raise ValueError(f'nframes={nframes} must be >= 2')
    return np.linspace(tstart, tend, num=nframes)


def auto_path_scale(trajectory: Trajectory, units_scale: float,
                    vehicle_size: float, ratio: float=20.) -> float:
    """
    A path scale so the path is ~``ratio`` vehicle lengths across
    (never more than 1; the path is only shrunk)
    """
    extent = units_scale * np.ptp(trajectory.xyz, axis=0).max()
    if extent <= 0. or vehicle_size <= 0.:
        return 1.0
    return float(min(1.0, ratio * vehicle_size / extent))
