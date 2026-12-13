"""
Section (clipping) plane helpers shared by the Clipping menu and headless.

defines:
 - parse_clip(clip) -> (origin, normal)
 - clip_to_str(origin, normal) -> clip
 - box_clips(bounds, axes, origin) -> clips
 - box_corners(bounds, axes, origin) -> corners
 - rotation_matrix(axis, angle) -> rotation
 - rotate_clip(clip, axis, angle) -> clip
 - check_box(box, axes, origin) -> (box, axes, origin)
 - rotate_box(bounds, rotations, pivot) -> (box, axes, origin)
 - euler_rotations(angles) -> rotations
 - rotation_between(vector1, vector2) -> rotation
 - euler_matrix(angles) -> rotation
 - matrix_to_euler(rotation) -> angles
 - normal_to_angles(normal) -> (azimuth, elevation)
 - angles_to_normal(azimuth, elevation) -> normal
 - keep_mask(xyz, clips) -> is_kept
 - get_clippable_mappers(gui) -> mappers
 - add_mapper_planes(mappers, clips) -> mapper_planes
 - CpuClip(mapper, clips, add_cell_ids)

A clip plane keeps the side its normal points to:
``(xyz - origin) @ normal >= 0``.  Several planes keep the intersection of
their kept sides (e.g., 6 inward-facing planes keep the inside of a box).

"""
from __future__ import annotations
import re
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.vtkCommonCore import vtkPoints, vtkDoubleArray
from vtkmodules.vtkCommonDataModel import vtkPlane, vtkPlanes
from vtkmodules.vtkFiltersCore import vtkClipPolyData, vtkGenerateIds
from vtkmodules.vtkFiltersGeneral import vtkTableBasedClipDataSet
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

# OpenGL mappers honor at most 6 clipping planes; with more, VTK logs an
# error and ignores *all* of them, so more planes are clipped on the CPU
MAX_GPU_PLANES = 6
# maps the cells of a clipped/extracted main grid back to gui.grid
ORIGINAL_CELL_IDS = 'vtkOriginalCellIds'
# 'cut': slice through the elements (GPU); 'elements': show/hide whole elements
CLIP_MODES = ('cut', 'elements')
# the non-geometry actors that are drawn on the model, so they're cut too
OVERLAY_ACTOR_NAMES = ('edge_actor', 'arrow_actor', 'arrow_actor_centroid',
                       'contour_lines_actor')


def parse_clip(clip: str) -> tuple[np.ndarray, np.ndarray]:
    """
    Parses a section (clipping) plane into the (origin, normal) of the kept side

    Parameters
    ----------
    clip : str
        'x>100', 'y<0', 'z>=-5' : keep that side of an axis plane
        'ox,oy,oz,nx,ny,nz' : keep the side the normal points to

    Returns
    -------
    origin, normal : (3, ) float ndarray
        the kept points have (xyz - origin) @ normal >= 0; normal is a unit vector

    Notes
    -----
    '>' and '>=' are the same (the plane itself is kept).
    """
    text = clip.replace(' ', '')
    match = re.fullmatch(r'([xyzXYZ])(>=?|<=?)([-+0-9.eE]+)', text)
    if match:
        axis, sign, value = match.groups()
        origin = np.zeros(3)
        normal = np.zeros(3)
        iaxis = 'xyz'.index(axis.lower())
        origin[iaxis] = float(value)
        normal[iaxis] = 1. if sign.startswith('>') else -1.
        return origin, normal
    values = text.split(',')
    if len(values) != 6:
        raise ValueError(f"clip={clip!r} must be like 'x>100' or 'ox,oy,oz,nx,ny,nz'")
    try:
        origin = np.array(values[:3], dtype='float64')
        normal = np.array(values[3:], dtype='float64')
    except ValueError:
        raise ValueError(f"clip={clip!r} must be like 'x>100' or 'ox,oy,oz,nx,ny,nz'")
    length = np.linalg.norm(normal)
    if length == 0. or not np.all(np.isfinite(origin)) or not np.isfinite(length):
        raise ValueError(f'clip={clip!r} has a zero or non-finite normal/origin')
    return origin, normal / length


def clip_to_str(origin: np.ndarray, normal: np.ndarray) -> str:
    """
    Writes a plane in the ``parse_clip`` format

    An axis-aligned normal is written as 'x>value' / 'x<value', so the
    text can be read back by people; otherwise 'ox,oy,oz,nx,ny,nz'.
    """
    origin = np.asarray(origin, dtype='float64')
    normal = np.asarray(normal, dtype='float64')
    normal = normal / np.linalg.norm(normal)
    inonzero = np.flatnonzero(normal)
    if len(inonzero) == 1:
        iaxis = inonzero[0]
        axis = 'xyz'[iaxis]
        sign = '>' if normal[iaxis] > 0 else '<'
        return f'{axis}{sign}{origin[iaxis]:.10g}'
    return ','.join(f'{value:.10g}' for value in (*origin, *normal))


def _box_frame(axes: Optional[np.ndarray],
               origin: Optional[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """the box frame; default: the global frame"""
    axes = np.eye(3) if axes is None else np.asarray(axes, dtype='float64').reshape(3, 3)
    origin = np.zeros(3) if origin is None else np.asarray(origin, dtype='float64').ravel()
    return axes, origin


def box_clips(bounds: tuple[float, ...] | np.ndarray,
              axes: Optional[np.ndarray]=None,
              origin: Optional[np.ndarray]=None) -> list[str]:
    """
    Gets the 6 planes that keep the inside of a box

    Parameters
    ----------
    bounds : (xmin, xmax, ymin, ymax, zmin, zmax)
        the box in its own frame (in VTK bounds order)
    axes : (3, 3) float ndarray; default=None -> global axes
        the columns are the box x, y, z axes in the global frame
        (an orthonormal rotation matrix)
    origin : (3, ) float ndarray; default=None -> (0, 0, 0)
        the origin of the box frame in the global frame

    Returns
    -------
    clips : list[str]
        'x>xmin', ... for an axis-aligned box; 6 floats for a rotated one

    Notes
    -----
    A global point p is at (p - origin) @ axes in the box frame.

    Clip planes can only keep the intersection of their sides, so the
    outside of a box (a union) can't be kept.
    TODO: keep outside of a box (needs a vtkImplicitBoolean + vtkClipDataSet)
    """
    axes, origin = _box_frame(axes, origin)
    bounds = [float(value) for value in bounds]
    clips = []
    for iaxis in range(3):
        direction = axes[:, iaxis]
        low, high = bounds[2*iaxis:2*iaxis+2]
        clips.append(clip_to_str(origin + low * direction, direction))
        clips.append(clip_to_str(origin + high * direction, -direction))
    return clips


def box_corners(bounds: tuple[float, ...] | np.ndarray,
                axes: Optional[np.ndarray]=None,
                origin: Optional[np.ndarray]=None) -> np.ndarray:
    """
    Gets the 8 corners of a (rotated) box in the global frame

    Returns
    -------
    corners : (8, 3) float ndarray
        in vtkOutlineSource's oriented-box order (x varies fastest, then y, then z)
    """
    axes, origin = _box_frame(axes, origin)
    xmin, xmax, ymin, ymax, zmin, zmax = (float(value) for value in bounds)
    local = np.array([[x, y, z] for z in (zmin, zmax)
                      for y in (ymin, ymax) for x in (xmin, xmax)])
    return origin + local @ axes.T


def rotation_matrix(axis: np.ndarray | list[float], angle: float) -> np.ndarray:
    """
    Gets the rotation matrix about an axis (Rodrigues' formula)

    Parameters
    ----------
    axis : (3, ) float ndarray
        the rotation axis (doesn't need to be a unit vector)
    angle : float
        the right-handed angle in degrees

    Returns
    -------
    rotation : (3, 3) float ndarray
        rotated = rotation @ vector
    """
    axis = np.asarray(axis, dtype='float64').ravel()
    length = np.linalg.norm(axis)
    if axis.shape != (3, ) or length == 0. or not np.isfinite(length):
        raise ValueError(f'axis={axis} must be a non-zero 3D vector')
    kx, ky, kz = axis / length
    k_cross = np.array([[0., -kz, ky],
                        [kz, 0., -kx],
                        [-ky, kx, 0.]])
    theta = np.radians(angle)
    return np.eye(3) + np.sin(theta) * k_cross + (1. - np.cos(theta)) * (k_cross @ k_cross)


def rotate_clip(clip: str, axis: np.ndarray | list[float], angle: float) -> str:
    """
    Rotates a plane about an axis through the plane's origin

    Parameters
    ----------
    clip : str
        the plane (see ``parse_clip``)
    axis : (3, ) float ndarray
        the rotation axis
    angle : float
        the right-handed angle in degrees

    Notes
    -----
    Only the normal changes.  Rotating about the normal does nothing.
    Round-off is removed (|n_i| < 1e-12 -> 0), so 'x>1' rotated by 360
    degrees is still 'x>1'.
    """
    origin, normal = parse_clip(clip)
    normal = rotation_matrix(axis, angle) @ normal
    normal[np.abs(normal) < 1e-12] = 0.
    return clip_to_str(origin, normal)


def rotation_between(vector1: np.ndarray | list[float],
                     vector2: np.ndarray | list[float]) -> np.ndarray:
    """
    Gets the smallest rotation that turns vector1 into vector2's direction

    Returns
    -------
    rotation : (3, 3) float ndarray
        rotation @ unit(vector1) = unit(vector2)

    Notes
    -----
    Opposite vectors are turned 180 degrees about an axis perpendicular
    to vector1 (any one works).
    """
    unit1 = np.asarray(vector1, dtype='float64') / np.linalg.norm(vector1)
    unit2 = np.asarray(vector2, dtype='float64') / np.linalg.norm(vector2)
    axis = np.cross(unit1, unit2)
    sin_angle = np.linalg.norm(axis)
    cos_angle = float(unit1 @ unit2)
    if sin_angle < 1e-12:
        if cos_angle > 0.:
            return np.eye(3)
        # 180 degrees about any axis perpendicular to unit1
        trial = np.eye(3)[np.argmin(np.abs(unit1))]
        return rotation_matrix(np.cross(unit1, trial), 180.)
    angle = np.degrees(np.arctan2(sin_angle, cos_angle))
    return rotation_matrix(axis, angle)


def euler_matrix(angles: np.ndarray | list[float]) -> np.ndarray:
    """
    Gets the rotation for angles about the global X, then Y, then Z axes

    Parameters
    ----------
    angles : (3, ) float ndarray
        (rx, ry, rz) in degrees

    Returns
    -------
    rotation : (3, 3) float ndarray
        Rz @ Ry @ Rx; the columns are the rotated x, y, z axes
    """
    rx, ry, rz = (float(angle) for angle in angles)
    rotation = (rotation_matrix([0., 0., 1.], rz) @ rotation_matrix([0., 1., 0.], ry) @
                rotation_matrix([1., 0., 0.], rx))
    rotation[np.abs(rotation) < 1e-12] = 0.
    return rotation


def matrix_to_euler(rotation: np.ndarray) -> np.ndarray:
    """
    Gets the (rx, ry, rz) angles in degrees of ``euler_matrix``

    Notes
    -----
    At ry = +/-90 degrees (gimbal lock), rx is set to 0.
    """
    rotation = np.asarray(rotation, dtype='float64')
    ry = np.arcsin(np.clip(-rotation[2, 0], -1., 1.))
    if abs(np.cos(ry)) > 1e-9:
        rx = np.arctan2(rotation[2, 1], rotation[2, 2])
        rz = np.arctan2(rotation[1, 0], rotation[0, 0])
    else:
        rx = 0.
        rz = np.arctan2(-rotation[0, 1], rotation[1, 1])
    return np.degrees([rx, ry, rz])


def normal_to_angles(normal: np.ndarray | list[float]) -> tuple[float, float]:
    """
    Gets the direction angles of a normal

    Returns
    -------
    azimuth : float
        the angle in the xy plane from +x toward +y (deg; -180 to 180)
    elevation : float
        the angle above the xy plane toward +z (deg; -90 to 90)

    Notes
    -----
    The azimuth of +/-z is 0 (undefined).
    """
    nx, ny, nz = np.asarray(normal, dtype='float64') / np.linalg.norm(normal)
    azimuth = float(np.degrees(np.arctan2(ny, nx))) if abs(nx) + abs(ny) > 1e-12 else 0.
    elevation = float(np.degrees(np.arcsin(np.clip(nz, -1., 1.))))
    return azimuth, elevation


def angles_to_normal(azimuth: float, elevation: float) -> np.ndarray:
    """the unit normal for ``normal_to_angles`` angles (round-off < 1e-12 -> 0)"""
    azimuth = np.radians(azimuth)
    elevation = np.radians(elevation)
    normal = np.array([np.cos(elevation) * np.cos(azimuth),
                       np.cos(elevation) * np.sin(azimuth),
                       np.sin(elevation)])
    normal[np.abs(normal) < 1e-12] = 0.
    return normal


def check_box(box: list[float] | np.ndarray,
              axes: Optional[np.ndarray | list[list[float]]]=None,
              origin: Optional[np.ndarray | list[float]]=None,
              ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Checks a clip box and sorts its min/max

    Parameters
    ----------
    box : (xmin, xmax, ymin, ymax, zmin, zmax)
        the box in its own frame; a swapped min/max is sorted
    axes : (3, 3) float ndarray; default=None -> global axes
        the columns are the box x, y, z axes (orthonormal, atol=1e-6)
    origin : (3, ) float ndarray; default=None -> (0, 0, 0)
        the box frame origin

    Returns
    -------
    box : (6, ) float ndarray
    axes : (3, 3) float ndarray
    origin : (3, ) float ndarray

    Raises
    ------
    ValueError : the box, axes, or origin are invalid
    """
    box = np.asarray(box, dtype='float64').ravel()
    if box.shape != (6, ) or not np.all(np.isfinite(box)):
        raise ValueError(f'box={box.tolist()} must be 6 floats (xmin, xmax, ymin, ymax, zmin, zmax)')
    box = np.column_stack([box[0::2], box[1::2]])
    box = np.column_stack([box.min(axis=1), box.max(axis=1)]).ravel()
    axes = np.eye(3) if axes is None else np.asarray(axes, dtype='float64')
    origin = np.zeros(3) if origin is None else np.asarray(origin, dtype='float64').ravel()
    if axes.shape != (3, 3) or not np.allclose(axes.T @ axes, np.eye(3), atol=1e-6):
        raise ValueError(f'box_axes={axes.tolist()} must be a 3x3 rotation matrix')
    if origin.shape != (3, ) or not np.all(np.isfinite(origin)):
        raise ValueError(f'box_origin={origin.tolist()} must be 3 floats')
    return box, axes, origin


def rotate_box(bounds: list[float] | np.ndarray,
               rotations: list[tuple[np.ndarray | list[float], float]],
               pivot: Optional[np.ndarray | list[float]]=None,
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Rotates a global (axis-aligned) box about a point

    Parameters
    ----------
    bounds : (xmin, xmax, ymin, ymax, zmin, zmax)
        the box before it's rotated (global frame)
    rotations : list[(axis, angle)]
        rotations in degrees about global axes through the pivot, applied
        in order; the Clipping menu's Rotate X/Y/Z are
        [([1, 0, 0], rx), ([0, 1, 0], ry), ([0, 0, 1], rz)]
    pivot : (3, ) float ndarray; default=None -> the box center
        the point the box turns about (e.g., the model center to orbit it)

    Returns
    -------
    box, axes, origin
        for ``box_clips`` / ``set_clip_planes`` (the box frame origin is
        the turned box center, so box = +/- the half sizes)
    """
    box, unused_axes, unused_origin = check_box(bounds)
    center = (box[0::2] + box[1::2]) / 2
    half = (box[1::2] - box[0::2]) / 2
    axes = np.eye(3)
    for axis, angle in rotations:
        axes = rotation_matrix(axis, angle) @ axes
    axes[np.abs(axes) < 1e-12] = 0.
    if pivot is not None:
        pivot = np.asarray(pivot, dtype='float64').ravel()
        if pivot.shape != (3, ) or not np.all(np.isfinite(pivot)):
            raise ValueError(f'pivot={pivot.tolist()} must be 3 floats')
        center = pivot + axes @ (center - pivot)
        center[np.abs(center) < 1e-12] = 0.
    return np.column_stack([-half, half]).ravel(), axes, center


def euler_rotations(angles: np.ndarray | list[float]) -> list[tuple[list[float], float]]:
    """the ``rotate_box`` rotations of the Clipping menu's Rotate X/Y/Z angles (deg)"""
    rx, ry, rz = (float(angle) for angle in angles)
    return [([1., 0., 0.], rx), ([0., 1., 0.], ry), ([0., 0., 1.], rz)]


def keep_mask(xyz: np.ndarray, clips: list[str]) -> np.ndarray:
    """
    Finds the points on the kept sides of all the planes

    Parameters
    ----------
    xyz : (n, 3) float ndarray
        the points (e.g., element centroids)
    clips : list[str]
        the planes (see ``parse_clip``)

    Returns
    -------
    is_kept : (n, ) bool ndarray
        True for the points on the plane or on its kept side
    """
    xyz = np.asarray(xyz, dtype='float64').reshape(-1, 3)
    is_kept = np.ones(len(xyz), dtype='bool')
    for clip in clips:
        origin, normal = parse_clip(clip)
        is_kept &= (xyz - origin) @ normal >= 0.
    return is_kept


def get_clippable_mappers(gui: MainWindow, include_main: bool=True) -> list[Any]:
    """
    Gets the mappers of the actors that are drawn on the model

    Parameters
    ----------
    gui : MainWindow
        the GUI
    include_main : bool; default=True
        False : skip the main model and its edges/arrows/contours, so the
        Clipping menu can hide whole elements of the main model

    Returns
    -------
    mappers : list[vtkMapper]
        the geometry actors (main model, caero, ...), edges, arrows, and
        contour lines; each mapper is listed once

    Notes
    -----
    Coordinate system axes (vtkAxesActor) have no mapper and aren't cut.
    Highlights and labels aren't cut either.
    """
    actors = []
    for name, actor in gui.geometry_actors.items():
        if name == 'main' and not include_main:
            continue
        actors.append(actor)
    if include_main:
        actors.extend(getattr(gui, name, None) for name in OVERLAY_ACTOR_NAMES)

    mappers = []
    mapper_ids = set()
    for actor in actors:
        mapper = actor.GetMapper() if hasattr(actor, 'GetMapper') else None
        if mapper is None or id(mapper) in mapper_ids:
            continue
        mapper_ids.add(id(mapper))
        mappers.append(mapper)
    return mappers


def add_mapper_planes(mappers: list[Any], clips: list[str]) -> list[tuple[Any, vtkPlane]]:
    """
    Cuts the mappers with section planes (on the GPU)

    Returns
    -------
    mapper_planes : list[(mapper, vtkPlane)]
        remove them with ``mapper.RemoveClippingPlane(plane)``

    Notes
    -----
    The picture is cut, not the data: results, groups, and
    min/max are unchanged.
    """
    planes = []
    for clip in clips:
        origin, normal = parse_clip(clip)
        plane = vtkPlane()
        plane.SetOrigin(*origin)
        plane.SetNormal(*normal)
        planes.append(plane)

    mapper_planes = []
    for mapper in mappers:
        for plane in planes:
            mapper.AddClippingPlane(plane)
            mapper_planes.append((mapper, plane))
    return mapper_planes


def remove_mapper_planes(mapper_planes: list[tuple[Any, vtkPlane]]) -> None:
    """removes the planes added by ``add_mapper_planes``"""
    for mapper, plane in mapper_planes:
        mapper.RemoveClippingPlane(plane)


def _vtk_planes(clips: list[str]) -> vtkPlanes:
    """
    the intersection of the kept sides as a vtkPlanes

    vtkPlanes is the max of the planes' signed distances, with outward
    normals, so the kept region is <= 0 (clip with InsideOutOn)
    """
    points = vtkPoints()
    normals = vtkDoubleArray()
    normals.SetNumberOfComponents(3)
    for clip in clips:
        origin, normal = parse_clip(clip)
        points.InsertNextPoint(*origin)
        normals.InsertNextTuple3(*(-normal))
    planes = vtkPlanes()
    planes.SetPoints(points)
    planes.SetNormals(normals)
    return planes


class CpuClip:
    """
    Clips a mapper's input on the CPU (for more than MAX_GPU_PLANES planes)

    The filter is put between the mapper and its input:
        input -> [vtkGenerateIds] -> clip -> mapper

    Parameters
    ----------
    mapper : vtkMapper
        the mapper to cut (vtkPolyDataMapper -> vtkClipPolyData;
        others -> vtkTableBasedClipDataSet)
    clips : list[str]
        the planes (see ``parse_clip``)
    add_cell_ids : bool
        add a vtkOriginalCellIds cell array (if the input doesn't have
        one), so picking can map the clipped cells back to the main grid

    Notes
    -----
    Unlike GPU clipping, this makes new geometry, so it's slower for big
    models (it reruns when the input changes, e.g., a new result or
    deflection).  The cut cells are split, so it looks like the GPU cut.
    The GUI sometimes replaces a mapper's input (e.g., posting a group);
    call ``refresh`` afterwards to put the clip back.
    """
    def __init__(self, mapper: Any, clips: list[str], add_cell_ids: bool=False):
        self.mapper = mapper
        self.add_cell_ids = add_cell_ids
        self.planes = _vtk_planes(clips)
        if mapper.IsA('vtkPolyDataMapper'):
            self.clip_filter = vtkClipPolyData()
        else:
            self.clip_filter = vtkTableBasedClipDataSet()
        self.clip_filter.SetClipFunction(self.planes)
        self.clip_filter.InsideOutOn()
        self.id_filter: Optional[vtkGenerateIds] = None
        # the mapper's own input (restored by disconnect)
        self.input_connection: Any = None
        self.input_data: Any = None
        self.connect()

    def _is_connected(self) -> bool:
        """is the mapper still drawing the clip output"""
        # GetInputConnection crashes (access violation) without a connection
        if self.mapper.GetNumberOfInputConnections(0) == 0:
            return False
        connection = self.mapper.GetInputConnection(0, 0)
        return connection is not None and connection.GetProducer() is self.clip_filter

    def connect(self) -> None:
        """puts the clip between the mapper and its current input"""
        mapper = self.mapper
        if mapper.GetNumberOfInputConnections(0) and mapper.GetInputConnection(0, 0) is not None:
            self.input_connection = mapper.GetInputConnection(0, 0)
            self.input_data = None
            data = None
            if self.add_cell_ids:
                # only the main grid needs the data (to check for cell ids);
                # other inputs may not be able to update (e.g., hidden arrows)
                producer = self.input_connection.GetProducer()
                producer.Update()
                data = producer.GetOutputDataObject(self.input_connection.GetIndex())
        else:
            self.input_connection = None
            self.input_data = mapper.GetInputDataObject(0, 0)
            data = self.input_data
        if self.input_connection is None and data is None:
            return

        has_ids = (data is not None and data.GetCellData() is not None and
                   data.GetCellData().GetArray(ORIGINAL_CELL_IDS) is not None)
        upstream = self.clip_filter
        if self.add_cell_ids and not has_ids:
            self.id_filter = vtkGenerateIds()
            self.id_filter.PointIdsOff()
            self.id_filter.CellIdsOn()
            self.id_filter.SetCellIdsArrayName(ORIGINAL_CELL_IDS)
            self.clip_filter.SetInputConnection(self.id_filter.GetOutputPort())
            upstream = self.id_filter
        else:
            self.id_filter = None
        if self.input_connection is not None:
            upstream.SetInputConnection(self.input_connection)
        else:
            upstream.SetInputData(self.input_data)
        mapper.SetInputConnection(self.clip_filter.GetOutputPort())

    def refresh(self) -> None:
        """reconnects if something replaced the mapper's input"""
        if not self._is_connected():
            self.connect()

    def disconnect(self) -> None:
        """gives the mapper its input back (unless it was already replaced)"""
        if not self._is_connected():
            return
        if self.input_connection is not None:
            self.mapper.SetInputConnection(self.input_connection)
        elif self.input_data is not None:
            self.mapper.SetInputData(self.input_data)

