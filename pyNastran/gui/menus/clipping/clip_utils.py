"""
Section (clipping) plane helpers shared by the Clipping menu and headless.

defines:
 - parse_clip(clip) -> (origin, normal)
 - clip_to_str(origin, normal) -> clip
 - box_clips(bounds) -> clips
 - keep_mask(xyz, clips) -> is_kept
 - get_clippable_mappers(gui) -> mappers
 - add_mapper_planes(mappers, clips) -> mapper_planes

A clip plane keeps the side its normal points to:
``(xyz - origin) @ normal >= 0``.  Several planes keep the intersection of
their kept sides (e.g., 6 inward-facing planes keep the inside of a box).

"""
from __future__ import annotations
import re
from typing import Any, TYPE_CHECKING

import numpy as np
from vtkmodules.vtkCommonDataModel import vtkPlane
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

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


def box_clips(bounds: tuple[float, ...] | np.ndarray) -> list[str]:
    """
    Gets the 6 planes that keep the inside of a box

    Parameters
    ----------
    bounds : (xmin, xmax, ymin, ymax, zmin, zmax)
        the box (in VTK bounds order)

    Notes
    -----
    Clip planes can only keep the intersection of their sides, so the
    outside of a box (a union) can't be kept.
    TODO: keep outside of a box (needs a vtkImplicitBoolean + vtkClipDataSet)
    """
    xmin, xmax, ymin, ymax, zmin, zmax = (float(value) for value in bounds)
    return [f'x>{xmin:.10g}', f'x<{xmax:.10g}',
            f'y>{ymin:.10g}', f'y<{ymax:.10g}',
            f'z>{zmin:.10g}', f'z<{zmax:.10g}']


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
