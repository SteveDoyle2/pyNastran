"""
Camera, view, and render settings for the headless GUI (see ``headless.py``).
"""
from __future__ import annotations
import os
import json
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkRenderingCore import vtkProp

from pyNastran.gui.utils.vtk.vtk_utils import get_cell_point_ids
from pyNastran.gui.menus.clipping.clip_utils import keep_mask

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


# render presets for save_views(quality=...); 'normal' keeps the GUI's settings
#   multisamples : MSAA samples (0 = off; also forced off by translucency)
#   smoothing : line/polygon/point smoothing (on_set_anti_aliasing turns them on)
#   max_peels : depth-peeling passes when something is translucent
#   magnify : minimum image resolution multiplier
#   jpeg_quality : vtkJPEGWriter quality for .jpg/.jpeg
RENDER_QUALITIES: dict[str, dict[str, Any]] = {
    'draft': {'multisamples': 0, 'smoothing': False, 'max_peels': 4,
              'magnify': 1, 'jpeg_quality': 75},
    'normal': {},
    'high': {'multisamples': 8, 'smoothing': True, 'max_peels': 100,
             'magnify': 2, 'jpeg_quality': 95},
}

# camera position (looking at the origin), view up
# the GUI convention is +x aft, +y right wing, +z up
VIEWS: dict[str, tuple[tuple[float, float, float], tuple[float, float, float]]] = {
    '+x': ((1., 0., 0.), (0., 0., 1.)),
    '-x': ((-1., 0., 0.), (0., 0., 1.)),
    '+y': ((0., 1., 0.), (0., 0., 1.)),
    '-y': ((0., -1., 0.), (0., 0., 1.)),
    '+z': ((0., 0., 1.), (0., 1., 0.)),
    '-z': ((0., 0., -1.), (0., -1., 0.)),
    # front-left-above
    'iso': ((-1., -1., 1.), (0., 0., 1.)),
    # aft-right-above
    'iso2': ((1., 1., 1.), (0., 0., 1.)),
}


def parse_view(view: str | tuple[float, float, float]
               ) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """
    Parses a view into the camera (direction, view_up)

    Parameters
    ----------
    view : str or (dx, dy, dz)
        str : a name in ``VIEWS`` (e.g., 'iso', '-y') or 'dx:dy:dz'
        (dx, dy, dz) / 'dx:dy:dz' : the direction from the model to the
        camera (e.g., '-1:-1:1' is 'iso'); +z is up, unless the direction
        is (nearly) vertical, then +y is up

    Returns
    -------
    direction : (3, ) float tuple
        the camera position relative to the focal point (not unit)
    view_up : (3, ) float tuple
        up on the screen
    """
    if isinstance(view, str):
        if view in VIEWS:
            return VIEWS[view]
        sview = view.split(':')
        if len(sview) != 3:
            raise ValueError(f'view={view!r} is not in {list(VIEWS)} or dx:dy:dz (e.g., -1:-1:1)')
        try:
            direction = np.array([float(value) for value in sview])
        except ValueError:
            raise ValueError(f'view={view!r} is not in {list(VIEWS)} or dx:dy:dz (e.g., -1:-1:1)') from None
    else:
        direction = np.asarray(view, dtype='float64')
        if direction.shape != (3,):
            raise ValueError(f'view={view!r} must be a name or 3 floats')
    length = np.linalg.norm(direction)
    if not np.isfinite(length) or length == 0.:
        raise ValueError(f'view={view!r} has no direction')
    # +z up, unless looking (nearly) along z
    view_up = (0., 0., 1.) if abs(direction[2]) < 0.999 * length else (0., 1., 0.)
    return tuple(float(value) for value in direction), view_up


def set_view(gui: MainWindow, view: str | tuple[float, float, float], zoom: float=1.0,
             bounds: Optional[tuple[float, ...]]=None, roll: float=0.) -> None:
    """
    Sets the camera to a view, fits the model, and zooms.

    Parameters
    ----------
    view : str or (dx, dy, dz)
        a name in ``VIEWS`` or a direction (see ``parse_view``)
    zoom : float; default=1.0
        >1 is closer
    bounds : (xmin, xmax, ymin, ymax, zmin, zmax); default=None -> main model
        the region to fit (e.g., the shown group)
    roll : float; default=0.
        degrees to turn the camera about its view direction (counterclockwise
        on screen is positive for the model)
    """
    position, view_up = parse_view(view)
    camera = gui.rend.GetActiveCamera()
    camera.SetFocalPoint(0., 0., 0.)
    camera.SetPosition(*position)
    camera.SetViewUp(*view_up)
    if roll:
        camera.Roll(roll)
    # fit the main model; ResetCamera() would also fit the coordinate
    # systems, CONM2s, etc., which can make the model tiny
    if bounds is None:
        bounds = gui.grid.GetBounds()
    gui.rend.ResetCamera(bounds)
    if zoom != 1.0:
        camera.Zoom(zoom)
    camera.Modified()


def set_opacity(gui: MainWindow, opacity: float | dict[str, float]) -> None:
    """
    Sets the opacity (1.0 is solid, 0.0 is invisible) of geometry actors.

    Parameters
    ----------
    opacity : float or dict[str, float]
        float : the main model
        dict : {actor_name: opacity}; e.g., {'main': 0.3, 'caero': 0.5}
        (see ``gui.geometry_actors`` for the names)

    Notes
    -----
    Depth peeling is turned on, so overlapping translucent surfaces
    are sorted correctly (otherwise the draw order is arbitrary).
    """
    if not isinstance(opacity, dict):
        opacity = {'main': opacity}
    for name, opacityi in opacity.items():
        if name not in gui.geometry_actors:
            raise ValueError(f'actor={name!r} not in {list(gui.geometry_actors)}')
        if not 0.0 <= opacityi <= 1.0:
            raise ValueError(f'opacity[{name!r}]={opacityi} is not in [0, 1]')
        if name in gui.geometry_properties:
            # keeps the GUI's view of the actor in sync
            gui.geometry_properties[name].opacity = opacityi
        prop = gui.geometry_actors[name].GetProperty()
        prop.SetOpacity(opacityi)
        prop.Modified()

    if any(opacityi < 1.0 for opacityi in opacity.values()):
        render_window = gui.render_window
        render_window.SetAlphaBitPlanes(1)
        render_window.SetMultiSamples(0)
        gui.rend.SetUseDepthPeeling(True)
        gui.rend.SetMaximumNumberOfPeels(100)
        gui.rend.SetOcclusionRatio(0.0)


def set_render_quality(gui: MainWindow, quality: str,
                       restore: Optional[list[tuple[Any, ...]]]=None) -> dict[str, Any]:
    """
    Applies a render preset (see ``RENDER_QUALITIES``) to the render window.

    Parameters
    ----------
    quality : str
        'draft' : no anti-aliasing/smoothing, at most 4 depth peels; the
        fastest render and the smallest image (e.g., images sent to an LLM)
        'normal' : the GUI's current settings (no change)
        'high' : 8x multisampling, smoothing, 100 depth peels, magnify >= 2
    restore : list[(setter, *args)]; default=None
        the calls that undo the change are appended (``save_views`` runs
        them at the end)

    Returns
    -------
    preset : dict[str, Any]
        the preset (its 'magnify' and 'jpeg_quality' are applied by the
        caller when the image is written)

    Notes
    -----
    Translucent actors (``set_opacity``) keep multisampling off, because
    depth peeling doesn't work with it; the preset's smoothing and peel
    count still apply.  Multisampling changes the pixels of an offscreen
    render (checked on VTK 9 with the Qt offscreen platform).
    """
    if quality not in RENDER_QUALITIES:
        raise ValueError(f'quality={quality!r} not in {list(RENDER_QUALITIES)}')
    preset = RENDER_QUALITIES[quality]
    render_window = gui.render_window
    rend = gui.rend
    if restore is not None and preset:
        restore.append((render_window.SetMultiSamples, render_window.GetMultiSamples()))
        restore.append((render_window.SetLineSmoothing, render_window.GetLineSmoothing()))
        restore.append((render_window.SetPolygonSmoothing, render_window.GetPolygonSmoothing()))
        restore.append((render_window.SetPointSmoothing, render_window.GetPointSmoothing()))
        restore.append((rend.SetMaximumNumberOfPeels, rend.GetMaximumNumberOfPeels()))
    # the GUI turns depth peeling on at startup, so check for visible
    # translucent actors instead (set_opacity turned multisampling off for
    # them); hidden ones don't count (e.g., 'main_copy' is 0.1 and hidden)
    is_translucent = any(actor.GetVisibility() and actor.GetProperty().GetOpacity() < 1.0
                         for actor in gui.geometry_actors.values()
                         if hasattr(actor, 'GetProperty'))
    if 'multisamples' in preset and not is_translucent:
        render_window.SetMultiSamples(preset['multisamples'])
    if 'smoothing' in preset:
        smoothing = int(preset['smoothing'])
        render_window.SetLineSmoothing(smoothing)
        render_window.SetPolygonSmoothing(smoothing)
        render_window.SetPointSmoothing(smoothing)
    if 'max_peels' in preset:
        rend.SetMaximumNumberOfPeels(preset['max_peels'])
    return preset


def hide_actors(gui: MainWindow, names: list[str]) -> None:
    """
    hides geometry actors (e.g., ['caero', 'conm2']; see ``gui.geometry_actors``)
    and their labels (e.g., the 'TFLAP' name of 'TFLAP_control_surface')
    """
    for name in names:
        if name not in gui.geometry_actors:
            raise ValueError(f'actor={name!r} not in {list(gui.geometry_actors)}')
        if name in gui.geometry_properties:
            gui.geometry_properties[name].is_visible = False
        gui.geometry_actors[name].VisibilityOff()
        for label_actor in _actor_labels(gui, name):
            label_actor.VisibilityOff()


def _actor_labels(gui: MainWindow, name: str) -> list[vtkProp]:
    """
    the 3d text labels that belong to a geometry actor
    (``gui.geometry_properties[name].label_actors``, e.g. a control surface name)
    """
    geometry_property = gui.geometry_properties.get(name)
    return list(getattr(geometry_property, 'label_actors', None) or [])


def get_camera(gui: MainWindow) -> dict[str, Any]:
    """
    Gets the camera as a json-able dict (see ``load_camera``)

    Keys: position, focal_point, view_up, view_angle, clip_range,
    parallel_scale, parallel_proj, distance (``gui.get_camera_data``)
    """
    data = gui.get_camera_data()
    return {key: (list(value) if isinstance(value, tuple) else value)
            for key, value in data.items()}


def save_camera(gui: MainWindow, json_filename: str) -> dict[str, Any]:
    """writes the current camera to a json file (see ``load_camera``)"""
    data = get_camera(gui)
    with open(json_filename, 'w') as json_file:
        json.dump(data, json_file, indent=4)
    return data


def read_camera(camera: str | os.PathLike | dict[str, Any]) -> dict[str, Any]:
    """
    Reads/checks a camera: a ``save_camera`` json file or its dict

    A hand-written camera only needs position, focal_point, and view_up
    (see ``CameraObject.on_set_camera_data`` for the optional keys).
    """
    if isinstance(camera, (str, os.PathLike)):
        if not os.path.exists(camera):
            raise FileNotFoundError(camera)
        with open(camera, 'r') as json_file:
            camera = json.load(json_file)
    if not isinstance(camera, dict):
        raise TypeError(f'camera={camera!r} must be a json filename or dict')
    for key in ('position', 'focal_point', 'view_up'):
        if key not in camera:
            raise KeyError(f'camera is missing {key!r}; keys={list(camera)}')
        if len(camera[key]) != 3:
            raise ValueError(f'camera[{key!r}]={camera[key]!r} must be 3 floats')
    return camera


def load_camera(gui: MainWindow, camera: str | os.PathLike | dict[str, Any],
                bounds: Optional[tuple[float, ...]]=None,
                zoom: float=1.0) -> None:
    """
    Sets the camera from a ``save_camera`` json file (or its dict)

    Parameters
    ----------
    camera : str / PathLike / dict
        the camera (see ``read_camera``)
    bounds : (xmin, xmax, ymin, ymax, zmin, zmax); default=None
        None : use the saved position/zoom as is
        bounds : keep the saved direction, view up, and projection, but
        fit the region (e.g., a group; like ``set_view``)
    zoom : float; default=1.0
        zoom after setting the camera (>1 is closer)

    Notes
    -----
    The clipping range is reset to the model, so a camera saved on another
    model (or with other actors) doesn't cut the model off.
    """
    camera = read_camera(camera)
    gui.on_set_camera_data(camera, show_log=False)
    if bounds is not None:
        gui.rend.ResetCamera(bounds)
    vtk_camera = gui.rend.GetActiveCamera()
    if zoom != 1.0:
        vtk_camera.Zoom(zoom)
    gui.rend.ResetCameraClippingRange()
    vtk_camera.Modified()


def _clipped_bounds(xyz: np.ndarray, clips: Optional[list[str]]) -> Optional[tuple[float, ...]]:
    """the bounds of the points on the kept sides of the clip planes (None: all clipped)"""
    keep = keep_mask(xyz, clips or [])
    if not keep.any():
        return None
    xyz_min = xyz[keep].min(axis=0)
    xyz_max = xyz[keep].max(axis=0)
    return (xyz_min[0], xyz_max[0], xyz_min[1], xyz_max[1], xyz_min[2], xyz_max[2])


def get_group_bounds(gui: MainWindow, icells: Optional[np.ndarray],
                     clips: Optional[list[str]]=None) -> Optional[tuple[float, ...]]:
    """
    gets (xmin, xmax, ymin, ymax, zmin, zmax) of the (displaced) cells

    Parameters
    ----------
    icells : (ncells, ) int ndarray; None -> all of the main model
        the cells to fit
    clips : list[str]; default=None
        only fit the points on the kept sides of these planes (see ``parse_clip``)

    Returns
    -------
    bounds : tuple[float, ...] or None
        None if every point is clipped
    """
    xyz = vtk_to_numpy(gui.grid.GetPoints().GetData())
    if icells is not None:
        xyz = xyz[get_cell_point_ids(gui.grid, icells), :]
    return _clipped_bounds(xyz, clips)


def _view_name(view: str | tuple[float, float, float]) -> str:
    """the filename suffix of a view: 'iso', '1:-2:0.5' -> '1_-2_0.5'"""
    if not isinstance(view, str):
        view = ':'.join(f'{float(value):g}' for value in view)
    return _sanitize(view)


def _sanitize(name: str) -> str:
    """makes a group name safe for a filename"""
    return ''.join(char if char.isalnum() or char in '-_+.' else '_' for char in str(name))
