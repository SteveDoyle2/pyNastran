"""
Headless (no window) screenshots of models using the pyNastran GUI.

The real :class:`pyNastran.gui.main_window.MainWindow` (which includes
``NastranIO`` and every other format) is built on Qt's ``offscreen``
platform, so geometry/results are loaded with exactly the same code as
the interactive GUI.

Example
-------
>>> from pyNastran.gui.headless import take_screenshots
>>> take_screenshots('bwb_saero.bdf', 'bwb.png', views=['iso', '+z'])
['bwb_iso.png', 'bwb_+z.png']

Load once, then make as many pictures as you want without rebuilding
the GUI or reloading the model:

>>> from pyNastran.gui.headless import create_headless_gui, load_model, save_views
>>> gui = create_headless_gui()
>>> load_model(gui, 'bwb_saero.bdf', 'bwb_saero.op2')
>>> save_views(gui, 'geom.png', views=['iso', '+z'], icase=None)  # no fringe
>>> save_views(gui, 'disp.png', icase=12, show_min_max=True, opacity={'caero': 0.3})

Command line::

    python -m pyNastran.gui.headless bwb_saero.bdf -o bwb.png --view=iso,+z,-y
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --list_cases
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case 12 --min_max
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case "Displacement T_XYZ; Subcase 1" --scale 50 --min 0 --max 2 --above_color 1 0 1
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case 78 --highlight_nodes 10:20 --highlight_elements 100:110
    python -m pyNastran.gui.headless bwb_saero.bdf --opacity 0.3 --opacity caero=0.5
    python -m pyNastran.gui.headless bwb_saero.bdf --group skin=1:5000 --group_pid spar=10,11
    python -m pyNastran.gui.headless bwb_saero.bdf --groups_by_property
    python -m pyNastran.gui.headless model.h5 -f nastran     # pyNastran BDF h5 (not MSC h5)
    python -m pyNastran.gui.headless bwb_saero.bdf --view=-y --save_camera cam.json
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case 12 --camera cam.json --clip "y>0" --clip "z<50"
    python -m pyNastran.gui.headless solid.bdf --clip_box 0,10,-5,5,0,2 --clip_box_rotate 0,0,1,30 --clip_mode elements
    python -m pyNastran.gui.headless solid.bdf --clip_box 0,10,-5,5,0,2 --clip_box_angles 0,0,30 --clip_box_pivot model
    python -m pyNastran.gui.headless bwb_saero.bdf --highlight_elements 100:110 --highlight_color 0 1 0
    python -m pyNastran.gui.headless bwb_saero.bdf --view=1:-2:0.5                      # a direction to the camera
    python -m pyNastran.gui.headless bwb_saero.bdf --camera cam.json --fit_camera --groups_by_property

In-memory models (no file) work too:

>>> load_model(gui, model)  # BDF -> 'nastran'; vectorized BDF -> 'nastran3'

"""
from __future__ import annotations
import os
import sys
import argparse
import json
import tempfile
from typing import Any, Callable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkPolyData, vtkCellArray
from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper, vtkProp
from vtkmodules.vtkCommonTransforms import vtkTransform
from vtkmodules.vtkFiltersCore import vtkAppendPolyData
from vtkmodules.vtkFiltersGeneral import vtkTransformPolyDataFilter
from vtkmodules.vtkFiltersSources import vtkArrowSource

from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.patran_utils.colon_syntax import parse_patran_syntax
from pyNastran.gui.arg_handling import determine_format, get_inputs
from pyNastran.gui.gui_objects.settings import NASTRAN_BOOL_KEYS
from pyNastran.gui.utils.colormaps import colormap_keys
from pyNastran.gui.utils.vtk.vtk_utils import get_cell_point_ids
from pyNastran.gui.menus.clipping.clip_utils import (
    CLIP_MODES, parse_clip, keep_mask, box_clips, check_box, rotate_box, euler_rotations)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

# camera position (looking at the origin), view up
# the GUI convention is +x aft, +y right wing, +z up
# save_views(icase=CURRENT_CASE): keep the fringe the GUI shows
CURRENT_CASE = 'current'
# the named highlight set of save_views (see MarkActions.clear_highlight)
HIGHLIGHT_NAME = 'headless_highlight'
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


def create_headless_gui(width: int=1600, height: int=1000,
                        load_all_results: bool=True,
                        default_settings: bool=False) -> MainWindow:
    """
    Creates a hidden pyNastran GUI that renders offscreen.

    Parameters
    ----------
    width / height : int
        the render window size in pixels
    load_all_results : bool; default=True
        True : load every Nastran result type in the results file
        False : use the user's saved GUI settings (Preferences -> Nastran),
                which can turn off stress, strain, force, SPC force, ...
    default_settings : bool; default=False
        False : load the user's saved GUI settings (~/pyNastranGUI.json)
        True : ignore them and use the defaults (e.g., for tests, so the
               result doesn't depend on Preferences such as disabled
               formats, colors, or the font size)

    Returns
    -------
    gui : MainWindow
        the (never shown) GUI

    Notes
    -----
    - ``QT_QPA_PLATFORM`` must be set before the ``QApplication`` is created,
      so if one already exists (e.g., you're inside the GUI), it is reused
      as-is.
    - On Windows, ``QVTKRenderWindowInteractor`` switches VTK to offscreen
      rendering when the Qt platform is ``offscreen``.
    - The window is never closed, so the user's GUI settings are loaded
      (colors, etc.), but never saved.
    - The saved settings include which Nastran result types are loaded, so
      a results file can silently show only displacements (e.g., stress was
      turned off in the interactive GUI).  ``load_all_results=True`` turns
      them all back on for this GUI only.

    """
    os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
    # function-level imports: pyNastran.gui.matplotlib_backend reads
    # QT_QPA_PLATFORM at import time, so it must be set first
    from qtpy.QtWidgets import QApplication
    from pyNastran.gui.main_window import MainWindow

    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv[:1])

    inputs = get_inputs(argv=[])
    inputs['is_gui'] = False
    settings_dir = None
    if default_settings:
        # a settings file that doesn't exist -> defaults; anything saved
        # goes to the temporary directory, not the user's settings
        settings_dir = tempfile.TemporaryDirectory()
        inputs['settings_filename'] = os.path.join(settings_dir.name, 'pyNastranGUI.json')
    gui = MainWindow(inputs)
    if load_all_results:
        _turn_on_nastran_results(gui.settings.nastran_settings)
    gui.render_window.SetSize(width, height)
    # holds a reference, so the QApplication isn't garbage collected
    gui._headless_app = app
    # holds the default settings directory (None -> the user's settings);
    # deleted with the gui
    gui._headless_settings_dir = settings_dir
    return gui


def _turn_on_nastran_results(nastran_settings: Any) -> None:
    """
    Loads every Nastran result type (displacement ... strain energy).

    Notes
    -----
    The result flags are the ``NASTRAN_BOOL_KEYS`` from 'nastran_displacement'
    on (the earlier ones are geometry options); the loader reads the short
    names (e.g., ``nastran_settings.stress``).  They already exist, so no
    attributes are created.
    """
    istart = NASTRAN_BOOL_KEYS.index('nastran_displacement')
    for key in NASTRAN_BOOL_KEYS[istart:]:
        name = key.split('_', 1)[1]  # nastran_stress -> stress
        assert hasattr(nastran_settings, name), name
        setattr(nastran_settings, name, True)


def get_case_titles(gui: MainWindow) -> dict[int, str]:
    """gets {icase: 'legend title (annotation)'} for the loaded results"""
    titles = {}
    for icase, (obj, (i, resname)) in sorted(gui.result_cases.items()):
        title = obj.get_legend_title(i, resname)
        try:
            annotation = obj.get_annotation(i, resname)
        except (AttributeError, NotImplementedError, KeyError, IndexError):
            # some result types don't support annotations
            annotation = ''
        titles[icase] = f'{title}; {annotation}' if annotation and annotation != title else str(title)
    return titles


def get_case_info(gui: MainWindow) -> dict[int, dict[str, Any]]:
    """
    Gets metadata for each result case.

    Returns
    -------
    info : dict[int, dict]
        {icase: {title, path, subcase_id, subtitle, label, location, vector_size,
        is_displacement, is_vector}}
        - path : the results-sidebar path, e.g.
          'Subcase 1 / Static / Stress / Composite Plate Stress / Max Principal';
          it tells stress from strain when the titles are the same
        - location : 'node', 'centroid', or None (e.g., normals)
        - is_displacement : a nodal vector that deflects the model
          (usable as ``icase_disp``)
        - is_vector : a 3-component result that can be drawn as arrows
          (usable as ``icase_vector``)
    """
    info = {}
    paths = _get_case_paths(gui)
    for icase, title in get_case_titles(gui).items():
        obj, (i, resname) = gui.result_cases[icase]
        vector_size = int(obj.get_vector_size(i, resname))
        location = obj.get_location(i, resname)
        is_vector = vector_size == 3 and location in {'node', 'centroid'}
        is_displacement = is_vector and location == 'node' and bool(obj.deflects(i, resname))
        subtitle, label = gui.get_subtitle_label(obj.subcase_id)
        info[icase] = {
            'title': title,
            'path': paths.get(icase, ''),
            'subcase_id': int(obj.subcase_id),
            'subtitle': subtitle,
            'label': label,
            'location': location,
            'vector_size': vector_size,
            'is_displacement': is_displacement,
            'is_vector': is_vector,
        }
    return info


def _get_case_paths(gui: MainWindow) -> dict[int, str]:
    """
    {icase: 'Subcase 1 / Static / Stress / ...'} from the results sidebar tree

    Notes
    -----
    The '<file>-Results' root is dropped; geometry cases start with 'Geometry'.
    """
    paths: dict[int, str] = {}

    def walk(items: list, prefix: list[str]) -> None:
        for name, icase, children in items:
            names = prefix if str(name).endswith('-Results') else prefix + [str(name)]
            if icase is not None:
                paths[icase] = ' / '.join(names)
            if children:
                walk(children, names)
    walk(gui.get_form(), [])
    return paths


def find_case(gui: MainWindow, case: int | str) -> int:
    """
    Gets the icase of a result case from its number or text.

    Parameters
    ----------
    case : int or str
        int : the icase (checked)
        str : ';' separated, case-insensitive pieces that must all appear in
              '<title>; <path>; <subtitle>; <label>' (e.g., 'von Mises; Subcase 2',
              'Strain / Composite; Max Principal'); an exact title match wins;
              'Subcase N' matches subcase N exactly

    Returns
    -------
    icase : int
        the result case

    Notes
    -----
    Raises ValueError (listing the candidates) when nothing or more than one
    case matches, so a picture never silently shows the wrong result.
    """
    if isinstance(case, (int, np.integer)):
        icase = int(case)
        if icase not in gui.result_cases:
            raise ValueError(f'icase={icase} not in {sorted(gui.result_cases)}')
        return icase
    if not isinstance(case, str):
        raise TypeError(f'case={case!r} must be an int or str')

    info = get_case_info(gui)
    text = case.strip().lower()
    exact = [icase for icase, infoi in info.items() if infoi['title'].lower() == text]
    if len(exact) == 1:
        return exact[0]

    subcase_id = None
    parts = []
    for part in text.split(';'):
        part = part.strip()
        words = part.split()
        if len(words) == 2 and words[0] == 'subcase' and words[1].isdigit():
            subcase_id = int(words[1])
        elif part:
            parts.append(part)

    matches = []
    for icase, infoi in info.items():
        if subcase_id is not None and infoi['subcase_id'] != subcase_id:
            continue
        searchable = (f"{infoi['title']}; {infoi['path']}; "
                      f"{infoi['subtitle']}; {infoi['label']}").lower()
        if all(part in searchable for part in parts):
            matches.append(icase)
    if len(matches) == 1:
        return matches[0]

    candidates = matches if matches else list(info)
    listing = '\n'.join(f"  {icase}: {info[icase]['path'] or info[icase]['title']}"
                        for icase in candidates[:30])
    more = f'\n  ... ({len(candidates)} total)' if len(candidates) > 30 else ''
    if matches:
        raise ValueError(f'case={case!r} matches {len(matches)} result cases; '
                         f'add text or use the icase:\n{listing}{more}')
    raise ValueError(f'case={case!r} matches no result case; the cases are:\n{listing}{more}')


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
             bounds: Optional[tuple[float, ...]]=None) -> None:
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
    """
    position, view_up = parse_view(view)
    camera = gui.rend.GetActiveCamera()
    camera.SetFocalPoint(0., 0., 0.)
    camera.SetPosition(*position)
    camera.SetViewUp(*view_up)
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
    """hides geometry actors (e.g., ['caero', 'conm2']; see ``gui.geometry_actors``)"""
    for name in names:
        if name not in gui.geometry_actors:
            raise ValueError(f'actor={name!r} not in {list(gui.geometry_actors)}')
        if name in gui.geometry_properties:
            gui.geometry_properties[name].is_visible = False
        gui.geometry_actors[name].VisibilityOff()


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


def get_group_cells(gui: MainWindow, element_ids: np.ndarray) -> np.ndarray:
    """gets the cell indices of the main grid for a set of element ids"""
    icells = np.where(np.isin(gui.element_ids, element_ids))[0]
    return icells


def get_property_element_ids(gui: MainWindow, property_ids: np.ndarray) -> np.ndarray:
    """gets the element ids with the given property ids (Nastran only)"""
    pids = gui.find_result_by_name('PropertyID', restype='fringe')
    return gui.element_ids[np.isin(pids, property_ids)]


def mark_min_max(gui: MainWindow, icase: int,
                 icells: Optional[np.ndarray]=None,
                 data_format: Optional[str]=None) -> list:
    """
    Labels the min/max locations of a fringe case.

    Parameters
    ----------
    icase : int
        the result case
    icells : (ncells, ) int ndarray; default=None -> all
        limits the search to these cells (e.g., the shown group);
        nodal results use the nodes of these cells
    data_format : str; default=None -> legend format
        the value format (e.g., '%.3f')

    Returns
    -------
    actors : list[vtkProp]
        the marker/label actors (remove them with ``gui.rend.RemoveActor``)

    Notes
    -----
    The labels are placed on the displaced grid, so they sit on the
    deformed shape.  NaNs are ignored.
    """
    obj, (i, resname) = gui.result_cases[icase]
    location = obj.get_location(i, resname)
    fringe = obj.get_fringe_result(i, resname)
    if fringe is None:
        raise ValueError(f'icase={icase} does not have a fringe result')
    fringe = np.asarray(fringe, dtype='float64')
    if data_format is None:
        data_format = obj.get_data_format(i, resname)
    if data_format is None:
        data_format = '%g'

    grid = gui.grid
    xyz_grid = vtk_to_numpy(grid.GetPoints().GetData())
    if location == 'node':
        ids = gui.node_ids
        ivalid = np.arange(len(fringe)) if icells is None else get_cell_point_ids(gui.grid, icells)
        label = 'Node'
    elif location == 'centroid':
        ids = gui.element_ids
        ivalid = np.arange(len(fringe)) if icells is None else np.asarray(icells)
        label = 'Element'
    else:  # pragma: no cover
        raise NotImplementedError(f'location={location!r}')

    values = fringe[ivalid]
    if np.all(np.isnan(values)):
        gui.log.warning(f'icase={icase} is all NaN; skipping min/max markers')
        return []
    imin = ivalid[np.nanargmin(values)]
    imax = ivalid[np.nanargmax(values)]

    actors = []
    for name, index, color in (('Min', imin, (0., 0., 1.)), ('Max', imax, (1., 0., 0.))):
        if location == 'node':
            xyz = xyz_grid[index, :]
        else:
            xyz = xyz_grid[get_cell_point_ids(gui.grid, [index]), :].mean(axis=0)
        value_str = data_format % fringe[index]
        text = f'{name}: {value_str}\n{label} {ids[index]}'
        actors.append(_create_label(gui, text, xyz, color))
        actors.append(_create_point_actor(gui, xyz.reshape(1, 3), color, point_size=12))
    return actors


def _create_label(gui: MainWindow, text: str, xyz: np.ndarray,
                  color: tuple[float, float, float]) -> vtkProp:
    """adds a 3d text label (with a white box) just above xyz"""
    annotation = gui.create_annotation(text, *xyz)
    # put the label above the marker instead of on top of it
    annotation.SetDisplayOffset(0, 20)
    prop = annotation.GetTextProperty()
    prop.SetColor(*color)
    # a box keeps the label readable on top of a same-colored fringe
    prop.ShadowOff()
    prop.SetBackgroundColor(1., 1., 1.)
    prop.SetBackgroundOpacity(0.75)
    return annotation


def _create_point_actor(gui: MainWindow, xyz: np.ndarray,
                        color: tuple[float, float, float],
                        point_size: float) -> vtkActor:
    """adds (npoints, 3) xyz as spheres drawn at a fixed pixel size"""
    points = vtkPoints()
    verts = vtkCellArray()
    for ipoint, xyzi in enumerate(xyz):
        points.InsertNextPoint(*xyzi)
        verts.InsertNextCell(1)
        verts.InsertCellPoint(ipoint)
    poly = vtkPolyData()
    poly.SetPoints(points)
    poly.SetVerts(verts)
    mapper = vtkPolyDataMapper()
    mapper.SetInputData(poly)
    mapper.ScalarVisibilityOff()
    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    prop.SetColor(*color)
    prop.SetPointSize(point_size)
    prop.SetRenderPointsAsSpheres(True)
    gui.rend.AddActor(actor)
    return actor


def _fringe_value(gui: MainWindow, icase: int, location: str,
                  index: int) -> Optional[str]:
    """the formatted fringe value of icase at a node/cell index, if icase has that location"""
    obj, (i, resname) = gui.result_cases[icase]
    if obj.get_location(i, resname) != location:
        return None
    fringe = obj.get_fringe_result(i, resname)
    if fringe is None:
        return None
    data_format = obj.get_data_format(i, resname) or '%g'
    return data_format % fringe[index]


def highlight_ids(gui: MainWindow,
                  node_ids: Optional[np.ndarray]=None,
                  element_ids: Optional[np.ndarray]=None,
                  color: tuple[float, float, float]=(1., 0., 1.),
                  representation: str='wire',
                  label: bool=True,
                  icase: Optional[int]=None,
                  max_labels: int=50,
                  name: Optional[str]=None) -> list[vtkProp]:
    """
    Highlights (and labels) nodes and/or elements.

    Parameters
    ----------
    node_ids : (nnodes, ) int ndarray; default=None
        nodes drawn as spheres
    element_ids : (nelements, ) int ndarray; default=None
        elements drawn with thick edges ('wire') or filled ('surface')
    color : (r, g, b) floats in [0, 1]; default=magenta
        the highlight/label color
    representation : str; default='wire'
        'wire' keeps the fringe visible under the elements; 'surface' fills them
    label : bool; default=True
        add a 'Node <id>' / 'Element <id>' label at each id
    icase : int; default=None
        adds the fringe value of icase to the label when the result is at
        that location (nodal result for nodes, centroidal for elements)
    max_labels : int; default=50
        at most this many labels (per nodes/elements); the rest are only
        highlighted
    name : str; default=None
        adds the highlight/label actors to a named highlight set, so
        ``gui.mark_actions.clear_highlight(name)`` removes them

    Returns
    -------
    actors : list[vtkProp]
        the highlight/label actors (remove them with ``gui.rend.RemoveActor``
        or, with ``name``, ``gui.mark_actions.clear_highlight``)

    Notes
    -----
    - Ids that aren't in the model are skipped with a warning.
    - The highlight is placed on the current (possibly displaced) grid.
    - The elements use ``gui.mark_actions.highlight_elements``.
    """
    if representation not in {'wire', 'surface'}:
        raise ValueError(f"representation={representation!r} not in ['wire', 'surface']")
    xyz_grid = vtk_to_numpy(gui.grid.GetPoints().GetData())
    actors: list[vtkProp] = []
    if node_ids is not None and len(node_ids):
        node_ids = np.unique(np.asarray(node_ids, dtype='int64'))
        inodes = np.where(np.isin(gui.node_ids, node_ids))[0]
        _warn_missing(gui, 'node', node_ids, gui.node_ids[inodes])
        if len(inodes):
            actors.append(_create_point_actor(gui, xyz_grid[inodes, :], color, point_size=10))
            if label:
                for inode in inodes[:max_labels]:
                    text = f'Node {gui.node_ids[inode]}'
                    value = None if icase is None else _fringe_value(gui, icase, 'node', inode)
                    if value is not None:
                        text += f'\n{value}'
                    actors.append(_create_label(gui, text, xyz_grid[inode, :], color))

    if element_ids is not None and len(element_ids):
        element_ids = np.unique(np.asarray(element_ids, dtype='int64'))
        icells = get_group_cells(gui, element_ids)
        _warn_missing(gui, 'element', element_ids, gui.element_ids[icells])
        if len(icells):
            actor = gui.mark_actions.highlight_elements(
                gui.element_ids[icells], color=color, representation=representation,
                opacity=1.0, line_width=3.0, add_actor=True)
            if representation == 'surface':
                prop = actor.GetProperty()
                prop.EdgeVisibilityOn()
                prop.SetEdgeColor(0., 0., 0.)
                prop.LightingOff()
            actors.append(actor)
            if label:
                for icell in icells[:max_labels]:
                    text = f'Element {gui.element_ids[icell]}'
                    value = None if icase is None else _fringe_value(gui, icase, 'centroid', icell)
                    if value is not None:
                        text += f'\n{value}'
                    xyz = xyz_grid[get_cell_point_ids(gui.grid, [icell]), :].mean(axis=0)
                    actors.append(_create_label(gui, text, xyz, color))
    gui.mark_actions.add_highlight(name, actors)
    return actors


FORCE_COLOR = (0.85, 0.1, 0.1)
MOMENT_COLOR = (0.1, 0.3, 0.9)


def _arrow_polydata(start: np.ndarray, vector: np.ndarray, length: float,
                    tip_fraction: float=0.25) -> vtkPolyData:
    """a vtkArrowSource from start along vector, ``length`` long"""
    source = vtkArrowSource()
    source.SetTipLength(tip_fraction)
    source.SetTipRadius(0.08)
    source.SetShaftRadius(0.025)
    source.SetTipResolution(16)
    source.SetShaftResolution(16)
    # the source points along +x with unit length: rotate +x onto the vector
    x_axis = vector / np.linalg.norm(vector)
    helper = np.array([0., 0., 1.]) if abs(x_axis[2]) < 0.9 else np.array([0., 1., 0.])
    z_axis = np.cross(x_axis, helper)
    z_axis /= np.linalg.norm(z_axis)
    y_axis = np.cross(z_axis, x_axis)
    matrix = np.eye(4)
    matrix[:3, 0] = x_axis * length
    matrix[:3, 1] = y_axis * length
    matrix[:3, 2] = z_axis * length
    matrix[:3, 3] = start
    transform = vtkTransform()
    transform.SetMatrix(matrix.ravel().tolist())
    transform_filter = vtkTransformPolyDataFilter()
    transform_filter.SetInputConnection(source.GetOutputPort())
    transform_filter.SetTransform(transform)
    transform_filter.Update()
    return transform_filter.GetOutput()


def _arrow_actor(gui: MainWindow, polys: list[vtkPolyData],
                 color: tuple[float, float, float]) -> vtkActor:
    """one actor for several arrow polydatas"""
    append = vtkAppendPolyData()
    for poly in polys:
        append.AddInputData(poly)
    append.Update()
    mapper = vtkPolyDataMapper()
    mapper.SetInputData(append.GetOutput())
    mapper.ScalarVisibilityOff()
    actor = vtkActor()
    actor.SetMapper(mapper)
    actor.GetProperty().SetColor(*color)
    gui.rend.AddActor(actor)
    return actor


def draw_load_arrows(gui: MainWindow, arrows: list[dict[str, Any]],
                     length: Optional[float]=None,
                     name: Optional[str]=None) -> list[vtkProp]:
    """
    Draws force (single-headed) and moment (double-headed, right-hand rule)
    arrows, e.g. the resultant at a section cut (a free-body diagram).

    Parameters
    ----------
    arrows : list[dict]
        each {'xyz': (3, ) start point, 'vector': (3, ) direction and size,
        'kind': 'force' or 'moment' (default 'force'), 'label': str (optional),
        'color': (r, g, b) (optional; red forces, blue moments)}
    length : float; default=None -> 15% of the model's largest dimension
        the length of the largest arrow of each kind; the others are scaled
        by their magnitude (forces and moments are scaled separately)
    name : str; default=None
        adds the actors to a named highlight set, so
        ``gui.mark_actions.clear_highlight(name)`` removes them

    Returns
    -------
    actors : list[vtkProp]

    Notes
    -----
    Arrows are drawn at the undeformed position (not moved with a
    deflected shape).  Zero vectors are skipped (their labels are kept).
    """
    if length is None:
        xyz_grid = vtk_to_numpy(gui.grid.GetPoints().GetData())
        length = 0.15 * float(np.ptp(xyz_grid, axis=0).max()) if len(xyz_grid) else 1.0
    if not np.isfinite(length) or length <= 0.:
        raise ValueError(f'length={length} must be > 0')
    kinds = {'force', 'moment'}
    scale: dict[str, float] = {}
    for arrow in arrows:
        kind = arrow.get('kind', 'force')
        if kind not in kinds:
            raise ValueError(f"arrow kind={kind!r} not in {sorted(kinds)}")
        vector = np.asarray(arrow['vector'], dtype='float64')
        if vector.shape != (3, ) or len(np.asarray(arrow['xyz'])) != 3:
            raise ValueError(f'arrow xyz/vector must be 3 floats: {arrow}')
        scale[kind] = max(scale.get(kind, 0.), float(np.linalg.norm(vector)))

    actors: list[vtkProp] = []
    for arrow in arrows:
        kind = arrow.get('kind', 'force')
        color = tuple(arrow.get('color', FORCE_COLOR if kind == 'force' else MOMENT_COLOR))
        start = np.asarray(arrow['xyz'], dtype='float64')
        vector = np.asarray(arrow['vector'], dtype='float64')
        norm = float(np.linalg.norm(vector))
        tip = start
        if norm > 0. and scale[kind] > 0.:
            lengthi = length * norm / scale[kind]
            polys = [_arrow_polydata(start, vector, lengthi)]
            if kind == 'moment':
                # a second head just behind the first: the double-headed
                # moment vector (right-hand rule)
                polys.append(_arrow_polydata(start, vector, 0.82 * lengthi, tip_fraction=0.3))
            actors.append(_arrow_actor(gui, polys, color))
            tip = start + vector / norm * lengthi
        label = arrow.get('label')
        if label:
            actors.append(_create_label(gui, str(label), tip, color))
    gui.mark_actions.add_highlight(name, actors)
    return actors


def _warn_missing(gui: MainWindow, name: str, ids: np.ndarray, found_ids: np.ndarray) -> None:
    """logs the ids that aren't in the model"""
    missing = np.setdiff1d(ids, found_ids)
    if len(missing):
        gui.log.warning(f'{len(missing)} {name} ids are not in the model; '
                        f'skipping {missing[:20].tolist()}')


def _view_name(view: str | tuple[float, float, float]) -> str:
    """the filename suffix of a view: 'iso', '1:-2:0.5' -> '1_-2_0.5'"""
    if not isinstance(view, str):
        view = ':'.join(f'{float(value):g}' for value in view)
    return _sanitize(view)


def _sanitize(name: str) -> str:
    """makes a group name safe for a filename"""
    return ''.join(char if char.isalnum() or char in '-_+.' else '_' for char in str(name))


def _set_legend_text_contrast(gui: MainWindow) -> None:
    """
    Makes the legend text black on light backgrounds and white on dark ones.

    Notes
    -----
    The GUI legend text is always white (with a shadow), so it's unreadable
    on a white background.  For a gradient, the bottom color is used.
    """
    red, green, blue = gui.rend.GetBackground()
    luminance = 0.299 * red + 0.587 * green + 0.114 * blue
    is_light = luminance > 0.5
    color = (0., 0., 0.) if is_light else (1., 1., 1.)
    scalar_bar = gui.scalar_bar_actor
    for prop in (scalar_bar.GetTitleTextProperty(), scalar_bar.GetLabelTextProperty()):
        prop.SetColor(*color)
        prop.SetShadow(not is_light)


def load_model(gui: MainWindow, input_filename: str | Any,
               output_filename: Optional[str]=None,
               input_format: Optional[str]=None) -> str:
    """
    Loads a model (and optionally results) into a (headless) GUI.

    Parameters
    ----------
    gui : MainWindow
        from ``create_headless_gui``
    input_filename : str or model object
        str : the geometry file (e.g., a bdf)
        model : an in-memory model, so nothing is written to disk; e.g., a
            ``pyNastran.bdf.bdf.BDF`` (format 'nastran') or a vectorized
            ``pyNastran.dev.bdf_vectorized3.bdf.BDF`` (format 'nastran3',
            call ``model.setup()`` first); other formats need input_format
    output_filename : str; default=None
        the results file (e.g., an op2)
    input_format : str; default=None
        the GUI format (nastran, cart3d, stl, ...)
        None : guess from the extensions like pyNastranGUI (.bdf/.op2 -> nastran,
               .h5 -> nastran3 (MSC h5), .obj -> obj); use 'nastran' for a pyNastran
               BDF .h5 / pickled .obj

    Returns
    -------
    input_format : str
        the format that was used

    Notes
    -----
    Loading is the slow part; call ``save_views`` as many times as you
    want afterwards (different views, cases, groups, opacity) without
    reloading.
    """
    is_file = isinstance(input_filename, (str, os.PathLike))
    if is_file and not os.path.exists(input_filename):
        raise FileNotFoundError(input_filename)
    if output_filename is not None and not os.path.exists(output_filename):
        raise FileNotFoundError(output_filename)

    if input_format is None and is_file:
        output_filenames = [] if output_filename is None else [output_filename]
        input_format = determine_format(str(input_filename), output_filenames)
    elif input_format is None:
        input_format = _model_format(input_filename)
    if is_file:
        input_filename = str(input_filename)

    is_failed = gui.on_load_geometry(input_filename, geometry_format=input_format,
                                     stop_on_failure=True)
    if is_failed:
        raise RuntimeError(f'failed to load {input_filename!r} (format={input_format!r})')
    if output_filename is not None:
        gui.on_load_results(output_filename)
    return input_format


def _model_format(model: Any) -> str:
    """
    Gets the GUI format of an in-memory model ('nastran' or 'nastran3')

    Notes
    -----
    The vectorized BDF is identified by its module, so the GUI doesn't
    import the dev package.
    """
    if isinstance(model, BDF):
        return 'nastran'
    if type(model).__module__.startswith('pyNastran.dev.bdf_vectorized3') and hasattr(model, 'grid'):
        return 'nastran3'
    raise ValueError(f'input_format is required for a {type(model).__name__} object')


def _get_actor_state(gui: MainWindow) -> dict[str, tuple[Optional[float], bool]]:
    """
    gets {actor_name: (opacity, is_visible)} for the geometry actors

    Notes
    -----
    Some actors (e.g., coordinate systems; vtkAxesActor) have no
    property, so their opacity is None.
    """
    state = {}
    for name, actor in gui.geometry_actors.items():
        opacity = actor.GetProperty().GetOpacity() if hasattr(actor, 'GetProperty') else None
        state[name] = (opacity, bool(actor.GetVisibility()))
    return state


def _set_actor_state(gui: MainWindow,
                     state: dict[str, tuple[Optional[float], bool]]) -> None:
    """restores the state from ``_get_actor_state``"""
    for name, (opacity, is_visible) in state.items():
        if name not in gui.geometry_actors:
            continue
        actor = gui.geometry_actors[name]
        actor.SetVisibility(is_visible)
        geometry_property = gui.geometry_properties.get(name)
        if geometry_property is not None:
            geometry_property.is_visible = is_visible
        if opacity is None:
            continue
        prop = actor.GetProperty()
        prop.SetOpacity(opacity)
        prop.Modified()
        if geometry_property is not None and hasattr(geometry_property, 'opacity'):
            geometry_property.opacity = opacity


def get_current_fringe_case(gui: MainWindow) -> Optional[int]:
    """the result case the GUI shows as a fringe (None: plain geometry)"""
    icase = gui.icase_fringe
    if icase is None or icase not in gui.result_cases:
        return None
    if not gui.grid_mapper.GetScalarVisibility():
        return None
    return icase


def save_views(gui: MainWindow,
               png_filename: str,
               views: Optional[list[str]]=None,
               icase: Optional[int | str]=CURRENT_CASE,
               zoom: float=1.0,
               width: Optional[int]=None, height: Optional[int]=None,
               magnify: int=1,
               background: Optional[tuple[float, float, float]]=None,
               show_text: bool=False,
               opacity: Optional[float | dict[str, float]]=None,
               show_min_max: bool=False,
               groups: Optional[dict[str, np.ndarray]]=None,
               groups_by_property: bool=False,
               group_property_ids: Optional[dict[str, np.ndarray]]=None,
               hidden_actors: Optional[list[str]]=None,
               min_value: Optional[float]=None,
               max_value: Optional[float]=None,
               colormap: Optional[str]=None,
               nlabels: Optional[int]=None,
               ncolors: Optional[int]=None,
               labelsize: Optional[int]=None,
               data_format: Optional[str]=None,
               icase_disp: Optional[int | str]=None,
               deflection_scale: Optional[float]=None,
               icase_vector: Optional[int | str]=None,
               arrow_scale: Optional[float]=None,
               highlight_node_ids: Optional[np.ndarray]=None,
               highlight_element_ids: Optional[np.ndarray]=None,
               highlight_labels: bool=True,
               highlight_color: tuple[float, float, float]=(1., 0., 1.),
               load_arrows: Optional[list[dict[str, Any]]]=None,
               load_arrow_length: Optional[float]=None,
               above_color: Optional[tuple[float, float, float]]=None,
               below_color: Optional[tuple[float, float, float]]=None,
               camera: Optional[str | dict[str, Any]]=None,
               fit_camera: bool=False,
               save_camera_filename: Optional[str]=None,
               clip: Optional[list[str]]=None,
               clip_box: Optional[list[float] | np.ndarray]=None,
               clip_box_axes: Optional[np.ndarray]=None,
               clip_box_origin: Optional[np.ndarray]=None,
               clip_box_rotations: Optional[list[tuple[list[float], float]]]=None,
               clip_box_pivot: str | list[float] | np.ndarray='box',
               clip_mode: str='cut',
               show_clip_outlines: bool=True,
               quality: str='normal',
               jpeg_quality: Optional[int]=None) -> list[str]:
    """
    Saves a picture per view (and group) of the model already loaded in ``gui``.

    Parameters
    ----------
    gui : MainWindow
        a GUI with a model (see ``create_headless_gui`` and ``load_model``)
    png_filename : str
        the output image (.png, .jpg, .tif, .bmp, .ps); for multiple views,
        the view is appended (e.g., model.png -> model_iso.png, model_+z.png)
    views : list[str or (dx, dy, dz)]; default=None -> ['iso']
        the camera views: names in ``VIEWS`` or directions from the model
        to the camera, e.g. '1:-2:0.5' (see ``parse_view``)
    icase : int or str; default='current'
        'current' : the fringe the GUI shows (plain geometry if none)
        None : plain geometry (no fringe, legend, or text)
        int : the result case to plot (see ``get_case_titles``)
        str : the case text, e.g. 'von Mises; Subcase 2' (see ``find_case``)
    zoom : float; default=1.0
        zoom after fitting the model (>1 is closer; the fit is conservative);
        also applies to ``camera``
    width / height : int; default=None -> current size
        the image size in pixels (before magnification)
    magnify : int; default=1
        image resolution multiplier
    background : (r, g, b) floats in [0, 1]; default=None
        None : keep the current background (the user's saved GUI
        background, or the last one set)
        The default (near white) surface color washes out against a white
        background in head-on views (e.g., +z), so pick a darker one there.
        The legend text is black or white, whichever contrasts.
    show_text : bool; default=False
        show the corner text (max/min/subcase); only used when icase is set
    opacity : float or dict[str, float]; default=None -> current
        float : the main model's opacity (1.0 is solid)
        dict : {actor_name: opacity}; e.g., {'main': 0.3, 'caero': 0.5}
    show_min_max : bool; default=False
        label the min/max locations of icase (within the shown group)
    groups : dict[str, (neids, ) int ndarray]; default=None
        {name: element_ids}; one image per group (and view), named
        <png_base>_<group>[_<view>].<ext>; the camera fits the group
    groups_by_property : bool; default=False
        adds a group per property id (Nastran), named 'property <pid>'
    group_property_ids : dict[str, (npids, ) int ndarray]; default=None
        {name: property_ids}; like groups, but by property (Nastran)
    hidden_actors : list[str]; default=None
        actors to hide (e.g., ['caero']; see ``gui.geometry_actors``)
    min_value / max_value : float; default=None -> the result's range
        the legend range of icase; values outside it are clipped to the end
        colors (use the same range to compare pictures), unless
        above_color/below_color are set
    colormap : str; default=None -> current
        the legend colormap (see ``pyNastran.gui.utils.colormaps.colormap_keys``;
        e.g., 'jet', 'viridis', 'patran_jet')
    nlabels / ncolors / labelsize : int; default=None -> current
        the number of legend labels / colors, and the label text size
    data_format : str; default=None -> current
        the legend value format (e.g., '%.3f', '%.2e')
    icase_disp : int or str; default=None
        a displacement-like case that deflects the model (e.g., to fringe
        stress on the deformed shape); a displacement icase already
        deflects the model
    deflection_scale : float; default=None -> the GUI's auto scale
        the true scale factor of the deflection (1.0 is the actual
        deflection); applies to icase_disp, else to icase
    icase_vector : int or str; default=None
        a 3-component case drawn as arrows (e.g., SPC forces)
    arrow_scale : float; default=None -> the GUI's auto scale
        the arrow scale factor of icase_vector
    highlight_node_ids / highlight_element_ids : (n, ) int ndarray; default=None
        nodes/elements to highlight (see ``highlight_ids``); e.g., hot spots
        from a max search or the singular grids of a run
    highlight_labels : bool; default=True
        label the highlighted ids (with the icase value, when it's at that
        location); at most 50 labels each
    highlight_color : (r, g, b) floats in [0, 1]; default=magenta
        the highlight color
    load_arrows : list[dict]; default=None
        force/moment arrows, e.g. a section cut resultant (see
        ``draw_load_arrows``)
    load_arrow_length : float; default=None -> 15% of the model size
        the length of the largest force (and moment) arrow
    above_color / below_color : (r, g, b) floats in [0, 1]; default=None
        the color of values above max_value / below min_value (a swatch is
        added to the legend), e.g. above_color=(1, 0, 1) with
        max_value=allowable shows what exceeds it; None clips to the end
        color.  Requires icase.
    camera : str or dict; default=None
        a ``save_camera`` json file (or its dict) used instead of views
        (one image per group), so pictures of different runs line up
        exactly; a hand-written dict only needs position, focal_point,
        and view_up (see ``read_camera``)
    fit_camera : bool; default=False
        False : use the camera as saved (the same framing for every group)
        True : keep the camera's direction/view up/projection, but fit each
        group (or what's left after clip), like ``views`` do
    save_camera_filename : str; default=None
        writes the camera of the first image to a json file (see ``camera``)
    clip : list[str]; default=None
        section planes, e.g. ['x>100'] or ['0,0,0,0,1,0'] (see ``parse_clip``);
        the view fits what's left
    clip_box : (xmin, xmax, ymin, ymax, zmin, zmax); default=None
        keep the inside of this box (in the box frame); its outline is drawn
    clip_box_axes : (3, 3) float ndarray; default=None -> global axes
        the columns are the box x, y, z axes (a rotation matrix; see
        ``clip_utils.rotation_matrix`` / ``clip_utils.rotate_box``)
    clip_box_origin : (3, ) float ndarray; default=None -> (0, 0, 0)
        the box frame origin
    clip_box_rotations : list[(axis, angle)]; default=None
        an easier way to rotate clip_box (global bounds): rotations in
        degrees about global axes through clip_box_pivot, applied in order;
        the Clipping menu's Rotate X/Y/Z are ``euler_rotations([rx, ry, rz])``;
        can't be combined with clip_box_axes/clip_box_origin
    clip_box_pivot : str / (3, ) float ndarray; default='box'
        what clip_box_rotations turn about (like the menu's Rotate About):
        'box' : the box center (it turns in place)
        'model' : the middle of the model bounds (the box orbits it)
        (x, y, z) : a point
    clip_mode : str; default='cut'
        'cut' : slice through the elements
        'elements' : show the main model's elements with a centroid on the
        kept sides (whole elements, so solid faces inside the model show)
    show_clip_outlines : bool; default=True
        draw the orange outlines of the clip planes and box (they clip either way)
    quality : str; default='normal'
        the render preset (see ``set_render_quality``/``RENDER_QUALITIES``):
        'draft' (fast, small; no anti-aliasing, JPEG quality 75),
        'normal' (the GUI's settings), or 'high' (8x multisampling,
        magnify >= 2); restored after the call
    jpeg_quality : int; default=None -> the preset's (95 for 'normal')
        the quality in [0, 100] of .jpg/.jpeg images

    Returns
    -------
    png_filenames : list[str]
        the images that were written

    Notes
    -----
    The GUI is left as it was found (actor opacity/visibility, all elements
    shown, no min/max or highlight labels, legend range/colormap/scales),
    so it can be reused for the next call; only the background, result case
    (and its deflection/arrows), and camera persist until the next call.
    """
    if views is None:
        views = ['iso']
    for view in views:
        parse_view(view)
    if quality not in RENDER_QUALITIES:
        raise ValueError(f'quality={quality!r} not in {list(RENDER_QUALITIES)}')
    if jpeg_quality is not None and not 0 <= jpeg_quality <= 100:
        raise ValueError(f'jpeg_quality={jpeg_quality} is not in [0, 100]')
    if camera is not None:
        if views != ['iso']:
            raise ValueError(f'use camera or views={views}, not both')
        # read once, so a bad camera fails before the GUI changes
        camera = read_camera(camera)
    elif fit_camera:
        raise ValueError('fit_camera=True requires camera')
    for clipi in clip or []:
        parse_clip(clipi)
    if clip_mode not in CLIP_MODES:
        raise ValueError(f'clip_mode={clip_mode!r} must be in {CLIP_MODES}')
    # the planes that cut the model (for fitting the view)
    all_clips = list(clip or [])
    if clip_box_rotations:
        if clip_box is None:
            raise ValueError('clip_box_rotations requires clip_box')
        if clip_box_axes is not None or clip_box_origin is not None:
            raise ValueError('use clip_box_rotations or clip_box_axes/clip_box_origin, not both')
        pivot = _clip_box_pivot(gui, clip_box_pivot)
        clip_box, clip_box_axes, clip_box_origin = rotate_box(
            clip_box, clip_box_rotations, pivot=pivot)
    if clip_box is not None:
        clip_box, clip_box_axes, clip_box_origin = check_box(
            clip_box, clip_box_axes, clip_box_origin)
        all_clips.extend(box_clips(clip_box, clip_box_axes, clip_box_origin))
    is_clipped = bool(clip) or clip_box is not None
    if isinstance(icase, str) and icase == CURRENT_CASE:
        icase = get_current_fringe_case(gui)
    if show_min_max and icase is None:
        raise ValueError('show_min_max=True requires icase')
    # check everything before changing the GUI, so a bad input leaves it usable
    icase, icase_disp, icase_vector = _check_result_inputs(
        gui, icase, icase_disp, deflection_scale, icase_vector, arrow_scale,
        min_value, max_value, colormap, nlabels, ncolors, labelsize, data_format)
    for name, color in (('above_color', above_color), ('below_color', below_color)):
        if color is None:
            continue
        if icase is None:
            raise ValueError(f'{name} requires icase (the fringe result)')
        if len(color) != 3 or not all(0. <= float(value) <= 1. for value in color):
            raise ValueError(f'{name}={color!r} must be 3 floats in [0, 1]')
    if width is not None or height is not None:
        width0, height0 = gui.render_window.GetSize()
        gui.render_window.SetSize(width0 if width is None else width,
                                  height0 if height is None else height)

    if background is not None:
        gui.settings.set_gradient_background(use_gradient_background=False, render=False)
        gui.settings.set_background_color(tuple(background), render=False, quiet=True)
    _set_legend_text_contrast(gui)

    # resets the deflection/arrows of an earlier call
    gui.on_clear_results(show_msg=False)
    if icase is None:
        gui.hide_legend()
        gui.turn_corner_text_off()
    else:
        gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
        gui.show_legend()
        if show_text:
            gui.turn_corner_text_on()
        else:
            gui.turn_corner_text_off()

    # the legend/scale settings are stored on the result objects; they're
    # restored at the end, so they only apply to this call
    restore: list[tuple[Any, ...]] = []
    clipping_obj = gui.clipping_obj
    # the GUI's own clipping (replaced by clip/clip_box for these images)
    clip_state0 = (clipping_obj.clips, clipping_obj.enabled, clipping_obj.mode,
                   clipping_obj.box, clipping_obj.box_axes, clipping_obj.box_origin,
                   clipping_obj.show_outlines)
    actor_state = _get_actor_state(gui)
    groups2: dict[str, np.ndarray] = {}
    try:
        _apply_result_settings(
            gui, restore, icase, icase_disp, deflection_scale, icase_vector, arrow_scale,
            min_value, max_value, colormap, nlabels, ncolors, labelsize, data_format)
        _set_out_of_range_colors(gui, restore, above_color, below_color)
        if highlight_node_ids is not None or highlight_element_ids is not None:
            highlight_ids(
                gui, node_ids=highlight_node_ids, element_ids=highlight_element_ids,
                color=highlight_color, label=highlight_labels, icase=icase,
                name=HIGHLIGHT_NAME)
        if load_arrows:
            draw_load_arrows(gui, load_arrows, length=load_arrow_length, name=HIGHLIGHT_NAME)
        if is_clipped:
            clipping_obj.set_outline_visibility(
                show_clip_outlines, render=False, show_log=False)
            clipping_obj.set_clip_planes(
                list(clip or []), mode=clip_mode, box=clip_box,
                box_axes=clip_box_axes, box_origin=clip_box_origin,
                render=False, show_log=False)

        if groups is not None:
            groups2.update(groups)
        if group_property_ids is not None:
            for name, property_ids in group_property_ids.items():
                groups2[name] = get_property_element_ids(gui, property_ids)
        if groups_by_property:
            pids = gui.find_result_by_name('PropertyID', restype='fringe')
            for pid in np.unique(pids):
                groups2[f'property {pid}'] = gui.element_ids[pids == pid]

        if opacity is not None:
            set_opacity(gui, opacity)
        if hidden_actors:
            hide_actors(gui, hidden_actors)
        # after set_opacity, so the preset caps its depth peels
        preset = set_render_quality(gui, quality, restore)
        png_filenames = _save_group_views(gui, png_filename, views, groups2, icase,
                                          zoom, max(magnify, preset.get('magnify', 1)),
                                          show_min_max,
                                          camera=camera, fit_camera=fit_camera, clips=all_clips,
                                          save_camera_filename=save_camera_filename,
                                          jpeg_quality=(preset.get('jpeg_quality')
                                                        if jpeg_quality is None
                                                        else jpeg_quality))
    finally:
        # leave the GUI reusable
        gui.mark_actions.clear_highlight(f'{HIGHLIGHT_NAME}$', render=False)
        if is_clipped:
            clips0, enabled0, mode0, box0, box_axes0, box_origin0, show_outline0 = clip_state0
            clipping_obj.set_outline_visibility(show_outline0, render=False, show_log=False)
            clipping_obj.set_clip_planes(
                clips0, mode=mode0, enabled=enabled0, box=box0,
                box_axes=box_axes0, box_origin=box_origin0,
                render=False, show_log=False)
        for setter, *args in reversed(restore):
            setter(*args)
        _set_actor_state(gui, actor_state)
        if groups2:
            gui.show_eids(gui.element_ids)
    return png_filenames


def _clip_box_pivot(gui: MainWindow,
                    pivot: str | list[float] | np.ndarray) -> Optional[np.ndarray]:
    """the clip box rotation point (None: the box center)"""
    if isinstance(pivot, str):
        if pivot == 'box':
            return None
        if pivot == 'model':
            bounds = gui.clipping_obj.get_model_bounds()
            return (bounds[0::2] + bounds[1::2]) / 2
        raise ValueError(f"clip_box_pivot={pivot!r} must be 'box', 'model', or (x, y, z)")
    pivot = np.asarray(pivot, dtype='float64').ravel()
    if pivot.shape != (3, ):
        raise ValueError(f"clip_box_pivot={pivot.tolist()} must be 'box', 'model', or (x, y, z)")
    return pivot


def _check_result_inputs(gui: MainWindow,
                         icase: Optional[int | str],
                         icase_disp: Optional[int | str],
                         deflection_scale: Optional[float],
                         icase_vector: Optional[int | str],
                         arrow_scale: Optional[float],
                         min_value: Optional[float], max_value: Optional[float],
                         colormap: Optional[str],
                         nlabels: Optional[int], ncolors: Optional[int],
                         labelsize: Optional[int],
                         data_format: Optional[str],
                         ) -> tuple[Optional[int], Optional[int], Optional[int]]:
    """
    Resolves the case text to icase numbers and checks the legend/scale inputs.

    Returns
    -------
    icase, icase_disp, icase_vector : int or None
        the resolved result cases
    """
    icase = None if icase is None else find_case(gui, icase)
    icase_disp = None if icase_disp is None else find_case(gui, icase_disp)
    icase_vector = None if icase_vector is None else find_case(gui, icase_vector)
    is_info = icase_disp is not None or icase_vector is not None or deflection_scale is not None
    info = get_case_info(gui) if is_info else {}
    if icase_disp is not None and not info[icase_disp]['is_displacement']:
        raise ValueError(f'icase_disp={icase_disp} ({info[icase_disp]["title"]!r}) '
                         'is not a displacement-like (deflecting nodal vector) result')
    if icase_vector is not None and not info[icase_vector]['is_vector']:
        raise ValueError(f'icase_vector={icase_vector} ({info[icase_vector]["title"]!r}) '
                         'is not a 3-component vector result')
    if deflection_scale is not None:
        if icase_disp is None and (icase is None or not info[icase]['is_displacement']):
            raise ValueError('deflection_scale requires icase_disp or a displacement icase')
        if not np.isfinite(deflection_scale):
            raise ValueError(f'deflection_scale={deflection_scale} must be finite')
    if arrow_scale is not None:
        if icase_vector is None:
            raise ValueError('arrow_scale requires icase_vector')
        if not np.isfinite(arrow_scale) or arrow_scale <= 0.:
            raise ValueError(f'arrow_scale={arrow_scale} must be > 0')

    legend = {'min_value': min_value, 'max_value': max_value, 'colormap': colormap,
              'nlabels': nlabels, 'ncolors': ncolors, 'labelsize': labelsize,
              'data_format': data_format}
    used = [name for name, value in legend.items() if value is not None]
    if used and icase is None:
        raise ValueError(f'{used} require icase (the fringe result)')
    if min_value is not None and max_value is not None and min_value > max_value:
        raise ValueError(f'min_value={min_value} > max_value={max_value}')
    if colormap is not None and colormap not in colormap_keys:
        raise ValueError(f'colormap={colormap!r} not in {colormap_keys}')
    for name, value in (('nlabels', nlabels), ('ncolors', ncolors), ('labelsize', labelsize)):
        if value is not None and value < 1:
            raise ValueError(f'{name}={value} must be >= 1')
    if data_format is not None:
        try:
            data_format % 1.0
        except (TypeError, ValueError):
            raise ValueError(f'data_format={data_format!r} is not a %-format (e.g., %.3f)') from None
    return icase, icase_disp, icase_vector


def _apply_result_settings(gui: MainWindow,
                           restore: list[tuple[Any, ...]],
                           icase: Optional[int],
                           icase_disp: Optional[int],
                           deflection_scale: Optional[float],
                           icase_vector: Optional[int],
                           arrow_scale: Optional[float],
                           min_value: Optional[float], max_value: Optional[float],
                           colormap: Optional[str],
                           nlabels: Optional[int], ncolors: Optional[int],
                           labelsize: Optional[int],
                           data_format: Optional[str]) -> None:
    """
    Applies the legend, deflection, and arrow settings to the shown results.

    Parameters
    ----------
    restore : list[(setter, *args)]
        appended to with the calls that undo the changes (run in reverse)
    other parameters
        see ``save_views`` (already checked by ``_check_result_inputs``)

    Notes
    -----
    - The settings live on the result objects (the legend menu changes the
      same values), so ``on_fringe``/``on_disp``/``on_vector`` pick them up.
    - Some result classes (e.g., DisplacementResults2) share
      nlabels/ncolors/colormap across all of their cases, so those are
      restored too.
    """
    legend_values = (min_value, max_value, colormap, nlabels, ncolors, labelsize, data_format)
    if icase is not None and any(value is not None for value in legend_values):
        obj, (i, resname) = gui.result_cases[icase]
        min0, max0 = obj.get_min_max(i, resname)
        format0 = obj.get_data_format(i, resname)
        colors0 = obj.get_nlabels_labelsize_ncolors_colormap(i, resname)
        restore.append((obj.set_min_max, i, resname, min0, max0))
        restore.append((obj.set_data_format, i, resname, format0))
        restore.append((obj.set_nlabels_labelsize_ncolors_colormap, i, resname, *colors0))

        nlabels0, labelsize0, ncolors0, colormap0 = colors0
        obj.set_min_max(i, resname,
                        min0 if min_value is None else min_value,
                        max0 if max_value is None else max_value)
        if data_format is not None:
            obj.set_data_format(i, resname, data_format)
        obj.set_nlabels_labelsize_ncolors_colormap(
            i, resname,
            nlabels0 if nlabels is None else nlabels,
            labelsize0 if labelsize is None else labelsize,
            ncolors0 if ncolors is None else ncolors,
            colormap0 if colormap is None else colormap)
        gui.on_fringe(icase, update_legend_window=False, show_msg=False)

    if icase_disp is None and deflection_scale is not None:
        icase_disp = icase  # the fringe case deflects (checked)
    if icase_disp is not None:
        if deflection_scale is not None:
            objd, (i, resname) = gui.result_cases[icase_disp]
            restore.append((objd.set_scale, i, resname, objd.get_scale(i, resname)))
            objd.set_scale(i, resname, float(deflection_scale))
        gui.on_disp(icase_disp, apply_fringe=False, update_legend_window=False,
                    show_msg=False, stop_on_failure=True)

    if icase_vector is not None:
        if arrow_scale is not None:
            objv, (i, resname) = gui.result_cases[icase_vector]
            restore.append((objv.set_scale, i, resname, objv.get_scale(i, resname)))
            objv.set_scale(i, resname, float(arrow_scale))
        gui.on_vector(icase_vector, apply_fringe=False, update_legend_window=False,
                      show_msg=False, stop_on_failure=True)


def _set_out_of_range_colors(gui: MainWindow, restore: list[tuple[Any, ...]],
                             above_color: Optional[tuple[float, float, float]],
                             below_color: Optional[tuple[float, float, float]]) -> None:
    """
    Colors values above/below the legend range and adds legend swatches.

    Notes
    -----
    Uses the same settings as the GUI legend menu
    (``Settings.set_out_of_range_colors``); None leaves that side as is.
    The call that undoes this is appended to ``restore``.
    """
    if above_color is None and below_color is None:
        return
    settings = gui.settings
    state0 = (settings.use_above_range_color, settings.above_range_color,
              settings.use_below_range_color, settings.below_range_color)
    restore.append((settings.set_out_of_range_colors, *state0, False, True))
    settings.set_out_of_range_colors(
        state0[0] if above_color is None else True,
        state0[1] if above_color is None else above_color,
        state0[2] if below_color is None else True,
        state0[3] if below_color is None else below_color,
        render=False, quiet=True)


def _save_group_views(gui: MainWindow, png_filename: str,
                      views: list[str | tuple[float, float, float]],
                      groups: dict[str, np.ndarray], icase: Optional[int],
                      zoom: float, magnify: int, show_min_max: bool,
                      camera: Optional[dict[str, Any]]=None,
                      fit_camera: bool=False,
                      clips: Optional[list[str]]=None,
                      save_camera_filename: Optional[str]=None,
                      jpeg_quality: Optional[int]=None) -> list[str]:
    """
    writes one image per group (None is the full model) and view
    (camera: one image per group with that camera)
    """
    if camera is not None:
        views = ['camera']
    group_names: list[Optional[str]] = list(groups) if groups else [None]
    base, ext = os.path.splitext(png_filename)
    if not ext:
        ext = '.png'
    png_filenames = []
    for group_name in group_names:
        if group_name is None:
            icells = None
            bounds = get_group_bounds(gui, None, clips) if clips else None
            if bounds is None and fit_camera:
                bounds = gui.grid.GetBounds()
            group_base = base
        else:
            icells = get_group_cells(gui, groups[group_name])
            if len(icells) == 0:
                gui.log.warning(f'group={group_name!r} has no elements in the model; skipping')
                continue
            gui.show_eids(gui.element_ids[icells])
            bounds = get_group_bounds(gui, icells, clips)
            group_base = f'{base}_{_sanitize(group_name)}'

        marker_actors = mark_min_max(gui, icase, icells=icells) if show_min_max else []
        try:
            for view in views:
                if camera is not None:
                    load_camera(gui, camera, bounds=bounds if fit_camera else None, zoom=zoom)
                else:
                    set_view(gui, view, zoom=zoom, bounds=bounds)
                if save_camera_filename is not None and not png_filenames:
                    save_camera(gui, save_camera_filename)
                png_filenamei = (f'{group_base}{ext}' if len(views) == 1 else
                                 f'{group_base}_{_view_name(view)}{ext}')
                gui.on_take_screenshot(png_filenamei, magnify=magnify, show_msg=False,
                                       jpeg_quality=jpeg_quality)
                png_filenames.append(png_filenamei)
        finally:
            for actor in marker_actors:
                gui.rend.RemoveActor(actor)
    return png_filenames


def take_screenshots(input_filename: str | Any,
                     png_filename: str,
                     output_filename: Optional[str]=None,
                     input_format: Optional[str]=None,
                     views: Optional[list[str]]=None,
                     icase: Optional[int | str]=None,
                     zoom: float=1.0,
                     width: int=1600, height: int=1000,
                     magnify: int=1,
                     background: Optional[tuple[float, float, float]]=None,
                     show_text: bool=False,
                     opacity: Optional[float | dict[str, float]]=None,
                     show_min_max: bool=False,
                     groups: Optional[dict[str, np.ndarray]]=None,
                     groups_by_property: bool=False,
                     group_property_ids: Optional[dict[str, np.ndarray]]=None,
                     hidden_actors: Optional[list[str]]=None,
                     gui: Optional[MainWindow]=None,
                     **kwargs: Any) -> list[str]:
    """
    Loads a model (and optionally results) and saves a picture per view.

    ``load_model`` + ``save_views`` in one call; see them for the
    parameters.  To make more pictures of the same model without
    reloading it, call ``save_views`` on the returned/passed ``gui``.

    Parameters
    ----------
    input_filename / output_filename / input_format
        see ``load_model`` (input_filename may be a model object)
    width / height : int; default=1600/1000
        the image size in pixels (before magnification)
    gui : MainWindow; default=None
        reuse an existing (headless) GUI; the model is reloaded
    kwargs : dict
        more ``save_views`` arguments (legend range/colormap, icase_disp,
        deflection_scale, icase_vector, arrow_scale, highlights, camera,
        clip, clip_box, clip_box_axes, clip_box_origin, clip_box_rotations,
        clip_box_pivot, clip_mode, show_clip_outlines)
    other parameters
        see ``save_views``

    Returns
    -------
    png_filenames : list[str]
        the images that were written

    """
    if views is None:
        views = ['iso']
    for view in views:
        parse_view(view)
    if show_min_max and icase is None:
        raise ValueError('show_min_max=True requires icase')

    if gui is None:
        gui = create_headless_gui(width=width, height=height)
    load_model(gui, input_filename, output_filename=output_filename,
               input_format=input_format)
    return save_views(
        gui, png_filename, views=views, icase=icase, zoom=zoom,
        width=width, height=height, magnify=magnify, background=background,
        show_text=show_text, opacity=opacity, show_min_max=show_min_max,
        groups=groups, groups_by_property=groups_by_property,
        group_property_ids=group_property_ids, hidden_actors=hidden_actors,
        **kwargs)


def _float_list(nvalues: int) -> Callable[[str], list[float]]:
    """an argparse type for 'a,b,c' with nvalues floats"""
    def parse(text: str) -> list[float]:
        try:
            values = [float(value) for value in text.split(',')]
        except ValueError:
            raise argparse.ArgumentTypeError(f'{text!r} must be {nvalues} comma-separated floats')
        if len(values) != nvalues:
            raise argparse.ArgumentTypeError(f'{text!r} must be {nvalues} comma-separated floats')
        return values
    return parse


def _clip_box_kwargs(args: argparse.Namespace) -> dict[str, Any]:
    """
    the save_views clip box arguments from --clip_box, --clip_box_angles,
    --clip_box_rotate, and --clip_box_pivot
    """
    is_rotated = bool(args.clip_box_rotate) or args.clip_box_angles is not None
    if args.clip_box is None:
        if is_rotated or args.clip_box_pivot != 'box':
            raise ValueError('--clip_box_angles/--clip_box_rotate/--clip_box_pivot '
                             'require --clip_box')
        return {}
    if args.clip_box_rotate and args.clip_box_angles is not None:
        raise ValueError('use --clip_box_angles or --clip_box_rotate, not both')
    if args.clip_box_angles is not None:
        rotations = euler_rotations(args.clip_box_angles)
    else:
        rotations = [(values[:3], values[3]) for values in args.clip_box_rotate or []]
    pivot: str | list[float] = args.clip_box_pivot
    if pivot not in ('box', 'model'):
        pivot = _float_list(3)(pivot)
    return {'clip_box': args.clip_box, 'clip_box_rotations': rotations,
            'clip_box_pivot': pivot}


def _parse_opacity(opacity_strs: Optional[list[str]]) -> Optional[dict[str, float]]:
    """parses ['0.3', 'caero=0.5'] into {'main': 0.3, 'caero': 0.5}"""
    if not opacity_strs:
        return None
    opacity = {}
    for opacity_str in opacity_strs:
        name, sep, value = opacity_str.rpartition('=')
        opacity[name if sep else 'main'] = float(value)
    return opacity


def parse_groups(group_strs: Optional[list[str]]) -> Optional[dict[str, np.ndarray]]:
    """parses ['skin=1:5000,6000'] into {'skin': array([1, ..., 5000, 6000])}"""
    if not group_strs:
        return None
    groups = {}
    for group_str in group_strs:
        name, sep, ids_str = group_str.partition('=')
        if not sep:
            raise ValueError(f'group={group_str!r} must be NAME=IDS (e.g., skin=1:5000,6000)')
        groups[name] = parse_patran_syntax(ids_str.replace(',', ' '))
    return groups


def _case_type(value: str) -> int | str:
    """argparse type: an icase number or the case text"""
    return int(value) if value.strip().lstrip('-').isdigit() else value


def _parse_ids(ids_str: Optional[str]) -> Optional[np.ndarray]:
    """parses '10:20,35' (Patran syntax) into ids"""
    if not ids_str:
        return None
    return parse_patran_syntax(ids_str.replace(',', ' '))


def cmd_line(argv: Optional[list[str]]=None, quiet: bool=False) -> list[str]:
    """``python -m pyNastran.gui.headless``"""
    if argv is None:
        argv = sys.argv
    parser = argparse.ArgumentParser(
        prog='pyNastranGUI_headless',
        description='Saves pictures of a model without opening the GUI.')
    parser.add_argument('input', help='geometry file (e.g., model.bdf)')
    parser.add_argument('results', nargs='?', default=None,
                        help='results file (e.g., model.op2)')
    parser.add_argument('-o', '--png', default=None,
                        help='image filename (default=<input>.png)')
    parser.add_argument('-f', '--format', default=None,
                        help='GUI input format; required if the extension is ambiguous '
                        '(default: guess like pyNastranGUI; .bdf/.op2 -> nastran)')
    # comma separated because argparse treats '-y' as a flag
    parser.add_argument('--view', default='iso',
                        help=f"comma separated camera views {list(VIEWS)} or directions from the "
                        "model to the camera (dx:dy:dz, e.g. 1:-2:0.5); use --view=-y for a leading '-' "
                        '(default=iso)')
    parser.add_argument('--case', type=_case_type, default=None,
                        help="result case to fringe: icase or text, e.g. 'von Mises; Subcase 2' "
                        '(default=geometry only)')
    parser.add_argument('--disp_case', type=_case_type, default=None,
                        help='displacement case (icase or text) that deflects the model')
    parser.add_argument('--scale', type=float, default=None,
                        help='true deflection scale factor (default=GUI auto scale)')
    parser.add_argument('--vector_case', type=_case_type, default=None,
                        help='3-component case (icase or text) drawn as arrows')
    parser.add_argument('--arrow_scale', type=float, default=None,
                        help='arrow scale factor (default=GUI auto scale)')
    parser.add_argument('--min', type=float, default=None, dest='min_value',
                        help='legend min of --case')
    parser.add_argument('--max', type=float, default=None, dest='max_value',
                        help='legend max of --case')
    parser.add_argument('--colormap', default='viridis', choices=colormap_keys,
                        help='legend colormap of --case (default=viridis)')
    parser.add_argument('--above_color', nargs=3, type=float, default=None,
                        metavar=('R', 'G', 'B'),
                        help='color in [0, 1] of values above --max (default=clip to the end color)')
    parser.add_argument('--below_color', nargs=3, type=float, default=None,
                        metavar=('R', 'G', 'B'),
                        help='color in [0, 1] of values below --min (default=clip to the end color)')
    parser.add_argument('--nlabels', type=int, default=None, help='number of legend labels')
    parser.add_argument('--ncolors', type=int, default=None, help='number of legend colors')
    parser.add_argument('--data_format', default=None,
                        help="legend value format; e.g., '%%.3f'")
    parser.add_argument('--highlight_nodes', default=None, metavar='NIDS',
                        help="nodes to highlight/label using Patran syntax; e.g., '10:20,35'")
    parser.add_argument('--highlight_elements', default=None, metavar='EIDS',
                        help="elements to highlight/label using Patran syntax; e.g., '100:110'")
    parser.add_argument('--no_highlight_labels', action='store_true',
                        help='highlight without the id labels')
    parser.add_argument('--highlight_color', nargs=3, type=float, default=[1., 0., 1.],
                        metavar=('R', 'G', 'B'),
                        help='highlight/label color in [0, 1] (default=1 0 1, magenta)')
    parser.add_argument('--camera', default=None, metavar='JSON',
                        help='use a saved camera (see --save_camera) instead of --view')
    parser.add_argument('--fit_camera', action='store_true',
                        help="keep --camera's direction, but fit each group/clipped region")
    parser.add_argument('--save_camera', default=None, metavar='JSON',
                        help='write the camera of the first image to a json file')
    parser.add_argument('--clip', action='append', default=None,
                        help="section plane; keep 'x>100', 'z<0', or 'ox,oy,oz,nx,ny,nz' "
                        '(the normal side) (repeatable)')
    parser.add_argument('--clip_box', type=_float_list(6), default=None,
                        metavar='XMIN,XMAX,YMIN,YMAX,ZMIN,ZMAX',
                        help='keep the inside of a box (global frame; its outline is drawn)')
    parser.add_argument('--clip_box_angles', type=_float_list(3), default=None,
                        metavar='RX,RY,RZ',
                        help="rotate --clip_box like the Clipping menu's Rotate X/Y/Z: "
                        'absolute angles (deg) about the global X, then Y, then Z axes '
                        'through --clip_box_pivot')
    parser.add_argument('--clip_box_pivot', default='box', metavar='box|model|X,Y,Z',
                        help="what the box rotations turn about: 'box' (its center; "
                        "default), 'model' (the middle of the model bounds), or a point")
    parser.add_argument('--clip_box_rotate', type=_float_list(4), action='append', default=None,
                        metavar='AX,AY,AZ,ANGLE',
                        help='rotate --clip_box about --clip_box_pivot by ANGLE (deg) about the '
                        '(AX,AY,AZ) axis (repeatable; applied in order)')
    parser.add_argument('--no_clip_outlines', action='store_true',
                        help="don't draw the --clip/--clip_box outlines (they still clip)")
    parser.add_argument('--clip_mode', choices=CLIP_MODES, default='cut',
                        help="'cut' slices through the elements; 'elements' shows whole "
                        'elements by centroid (shows solid faces inside the model) (default=cut)')
    parser.add_argument('--zoom', type=float, default=1.0,
                        help='zoom after fitting the model; >1 is closer (default=1.0)')
    parser.add_argument('--list_cases', action='store_true',
                        help='print the result cases and exit')
    parser.add_argument('--size', nargs=2, type=int, default=[1600, 1000],
                        metavar=('WIDTH', 'HEIGHT'), help='image size (default=1600 1000)')
    parser.add_argument('--magnify', type=int, default=1, help='resolution multiplier')
    parser.add_argument('--quality', choices=list(RENDER_QUALITIES), default='normal',
                        help="render preset: draft (fast, no anti-aliasing), normal "
                             "(GUI settings), high (8x multisampling, magnify>=2)")
    parser.add_argument('--jpeg_quality', type=int, default=None,
                        help='JPEG quality in [0, 100] for .jpg output (default: the preset)')
    parser.add_argument('--background', nargs=3, type=float, default=None,
                        metavar=('R', 'G', 'B'),
                        help="background color in [0, 1] (default=GUI setting); e.g., 1 1 1 is white")
    parser.add_argument('--text', action='store_true',
                        help='show the corner text when plotting a case')
    parser.add_argument('--min_max', action='store_true',
                        help='label the min/max locations of --case')
    parser.add_argument('--opacity', action='append', default=None,
                        help="opacity in [0, 1]: '0.3' (main model) or 'caero=0.5' (repeatable)")
    parser.add_argument('--group', action='append', default=None, metavar='NAME=EIDS',
                        help="element group using Patran syntax; e.g., 'skin=1:5000,6000' (repeatable)")
    parser.add_argument('--group_pid', action='append', default=None, metavar='NAME=PIDS',
                        help="property group using Patran syntax; e.g., 'spar=10:12' (repeatable)")
    parser.add_argument('--hide', default=None,
                        help="comma separated actors to hide; e.g., 'caero,conm2'")
    parser.add_argument('--groups_by_property', action='store_true',
                        help='one image per property id')
    args = parser.parse_args(argv[1:])

    if args.list_cases:
        gui = create_headless_gui(*args.size)
        load_model(gui, args.input, output_filename=args.results, input_format=args.format)
        for icase, info in get_case_info(gui).items():
            flags = ' [disp]' if info['is_displacement'] else (' [vector]' if info['is_vector'] else '')
            print(f"{icase:4d}: {info['title']} (subcase {info['subcase_id']}){flags}")
        return []

    opacity = _parse_opacity(args.opacity)
    groups_eid = parse_groups(args.group)
    groups_pid = parse_groups(args.group_pid)

    png_filename = args.png
    if png_filename is None:
        png_filename = os.path.splitext(args.input)[0] + '.png'
    width, height = args.size
    png_filenames = take_screenshots(
        args.input, png_filename, output_filename=args.results,
        input_format=args.format, views=None if args.camera else args.view.split(','),
        icase=args.case, zoom=args.zoom,
        width=width, height=height, magnify=args.magnify,
        quality=args.quality, jpeg_quality=args.jpeg_quality,
        background=args.background, show_text=args.text,
        opacity=opacity, show_min_max=args.min_max,
        groups=groups_eid, groups_by_property=args.groups_by_property,
        group_property_ids=groups_pid,
        hidden_actors=args.hide.split(',') if args.hide else None,
        min_value=args.min_value, max_value=args.max_value,
        colormap=None if args.case is None else args.colormap,
        above_color=args.above_color, below_color=args.below_color,
        nlabels=args.nlabels, ncolors=args.ncolors, data_format=args.data_format,
        icase_disp=args.disp_case, deflection_scale=args.scale,
        icase_vector=args.vector_case, arrow_scale=args.arrow_scale,
        highlight_node_ids=_parse_ids(args.highlight_nodes),
        highlight_element_ids=_parse_ids(args.highlight_elements),
        highlight_labels=not args.no_highlight_labels,
        highlight_color=tuple(args.highlight_color),
        camera=args.camera, fit_camera=args.fit_camera,
        save_camera_filename=args.save_camera, clip=args.clip,
        clip_mode=args.clip_mode, show_clip_outlines=not args.no_clip_outlines,
        **_clip_box_kwargs(args))
    if not quiet:
        for fname in png_filenames:
            print(f'wrote {fname}')
    return png_filenames


if __name__ == '__main__':  # pragma: no cover
    cmd_line()
