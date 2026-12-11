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
>>> save_views(gui, 'geom.png', views=['iso', '+z'])
>>> save_views(gui, 'disp.png', icase=12, show_min_max=True, opacity={'caero': 0.3})

Command line::

    python -m pyNastran.gui.headless bwb_saero.bdf -o bwb.png --view=iso,+z,-y
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --list_cases
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case 12 --min_max
    python -m pyNastran.gui.headless bwb_saero.bdf --opacity 0.3 --opacity caero=0.5
    python -m pyNastran.gui.headless bwb_saero.bdf --group skin=1:5000 --group_pid spar=10,11
    python -m pyNastran.gui.headless bwb_saero.bdf --groups_by_property
    python -m pyNastran.gui.headless model.h5 -f nastran     # pyNastran BDF h5 (not MSC h5)

"""
from __future__ import annotations
import os
import sys
import argparse
from typing import Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkPolyData, vtkCellArray
from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper

from pyNastran.bdf.patran_utils.colon_syntax import parse_patran_syntax
from pyNastran.gui.arg_handling import determine_format, get_inputs

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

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


def create_headless_gui(width: int=1600, height: int=1000) -> MainWindow:
    """
    Creates a hidden pyNastran GUI that renders offscreen.

    Parameters
    ----------
    width / height : int
        the render window size in pixels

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
    gui = MainWindow(inputs)
    gui.render_window.SetSize(width, height)
    # holds a reference, so the QApplication isn't garbage collected
    gui._headless_app = app
    return gui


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


def set_view(gui: MainWindow, view: str, zoom: float=1.0,
             bounds: Optional[tuple[float, ...]]=None) -> None:
    """
    Sets the camera to a named view (see ``VIEWS``), fits the model, and zooms.

    Parameters
    ----------
    view : str
        the view name
    zoom : float; default=1.0
        >1 is closer
    bounds : (xmin, xmax, ymin, ymax, zmin, zmax); default=None -> main model
        the region to fit (e.g., the shown group)
    """
    if view not in VIEWS:
        raise ValueError(f'view={view!r} not in {list(VIEWS)}')
    position, view_up = VIEWS[view]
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


def hide_actors(gui: MainWindow, names: list[str]) -> None:
    """hides geometry actors (e.g., ['caero', 'conm2']; see ``gui.geometry_actors``)"""
    for name in names:
        if name not in gui.geometry_actors:
            raise ValueError(f'actor={name!r} not in {list(gui.geometry_actors)}')
        if name in gui.geometry_properties:
            gui.geometry_properties[name].is_visible = False
        gui.geometry_actors[name].VisibilityOff()


def _cell_point_ids(gui: MainWindow, icells: np.ndarray) -> np.ndarray:
    """gets the unique grid point indices used by a set of cells"""
    cells = gui.grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray())
    connectivity = vtk_to_numpy(cells.GetConnectivityArray())
    ipoints = [connectivity[offsets[icell]:offsets[icell+1]] for icell in icells]
    if len(ipoints) == 0:
        return np.array([], dtype='int64')
    return np.unique(np.hstack(ipoints))


def get_group_bounds(gui: MainWindow, icells: np.ndarray) -> tuple[float, ...]:
    """gets (xmin, xmax, ymin, ymax, zmin, zmax) of the (displaced) cells"""
    ipoints = _cell_point_ids(gui, icells)
    xyz = vtk_to_numpy(gui.grid.GetPoints().GetData())[ipoints, :]
    xyz_min = xyz.min(axis=0)
    xyz_max = xyz.max(axis=0)
    return (xyz_min[0], xyz_max[0], xyz_min[1], xyz_max[1], xyz_min[2], xyz_max[2])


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
        ivalid = np.arange(len(fringe)) if icells is None else _cell_point_ids(gui, icells)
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
    points = vtkPoints()
    for name, index, color in (('Min', imin, (0., 0., 1.)), ('Max', imax, (1., 0., 0.))):
        if location == 'node':
            xyz = xyz_grid[index, :]
        else:
            xyz = xyz_grid[_cell_point_ids(gui, [index]), :].mean(axis=0)
        value_str = data_format % fringe[index]
        text = f'{name}: {value_str}\n{label} {ids[index]}'
        annotation = gui.create_annotation(text, *xyz)
        # put the label above the marker instead of on top of it
        annotation.SetDisplayOffset(0, 20)
        prop = annotation.GetTextProperty()
        prop.SetColor(*color)
        # a box keeps the label readable on top of a same-colored fringe
        prop.ShadowOff()
        prop.SetBackgroundColor(1., 1., 1.)
        prop.SetBackgroundOpacity(0.75)
        actors.append(annotation)
        points.InsertNextPoint(*xyz)

        marker_points = vtkPoints()
        marker_points.InsertNextPoint(*xyz)
        verts = vtkCellArray()
        verts.InsertNextCell(1)
        verts.InsertCellPoint(0)
        poly = vtkPolyData()
        poly.SetPoints(marker_points)
        poly.SetVerts(verts)
        mapper = vtkPolyDataMapper()
        mapper.SetInputData(poly)
        mapper.ScalarVisibilityOff()
        actor = vtkActor()
        actor.SetMapper(mapper)
        marker_prop = actor.GetProperty()
        marker_prop.SetColor(*color)
        marker_prop.SetPointSize(12)
        marker_prop.SetRenderPointsAsSpheres(True)
        gui.rend.AddActor(actor)
        actors.append(actor)
    return actors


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


def load_model(gui: MainWindow, input_filename: str,
               output_filename: Optional[str]=None,
               input_format: Optional[str]=None) -> str:
    """
    Loads a model (and optionally results) into a (headless) GUI.

    Parameters
    ----------
    gui : MainWindow
        from ``create_headless_gui``
    input_filename : str
        the geometry file (e.g., a bdf)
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
    if not os.path.exists(input_filename):
        raise FileNotFoundError(input_filename)
    if output_filename is not None and not os.path.exists(output_filename):
        raise FileNotFoundError(output_filename)

    if input_format is None:
        output_filenames = [] if output_filename is None else [output_filename]
        input_format = determine_format(input_filename, output_filenames)

    is_failed = gui.on_load_geometry(input_filename, geometry_format=input_format,
                                     stop_on_failure=True)
    if is_failed:
        raise RuntimeError(f'failed to load {input_filename!r} (format={input_format!r})')
    if output_filename is not None:
        gui.on_load_results(output_filename)
    return input_format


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


def save_views(gui: MainWindow,
               png_filename: str,
               views: Optional[list[str]]=None,
               icase: Optional[int]=None,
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
               hidden_actors: Optional[list[str]]=None) -> list[str]:
    """
    Saves a picture per view (and group) of the model already loaded in ``gui``.

    Parameters
    ----------
    gui : MainWindow
        a GUI with a model (see ``create_headless_gui`` and ``load_model``)
    png_filename : str
        the output image (.png, .jpg, .tif, .bmp, .ps); for multiple views,
        the view is appended (e.g., model.png -> model_iso.png, model_+z.png)
    views : list[str]; default=None -> ['iso']
        the camera views (see ``VIEWS``)
    icase : int; default=None
        None : plain geometry (no fringe, legend, or text)
        int : the result case to plot (see ``get_case_titles``)
    zoom : float; default=1.0
        zoom after fitting the model (>1 is closer; the fit is conservative)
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

    Returns
    -------
    png_filenames : list[str]
        the images that were written

    Notes
    -----
    The GUI is left as it was found (actor opacity/visibility, all elements
    shown, no min/max labels), so it can be reused for the next call; only
    the background, result case, and camera persist.
    """
    if views is None:
        views = ['iso']
    for view in views:
        if view not in VIEWS:
            raise ValueError(f'view={view!r} not in {list(VIEWS)}')
    if show_min_max and icase is None:
        raise ValueError('show_min_max=True requires icase')
    if width is not None or height is not None:
        width0, height0 = gui.render_window.GetSize()
        gui.render_window.SetSize(width0 if width is None else width,
                                  height0 if height is None else height)

    if background is not None:
        gui.settings.set_gradient_background(use_gradient_background=False, render=False)
        gui.settings.set_background_color(tuple(background), render=False, quiet=True)
    _set_legend_text_contrast(gui)

    if icase is None:
        gui.on_clear_results(show_msg=False)
        gui.hide_legend()
        gui.turn_corner_text_off()
    else:
        titles = get_case_titles(gui)
        if icase not in titles:
            raise ValueError(f'icase={icase} not in {list(titles)}')
        gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
        gui.show_legend()
        if show_text:
            gui.turn_corner_text_on()
        else:
            gui.turn_corner_text_off()

    groups2: dict[str, np.ndarray] = {}
    if groups is not None:
        groups2.update(groups)
    if group_property_ids is not None:
        for name, property_ids in group_property_ids.items():
            groups2[name] = get_property_element_ids(gui, property_ids)
    if groups_by_property:
        pids = gui.find_result_by_name('PropertyID', restype='fringe')
        for pid in np.unique(pids):
            groups2[f'property {pid}'] = gui.element_ids[pids == pid]

    actor_state = _get_actor_state(gui)
    try:
        if opacity is not None:
            set_opacity(gui, opacity)
        if hidden_actors:
            hide_actors(gui, hidden_actors)
        png_filenames = _save_group_views(gui, png_filename, views, groups2, icase,
                                          zoom, magnify, show_min_max)
    finally:
        # leave the GUI reusable
        _set_actor_state(gui, actor_state)
        if groups2:
            gui.show_eids(gui.element_ids)
    return png_filenames


def _save_group_views(gui: MainWindow, png_filename: str, views: list[str],
                      groups: dict[str, np.ndarray], icase: Optional[int],
                      zoom: float, magnify: int, show_min_max: bool) -> list[str]:
    """writes one image per group (None is the full model) and view"""
    group_names: list[Optional[str]] = list(groups) if groups else [None]
    base, ext = os.path.splitext(png_filename)
    if not ext:
        ext = '.png'
    png_filenames = []
    for group_name in group_names:
        if group_name is None:
            icells = None
            bounds = None
            group_base = base
        else:
            icells = get_group_cells(gui, groups[group_name])
            if len(icells) == 0:
                gui.log.warning(f'group={group_name!r} has no elements in the model; skipping')
                continue
            gui.show_eids(gui.element_ids[icells])
            bounds = get_group_bounds(gui, icells)
            group_base = f'{base}_{_sanitize(group_name)}'

        marker_actors = mark_min_max(gui, icase, icells=icells) if show_min_max else []
        try:
            for view in views:
                set_view(gui, view, zoom=zoom, bounds=bounds)
                png_filenamei = f'{group_base}{ext}' if len(views) == 1 else f'{group_base}_{view}{ext}'
                gui.on_take_screenshot(png_filenamei, magnify=magnify, show_msg=False)
                png_filenames.append(png_filenamei)
        finally:
            for actor in marker_actors:
                gui.rend.RemoveActor(actor)
    return png_filenames


def take_screenshots(input_filename: str,
                     png_filename: str,
                     output_filename: Optional[str]=None,
                     input_format: Optional[str]=None,
                     views: Optional[list[str]]=None,
                     icase: Optional[int]=None,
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
                     gui: Optional[MainWindow]=None) -> list[str]:
    """
    Loads a model (and optionally results) and saves a picture per view.

    ``load_model`` + ``save_views`` in one call; see them for the
    parameters.  To make more pictures of the same model without
    reloading it, call ``save_views`` on the returned/passed ``gui``.

    Parameters
    ----------
    input_filename / output_filename / input_format
        see ``load_model``
    width / height : int; default=1600/1000
        the image size in pixels (before magnification)
    gui : MainWindow; default=None
        reuse an existing (headless) GUI; the model is reloaded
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
        if view not in VIEWS:
            raise ValueError(f'view={view!r} not in {list(VIEWS)}')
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
        group_property_ids=group_property_ids, hidden_actors=hidden_actors)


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
                        help=f"comma separated camera views {list(VIEWS)}; use --view=-y for a leading '-' (default=iso)")
    parser.add_argument('--case', type=int, default=None,
                        help='result case to fringe (default=geometry only)')
    parser.add_argument('--zoom', type=float, default=1.0,
                        help='zoom after fitting the model; >1 is closer (default=1.0)')
    parser.add_argument('--list_cases', action='store_true',
                        help='print the result cases and exit')
    parser.add_argument('--size', nargs=2, type=int, default=[1600, 1000],
                        metavar=('WIDTH', 'HEIGHT'), help='image size (default=1600 1000)')
    parser.add_argument('--magnify', type=int, default=1, help='resolution multiplier')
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
        for icase, title in get_case_titles(gui).items():
            print(f'{icase:4d}: {title}')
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
        input_format=args.format, views=args.view.split(','), icase=args.case, zoom=args.zoom,
        width=width, height=height, magnify=args.magnify,
        background=args.background, show_text=args.text,
        opacity=opacity, show_min_max=args.min_max,
        groups=groups_eid, groups_by_property=args.groups_by_property,
        group_property_ids=groups_pid,
        hidden_actors=args.hide.split(',') if args.hide else None)
    if not quiet:
        for fname in png_filenames:
            print(f'wrote {fname}')
    return png_filenames


if __name__ == '__main__':  # pragma: no cover
    cmd_line()
