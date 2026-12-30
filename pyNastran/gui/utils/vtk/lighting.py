"""
Lighting of the model actors (the Preferences "Lighting" setting)

defines:
 - LIGHTING_MODES
 - is_flat_lighting(lighting, has_fringe)
 - update_actor_lighting(gui)
 - install_lighting_observer(gui)

"""
from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy, numpy_to_vtk
from vtkmodules.vtkFiltersCore import vtkPolyDataNormals
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkRenderingCore import vtkLightKit
if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkCommonDataModel import vtkDataSet
    from vtkmodules.vtkRenderingCore import vtkActor
    from pyNastran.gui.main_window import MainWindow

# shaded : the VTK headlight (faceted; a fringe darkens on faces angled away
#          from the camera, so it no longer matches the legend)
# smooth : the VTK headlight with Phong interpolation and smooth point normals
# studio : 3-point studio lighting (vtkLightKit: key/fill/back/head) with Phong
#          smooth normals and subtle specular highlights
# auto   : flat when a fringe is shown, shaded otherwise
# flat   : no shading; the pixel color is the fringe/group color exactly
LIGHTING_MODES = ('shaded', 'smooth', 'studio', 'auto', 'flat')
SMOOTH_LIGHTING_MODES = ('smooth', 'studio')


def is_flat_lighting(lighting: str, has_fringe: bool) -> bool:
    """
    Is an actor drawn without lighting?

    Parameters
    ----------
    lighting : str
        'shaded', 'smooth', 'studio', 'auto', 'flat'
    has_fringe : bool
        is the actor colored by a result (fringe)?

    Returns
    -------
    is_flat : bool
        True: lighting is off (exact colors)
    """
    if lighting == 'flat':
        return True
    if lighting == 'auto':
        return has_fringe
    assert lighting in LIGHTING_MODES, f'lighting={lighting!r} not in {LIGHTING_MODES}'
    return False


def _compute_smooth_point_normals(dataset: vtkDataSet) -> None:
    """Computes smooth averaged point normals on a dataset's exterior surface"""
    npoints = dataset.GetNumberOfPoints()
    if npoints == 0 or dataset.GetNumberOfCells() == 0:
        return
    surf = vtkDataSetSurfaceFilter()
    surf.SetInputData(dataset)
    surf.PassThroughPointIdsOn()
    surf.Update()
    surface_pd = surf.GetOutput()
    if surface_pd is None or surface_pd.GetNumberOfPoints() == 0:
        return

    pnorm = vtkPolyDataNormals()
    pnorm.SetInputData(surface_pd)
    pnorm.SplittingOff()
    pnorm.ConsistencyOn()
    pnorm.ComputePointNormalsOn()
    pnorm.ComputeCellNormalsOff()
    pnorm.Update()
    out_pd = pnorm.GetOutput()

    orig_ids_arr = out_pd.GetPointData().GetArray('vtkOriginalPointIds')
    norms_arr = out_pd.GetPointData().GetNormals()
    if orig_ids_arr is None or norms_arr is None:
        return

    orig_ids = vtk_to_numpy(orig_ids_arr)
    norms = vtk_to_numpy(norms_arr)
    full_norms = np.zeros((npoints, 3), dtype=np.float32)
    full_norms[orig_ids] = norms
    vtk_norms = numpy_to_vtk(full_norms, deep=True)
    vtk_norms.SetName('Normals')
    dataset.GetPointData().SetNormals(vtk_norms)
    dataset.Modified()


def _update_dataset_normals(gui: MainWindow, dataset: vtkDataSet | None,
                            use_smooth: bool) -> None:
    """Adds or removes smooth point normals on ``dataset``, caching by geometry MTime"""
    if dataset is None:
        return
    cache = getattr(gui, '_smooth_normals_cache', None)
    if cache is None:
        cache = {}
        gui._smooth_normals_cache = cache

    key = id(dataset)
    if use_smooth:
        pts = dataset.GetPoints()
        pts_mtime = pts.GetMTime() if pts is not None else 0
        sig = (pts_mtime, dataset.GetNumberOfPoints(), dataset.GetNumberOfCells())
        if cache.get(key) != sig or dataset.GetPointData().GetNormals() is None:
            _compute_smooth_point_normals(dataset)
            cache[key] = sig
    else:
        if key in cache:
            if dataset.GetPointData().GetNormals() is not None:
                dataset.GetPointData().SetNormals(None)
                dataset.Modified()
            cache.pop(key, None)


def _update_renderer_lights(gui: MainWindow, use_studio: bool) -> None:
    """Switches the renderer between vtkLightKit studio lighting and VTK's default headlight"""
    rend = getattr(gui, 'rend', None)
    if rend is None:
        return
    light_kit = getattr(gui, '_studio_light_kit', None)
    if use_studio:
        if light_kit is None:
            rend.AutomaticLightCreationOff()
            rend.RemoveAllLights()
            light_kit = vtkLightKit()
            light_kit.AddLightsToRenderer(rend)
            gui._studio_light_kit = light_kit
    else:
        if light_kit is not None:
            light_kit.RemoveLightsFromRenderer(rend)
            gui._studio_light_kit = None
            rend.AutomaticLightCreationOn()


def _set_actor_lighting(gui: MainWindow, actor: vtkActor,
                        lighting: str, is_flat: bool) -> None:
    """Applies lighting, interpolation, material coefficients, and smooth normals"""
    prop = actor.GetProperty()
    is_lit = not is_flat
    if bool(prop.GetLighting()) != is_lit:
        prop.SetLighting(is_lit)

    use_smooth = is_lit and lighting in SMOOTH_LIGHTING_MODES
    use_studio = is_lit and lighting == 'studio'

    if use_smooth:
        if prop.GetInterpolation() != 2:  # VTK_PHONG == 2
            prop.SetInterpolationToPhong()
    else:
        if prop.GetInterpolation() != 1:  # VTK_GOURAUD == 1
            prop.SetInterpolationToGouraud()

    if use_studio:
        ambient, diffuse, specular, spec_power = 0.1, 0.85, 0.25, 30.0
    else:
        ambient, diffuse, specular, spec_power = 0.0, 1.0, 0.0, 1.0

    if prop.GetAmbient() != ambient:
        prop.SetAmbient(ambient)
    if prop.GetDiffuse() != diffuse:
        prop.SetDiffuse(diffuse)
    if prop.GetSpecular() != specular:
        prop.SetSpecular(specular)
    if prop.GetSpecularPower() != spec_power:
        prop.SetSpecularPower(spec_power)

    mapper = actor.GetMapper()
    dataset = mapper.GetInput() if mapper is not None else None
    _update_dataset_normals(gui, dataset, use_smooth)


def update_actor_lighting(gui: MainWindow) -> None:
    """
    Applies ``gui.settings.lighting`` to the main model and the group actors

    Notes
    -----
    The fringe is on when ``gui.icase_fringe`` is set and the main mapper
    shows scalars; a group's fringe also needs its own mapper to show
    scalars (use_fringe groups mirror the main mapper).

    TODO: the alternate geometry actors (CAERO, CONM2, ...) keep their own
          lighting; some turn it off on purpose (highlights, patches), so
          they'd need their original flag stored to go back to 'shaded'.
    """
    # grid_mapper/geom_actor are lookups by gui.name that raise a KeyError
    # until a model is loaded (renders happen before that)
    name = getattr(gui, 'name', None)
    settings = getattr(gui, 'settings', None)
    if (settings is None or
            name not in getattr(gui, 'main_grid_mappers', {}) or
            name not in getattr(gui, 'main_geometry_actors', {})):
        return
    grid_mapper = gui.grid_mapper
    geom_actor = gui.geom_actor
    lighting = settings.lighting
    has_main_fringe = (gui.icase_fringe is not None and
                       bool(grid_mapper.GetScalarVisibility()))
    _update_renderer_lights(gui, lighting == 'studio')
    _set_actor_lighting(gui, geom_actor, lighting, is_flat_lighting(lighting, has_main_fringe))
    for actor in gui.group_actors.values():
        has_fringe = has_main_fringe and bool(actor.GetMapper().GetScalarVisibility())
        _set_actor_lighting(gui, actor, lighting, is_flat_lighting(lighting, has_fringe))


def install_lighting_observer(gui: MainWindow) -> int:
    """
    Updates the actor lighting at the start of every render

    Returns
    -------
    tag : int
        the observer tag on ``gui.rend``

    Notes
    -----
    A render-time observer follows 'auto' through every way the fringe is
    turned on/off (result cases, the legend, groups, scripts) without each
    of them having to call ``update_actor_lighting``.  It only changes a
    property when the flag differs, so it doesn't trigger extra renders.
    """
    return gui.rend.AddObserver(
        'StartEvent', lambda unused_obj, unused_event: update_actor_lighting(gui))
