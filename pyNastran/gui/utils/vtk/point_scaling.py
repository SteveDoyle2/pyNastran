"""
Draws the points of a point actor (e.g., the 'conm2' masses) as spheres
sized by a per-point value, instead of fixed-size dots.

The size is ``scale(|value|)`` normalized so the largest is ``size`` x the
model size.  ``value`` defaults to the actor's own point-data array
``VALUE_ARRAY`` ('value'); the Nastran 'conm2' actor stores each mass
(CONM2/CMASS1/CMASS2 Mass(), deck units, no WTMASS) there.

>>> set_point_scaling(gui, 'conm2')                    # radius ~ mass
>>> set_point_scaling(gui, 'conm2', scale='cbrt')      # volume ~ mass
>>> set_point_scaling(gui, 'conm2', value=my_values, scale=np.log1p)
>>> set_point_scaling(gui, 'conm2', scale=None)        # dots again
"""
from __future__ import annotations
from typing import Callable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.vtkCommonCore import vtkDoubleArray
from vtkmodules.vtkCommonDataModel import vtkDataObject
from vtkmodules.vtkFiltersCore import vtkGlyph3D
from vtkmodules.vtkFiltersSources import vtkSphereSource
from vtkmodules.util.numpy_support import vtk_to_numpy

if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkCommonDataModel import vtkDataSet
    from pyNastran.gui.main_window import MainWindow

# the point-data array a point actor is scaled by (when value isn't passed)
VALUE_ARRAY = 'value'
# the diameters the glyph filter reads (written next to VALUE_ARRAY)
GLYPH_SCALE_ARRAY = 'glyph_diameter'


def _log_scale(values: np.ndarray) -> np.ndarray:
    """1 + log10(v / smallest positive v); 0 for v <= 0 (spans decades)"""
    out = np.zeros(len(values))
    positive = values > 0.
    if positive.any():
        out[positive] = 1. + np.log10(values[positive] / values[positive].min())
    return out


# scale name -> f(|value|); the result is normalized by its max
SCALES: dict[str, Callable[[np.ndarray], np.ndarray]] = {
    'linear': lambda values: values,  # radius ~ value
    'sqrt': np.sqrt,                  # area ~ value
    'cbrt': np.cbrt,                  # volume ~ value
    'log': _log_scale,                # radius ~ decades above the smallest
}


def sphere_glyph(dataset: vtkDataSet, scale_array: str,
                 resolution: int=12) -> vtkGlyph3D:
    """
    A vtkGlyph3D that puts a sphere on every point of ``dataset``, with the
    diameter in its point-data array ``scale_array``.

    Notes
    -----
    vtkSphereSource has a 0.5 radius, so a scale of 1 is a unit diameter.
    The filter keeps a pipeline link to ``dataset``, so moving its points
    (e.g., a deflected shape) moves the spheres.
    """
    source = vtkSphereSource()
    source.SetThetaResolution(resolution)
    source.SetPhiResolution(resolution)
    glyph = vtkGlyph3D()
    glyph.SetSourceConnection(source.GetOutputPort())
    glyph.SetInputData(dataset)
    glyph.SetInputArrayToProcess(0, 0, 0, vtkDataObject.FIELD_ASSOCIATION_POINTS,
                                 scale_array)
    glyph.SetScaleModeToScaleByScalar()
    glyph.SetScaleFactor(1.0)
    return glyph


def sphere_diameters(values: np.ndarray, max_radius: float,
                     scale: str | Callable[[np.ndarray], np.ndarray]='linear') -> np.ndarray:
    """
    Sphere diameters from per-point values.

    Parameters
    ----------
    values : (n, ) float ndarray
        the values; |value| is used, NaN counts as 0
    max_radius : float
        radius of the largest sphere
    scale : str or callable; default='linear'
        a ``SCALES`` name ('linear', 'sqrt', 'cbrt', 'log') or f(|value|)
        returning (n, ) sizes >= 0

    Returns
    -------
    diameters : (n, ) float ndarray
        2 * max_radius * f(|v|) / max(f(|v|)); all 0 when every size is 0
    """
    if isinstance(scale, str) and scale not in SCALES:
        raise ValueError(f'scale={scale!r} not in {list(SCALES)} (or a function)')
    func = SCALES[scale] if isinstance(scale, str) else scale
    values = np.abs(np.asarray(values, dtype='float64'))
    values[~np.isfinite(values)] = 0.
    sizes = np.asarray(func(values), dtype='float64')
    if sizes.shape != values.shape:
        raise ValueError(f'scale returned shape {sizes.shape}; expected {values.shape}')
    sizes[~np.isfinite(sizes) | (sizes < 0.)] = 0.
    smax = sizes.max() if len(sizes) else 0.
    if smax <= 0.:
        return np.zeros(len(values))
    return 2. * max_radius * sizes / smax


def is_point_scaled(gui: MainWindow, name: str) -> bool:
    """is the point actor ``name`` currently drawn as scaled spheres"""
    glyph_info = gui.point_glyphs.get(name)
    return glyph_info is not None and glyph_info[0] is gui.alt_grids.get(name)


def set_point_scaling(gui: MainWindow, name: str,
                      scale: Optional[str | Callable[[np.ndarray], np.ndarray]]='linear',
                      value: Optional[np.ndarray]=None,
                      size: float=0.03, resolution: int=12,
                      render: bool=True) -> np.ndarray:
    """
    Draws a point actor as spheres sized by a per-point value (or back as
    fixed-size points).

    Parameters
    ----------
    name : str
        the point actor, e.g. 'conm2' (see ``gui.alt_grids``)
    scale : str, callable, or None; default='linear'
        how |value| becomes a size: 'linear' (radius ~ value), 'sqrt'
        (area ~ value), 'cbrt' (volume ~ value), 'log' (decades), or any
        f(|value|) -> sizes; None : the normal fixed-size points
    value : (npoints, ) float ndarray; default=None
        one value per point of the actor, in its point order; None uses the
        actor's ``VALUE_ARRAY`` (for 'conm2', the mass)
    size : float; default=0.03
        radius of the largest sphere as a fraction of the model size
        (``gui.settings.dim_max``)
    resolution : int; default=12
        sphere resolution
    render : bool; default=True
        render the window afterwards

    Returns
    -------
    diameters : (npoints, ) float ndarray
        the sphere diameters (empty for scale=None)

    Notes
    -----
    - The actor keeps its color/opacity/visibility (Edit Geometry
      Properties still works); its representation is 'surface' while
      scaled and goes back to 'point'.
    - The spheres follow the points, so they move with a deflected shape.
    - Rerun it after loading another model (the actor is rebuilt).
    """
    if name not in gui.alt_grids:
        raise ValueError(f'actor={name!r} not in {list(gui.alt_grids)}')
    if isinstance(scale, str) and scale not in SCALES:
        raise ValueError(f'scale={scale!r} not in {list(SCALES)} (or a function, or None)')
    alt_grid = gui.alt_grids[name]
    actor = gui.geometry_actors[name]
    mapper = actor.GetMapper()
    prop = actor.GetProperty()
    geometry_property = gui.geometry_properties[name]

    if scale is None:
        if name in gui.point_glyphs:
            del gui.point_glyphs[name]
            mapper.SetInputData(alt_grid)
            geometry_property.representation = 'point'
            prop.SetRepresentationToPoints()
            prop.RenderPointsAsSpheresOn()
            prop.SetLighting(False)
            prop.SetPointSize(geometry_property.point_size)
            actor.Modified()
        if render:
            gui.Render()
        return np.zeros(0)

    npoints = alt_grid.GetNumberOfPoints()
    if value is None:
        value_array = alt_grid.GetPointData().GetArray(VALUE_ARRAY)
        if value_array is None:
            raise ValueError(f'actor={name!r} has no {VALUE_ARRAY!r} point array; pass value')
        value = vtk_to_numpy(value_array)
    value = np.asarray(value, dtype='float64')
    if value.shape != (npoints, ):
        raise ValueError(f'value has shape {value.shape}; actor={name!r} has {npoints} points')
    if not size > 0.:
        raise ValueError(f'size={size} must be > 0')
    dim_max = float(gui.settings.dim_max) or 1.0
    diameters = sphere_diameters(value, size * dim_max, scale)
    scale_array = vtkDoubleArray()
    scale_array.SetName(GLYPH_SCALE_ARRAY)
    scale_array.SetNumberOfValues(npoints)
    for ipoint, diameter in enumerate(diameters):
        scale_array.SetValue(ipoint, diameter)
    alt_grid.GetPointData().AddArray(scale_array)
    glyph = sphere_glyph(alt_grid, GLYPH_SCALE_ARRAY, resolution=resolution)
    mapper.SetInputConnection(glyph.GetOutputPort())
    mapper.ScalarVisibilityOff()
    geometry_property.representation = 'surface'
    prop.SetRepresentationToSurface()
    prop.SetLighting(True)
    gui.point_glyphs[name] = (alt_grid, glyph)
    actor.Modified()
    if render:
        gui.Render()
    return diameters
