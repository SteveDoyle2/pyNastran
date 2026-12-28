"""
Draws the points of a point actor (e.g., the 'conm2' masses) as spheres
sized and (optionally) colored by a per-point value, instead of fixed-size
dots.

The size is ``scale(value)`` normalized so the largest is ``size`` x the
view height, so the spheres stay the same size on screen while zooming
(see pyNastran.gui.utils.vtk.screen_scale).  ``value`` defaults to the actor's own point-data array
``VALUE_ARRAY`` ('value'); the Nastran 'conm2' actor stores each mass
(CONM2/CMASS1/CMASS2 Mass(), deck units, no WTMASS) there and the element id
in ``ID_ARRAY``, so values can also be given per element id.

Scales (``scale=``):

=================  ====================================================
'linear'           radius ~ |value|
'sqrt'             area ~ |value|
'cbrt'             volume ~ |value|
'square'           radius ~ value^2
'log'              radius ~ decades above the smallest positive |value|
'power:P'          radius ~ |value|^P (e.g. 'power:0.25')
'rank'             radius ~ the rank of |value| (1 = smallest positive)
'constant'         every point with a finite value the same size (use with
                   color='value' to show the value by color only)
'range'            the signed value mapped linearly from the smallest
                   (``min_size``, default 0.1) to the largest (1)
'expr:EXPR'        a numpy expression of the signed value ``v`` (also
                   ``vmin``, ``vmax``, ``pi``, ``e`` and numpy functions such
                   as sqrt/log10/exp/clip/where), e.g. 'expr:sqrt(abs(v))'
callable           f(|value|) -> sizes
=================  ====================================================

>>> set_point_scaling(gui, 'conm2')                    # radius ~ mass
>>> set_point_scaling(gui, 'conm2', scale='cbrt')      # volume ~ mass
>>> set_point_scaling(gui, 'conm2', value=my_values, scale=np.log1p)
>>> set_point_scaling(gui, 'conm2', value={101: 0.3, 102: 0.9},
...                   scale='constant', color='value', colormap='viridis')
>>> set_point_scaling(gui, 'conm2', scale=None)        # dots again
"""
from __future__ import annotations
import ast
from typing import Any, Callable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.vtkCommonCore import vtkDoubleArray
from vtkmodules.vtkCommonDataModel import vtkDataObject
from vtkmodules.vtkFiltersCore import vtkGlyph3D
from vtkmodules.vtkFiltersSources import vtkSphereSource
from vtkmodules.vtkRenderingCore import vtkColorTransferFunction
from vtkmodules.vtkRenderingAnnotation import vtkScalarBarActor
from vtkmodules.util.numpy_support import vtk_to_numpy

from pyNastran.gui.qt_files.scalar_bar import fill_color_function
from pyNastran.gui.utils.vtk.screen_scale import update_screen_scaled_actors

if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkCommonDataModel import vtkDataSet
    from pyNastran.gui.main_window import MainWindow

# the point-data array a point actor is scaled by (when value isn't passed)
VALUE_ARRAY = 'value'
# the point-data array of ids (e.g., the 'conm2' element ids) that
# value/color dicts are matched against
ID_ARRAY = 'element_id'
# the diameters the glyph filter reads (written next to VALUE_ARRAY)
GLYPH_SCALE_ARRAY = 'glyph_diameter'
# the color values the glyph filter copies to the spheres
GLYPH_COLOR_ARRAY = 'glyph_color'
# points with no color value (NaN; or <= 0 with color_scale='log')
NAN_COLOR = (0.6, 0.6, 0.6)
COLOR_SCALES = ('linear', 'log')
# the smooth colormap resolution of the point legend
NCOLORS = 256
# size (largest sphere radius / view height) per unit of the actor's
# point_size when size isn't passed; the 'conm2' point_size=4 -> 0.03
POINT_SIZE_TO_SIZE = 0.0075

ScaleType = str | Callable[[np.ndarray], np.ndarray]
ValueType = np.ndarray | dict[int, float] | list[float]


def _log_scale(values: np.ndarray) -> np.ndarray:
    """1 + log10(v / smallest positive v); 0 for v <= 0 (spans decades)"""
    out = np.zeros(len(values))
    positive = values > 0.
    if positive.any():
        out[positive] = 1. + np.log10(values[positive] / values[positive].min())
    return out


def _rank_scale(values: np.ndarray) -> np.ndarray:
    """the rank of each positive value (ties share one; 1 = smallest); 0 for v <= 0"""
    out = np.zeros(len(values))
    positive = values > 0.
    if positive.any():
        unique = np.unique(values[positive])
        out[positive] = np.searchsorted(unique, values[positive]) + 1.
    return out


# scale name -> f(|value|); the result is normalized by its max
SCALES: dict[str, Callable[[np.ndarray], np.ndarray]] = {
    'linear': lambda values: values,  # radius ~ value
    'sqrt': np.sqrt,                  # area ~ value
    'cbrt': np.cbrt,                  # volume ~ value
    'square': np.square,              # radius ~ value^2
    'log': _log_scale,                # radius ~ decades above the smallest
    'rank': _rank_scale,              # radius ~ rank
}
# scales that aren't f(|value|) or take an argument
SPECIAL_SCALES = ('constant', 'range', 'power:P', 'expr:EXPR')
# every scale name (for help text/errors)
SCALE_NAMES = list(SCALES) + list(SPECIAL_SCALES)

# numpy functions an 'expr:' scale may call
_EXPR_FUNCS = (
    'abs', 'sqrt', 'cbrt', 'square', 'exp', 'log', 'log10', 'log1p', 'log2',
    'sin', 'cos', 'tan', 'arctan', 'tanh', 'sign', 'minimum', 'maximum', 'clip',
    'where', 'floor', 'ceil', 'round')
_EXPR_NAMES = ('v', 'vmin', 'vmax', 'pi', 'e')
_EXPR_NODES = (
    ast.Expression, ast.BinOp, ast.UnaryOp, ast.Compare, ast.BoolOp, ast.Call,
    ast.Name, ast.Load, ast.Constant,
    ast.Add, ast.Sub, ast.Mult, ast.Div, ast.FloorDiv, ast.Mod, ast.Pow,
    ast.USub, ast.UAdd, ast.Lt, ast.LtE, ast.Gt, ast.GtE, ast.Eq, ast.NotEq,
    ast.And, ast.Or, ast.BitAnd, ast.BitOr, ast.Invert)


def expression_function(expr: str) -> Callable[[np.ndarray], np.ndarray]:
    """
    A size function from a numpy expression of the (signed) value ``v``.

    Parameters
    ----------
    expr : str
        e.g. 'sqrt(abs(v))', 'clip(v, 0, 10)', 'where(v > 0.5, 1, 0.2)';
        names: v, vmin/vmax (finite min/max of v), pi, e; functions:
        ``_EXPR_FUNCS`` (numpy)

    Returns
    -------
    func : callable
        f(v) -> (n, ) float sizes

    Notes
    -----
    The expression is checked node by node (numbers, arithmetic,
    comparisons, the listed names/functions only; no attributes,
    subscripts, or keyword arguments), so a string from a CLI/MCP call
    can't run arbitrary code.
    """
    try:
        tree = ast.parse(expr.strip(), mode='eval')
    except SyntaxError as error:
        raise ValueError(f'expr={expr!r} is not a valid expression: {error}') from error
    for node in ast.walk(tree):
        if not isinstance(node, _EXPR_NODES):
            raise ValueError(f'expr={expr!r}: {type(node).__name__} is not allowed')
        if isinstance(node, ast.Name) and node.id not in _EXPR_NAMES + _EXPR_FUNCS:
            raise ValueError(f'expr={expr!r}: name {node.id!r} not in '
                             f'{list(_EXPR_NAMES)} or {list(_EXPR_FUNCS)}')
        if isinstance(node, ast.Call) and (
                not isinstance(node.func, ast.Name) or node.func.id not in _EXPR_FUNCS
                or node.keywords):
            raise ValueError(f'expr={expr!r}: only {list(_EXPR_FUNCS)} may be called '
                             '(positional arguments)')
        if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float)):
            raise ValueError(f'expr={expr!r}: only numbers are allowed as constants')
    code = compile(tree, '<point scale expr>', 'eval')
    funcs = {name: getattr(np, name) for name in _EXPR_FUNCS}

    def func(values: np.ndarray) -> np.ndarray:
        finite = values[np.isfinite(values)]
        namespace = dict(funcs)
        namespace.update(v=values, pi=np.pi, e=np.e,
                         vmin=float(finite.min()) if len(finite) else 0.,
                         vmax=float(finite.max()) if len(finite) else 0.)
        with np.errstate(all='ignore'):
            out = eval(code, {'__builtins__': {}}, namespace)  # checked above
        return np.broadcast_to(np.asarray(out, dtype='float64'), values.shape).copy()
    return func


def _scale_function(scale: ScaleType,
                    ) -> tuple[Callable[[np.ndarray], np.ndarray], bool, bool]:
    """
    Returns (f, signed, keep_zero) for a scale:
     - signed : f gets the signed value (else |value|)
     - keep_zero : a point with a finite value is drawn even when f = 0
    """
    if callable(scale):
        return scale, False, False
    if not isinstance(scale, str):
        raise ValueError(f'scale={scale!r} must be a string or a function')
    if scale in SCALES:
        return SCALES[scale], False, False
    name, sep, arg = scale.partition(':')
    name = name.strip().lower()
    if name == 'constant' and not sep:
        return (lambda values: np.ones(values.shape)), False, True
    if name == 'range' and not sep:
        def range_func(values: np.ndarray) -> np.ndarray:
            finite = values[np.isfinite(values)]
            if len(finite) == 0:
                return np.zeros(values.shape)
            vmin = finite.min()
            dv = finite.max() - vmin
            return (values - vmin) / dv if dv > 0. else np.ones(values.shape)
        return range_func, True, True
    if name == 'power' and sep:
        try:
            exponent = float(arg)
        except ValueError:
            exponent = np.nan
        if not np.isfinite(exponent) or exponent <= 0.:
            raise ValueError(f'scale={scale!r}: the power must be a number > 0')
        return (lambda values: values ** exponent), False, False
    if name == 'expr' and sep:
        return expression_function(arg), True, False
    raise ValueError(f'scale={scale!r} not in {SCALE_NAMES} (or a function, or None)')


def validate_scale(scale: Optional[ScaleType]) -> None:
    """raises ValueError if ``scale`` isn't None, a function, or a valid scale string"""
    if scale is not None:
        _scale_function(scale)


def sphere_glyph(dataset: vtkDataSet, scale_array: str,
                 resolution: int=12, color_array: str='') -> vtkGlyph3D:
    """
    A vtkGlyph3D that puts a sphere on every point of ``dataset``, with the
    diameter in its point-data array ``scale_array``.

    Parameters
    ----------
    color_array : str; default=''
        a point-data array copied to the spheres as their scalars (color
        them through the mapper's lookup table); '' : no scalars

    Notes
    -----
    vtkSphereSource has a 0.5 radius, so a scale of 1 is a unit diameter.
    The filter keeps a pipeline link to ``dataset``, so moving its points
    (e.g., a deflected shape) moves the spheres.  Input array 0 sizes the
    glyphs and input array 3 colors them (vtkGlyph3D's convention).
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
    if color_array:
        glyph.SetInputArrayToProcess(3, 0, 0, vtkDataObject.FIELD_ASSOCIATION_POINTS,
                                     color_array)
        glyph.SetColorModeToColorByScalar()
    return glyph


def sphere_diameters(values: np.ndarray, max_radius: float,
                     scale: ScaleType='linear',
                     min_size: Optional[float]=None,
                     value_range: Optional[tuple[float, float]]=None) -> np.ndarray:
    """
    Sphere diameters from per-point values.

    Parameters
    ----------
    values : (n, ) float ndarray
        the values; NaN = not drawn
    max_radius : float
        radius of the largest sphere
    scale : str or callable; default='linear'
        see the module docstring ('linear', 'sqrt', 'cbrt', 'square', 'log',
        'rank', 'constant', 'range', 'power:P', 'expr:EXPR') or f(|v|)
        returning (n, ) sizes >= 0
    min_size : float; default=None -> 0.1 for 'range', else 0
        the smallest drawn radius as a fraction of the largest: radius =
        min_size + (1 - min_size) * f / max(f), so small values stay visible
    value_range : (vmin, vmax); default=None
        clip the (signed) values to this range first, e.g. so one huge mass
        doesn't shrink the rest; with 'range', vmin/vmax are the ends

    Returns
    -------
    diameters : (n, ) float ndarray
        2 * max_radius * the radius fraction; 0 = not drawn (NaN values, and
        sizes <= 0 except for 'constant'/'range')
    """
    func, signed, keep_zero = _scale_function(scale)
    if min_size is None:
        min_size = 0.1 if scale == 'range' else 0.
    if not 0. <= min_size <= 1.:
        raise ValueError(f'min_size={min_size} must be in [0, 1]')
    values = np.array(values, dtype='float64')
    finite = np.isfinite(values)
    if value_range is not None:
        vmin, vmax = value_range
        if not vmax >= vmin:
            raise ValueError(f'value_range={value_range} must be (vmin, vmax) with vmin <= vmax')
        values[finite] = np.clip(values[finite], vmin, vmax)
    x = values if signed else np.abs(values)
    x[~finite] = np.nan if signed else 0.
    if scale == 'range' and value_range is not None:
        # the ends of the map are the requested range, not the data's
        dv = value_range[1] - value_range[0]
        sizes = (x - value_range[0]) / dv if dv > 0. else np.ones(len(x))
    else:
        sizes = np.asarray(func(x), dtype='float64')
    if sizes.shape != values.shape:
        raise ValueError(f'scale returned shape {sizes.shape}; expected {values.shape}')
    sizes[~np.isfinite(sizes) | (sizes < 0.)] = 0.
    drawn = finite & ((sizes > 0.) | keep_zero)
    diameters = np.zeros(len(values))
    if not drawn.any():
        return diameters
    smax = sizes[drawn].max()
    norm = sizes[drawn] / smax if smax > 0. else np.ones(drawn.sum())
    diameters[drawn] = 2. * max_radius * (min_size + (1. - min_size) * norm)
    return diameters


def values_by_id(point_ids: Optional[np.ndarray], value: ValueType,
                 npoints: int, ids: Optional[np.ndarray]=None,
                 name: str='value') -> np.ndarray:
    """
    One value per point from an array, a {id: value} dict, or values + ids.

    Parameters
    ----------
    point_ids : (npoints, ) int ndarray or None
        the actor's ``ID_ARRAY`` (None if it has none)
    value : (npoints, ) array, dict[int, float], or (nids, ) array with ids
        the values
    ids : (nids, ) int ndarray; default=None
        the ids of ``value`` (when it's an array)

    Returns
    -------
    values : (npoints, ) float ndarray
        NaN where an id has no value (not drawn)

    Notes
    -----
    Ids that aren't points of the actor raise ValueError (a typo shouldn't
    silently draw nothing).  JSON dict keys (strings) are converted to int.
    """
    if isinstance(value, dict):
        ids = np.array([int(key) for key in value], dtype='int64')
        value = np.array(list(value.values()), dtype='float64')
    value = np.asarray(value, dtype='float64')
    if ids is None:
        if value.shape != (npoints, ):
            raise ValueError(f'{name} has shape {value.shape}; the actor has {npoints} points '
                             '(or pass {id: value} / ids)')
        return value
    ids = np.asarray(ids, dtype='int64')
    if point_ids is None:
        raise ValueError(f'the actor has no {ID_ARRAY!r} point array; pass {name} per point')
    if ids.shape != value.shape:
        raise ValueError(f'{name} has shape {value.shape}; ids has shape {ids.shape}')
    point_ids = np.asarray(point_ids, dtype='int64')
    isort = np.argsort(point_ids)
    sorted_ids = point_ids[isort]
    j = np.clip(np.searchsorted(sorted_ids, ids), 0, max(len(sorted_ids) - 1, 0))
    found = (sorted_ids[j] == ids) if len(sorted_ids) else np.zeros(len(ids), dtype=bool)
    if not found.all():
        missing = ids[~found][:10].tolist()
        raise ValueError(f'{name}: ids {missing} are not points of the actor')
    out = np.full(npoints, np.nan)
    out[isort[j]] = value
    return out


def is_point_scaled(gui: MainWindow, name: str) -> bool:
    """is the point actor ``name`` currently drawn as scaled spheres"""
    glyph_info = gui.point_glyphs.get(name)
    return glyph_info is not None and glyph_info[0] is gui.alt_grids.get(name)


def _remove_legend(gui: MainWindow, name: str) -> None:
    """removes the point legend of actor ``name`` (if any)"""
    legend = gui.point_legends.pop(name, None)
    if legend is not None:
        gui.rend.RemoveActor(legend)


def _point_ids(alt_grid: vtkDataSet) -> Optional[np.ndarray]:
    """the actor's ``ID_ARRAY`` or None"""
    id_array = alt_grid.GetPointData().GetArray(ID_ARRAY)
    return None if id_array is None else vtk_to_numpy(id_array)


def _color_function(color_values: np.ndarray, colormap: str,
                    color_range: Optional[tuple[float, float]],
                    color_scale: str) -> tuple[np.ndarray, vtkColorTransferFunction,
                                               float, float]:
    """the (log10) color values, the color function, and its range"""
    if color_scale not in COLOR_SCALES:
        raise ValueError(f'color_scale={color_scale!r} not in {list(COLOR_SCALES)}')
    color_values = np.array(color_values, dtype='float64')
    if color_scale == 'log':
        with np.errstate(all='ignore'):
            color_values = np.where(color_values > 0., np.log10(color_values), np.nan)
        if color_range is not None:
            if not min(color_range) > 0.:
                raise ValueError(f'color_range={color_range} must be > 0 for color_scale=log')
            color_range = (np.log10(color_range[0]), np.log10(color_range[1]))
    finite = color_values[np.isfinite(color_values)]
    if color_range is None:
        cmin, cmax = (float(finite.min()), float(finite.max())) if len(finite) else (0., 1.)
    else:
        cmin, cmax = float(color_range[0]), float(color_range[1])
        if not cmax >= cmin:
            raise ValueError(f'color_range={color_range} must be (min, max) with min <= max')
    if cmax == cmin:
        cmax = cmin + (abs(cmin) * 1e-6 or 1.)
    color_function = vtkColorTransferFunction()
    fill_color_function(color_function, cmin, cmax, NCOLORS, colormap=colormap)
    color_function.SetNanColor(*NAN_COLOR)
    color_function.SetAboveRangeColor(*color_function.GetColor(cmax))
    color_function.SetBelowRangeColor(*color_function.GetColor(cmin))
    color_function.UseAboveRangeColorOn()
    color_function.UseBelowRangeColorOn()
    return color_values, color_function, cmin, cmax


def _add_legend(gui: MainWindow, name: str, color_function: vtkColorTransferFunction,
                title: str, color_scale: str) -> vtkScalarBarActor:
    """a vertical scalar bar for the point colors on the left of the window"""
    legend = vtkScalarBarActor()
    legend.SetLookupTable(color_function)
    legend.SetTitle(f'log10({title})' if color_scale == 'log' else title)
    legend.SetOrientationToVertical()
    legend.SetNumberOfLabels(5)
    legend.SetLabelFormat('%.3g')
    legend.SetPosition(0.02, 0.15)
    legend.SetWidth(0.08)
    legend.SetHeight(0.6)
    legend.SetMaximumNumberOfColors(NCOLORS)
    color = tuple(gui.settings.corner_text_color)
    for text_prop in (legend.GetTitleTextProperty(), legend.GetLabelTextProperty()):
        text_prop.SetColor(*color)
        text_prop.ItalicOff()
        text_prop.ShadowOff()
    gui.rend.AddActor(legend)
    gui.point_legends[name] = legend
    return legend


def set_point_scaling(gui: MainWindow, name: str,
                      scale: Optional[ScaleType]='linear',
                      value: Optional[ValueType]=None,
                      size: Optional[float]=None, resolution: int=12,
                      render: bool=True,
                      ids: Optional[np.ndarray]=None,
                      min_size: Optional[float]=None,
                      value_range: Optional[tuple[float, float]]=None,
                      color: Optional[str | ValueType]=None,
                      color_ids: Optional[np.ndarray]=None,
                      colormap: str='',
                      color_range: Optional[tuple[float, float]]=None,
                      color_scale: str='linear',
                      legend_title: str='',
                      show_legend: bool=True) -> np.ndarray:
    """
    Draws a point actor as spheres sized (and colored) by a per-point value,
    or back as fixed-size points.

    Parameters
    ----------
    name : str
        the point actor, e.g. 'conm2' (see ``gui.alt_grids``)
    scale : str, callable, or None; default='linear'
        how the value becomes a size (see the module docstring): 'linear',
        'sqrt', 'cbrt', 'square', 'log', 'rank', 'constant', 'range',
        'power:P', 'expr:EXPR', or f(|value|) -> sizes; None : the normal
        fixed-size points
    value : (npoints, ) array, dict[int, float], or (nids, ) array + ids; default=None
        the values: one per point of the actor (in its point order), or
        per id ({element id: value} for 'conm2'; points without a value
        aren't drawn); None uses the actor's ``VALUE_ARRAY`` (for 'conm2',
        the mass)
    size : float; default=None -> POINT_SIZE_TO_SIZE x the actor's point_size
        radius of the largest sphere as a fraction of the view height
        (the diameters are built with ``gui.settings.dim_max`` and the
        glyph scale factor is view height / dim_max).  The default lets the
        ``Edit Geometry Properties`` Point Size grow/shrink the spheres
        (0.03 for the 'conm2' point_size=4)
    resolution : int; default=12
        sphere resolution
    render : bool; default=True
        render the window afterwards
    ids : (nids, ) int ndarray; default=None
        the ids of an array ``value``
    min_size : float; default=None -> 0.1 for 'range', else 0
        the smallest drawn radius as a fraction of the largest
    value_range : (vmin, vmax); default=None
        clip the values to this range before sizing (the ends of 'range')
    color : str, array, dict, or None; default=None
        None : the actor's color (Edit Geometry Properties)
        'value' : color by the (signed) sizing value
        array / {id: value} (+ color_ids) : color by these values
    colormap : str; default='' -> the GUI's (settings.colormap)
        a pyNastran colormap ('jet', 'viridis', 'magma', ...)
    color_range : (min, max); default=None -> the color values' range
        values outside get the end colors
    color_scale : str; default='linear'
        'linear' or 'log' (log10 of the color values; <= 0 is gray)
    legend_title : str; default='' -> name
        the title of the point legend
    show_legend : bool; default=True
        draw a legend for the point colors (left side of the window)

    Returns
    -------
    diameters : (npoints, ) float ndarray
        the sphere diameters (empty for scale=None); 0 = not drawn

    Notes
    -----
    - The actor keeps its color/opacity/visibility (Edit Geometry
      Properties still works) when color=None; its representation is
      'surface' while scaled and goes back to 'point'.
    - The spheres follow the points, so they move with a deflected shape.
    - Rerun it after loading another model (the actor is rebuilt).
    - Points without a color value (NaN) are gray.
    """
    if name not in gui.alt_grids:
        raise ValueError(f'actor={name!r} not in {list(gui.alt_grids)}')
    validate_scale(scale)
    alt_grid = gui.alt_grids[name]
    actor = gui.geometry_actors[name]
    mapper = actor.GetMapper()
    prop = actor.GetProperty()
    geometry_property = gui.geometry_properties[name]
    _remove_legend(gui, name)

    # Edit Geometry Properties shows (and edits) this; a callable has no name
    geometry_property.point_scale = '' if scale is None else (
        scale if isinstance(scale, str) else 'custom')
    if scale is None:
        if name in gui.point_glyphs:
            del gui.point_glyphs[name]
            mapper.SetInputData(alt_grid)
            mapper.ScalarVisibilityOff()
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
    point_ids = _point_ids(alt_grid)
    if value is None:
        value_array = alt_grid.GetPointData().GetArray(VALUE_ARRAY)
        if value_array is None:
            raise ValueError(f'actor={name!r} has no {VALUE_ARRAY!r} point array; pass value')
        value = vtk_to_numpy(value_array).astype('float64')
    value = values_by_id(point_ids, value, npoints, ids=ids, name='value')
    if size is None:
        size = POINT_SIZE_TO_SIZE * max(1, geometry_property.point_size)
    if not size > 0.:
        raise ValueError(f'size={size} must be > 0')

    color_values = None
    if isinstance(color, str):
        if color != 'value':
            raise ValueError(f"color={color!r}; use None, 'value', an array, or {{id: value}}")
        color_values = value
    elif color is not None:
        color_values = values_by_id(point_ids, color, npoints, ids=color_ids, name='color')

    dim_max = float(gui.settings.dim_max) or 1.0
    diameters = sphere_diameters(value, size * dim_max, scale,
                                 min_size=min_size, value_range=value_range)
    scale_array = vtkDoubleArray()
    scale_array.SetName(GLYPH_SCALE_ARRAY)
    scale_array.SetNumberOfValues(npoints)
    for ipoint, diameter in enumerate(diameters):
        scale_array.SetValue(ipoint, diameter)
    alt_grid.GetPointData().AddArray(scale_array)

    color_name = ''
    if color_values is not None:
        colormap = colormap or gui.settings.colormap
        color_values, color_function, cmin, cmax = _color_function(
            color_values, colormap, color_range, color_scale)
        color_array = vtkDoubleArray()
        color_array.SetName(GLYPH_COLOR_ARRAY)
        color_array.SetNumberOfValues(npoints)
        for ipoint, color_value in enumerate(color_values):
            color_array.SetValue(ipoint, color_value)
        alt_grid.GetPointData().AddArray(color_array)
        color_name = GLYPH_COLOR_ARRAY

    glyph = sphere_glyph(alt_grid, GLYPH_SCALE_ARRAY, resolution=resolution,
                         color_array=color_name)
    gui.point_glyphs[name] = (alt_grid, glyph)
    update_screen_scaled_actors(gui)
    mapper.SetInputConnection(glyph.GetOutputPort())
    if color_name:
        mapper.SetLookupTable(color_function)
        mapper.SetScalarRange(cmin, cmax)
        mapper.SetScalarModeToUsePointData()
        mapper.ScalarVisibilityOn()
        if show_legend:
            _add_legend(gui, name, color_function, legend_title or name, color_scale)
    else:
        mapper.ScalarVisibilityOff()
    geometry_property.representation = 'surface'
    prop.SetRepresentationToSurface()
    prop.SetLighting(True)
    actor.Modified()
    if render:
        gui.Render()
    return diameters


def point_scaling_options(options: Any) -> dict[str, Any]:
    """
    ``set_point_scaling`` keyword arguments from a scale or an options dict
    (e.g. from JSON: string ids are converted, lists become arrays).

    Parameters
    ----------
    options : str, callable, or dict
        'cbrt' -> {'scale': 'cbrt'}; a dict is checked against the
        ``set_point_scaling`` arguments

    Returns
    -------
    kwargs : dict
        the checked keyword arguments (the scale and color_scale validated)
    """
    if not isinstance(options, dict):
        options = {'scale': options}
    allowed = {'scale', 'value', 'size', 'resolution', 'ids', 'min_size', 'value_range',
               'color', 'color_ids', 'colormap', 'color_range', 'color_scale',
               'legend_title', 'show_legend'}
    unknown = set(options) - allowed
    if unknown:
        raise ValueError(f'point scale options {sorted(unknown)} not in {sorted(allowed)}')
    kwargs = dict(options)
    validate_scale(kwargs.get('scale', 'linear'))
    if kwargs.get('color_scale', 'linear') not in COLOR_SCALES:
        raise ValueError(f"color_scale={kwargs['color_scale']!r} not in {list(COLOR_SCALES)}")
    for key in ('value', 'color'):
        val = kwargs.get(key)
        if isinstance(val, dict):
            kwargs[key] = {int(k): float(v) for k, v in val.items()}
        elif isinstance(val, (list, tuple)):
            kwargs[key] = np.asarray(val, dtype='float64')
    for key in ('ids', 'color_ids'):
        if kwargs.get(key) is not None:
            kwargs[key] = np.asarray(kwargs[key], dtype='int64')
    for key in ('value_range', 'color_range'):
        if kwargs.get(key) is not None:
            vals = tuple(float(v) for v in kwargs[key])
            if len(vals) != 2:
                raise ValueError(f'{key}={kwargs[key]} must be (min, max)')
            kwargs[key] = vals
    return kwargs
