"""
Extra actors for headless GUI pictures (see ``headless.py``): highlights,
min/max markers, load arrows, patches, spheres, labels, free edges,
coordinate systems, exploded views, id labels of a small region, and
boundary conditions (SPC/SUPORT/RBE/CONM2).
"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkPoints, vtkDoubleArray, vtkIdList
from vtkmodules.vtkCommonDataModel import vtkPolyData, vtkCellArray
from vtkmodules.vtkRenderingCore import vtkActor, vtkDataSetMapper, vtkPolyDataMapper, vtkProp
from vtkmodules.vtkCommonTransforms import vtkTransform
from vtkmodules.vtkFiltersCore import vtkAppendPolyData, vtkFeatureEdges
from vtkmodules.vtkFiltersGeometry import vtkGeometryFilter
from vtkmodules.vtkFiltersCore import vtkExtractCells  # 9.3.0+
from vtkmodules.vtkFiltersGeneral import vtkTransformFilter, vtkTransformPolyDataFilter
from vtkmodules.vtkFiltersSources import vtkArrowSource

from pyNastran.gui.utils.vtk.point_scaling import GLYPH_SCALE_ARRAY, sphere_glyph
from pyNastran.gui.utils.vtk.vtk_utils import get_cell_point_ids
from pyNastran.gui.menus.clipping.clip_utils import keep_mask
from pyNastran.gui.headless_cases import (
    _warn_missing, get_element_centroids, get_group_cells, get_node_xyz)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


# the named highlight set of save_views (see MarkActions.clear_highlight)
HIGHLIGHT_NAME = 'headless_highlight'

# draw_exploded: the most groups (each is an actor)
MAX_EXPLODE_GROUPS = 200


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
                  color: tuple[float, float, float],
                  display_offset: tuple[int, int]=(0, 20)) -> vtkProp:
    """adds a 3d text label (with a white box) just above xyz"""
    annotation = gui.create_annotation(text, *xyz)
    # put the label above the marker instead of on top of it
    annotation.SetDisplayOffset(*display_offset)
    prop = annotation.GetTextProperty()
    prop.SetColor(*color)
    # a box keeps the label readable on top of a same-colored fringe
    prop.ShadowOff()
    prop.SetBackgroundColor(1., 1., 1.)
    prop.SetBackgroundOpacity(0.75)
    return annotation


def _estimate_label_size(text: str) -> tuple[float, float]:
    """Approximate pixel (width, height) of a billboard label box."""
    lines = text.splitlines() or ['']
    max_chars = max(len(line) for line in lines)
    return float(max(64, 7 * max_chars + 14)), float(18 * len(lines) + 8)


def compute_decluttered_offsets(
    screen_xy: np.ndarray,
    box_sizes: list[tuple[float, float]],
    base_offset: tuple[int, int]=(0, 20),
    pad: int=6,
) -> list[tuple[int, int]]:
    """
    Computes per-label 2D display offsets ``(ox, oy)`` (in pixels) so
    neighboring billboard labels do not overlap in screen space.

    Parameters
    ----------
    screen_xy : (n, 2) float ndarray
        projected 2D display coordinates ``(x, y)`` of each label anchor
    box_sizes : list[(width, height)]
        estimated pixel bounding-box size of each label
    base_offset : (int, int); default=(0, 20)
        preferred display offset when there is no overlap
    pad : int; default=6
        minimum pixel gap between adjacent label boxes

    Returns
    -------
    offsets : list[(int, int)]
        pixel ``(ox, oy)`` display offset for each label
    """
    n = len(box_sizes)
    if n <= 1:
        return [base_offset] * n
    pts = np.asarray(screen_xy, dtype='float64').reshape(n, 2)
    bx0, by0 = base_offset

    # Precompute radial search directions (up/up-right/up-left first)
    angles = np.radians([90, 45, 135, 0, 180, -45, -135, -90,
                         22.5, 67.5, 112.5, 157.5, -22.5, -67.5, -112.5, -157.5])
    unit_dirs = [(float(np.cos(a)), float(np.sin(a))) for a in angles]

    placed: list[tuple[float, float, float, float]] = []  # (x0, y0, x1, y1)
    offsets: list[tuple[int, int]] = []

    def _overlaps(x0: float, y0: float, x1: float, y1: float) -> bool:
        for px0, py0, px1, py1 in placed:
            if not (x1 + pad <= px0 or px1 + pad <= x0 or y1 + pad <= py0 or py1 + pad <= y0):
                return True
        return False

    for i in range(n):
        sx, sy = float(pts[i, 0]), float(pts[i, 1])
        w, h = box_sizes[i]
        if not (np.isfinite(sx) and np.isfinite(sy)):
            offsets.append(base_offset)
            continue

        # Candidate 0: base_offset
        cx, cy = sx + bx0, sy + by0
        if not _overlaps(cx - 0.5 * w, cy, cx + 0.5 * w, cy + h):
            placed.append((cx - 0.5 * w, cy, cx + 0.5 * w, cy + h))
            offsets.append(base_offset)
            continue

        chosen = base_offset
        step_x = max(w * 0.65, 50.0)
        step_y = max(h + pad, 28.0)
        found = False
        for ring in range(1, 9):
            for ux, uy in unit_dirs:
                ox = int(round(bx0 + ring * step_x * ux))
                oy = int(round(by0 + ring * step_y * uy))
                cx, cy = sx + ox, sy + oy
                if not _overlaps(cx - 0.5 * w, cy, cx + 0.5 * w, cy + h):
                    placed.append((cx - 0.5 * w, cy, cx + 0.5 * w, cy + h))
                    chosen = (ox, oy)
                    found = True
                    break
            if found:
                break
        if not found:
            # Fallback: stack vertically above the last ring
            ox = bx0
            oy = int(round(by0 + (i + 1) * (h + pad)))
            placed.append((sx + ox - 0.5 * w, sy + oy, sx + ox + 0.5 * w, sy + oy + h))
            chosen = (ox, oy)
        offsets.append(chosen)
    return offsets


def declutter_labels(
    gui: MainWindow,
    actors: list[vtkProp],
    base_offset: tuple[int, int]=(0, 20),
    pad: int=6,
) -> list[tuple[int, int]]:
    """
    Updates ``SetDisplayOffset`` on every billboard text label in ``actors``
    using the current camera so neighboring labels do not overlap.
    """
    label_actors = [a for a in actors
                    if hasattr(a, 'SetDisplayOffset') and hasattr(a, 'GetPosition')
                    and hasattr(a, 'GetInput')]
    if len(label_actors) <= 1:
        return [base_offset] * len(label_actors)
    rend = getattr(gui, 'rend', None)
    if rend is None:
        return [base_offset] * len(label_actors)

    screen_xy = np.zeros((len(label_actors), 2), dtype='float64')
    box_sizes: list[tuple[float, float]] = []
    for i, actor in enumerate(label_actors):
        x, y, z = actor.GetPosition()
        rend.SetWorldPoint(float(x), float(y), float(z), 1.0)
        rend.WorldToDisplay()
        dx, dy, _dz = rend.GetDisplayPoint()
        screen_xy[i, 0] = dx
        screen_xy[i, 1] = dy
        box_sizes.append(_estimate_label_size(str(actor.GetInput() or '')))

    offsets = compute_decluttered_offsets(screen_xy, box_sizes,
                                          base_offset=base_offset, pad=pad)
    for actor, (ox, oy) in zip(label_actors, offsets):
        actor.SetDisplayOffset(ox, oy)
    return offsets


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
                  name: Optional[str]=None,
                  declutter: bool=True) -> list[vtkProp]:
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
                # the faces coincide with the main model's: pull them toward the
                # camera, or they z-fight with it (a translucent main model hides
                # most of a lower skin seen from below)
                actor.GetMapper().SetRelativeCoincidentTopologyPolygonOffsetParameters(-4., -4.)
            actors.append(actor)
            if label:
                for icell in icells[:max_labels]:
                    text = f'Element {gui.element_ids[icell]}'
                    value = None if icase is None else _fringe_value(gui, icase, 'centroid', icell)
                    if value is not None:
                        text += f'\n{value}'
                    xyz = xyz_grid[get_cell_point_ids(gui.grid, [icell]), :].mean(axis=0)
                    actors.append(_create_label(gui, text, xyz, color))
    if declutter and label:
        declutter_labels(gui, actors)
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
                     name: Optional[str]=None,
                     declutter: bool=True) -> list[vtkProp]:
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
    has_label = False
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
            has_label = True
            actors.append(_create_label(gui, str(label), tip, color))
    if declutter and has_label:
        declutter_labels(gui, actors)
    gui.mark_actions.add_highlight(name, actors)
    return actors


def draw_patches(gui: MainWindow, patches: list[dict[str, Any]],
                 name: Optional[str]=None,
                 edge_color: Optional[tuple[float, float, float]]=(0., 0., 0.),
                 declutter: bool=True
                 ) -> list[vtkProp]:
    """
    Draws flat colored polygons (e.g., aero boxes colored by spline).

    Parameters
    ----------
    patches : list[dict]
        each {'corners': (n >= 3, 3) points in order (basic), 'color':
        (r, g, b) in [0, 1], 'opacity': float (optional; default 1),
        'label': str (optional; drawn at the corner average)}
    name : str; default=None
        adds the actors to a named highlight set, so
        ``gui.mark_actions.clear_highlight(name)`` removes them
    edge_color : (r, g, b); default=black
        polygon edge color; None hides the edges

    Returns
    -------
    actors : list[vtkProp]
        one actor per (color, opacity) plus the labels

    Notes
    -----
    Polygons with the same color/opacity share one actor, so thousands of
    patches stay cheap.  Lighting is off, so the color is exact in the image
    (no shading), which keeps a categorical coloring readable.
    """
    by_style: dict[tuple[float, ...], list[np.ndarray]] = {}
    labels = []
    for patch in patches:
        corners = np.asarray(patch['corners'], dtype='float64')
        if corners.ndim != 2 or corners.shape[1] != 3 or len(corners) < 3:
            raise ValueError(f"patch corners must be (n>=3, 3); shape={corners.shape}")
        color = tuple(float(value) for value in patch.get('color', (0.5, 0.5, 0.5)))
        if len(color) != 3 or not all(0. <= value <= 1. for value in color):
            raise ValueError(f'patch color={color!r} must be 3 floats in [0, 1]')
        opacity = float(patch.get('opacity', 1.0))
        by_style.setdefault((*color, opacity), []).append(corners)
        if patch.get('label'):
            labels.append((str(patch['label']), corners.mean(axis=0), color))

    actors: list[vtkProp] = []
    for (red, green, blue, opacity), polygons in by_style.items():
        points = vtkPoints()
        cells = vtkCellArray()
        ipoint = 0
        for corners in polygons:
            cells.InsertNextCell(len(corners))
            for xyz in corners:
                points.InsertNextPoint(*xyz)
                cells.InsertCellPoint(ipoint)
                ipoint += 1
        poly = vtkPolyData()
        poly.SetPoints(points)
        poly.SetPolys(cells)
        mapper = vtkPolyDataMapper()
        mapper.SetInputData(poly)
        mapper.ScalarVisibilityOff()
        actor = vtkActor()
        actor.SetMapper(mapper)
        prop = actor.GetProperty()
        prop.SetColor(red, green, blue)
        prop.SetOpacity(opacity)
        prop.LightingOff()
        if edge_color is not None:
            prop.EdgeVisibilityOn()
            prop.SetEdgeColor(*edge_color)
        gui.rend.AddActor(actor)
        actors.append(actor)
    for text, xyz, color in labels:
        # a darker label than the patch, so it reads on top of it
        actors.append(_create_label(gui, text, xyz, tuple(0.5 * value for value in color)))
    if declutter and labels:
        declutter_labels(gui, actors)
    gui.mark_actions.add_highlight(name, actors)
    return actors


def draw_spheres(gui: MainWindow, spheres: list[dict[str, Any]],
                 name: Optional[str]=None, resolution: int=16,
                 declutter: bool=True) -> list[vtkProp]:
    """
    Draws spheres at points (e.g., CONM2s sized by mass).

    Parameters
    ----------
    spheres : list[dict]
        each {'xyz': (3, ) center (basic), 'radius': float > 0, 'color':
        (r, g, b) in [0, 1] (optional; default orange), 'opacity': float
        (optional; default 1), 'label': str (optional)}
    name : str; default=None
        adds the actors to a named highlight set, so
        ``gui.mark_actions.clear_highlight(name)`` removes them
    resolution : int; default=16
        sphere theta/phi resolution

    Returns
    -------
    actors : list[vtkProp]
        one actor per (color, opacity) plus the labels

    Notes
    -----
    Spheres of one color share a vtkGlyph3D actor (scaled by radius), so
    thousands of masses stay cheap.  They are drawn at the undeformed
    position.
    """
    by_style: dict[tuple[float, ...], list[tuple[np.ndarray, float]]] = {}
    labels = []
    for sphere in spheres:
        xyz = np.asarray(sphere['xyz'], dtype='float64')
        radius = float(sphere['radius'])
        if xyz.shape != (3, ) or not radius > 0.:
            raise ValueError(f'sphere xyz must be 3 floats and radius > 0: {sphere}')
        color = tuple(float(value) for value in sphere.get('color', (1., 0.55, 0.)))
        if len(color) != 3 or not all(0. <= value <= 1. for value in color):
            raise ValueError(f'sphere color={color!r} must be 3 floats in [0, 1]')
        opacity = float(sphere.get('opacity', 1.0))
        by_style.setdefault((*color, opacity), []).append((xyz, radius))
        if sphere.get('label'):
            labels.append((str(sphere['label']), xyz, color))

    actors: list[vtkProp] = []
    for (red, green, blue, opacity), centers in by_style.items():
        points = vtkPoints()
        diameters = vtkDoubleArray()
        diameters.SetName(GLYPH_SCALE_ARRAY)
        for xyz, radius in centers:
            points.InsertNextPoint(*xyz)
            diameters.InsertNextValue(2. * radius)
        poly = vtkPolyData()
        poly.SetPoints(points)
        poly.GetPointData().AddArray(diameters)
        glyph = sphere_glyph(poly, GLYPH_SCALE_ARRAY, resolution=resolution)
        glyph.Update()
        mapper = vtkPolyDataMapper()
        mapper.SetInputData(glyph.GetOutput())
        mapper.ScalarVisibilityOff()
        actor = vtkActor()
        actor.SetMapper(mapper)
        prop = actor.GetProperty()
        prop.SetColor(red, green, blue)
        prop.SetOpacity(opacity)
        gui.rend.AddActor(actor)
        actors.append(actor)
    for text, xyz, color in labels:
        actors.append(_create_label(gui, text, xyz, tuple(0.6 * value for value in color)))
    if declutter and labels:
        declutter_labels(gui, actors)
    gui.mark_actions.add_highlight(name, actors)
    return actors


def draw_labels(gui: MainWindow, labels: list[dict[str, Any]],
                name: Optional[str]=None,
                declutter: bool=True) -> list[vtkProp]:
    """
    Draws 3d text labels (white box, offset above the point).

    Parameters
    ----------
    labels : list[dict]
        each {'xyz': (3, ) point (basic), 'text': str, 'color': (r, g, b)
        (optional; default black)}
    name : str; default=None
        adds the actors to a named highlight set, so
        ``gui.mark_actions.clear_highlight(name)`` removes them

    Returns
    -------
    actors : list[vtkProp]
    """
    actors: list[vtkProp] = []
    for label in labels:
        xyz = np.asarray(label['xyz'], dtype='float64')
        if xyz.shape != (3, ):
            raise ValueError(f'label xyz must be 3 floats: {label}')
        color = tuple(float(value) for value in label.get('color', (0., 0., 0.)))
        actors.append(_create_label(gui, str(label['text']), xyz, color))
    if declutter and labels:
        declutter_labels(gui, actors)
    gui.mark_actions.add_highlight(name, actors)
    return actors


def draw_free_edges(gui: MainWindow, color: tuple[float, float, float]=(1., 0., 0.),
                    line_width: float=3., non_manifold: bool=False,
                    name: str=HIGHLIGHT_NAME) -> int:
    """
    Draws the free edges of the main model (edges on only one face).

    Parameters
    ----------
    color : (r, g, b) in [0, 1]; default=red
        the line color
    line_width : float; default=3.
        the line width in pixels
    non_manifold : bool; default=False
        also draw edges on 3+ faces (e.g., T-joints of shells)
    name : str; default=HIGHLIGHT_NAME
        the highlight set (``gui.mark_actions.clear_highlight(name)`` removes it)

    Returns
    -------
    nedges : int
        the number of edges drawn

    Notes
    -----
    - Shell free edges are the model boundary plus cracks (unequivalenced
      nodes, missing elements); solids only show the outside surface, so a
      closed solid has none.
    - Bars, springs, and masses don't have faces, so they aren't checked.
    - The lines follow ``gui.grid``, so they move with a deflected shape.
    """
    geometry = vtkGeometryFilter()
    geometry.SetInputData(gui.grid)
    edges = vtkFeatureEdges()
    edges.SetInputConnection(geometry.GetOutputPort())
    edges.BoundaryEdgesOn()
    edges.FeatureEdgesOff()
    edges.ManifoldEdgesOff()
    edges.SetNonManifoldEdges(non_manifold)
    edges.ColoringOff()
    edges.Update()
    nedges = edges.GetOutput().GetNumberOfCells()

    mapper = vtkPolyDataMapper()
    mapper.SetInputConnection(edges.GetOutputPort())
    mapper.ScalarVisibilityOff()
    # draw the lines over the faces they lie on
    mapper.SetResolveCoincidentTopologyToPolygonOffset()
    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    prop.SetColor(*color)
    prop.SetLineWidth(line_width)
    prop.SetLighting(False)
    actor.PickableOff()
    gui.rend.AddActor(actor)
    gui.mark_actions.add_highlight(name, [actor])
    return nedges


def show_coords(gui: MainWindow, coord_ids: list[int] | str) -> list[int]:
    """
    Shows coordinate system triads (the GUI builds one per coord, hidden).

    Parameters
    ----------
    coord_ids : list[int] or 'all'
        the coords to show; 'all' is every coord except the global (0)

    Returns
    -------
    coord_ids : list[int]
        the coords shown

    Notes
    -----
    - The triad size is ``settings.coord_scale`` x the model size.
    - The Nastran GUI only builds them with Preferences -> Nastran ->
      Create Coords on (``nastran_settings.create_coords``).
    - Hide them with ``hide_actors(gui, [f'Coord {cid}'])`` (``save_views``
      restores the visibility itself).
    """
    available = sorted(cid for cid in gui.axes if cid != 0)
    if isinstance(coord_ids, str):
        if coord_ids != 'all':
            raise ValueError(f"coord_ids={coord_ids!r}; use 'all' or a list of ids")
        coord_ids = available
    missing = [cid for cid in coord_ids if cid not in gui.axes]
    if missing:
        raise ValueError(f'coord_ids={missing} are not in the model; available={available}')
    for cid in coord_ids:
        gui.axes[cid].VisibilityOn()
    return [int(cid) for cid in coord_ids]


def draw_exploded(gui: MainWindow, groups: dict[str, np.ndarray], factor: float=0.5,
                  axis: Optional[np.ndarray | list[float]]=None, labels: bool=True,
                  max_groups: int=MAX_EXPLODE_GROUPS,
                  name: str=HIGHLIGHT_NAME) -> dict[str, Any]:
    """
    Draws the element groups moved apart (an exploded view) with the current
    fringe; hide 'main' to see only the pieces.

    Parameters
    ----------
    groups : dict[str, (n, ) int ndarray]
        {name: element ids}, e.g. ``get_id_groups(gui, 'property')``;
        elements in several groups are drawn in each
    factor : float; default=0.5
        axis=None : each group moves by factor x (group center - model
        center), so 0 is assembled and 1 doubles the distances
        axis : the gap between neighboring groups as a fraction of the model size
    axis : (3, ) float; default=None
        None : explode out from the model center (wing boxes, fuselages)
        (x, y, z) : stack the groups along this direction, ordered by where
        their centers are along it (skins/spars/ribs, layers)
    labels : bool; default=True
        label each group at its moved center
    max_groups : int; default=MAX_EXPLODE_GROUPS
        more groups raise (each is an actor)
    name : str; default=HIGHLIGHT_NAME
        the highlight set (``gui.mark_actions.clear_highlight(name)`` removes it)

    Returns
    -------
    info : dict
        offsets: {group: (3, ) translation}, bounds: (6, ) of the moved
        pieces (fit the camera to these), ngroups

    Notes
    -----
    - Each piece is vtkExtractCells on ``gui.grid`` (so it has the fringe
      and follows a deflection) moved by vtkTransformFilter, drawn with the
      main mapper's lookup table and range and the main actor's property.
    - Min/max labels, highlights, arrows, masses, and aero actors stay on
      the assembled model; clipping doesn't cut the pieces.
    """
    if not np.isfinite(factor) or factor < 0.:
        raise ValueError(f'factor={factor} must be >= 0')
    names = [group_name for group_name in groups]
    if len(names) > max_groups:
        raise ValueError(f'{len(names)} groups > max_groups={max_groups}; '
                         'merge them or raise max_groups')
    centroids = get_element_centroids(gui)
    xyz_min, xyz_max = np.array(gui.grid.GetBounds()).reshape(3, 2).T
    model_center = (xyz_min + xyz_max) / 2.
    model_size = float(np.linalg.norm(xyz_max - xyz_min)) or 1.

    group_cells: dict[str, np.ndarray] = {}
    group_centers: dict[str, np.ndarray] = {}
    for group_name in names:
        icells = get_group_cells(gui, np.asarray(groups[group_name]))
        if len(icells) == 0:
            gui.log.warning(f'group={group_name!r} has no elements in the model; skipping')
            continue
        group_cells[group_name] = icells
        group_centers[group_name] = centroids[icells].mean(axis=0)
    if not group_cells:
        raise ValueError('none of the groups have elements in the model')

    offsets: dict[str, np.ndarray] = {}
    if axis is None:
        for group_name, center in group_centers.items():
            offsets[group_name] = factor * (center - model_center)
    else:
        direction = np.asarray(axis, dtype='float64').ravel()
        length = np.linalg.norm(direction)
        if direction.shape != (3, ) or not length > 0.:
            raise ValueError(f'axis={axis!r} must be a nonzero (x, y, z)')
        direction /= length
        order = sorted(group_centers, key=lambda key: float(group_centers[key] @ direction))
        middle = (len(order) - 1) / 2.
        for rank, group_name in enumerate(order):
            offsets[group_name] = direction * (rank - middle) * factor * model_size

    grid_mapper = gui.grid_mapper
    main_prop = gui.geom_actor.GetProperty()
    actors: list[vtkProp] = []
    bounds = np.array([np.inf, -np.inf] * 3)
    label_list = []
    for group_name, icells in group_cells.items():
        id_list = vtkIdList()
        id_list.SetNumberOfIds(len(icells))
        for i, icell in enumerate(icells):
            id_list.SetId(i, int(icell))
        extract = vtkExtractCells()
        extract.SetInputData(gui.grid)
        extract.SetCellList(id_list)
        transform = vtkTransform()
        transform.Translate(*offsets[group_name])
        moved = vtkTransformFilter()
        moved.SetInputConnection(extract.GetOutputPort())
        moved.SetTransform(transform)
        moved.Update()
        boundsi = moved.GetOutput().GetBounds()
        bounds[0::2] = np.minimum(bounds[0::2], boundsi[0::2])
        bounds[1::2] = np.maximum(bounds[1::2], boundsi[1::2])

        mapper = vtkDataSetMapper()
        mapper.SetInputConnection(moved.GetOutputPort())
        # the same colors as the main model (and its legend)
        # the GUI colors by the lookup table's range (the mapper range is 0-1)
        mapper.SetLookupTable(grid_mapper.GetLookupTable())
        mapper.SetUseLookupTableScalarRange(grid_mapper.GetUseLookupTableScalarRange())
        mapper.SetScalarRange(grid_mapper.GetScalarRange())
        mapper.SetScalarVisibility(grid_mapper.GetScalarVisibility())
        mapper.SetScalarMode(grid_mapper.GetScalarMode())
        mapper.SetColorMode(grid_mapper.GetColorMode())
        mapper.SetInterpolateScalarsBeforeMapping(
            grid_mapper.GetInterpolateScalarsBeforeMapping())
        actor = vtkActor()
        actor.SetMapper(mapper)
        actor.GetProperty().DeepCopy(main_prop)
        actor.PickableOff()
        gui.rend.AddActor(actor)
        actors.append(actor)
        label_list.append({'xyz': group_centers[group_name] + offsets[group_name],
                           'text': group_name})
    gui.mark_actions.add_highlight(name, actors)
    if labels:
        draw_labels(gui, label_list, name=name)
    return {
        'offsets': {key: value.tolist() for key, value in offsets.items()},
        'bounds': tuple(float(value) for value in bounds),
        'ngroups': len(group_cells),
    }


# label_region(what=...)
AUTO_LABEL_MODES = ('nodes', 'elements', 'both')
NODE_LABEL_COLOR = (0., 0., 0.6)
ELEMENT_LABEL_COLOR = (0., 0., 0.)


def label_region(gui: MainWindow, what: str,
                 icells: Optional[np.ndarray]=None,
                 clips: Optional[list[str]]=None,
                 icase: Optional[int]=None,
                 max_labels: int=200,
                 name: Optional[str]=None) -> tuple[list[vtkProp], dict[str, Any]]:
    """
    Labels every node and/or element id in a small region (a group and/or
    the side of the clip planes that is kept), e.g. a fitting or the
    elements around a singularity, without listing the ids first.

    Parameters
    ----------
    what : str
        'nodes', 'elements', or 'both'
    icells : (n, ) int ndarray; default=None -> every cell
        the region's 0-based cells (e.g., ``get_group_cells``)
    clips : list[str]; default=None
        clip planes (e.g., ['y>0']); nodes and element centroids on the
        clipped side are not labeled
    icase : int; default=None
        adds the fringe value of icase to the labels at its location
    max_labels : int; default=200
        no labels when the region has more nodes + elements (of ``what``)
        than this, so a big model isn't buried in text
    name : str; default=None
        adds the actors to a named highlight set

    Returns
    -------
    actors : list[vtkProp]
        the label actors ([] if the region is too big)
    info : dict
        nnodes / nelements in the region (for ``what``), and labeled (bool)

    Notes
    -----
    The clip test uses the undeformed positions; the labels sit on the
    current (possibly deflected) grid.  Node labels are dark blue, element
    labels black.
    """
    if what not in AUTO_LABEL_MODES:
        raise ValueError(f'what={what!r} not in {AUTO_LABEL_MODES}')
    ncells = gui.grid.GetNumberOfCells()
    icells = np.arange(ncells) if icells is None else np.asarray(icells, dtype='int64')
    xyz_undeformed = get_node_xyz(gui)
    inodes = np.zeros(0, dtype='int64')
    ielements = np.zeros(0, dtype='int64')
    if what in {'nodes', 'both'}:
        inodes = np.unique(get_cell_point_ids(gui.grid, icells)) if len(icells) else inodes
        if clips:
            inodes = inodes[keep_mask(xyz_undeformed[inodes], clips)]
    if what in {'elements', 'both'}:
        ielements = icells
        if clips and len(ielements):
            centroids = get_element_centroids(gui, xyz_undeformed)[ielements]
            ielements = ielements[keep_mask(centroids, clips)]
    info: dict[str, Any] = {'nnodes': int(len(inodes)), 'nelements': int(len(ielements)),
                            'labeled': False}
    if len(inodes) + len(ielements) > max_labels:
        gui.log.warning(f'label_region: {len(inodes)} nodes + {len(ielements)} elements > '
                        f'max_labels={max_labels}; not labeling (zoom in with a group/clip)')
        return [], info

    xyz_grid = vtk_to_numpy(gui.grid.GetPoints().GetData())
    actors: list[vtkProp] = []
    for inode in inodes:
        text = f'{gui.node_ids[inode]}'
        value = None if icase is None else _fringe_value(gui, icase, 'node', inode)
        if value is not None:
            text += f': {value}'
        actors.append(_create_small_label(gui, text, xyz_grid[inode, :], NODE_LABEL_COLOR))
    for icell in ielements:
        text = f'e{gui.element_ids[icell]}'
        value = None if icase is None else _fringe_value(gui, icase, 'centroid', icell)
        if value is not None:
            text += f': {value}'
        xyz = xyz_grid[get_cell_point_ids(gui.grid, [icell]), :].mean(axis=0)
        actors.append(_create_small_label(gui, text, xyz, ELEMENT_LABEL_COLOR))
    gui.mark_actions.add_highlight(name, actors)
    info['labeled'] = True
    return actors, info


def _create_small_label(gui: MainWindow, text: str, xyz: np.ndarray,
                        color: tuple[float, float, float]) -> vtkProp:
    """a 3d text label at xyz without an offset (dense id labels)"""
    annotation = _create_label(gui, text, xyz, color)
    annotation.SetDisplayOffset(0, 0)
    annotation.GetTextProperty().SetBackgroundOpacity(0.5)
    return annotation


# draw_boundary_conditions(show=...)
BOUNDARY_CONDITIONS = ('spc', 'suport', 'rbe', 'conm2')
BC_COLORS: dict[str, tuple[float, float, float]] = {
    'spc': (0.1, 0.3, 0.9),
    'suport': (0.9, 0.1, 0.1),
    'rbe': (0.1, 0.65, 0.2),
    'conm2': (1., 0.55, 0.),
}


def draw_boundary_conditions(gui: MainWindow, model: Any,
                             show: Optional[list[str]]=None,
                             subcase_id: Optional[int]=None,
                             labels: bool=True,
                             max_labels: int=100,
                             point_size: float=14.,
                             name: Optional[str]=None,
                             draw: bool=True) -> dict[str, Any]:
    """
    Draws the boundary conditions of a Nastran model on the GUI model:
    SPC'd grids (SPC/SPC1 sets + GRID PS) and SUPORT/SUPORT1 grids as
    points labeled with their DOFs, rigid elements as lines from the
    independent to the dependent grids, and CONM2 grids as points.

    Parameters
    ----------
    model : BDF
        the deck the GUI model came from (``gui.model`` after a Nastran
        ``load_model``)
    show : list[str]; default=None -> all of ``BOUNDARY_CONDITIONS``
        'spc', 'suport', 'rbe', 'conm2'
    subcase_id : int; default=None
        the subcase whose SPC=/SUPORT1= sets are drawn; None: every set
        used in case control (all SPC sets in the deck if none are);
        SUPORT cards and GRID PS always apply
    labels : bool; default=True
        label SPC/SUPORT grids with their DOFs (e.g., 'SPC 123')
    max_labels : int; default=100
        per kind; more grids than this are drawn without labels
    point_size : float; default=14.
        marker size in pixels (CONM2s are 2/3 of it)
    name : str; default=None
        adds the actors to a named highlight set
    draw : bool; default=True
        False: only the summary (no actors)

    Returns
    -------
    summary : dict
        {kind: {'nnodes': n, 'spc_ids'/'suport_ids': [...], 'nelements': n
        (rbe), 'missing_node_ids': [...] (grids not in the GUI model)}}

    Notes
    -----
    - Colors: SPC blue, SUPORT red, RBE green, CONM2 orange (``BC_COLORS``).
    - Points are drawn at the undeformed grids; CONM2 offsets are ignored.
    - MPCs, SPCD enforced motion, and SPCAX/GMSPC are not drawn (TODO).
    """
    show = list(BOUNDARY_CONDITIONS) if show is None else list(show)
    bad = [kind for kind in show if kind not in BOUNDARY_CONDITIONS]
    if bad:
        raise ValueError(f'show={bad} not in {BOUNDARY_CONDITIONS}')
    xyz_by_nid = _node_xyz_lookup(gui)
    summary: dict[str, Any] = {}
    actors: list[vtkProp] = []

    def add_points(kind: str, nid_dofs: dict[int, str], size: float) -> dict[str, Any]:
        nids = sorted(nid_dofs)
        found = [nid for nid in nids if nid in xyz_by_nid]
        out: dict[str, Any] = {'nnodes': len(found)}
        missing = [nid for nid in nids if nid not in xyz_by_nid]
        if missing:
            out['missing_node_ids'] = missing[:20]
        if not found or not draw:
            return out
        color = BC_COLORS[kind]
        xyz = np.array([xyz_by_nid[nid] for nid in found])
        actors.append(_create_point_actor(gui, xyz, color, point_size=size))
        if labels and kind in {'spc', 'suport'} and len(found) <= max_labels:
            for nid, xyzi in zip(found, xyz):
                text = f"{kind.upper()} {_sorted_dofs(nid_dofs[nid])}"
                actors.append(_create_label(gui, text, xyzi, tuple(0.8 * value for value in color)))
        return out

    subcases = _bc_subcases(model, subcase_id)
    if 'spc' in show:
        spc_ids = _subcase_set_ids(model, subcases, 'SPC')
        if not spc_ids and subcase_id is None:
            spc_ids = sorted(set(model.spcs) | set(model.spcadds))
        nid_dofs: dict[int, str] = {}
        for spc_id in spc_ids:
            for nid, dofs in model.get_SPCx_node_ids_c1(spc_id, stop_on_failure=False).items():
                nid_dofs[nid] = nid_dofs.get(nid, '') + str(dofs)
        for nid, node in model.nodes.items():
            if node.ps:
                nid_dofs[nid] = nid_dofs.get(nid, '') + str(node.ps)
        summary['spc'] = add_points('spc', nid_dofs, point_size)
        summary['spc']['spc_ids'] = spc_ids

    if 'suport' in show:
        nid_dofs = {}
        for suport in model.suport:
            for nid, dofs in zip(suport.nodes, suport.Cs):
                nid_dofs[nid] = nid_dofs.get(nid, '') + str(dofs)
        suport_ids = [suport_id for suport_id in _subcase_set_ids(model, subcases, 'SUPORT1')
                      if suport_id in model.suport1]
        for suport_id in suport_ids:
            suport1 = model.suport1[suport_id]
            for nid, dofs in zip(suport1.nodes, suport1.Cs):
                nid_dofs[nid] = nid_dofs.get(nid, '') + str(dofs)
        summary['suport'] = add_points('suport', nid_dofs, point_size)
        summary['suport']['suport_ids'] = suport_ids

    if 'rbe' in show:
        lines = []
        dependent: set[int] = set()
        missing: set[int] = set()
        nelements = 0
        for elem in model.rigid_elements.values():
            independent_nids = [nid for nid in elem.independent_nodes if nid]
            dependent_nids = [nid for nid in elem.dependent_nodes if nid]
            if not independent_nids or not dependent_nids:
                continue
            nelements += 1
            dependent.update(dependent_nids)
            for nid_a in independent_nids:
                for nid_b in dependent_nids:
                    if nid_a in xyz_by_nid and nid_b in xyz_by_nid:
                        lines.append((xyz_by_nid[nid_a], xyz_by_nid[nid_b]))
                    else:
                        missing.update(nid for nid in (nid_a, nid_b) if nid not in xyz_by_nid)
        color = BC_COLORS['rbe']
        if lines and draw:
            actors.append(_create_line_actor(gui, lines, color, line_width=2.))
        found = [nid for nid in sorted(dependent) if nid in xyz_by_nid]
        if found and draw:
            xyz = np.array([xyz_by_nid[nid] for nid in found])
            actors.append(_create_point_actor(gui, xyz, color, point_size=point_size / 2.))
        summary['rbe'] = {'nelements': nelements, 'nlines': len(lines),
                          'ndependent_nodes': len(found)}
        if missing:
            summary['rbe']['missing_node_ids'] = sorted(missing)[:20]

    if 'conm2' in show:
        nid_dofs = {elem.Nid(): '' for elem in model.masses.values() if elem.type == 'CONM2'}
        summary['conm2'] = add_points('conm2', nid_dofs, point_size * 2. / 3.)
    gui.mark_actions.add_highlight(name, actors)
    return summary


def _sorted_dofs(dofs: str) -> str:
    """'3121' -> '123' ('0' for a scalar point)"""
    unique = sorted(set(dofs.replace(' ', '')))
    return ''.join(unique) if unique else '0'


def _bc_subcases(model: Any, subcase_id: Optional[int]) -> list[Any]:
    """the subcases whose sets are drawn (subcase 0 = the global case control)"""
    if model.case_control_deck is None:
        if subcase_id is not None:
            raise ValueError(f'subcase_id={subcase_id}, but the model has no case control')
        return []
    subcases = model.case_control_deck.subcases
    if subcase_id is None:
        return list(subcases.values())
    if subcase_id not in subcases:
        raise ValueError(f'subcase_id={subcase_id} not in {sorted(subcases)}')
    return [subcases[subcase_id]]


def _subcase_set_ids(model: Any, subcases: list[Any], key: str) -> list[int]:
    """the unique set ids of a case control key (e.g., 'SPC') over subcases"""
    set_ids = set()
    for subcase in subcases:
        if key in subcase:
            value = subcase.get_int_parameter(key)
            if value is not None:
                set_ids.add(int(value))
    return sorted(set_ids)


def _node_xyz_lookup(gui: MainWindow) -> dict[int, np.ndarray]:
    """{node id: undeformed xyz} of the GUI model"""
    xyz = get_node_xyz(gui)
    return {int(nid): xyz[inode] for inode, nid in enumerate(gui.node_ids)}


def _create_line_actor(gui: MainWindow, lines: list[tuple[np.ndarray, np.ndarray]],
                       color: tuple[float, float, float], line_width: float) -> vtkActor:
    """adds line segments [(xyz1, xyz2), ...] drawn over the faces"""
    points = vtkPoints()
    cells = vtkCellArray()
    for ipoint, (xyz1, xyz2) in enumerate(lines):
        points.InsertNextPoint(*xyz1)
        points.InsertNextPoint(*xyz2)
        cells.InsertNextCell(2)
        cells.InsertCellPoint(2 * ipoint)
        cells.InsertCellPoint(2 * ipoint + 1)
    poly = vtkPolyData()
    poly.SetPoints(points)
    poly.SetLines(cells)
    mapper = vtkPolyDataMapper()
    mapper.SetInputData(poly)
    mapper.ScalarVisibilityOff()
    mapper.SetResolveCoincidentTopologyToPolygonOffset()
    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    prop.SetColor(*color)
    prop.SetLineWidth(line_width)
    prop.SetLighting(False)
    actor.PickableOff()
    gui.rend.AddActor(actor)
    return actor
