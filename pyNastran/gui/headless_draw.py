"""
Extra actors for headless GUI pictures (see ``headless.py``): highlights,
min/max markers, load arrows, patches, spheres, labels, free edges,
coordinate systems, exploded views, id labels of a small region, and
boundary conditions (SPC/SUPORT/RBE/CONM2).
"""
from __future__ import annotations
import os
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
from vtkmodules.vtkFiltersGeneral import vtkTransformFilter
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
    if not label_actors:
        return []
    rend = getattr(gui, 'rend', None)
    if rend is None:
        return [base_offset] * len(label_actors)

    # Nudge billboard anchor slightly toward the camera so labels on shell/solid
    # faces are not clipped by the depth buffer behind their own element.
    cam = rend.GetActiveCamera()
    if cam is not None:
        cam_pos = np.asarray(cam.GetPosition(), dtype='float64')
        for actor in label_actors:
            pos = np.asarray(actor.GetPosition(), dtype='float64')
            vec = cam_pos - pos
            dist = float(np.linalg.norm(vec))
            if dist > 1e-12:
                actor.SetPosition(*(pos + 0.04 * vec).tolist())
    if len(label_actors) <= 1:
        label_actors[0].SetDisplayOffset(*base_offset)
        return [base_offset]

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
    transform_filter = vtkTransformFilter()
    transform_filter.SetInputConnection(source.GetOutputPort())
    transform_filter.SetTransform(transform)
    transform_filter.Update()
    return transform_filter.GetPolyDataOutput()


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


def draw_hotspots(
    gui: MainWindow,
    hotspots: dict[str, Any] | list[dict[str, Any]],
    *,
    location: Optional[str]=None,
    color: tuple[float, float, float]=(0.85, 0.1, 0.1),
    point_size: float=14.,
    data_format: str='%g',
    declutter: bool=True,
    name: Optional[str]=None,
) -> list[vtkProp]:
    """
    Draws ranked hotspot markers and decluttered labels (from ``find_hotspots``).

    Parameters
    ----------
    gui : MainWindow
        the headless GUI
    hotspots : dict or list[dict]
        either the dict returned by ``find_hotspots`` or its ``'hotspots'`` list
    location : str; default=None
        ``'node'`` or ``'centroid'`` (inferred from ``hotspots['location']`` if dict)
    color : (r, g, b); default=(0.85, 0.1, 0.1)
        marker and label color
    point_size : float; default=14.
        marker size in pixels
    data_format : str; default='%g'
        value format string
    declutter : bool; default=True
        nudge overlapping 2D labels apart
    name : str; default=None
        optional named highlight set for ``gui.mark_actions.clear_highlight``

    Returns
    -------
    actors : list[vtkProp]
        marker and label actors
    """
    if isinstance(hotspots, dict):
        if location is None:
            location = hotspots.get('location')
        entries = hotspots.get('hotspots', [])
    else:
        entries = list(hotspots)
    if not entries:
        return []

    entity_word = 'Node' if location == 'node' else 'Elem'
    xyz = np.array([entry['xyz'] for entry in entries], dtype='float64')
    actors: list[vtkProp] = [_create_point_actor(gui, xyz, color, point_size=point_size)]
    label_color = tuple(0.75 * c for c in color)
    for idx, entry in enumerate(entries, start=1):
        rank = entry.get('rank', idx)
        val_str = data_format % entry['value']
        eid = entry['id']
        pid = entry.get('pid')
        pid_str = f' (PID {pid})' if pid is not None else ''
        text = f'#{rank}: {val_str}\n{entity_word} {eid}{pid_str}'
        actors.append(_create_label(gui, text, np.asarray(entry['xyz'], dtype='float64'), label_color))

    if declutter:
        declutter_labels(gui, actors)
    if name is not None:
        gui.mark_actions.add_highlight(name, actors)
    return actors


RBE_SPIDER_COLORS: dict[str, tuple[float, float, float]] = {
    'RBE2': (0.1, 0.65, 0.2),
    'RBE3': (0.65, 0.15, 0.75),
    'other': (0.0, 0.6, 0.6),
    'MPC': (0.0, 0.55, 0.9),
}


def draw_contact_glue(
    gui: MainWindow,
    *,
    kinds: Optional[list[str]]=None,
    set_ids: Optional[list[int]]=None,
    opacity: float=0.8,
    labels: bool=True,
    name: Optional[str]='headless_contact',
) -> tuple[list[vtkProp], dict[str, Any]]:
    """
    Draws Nastran contact (BCTSET) and glue (BGSET) source (blue) / target
    (red) surfaces headlessly using the loaded ``contact_display`` plugin.

    Parameters
    ----------
    gui : MainWindow
        the headless GUI with a Nastran model loaded
    kinds : list[str]; default=None -> all
        filter to ``'contact'`` and/or ``'glue'``
    set_ids : list[int]; default=None -> all
        filter to these BCTSET/BGSET set IDs
    opacity : float; default=0.8
        surface patch opacity
    labels : bool; default=True
        label each source/target region
    name : str; default='headless_contact'
        named highlight set for ``gui.mark_actions.clear_highlight``

    Returns
    -------
    actors : list[vtkProp]
        the drawn patch and label actors
    summary : dict[str, Any]
        ``npairs``, ``nfaces``, and ``pairs`` list
    """
    contact_obj = getattr(gui, 'contact_display_obj', None)
    if contact_obj is None:
        contact_obj = getattr(gui, 'modules', {}).get('contact_display')
    if contact_obj is None:
        return [], {'npairs': 0, 'nfaces': 0, 'pairs': []}

    pairs = list(getattr(contact_obj, 'pairs', []))
    if kinds is not None:
        kind_set = {k.lower() for k in kinds}
        pairs = [p for p in pairs if p.kind.lower() in kind_set]
    if set_ids is not None:
        sid_set = {int(s) for s in set_ids}
        pairs = [p for p in pairs if int(p.set_id) in sid_set]

    patches = contact_obj.get_patches(pairs, opacity=opacity, label=labels) if pairs else []
    actors: list[vtkProp] = []
    if patches:
        actors = draw_patches(gui, patches, name=name)
    summary = {
        'npairs': len(pairs),
        'nfaces': len(patches),
        'pairs': [
            {
                'kind': p.kind,
                'set_id': int(p.set_id),
                'source_id': int(p.source_id),
                'target_id': int(p.target_id),
            }
            for p in pairs
        ],
    }
    return actors, summary


def draw_rbe_spiders(
    gui: MainWindow,
    model: Any,
    *,
    element_ids: Optional[list[int] | np.ndarray]=None,
    include_mpcs: bool=True,
    subcase_id: Optional[int]=None,
    line_width: float=2.5,
    point_size: float=12.,
    labels: bool=False,
    max_labels: int=50,
    name: Optional[str]='headless_rbe_spiders',
) -> tuple[list[vtkProp], dict[str, Any]]:
    """
    Draws RBE2/RBE3/rigid element spiders and MPC links with distinct colors
    for independent vs. dependent nodes and element types.

    Returns
    -------
    actors : list[vtkProp]
        line, point, and optional label actors
    summary : dict[str, Any]
        counts (``nrbe2``, ``nrbe3``, ``nother_rbe``, ``nmpc``, ``nlegs``)
        and ``independent_nodes`` / ``dependent_nodes`` lists
    """
    xyz_by_nid = _node_xyz_lookup(gui)
    eid_filter = None if element_ids is None else {int(e) for e in np.asarray(element_ids).ravel()}

    lines_by_kind: dict[str, list[tuple[np.ndarray, np.ndarray]]] = {
        'RBE2': [], 'RBE3': [], 'other': [], 'MPC': [],
    }
    indep_pts: dict[str, list[np.ndarray]] = {'RBE2': [], 'RBE3': [], 'other': [], 'MPC': []}
    dep_pts: list[np.ndarray] = []
    indep_nids: set[int] = set()
    dep_nids: set[int] = set()
    label_specs: list[tuple[str, np.ndarray, tuple[float, float, float]]] = []
    counts = {'RBE2': 0, 'RBE3': 0, 'other': 0, 'MPC': 0}

    for eid, elem in getattr(model, 'rigid_elements', {}).items():
        if eid_filter is not None and int(eid) not in eid_filter:
            continue
        etype = getattr(elem, 'type', 'other')
        kind = etype if etype in ('RBE2', 'RBE3') else 'other'
        ind_nodes = [int(n) for n in getattr(elem, 'independent_nodes', []) if n]
        dep_nodes = [int(n) for n in getattr(elem, 'dependent_nodes', []) if n]
        # RBE3 has refgrid as its single dependent node and weighted independent nodes;
        # draw legs from the hub (single node) to all spoke nodes
        if kind == 'RBE3':
            hubs = [n for n in dep_nodes if n in xyz_by_nid]
            spokes = [n for n in ind_nodes if n in xyz_by_nid]
        else:
            hubs = [n for n in ind_nodes if n in xyz_by_nid]
            spokes = [n for n in dep_nodes if n in xyz_by_nid]
        if not hubs or not spokes:
            continue
        counts[kind] += 1
        for h in hubs:
            indep_nids.add(h)
            indep_pts[kind].append(xyz_by_nid[h])
        for s in spokes:
            dep_nids.add(s)
            dep_pts.append(xyz_by_nid[s])
            for h in hubs:
                lines_by_kind[kind].append((xyz_by_nid[h], xyz_by_nid[s]))
        if labels and len(label_specs) < max_labels:
            label_specs.append((f'{etype} {eid}', xyz_by_nid[hubs[0]], RBE_SPIDER_COLORS[kind]))

    if include_mpcs:
        subcases = _bc_subcases(model, subcase_id)
        mpc_ids = _subcase_set_ids(model, subcases, 'MPC')
        if not mpc_ids and subcase_id is None:
            mpc_ids = sorted(set(getattr(model, 'mpcs', {})) | set(getattr(model, 'mpcadds', {})))
        for mpc_id in mpc_ids:
            try:
                mpc_cards = model.get_reduced_mpcs(mpc_id, consider_mpcadd=True)
            except Exception:
                mpc_cards = getattr(model, 'mpcs', {}).get(mpc_id, [])
            for card in mpc_cards:
                nids = [int(n) for n in getattr(card, 'nodes', []) if n and int(n) in xyz_by_nid]
                if len(nids) < 2:
                    continue
                counts['MPC'] += 1
                hub = nids[0]
                indep_nids.add(hub)
                indep_pts['MPC'].append(xyz_by_nid[hub])
                for s in nids[1:]:
                    dep_nids.add(s)
                    dep_pts.append(xyz_by_nid[s])
                    lines_by_kind['MPC'].append((xyz_by_nid[hub], xyz_by_nid[s]))
                if labels and len(label_specs) < max_labels:
                    label_specs.append((f'MPC {mpc_id}', xyz_by_nid[hub], RBE_SPIDER_COLORS['MPC']))

    actors: list[vtkProp] = []
    nlegs = 0
    for kind, lines in lines_by_kind.items():
        if lines:
            nlegs += len(lines)
            actors.append(_create_line_actor(gui, lines, RBE_SPIDER_COLORS[kind], line_width))
        if indep_pts[kind]:
            pts = np.array(indep_pts[kind], dtype='float64')
            actors.append(_create_point_actor(gui, pts, RBE_SPIDER_COLORS[kind], point_size=point_size))
    if dep_pts:
        pts = np.array(dep_pts, dtype='float64')
        actors.append(_create_point_actor(gui, pts, (0.2, 0.2, 0.2), point_size=0.6 * point_size))
    for text, xyz_l, color in label_specs:
        actors.append(_create_label(gui, text, xyz_l, tuple(0.8 * c for c in color)))
    if label_specs:
        declutter_labels(gui, actors)
    if name is not None and actors:
        gui.mark_actions.add_highlight(name, actors)

    summary = {
        'nrbe2': counts['RBE2'],
        'nrbe3': counts['RBE3'],
        'nother_rbe': counts['other'],
        'nmpc': counts['MPC'],
        'nlegs': nlegs,
        'independent_nodes': sorted(indep_nids),
        'dependent_nodes': sorted(dep_nids),
    }
    return actors, summary


def draw_loads_and_bcs(
    gui: MainWindow,
    model: Any,
    *,
    load_id: Optional[int]=None,
    subcase_id: Optional[int]=None,
    show_bcs: Optional[list[str]]=None,
    show_resultant: bool=True,
    length: Optional[float]=None,
    labels: bool=True,
    max_labels: int=100,
    name: Optional[str]='headless_loads_bcs',
) -> tuple[list[vtkProp], dict[str, Any]]:
    """
    One-call free-body QA overlay combining boundary conditions (SPC/SUPORT/
    RBE/CONM2) with applied FORCE/MOMENT/PLOAD4 load arrows and an optional
    net resultant force arrow.

    Returns
    -------
    actors : list[vtkProp]
        the drawn load arrow actors (BC actors are also added under ``name``)
    summary : dict[str, Any]
        ``load_id``, ``nforce_arrows``, ``nmoment_arrows``, ``npload4``,
        ``resultant_force``, ``resultant_moment``, and ``bcs``
    """
    bc_summary = draw_boundary_conditions(
        gui, model, show=show_bcs, subcase_id=subcase_id,
        labels=labels, max_labels=max_labels, name=name, draw=True,
    )

    # resolve load_id from subcase or model
    if load_id is None:
        subcases = _bc_subcases(model, subcase_id)
        load_ids = _subcase_set_ids(model, subcases, 'LOAD')
        if load_ids:
            load_id = load_ids[0]
        else:
            all_lids = sorted(set(getattr(model, 'loads', {})) |
                              set(getattr(model, 'load_combinations', {})))
            load_id = all_lids[0] if all_lids else None

    xyz_by_nid = _node_xyz_lookup(gui)
    arrows: list[dict[str, Any]] = []
    nforce = 0
    nmoment = 0
    npload4 = 0
    f_total = np.zeros(3, dtype='float64')
    m_total = np.zeros(3, dtype='float64')
    weighted_pos = np.zeros(3, dtype='float64')
    weight_sum = 0.0

    if load_id is not None:
        try:
            loads_list, scales_list = model.get_reduced_loads(
                load_id, scale=1.0, consider_load_combinations=True,
                skip_scale_factor0=True, stop_on_failure=False)
        except Exception:
            loads_list = getattr(model, 'loads', {}).get(load_id, [])
            scales_list = [1.0] * len(loads_list)

        for card, sf in zip(loads_list, scales_list):
            ctype = getattr(card, 'type', '')
            if ctype in ('FORCE', 'FORCE1', 'FORCE2'):
                nid = int(card.node_id)
                if nid not in xyz_by_nid:
                    continue
                vec = np.asarray(card.scaled_vector, dtype='float64') * float(sf)
                mag = float(np.linalg.norm(vec))
                if mag == 0.:
                    continue
                pos = xyz_by_nid[nid]
                f_total += vec
                m_total += np.cross(pos, vec)
                weighted_pos += pos * mag
                weight_sum += mag
                arrows.append({'xyz': pos, 'vector': vec, 'kind': 'force', 'color': (0.95, 0.25, 0.1)})
                nforce += 1
            elif ctype in ('MOMENT', 'MOMENT1', 'MOMENT2'):
                nid = int(card.node_id)
                if nid not in xyz_by_nid:
                    continue
                vec = np.asarray(card.scaled_vector, dtype='float64') * float(sf)
                if float(np.linalg.norm(vec)) == 0.:
                    continue
                pos = xyz_by_nid[nid]
                m_total += vec
                arrows.append({'xyz': pos, 'vector': vec, 'kind': 'moment', 'color': (0.95, 0.7, 0.05)})
                nmoment += 1
            elif ctype == 'PLOAD4':
                npload4 += 1
                pressures = [float(p) for p in getattr(card, 'pressures', []) if p is not None]
                p_avg = float(np.mean(pressures)) * float(sf) if pressures else 0.0
                if p_avg == 0.:
                    continue
                eids = getattr(card, 'eids', [])
                for eid in eids:
                    elem = model.elements.get(int(eid))
                    if elem is None:
                        continue
                    try:
                        centroid = np.asarray(elem.Centroid(), dtype='float64')
                        normal = np.asarray(elem.Normal(), dtype='float64')
                        area = float(elem.Area())
                    except Exception:
                        continue
                    vec = p_avg * area * normal
                    mag = float(np.linalg.norm(vec))
                    if mag == 0.:
                        continue
                    f_total += vec
                    m_total += np.cross(centroid, vec)
                    weighted_pos += centroid * mag
                    weight_sum += mag
                    arrows.append({'xyz': centroid, 'vector': vec, 'kind': 'force', 'color': (0.85, 0.15, 0.55)})

    if show_resultant and float(np.linalg.norm(f_total)) > 0.:
        res_origin = (weighted_pos / weight_sum) if weight_sum > 0. else np.zeros(3)
        res_label = f'Resultant |F|={np.linalg.norm(f_total):.3g}' if labels else None
        arrow_spec: dict[str, Any] = {
            'xyz': res_origin, 'vector': f_total, 'kind': 'force', 'color': (0.8, 0.0, 0.8),
        }
        if res_label:
            arrow_spec['label'] = res_label
        arrows.append(arrow_spec)

    actors: list[vtkProp] = []
    if arrows:
        actors = draw_load_arrows(gui, arrows, length=length, name=name)

    summary = {
        'load_id': int(load_id) if load_id is not None else None,
        'nforce_arrows': nforce,
        'nmoment_arrows': nmoment,
        'npload4': npload4,
        'resultant_force': [float(v) for v in f_total],
        'resultant_moment': [float(v) for v in m_total],
        'bcs': bc_summary,
    }
    return actors, summary


_BEAM_COMPONENT_ALIASES: dict[str, str] = {
    'M1': 'Moment plane 1 (M1)',
    'M2': 'Moment plane 2 (M2)',
    'V1': 'Shear plane 1 (V1)',
    'V2': 'Shear plane 2 (V2)',
    'P': 'Axial (P)',
    'T': 'Torque (T)',
}


def draw_beam_diagrams(
    gui: MainWindow,
    *,
    component: str='M1',
    subcase_id: Optional[int]=None,
    itime: int=0,
    element_ids: Optional[list[int] | np.ndarray]=None,
    scale: Optional[float]=None,
    label_max: bool=True,
    bdf_model: Any=None,
    op2_model: Any=None,
    name: Optional[str]='headless_beam_diagram',
) -> tuple[list[vtkProp], dict[str, Any]]:
    """
    Draws CBAR/CBEAM force/moment diagrams (M1, M2, V1, V2, P, T) headlessly,
    reusing the math from ``pyNastran.gui.menus.beam_diagrams``.

    Parameters
    ----------
    gui : MainWindow
        the headless GUI with a Nastran model and OP2 results loaded
    component : str; default='M1'
        short code (``'M1'``, ``'M2'``, ``'V1'``, ``'V2'``, ``'P'``, ``'T'``)
        or full key in ``beam_diagrams.COMPONENTS``
    subcase_id : int; default=None -> first available subcase
        subcase to plot
    itime : int; default=0
        time/mode/frequency index in the force table
    element_ids : array-like of int; default=None -> all CBAR/CBEAM
        restrict diagram to these elements
    scale : float; default=None -> auto (10% of model diagonal)
        diagram height per unit force/moment
    label_max : bool; default=True
        label the element with the largest ``|value|``
    bdf_model / op2_model : optional pre-loaded BDF / OP2
        avoids re-reading from disk when already in memory
    name : str; default='headless_beam_diagram'
        named highlight set for ``gui.mark_actions.clear_highlight``

    Returns
    -------
    actors : list[vtkProp]
        patch and optional max-label actors
    summary : dict[str, Any]
        ``component``, ``subcase_id``, ``nelements``, ``scale``, ``max_abs``,
        ``max_element_id``, and ``rows``
    """
    from pyNastran.gui.menus.beam_diagrams.beam_diagrams import (
        AUTO_SCALE_FRACTION, COMPONENTS, NEGATIVE_COLOR, POSITIVE_COLOR,
        diagram_patches, get_beam_axes, get_diagram_tables, get_element_stations,
    )
    from pyNastran.bdf.bdf import read_bdf
    from pyNastran.op2.op2 import read_op2

    comp_key = _BEAM_COMPONENT_ALIASES.get(component.upper(), component)
    if comp_key not in COMPONENTS:
        raise ValueError(f'component={component!r}; use one of '
                         f'{list(_BEAM_COMPONENT_ALIASES)} or {list(COMPONENTS)}')

    if bdf_model is None:
        bdf_model = getattr(gui, 'model', None)
    if bdf_model is None and getattr(gui, 'infile_name', None):
        bdf_model = read_bdf(gui.infile_name, log=gui.log)
    if bdf_model is None:
        raise ValueError('draw_beam_diagrams requires a loaded Nastran BDF model')

    if op2_model is None:
        out_file = getattr(gui, 'out_filename', None)
        if not out_file:
            res_files = getattr(gui, 'results_filenames', [])
            out_file = res_files[-1] if res_files else None
        if not out_file:
            raise ValueError('draw_beam_diagrams requires loaded OP2 results (or op2_model=...)')
        op2_model = read_op2(out_file, log=gui.log, load_geometry=False)

    axes_by_eid = get_beam_axes(bdf_model, log=gui.log)
    if element_ids is not None:
        eid_set = {int(e) for e in np.asarray(element_ids).ravel()}
        axes_by_eid = {eid: baxes for eid, baxes in axes_by_eid.items() if int(eid) in eid_set}

    tables = get_diagram_tables(op2_model)
    if not tables:
        return [], {
            'component': comp_key, 'subcase_id': subcase_id, 'nelements': 0,
            'scale': 0.0, 'max_abs': 0.0, 'max_element_id': None, 'rows': [],
        }

    # pick matching subcase table dict {'CBAR': obj, 'CBEAM': obj}
    if subcase_id is not None:
        if subcase_id not in tables:
            raise ValueError(f'subcase_id={subcase_id} not in beam force tables {sorted(tables)}')
        subcase_tables = tables[subcase_id]
    else:
        subcase_id = next(iter(tables))
        subcase_tables = tables[subcase_id]

    axis_name = COMPONENTS[comp_key][2]
    elem_data: list[tuple[Any, np.ndarray, np.ndarray]] = []
    rows: list[dict[str, Any]] = []
    max_abs = 0.0
    max_info: Optional[tuple[int, float, np.ndarray]] = None

    for eid, baxes in sorted(axes_by_eid.items()):
        obj = subcase_tables.get(baxes.element_type)
        if obj is None:
            continue
        try:
            stations, values = get_element_stations(
                obj, baxes.element_type, eid, comp_key, itime=itime)
        except (KeyError, ValueError, IndexError):
            continue
        if len(values) == 0:
            continue
        elem_data.append((baxes, stations, values))
        imax = int(np.argmax(np.abs(values)))
        peak = float(values[imax])
        abs_peak = abs(peak)
        rows.append({
            'element_id': int(eid),
            'type': baxes.element_type,
            'end_a': float(values[0]),
            'end_b': float(values[-1]),
            'max_abs': abs_peak,
        })
        if abs_peak >= max_abs:
            max_abs = abs_peak
            s_max = float(stations[imax])
            xyz_max = baxes.xyz_a + s_max * (baxes.xyz_b - baxes.xyz_a)
            max_info = (int(eid), peak, xyz_max)

    if not elem_data:
        return [], {
            'component': comp_key, 'subcase_id': int(subcase_id) if subcase_id is not None else None,
            'nelements': 0, 'scale': 0.0, 'max_abs': 0.0, 'max_element_id': None, 'rows': [],
        }

    if scale is None:
        bounds = np.asarray(gui.grid.GetBounds(), dtype='float64')
        diag = max(float(np.linalg.norm(bounds[1::2] - bounds[0::2])), 1e-6)
        scale = (AUTO_SCALE_FRACTION * diag / max_abs) if max_abs > 0. else 1.0

    patches: list[dict[str, Any]] = []
    for baxes, stations, values in elem_data:
        direction = baxes.yhat if axis_name == 'y' else baxes.zhat
        for corners, sign in diagram_patches(
                baxes.xyz_a, baxes.xyz_b, direction, stations, values, scale):
            color = POSITIVE_COLOR if sign >= 0 else NEGATIVE_COLOR
            patches.append({'corners': corners, 'color': color, 'opacity': 0.75})

    actors: list[vtkProp] = []
    if patches:
        actors.extend(draw_patches(gui, patches, name=name))
    if label_max and max_info is not None:
        eid_max, val_max, xyz_max = max_info
        lbl_actors = draw_labels(
            gui,
            [{'xyz': xyz_max, 'text': f'Max {comp_key}: {val_max:.3g} (Elem {eid_max})',
              'color': (0.7, 0.0, 0.0)}],
            name=name,
        )
        actors.extend(lbl_actors)

    rows.sort(key=lambda r: -r['max_abs'])
    summary = {
        'component': comp_key,
        'subcase_id': int(subcase_id) if subcase_id is not None else None,
        'nelements': len(elem_data),
        'scale': float(scale),
        'max_abs': float(max_abs),
        'max_element_id': max_info[0] if max_info is not None else None,
        'rows': rows,
    }
    return actors, summary


GEOM_DIFF_COLORS: dict[str, tuple[float, float, float]] = {
    'added': (0.1, 0.75, 0.2),             # green
    'removed': (0.9, 0.15, 0.15),          # red
    'prop_mat_changed': (0.95, 0.55, 0.05),  # orange
    'moved_nodes': (0.0, 0.65, 0.95),      # cyan
}


def _fields_equal(fields_a: list[Any], fields_b: list[Any],
                  rtol: float=1e-6, atol: float=1e-12) -> bool:
    """compares two BDF card field lists with numeric tolerance"""
    # strip trailing None/blank fields
    a = list(fields_a)
    b = list(fields_b)
    while a and (a[-1] is None or a[-1] == ''):
        a.pop()
    while b and (b[-1] is None or b[-1] == ''):
        b.pop()
    if len(a) != len(b):
        return False
    for va, vb in zip(a, b):
        if va == vb:
            continue
        if isinstance(va, (int, float, np.number)) and isinstance(vb, (int, float, np.number)):
            if not np.isclose(float(va), float(vb), rtol=rtol, atol=atol):
                return False
        else:
            return False
    return True


def _property_material_ids(prop: Any) -> list[int]:
    """extracts all positive material IDs referenced by a BDF property card"""
    mids: list[int] = []
    for attr in ('mid', 'mid1', 'mid2', 'mid3', 'mid4'):
        val = getattr(prop, attr, None)
        if isinstance(val, (int, np.integer)) and int(val) > 0:
            mids.append(int(val))
    raw_mids = getattr(prop, 'mids', None)
    if raw_mids is not None:
        for val in raw_mids:
            if isinstance(val, (int, np.integer)) and int(val) > 0:
                mids.append(int(val))
    # deduplicate preserving order
    seen: set[int] = set()
    unique: list[int] = []
    for m in mids:
        if m not in seen:
            seen.add(m)
            unique.append(m)
    return unique


def _elem_pid(elem: Any) -> Optional[int]:
    """gets an element's property ID (int or None)"""
    pid = getattr(elem, 'pid', None)
    if isinstance(pid, (int, np.integer)):
        return int(pid)
    if hasattr(elem, 'Pid'):
        try:
            val = elem.Pid()
            return int(val) if val is not None else None
        except Exception:
            return None
    return None


def _draw_bdf_elements(
    gui: MainWindow,
    bdf: Any,
    eids: list[int],
    color: tuple[float, float, float],
    opacity: float=0.85,
    line_width: float=3.0,
    name: Optional[str]=None,
) -> list[vtkProp]:
    """draws a set of BDF elements (shells, solids, 1D bars/beams/rods) as patches/lines"""
    from pyNastran.gui.menus.contact_display.contact_display import (
        NCORNERS, SOLID_FACES, SOLID_TYPES)

    patches: list[dict[str, Any]] = []
    lines: list[tuple[np.ndarray, np.ndarray]] = []
    xyz_cache: dict[int, np.ndarray] = {}

    def get_xyz(nid: int) -> Optional[np.ndarray]:
        if nid in xyz_cache:
            return xyz_cache[nid]
        node = bdf.nodes.get(nid)
        if node is None:
            return None
        xyz = np.asarray(node.get_position(), dtype='float64')
        xyz_cache[nid] = xyz
        return xyz

    for eid in eids:
        elem = bdf.elements.get(eid)
        if elem is None:
            continue
        etype = getattr(elem, 'type', '')
        nids = [int(n) for n in getattr(elem, 'node_ids', []) if n]
        if etype in NCORNERS:
            nc = NCORNERS[etype]
            corners_nids = nids[:nc]
            pts = [get_xyz(n) for n in corners_nids]
            if any(p is None for p in pts) or len(pts) < 3:
                continue
            pts_arr = np.array(pts, dtype='float64')
            if etype in SOLID_TYPES and len(pts_arr) in SOLID_FACES:
                for face_idx in SOLID_FACES[len(pts_arr)]:
                    patches.append({
                        'corners': pts_arr[list(face_idx)],
                        'color': color,
                        'opacity': opacity,
                    })
            else:
                patches.append({
                    'corners': pts_arr,
                    'color': color,
                    'opacity': opacity,
                })
        elif len(nids) >= 2:
            p0 = get_xyz(nids[0])
            p1 = get_xyz(nids[1])
            if p0 is not None and p1 is not None:
                lines.append((p0, p1))

    actors: list[vtkProp] = []
    if patches:
        actors.extend(draw_patches(gui, patches, name=name))
    if lines:
        line_actor = _create_line_actor(gui, lines, color, line_width)
        actors.append(line_actor)
        if name is not None:
            gui.mark_actions.add_highlight(name, [line_actor])
    return actors


def draw_geometry_diff(
    gui: MainWindow,
    old_bdf: str | Any,
    new_bdf: Optional[str | Any]=None,
    *,
    node_tol: float=1e-5,
    prop_rtol: float=1e-6,
    ghost_unchanged_opacity: Optional[float]=0.15,
    max_moved_arrows: int=500,
    opacity: float=0.85,
    name: Optional[str]='headless_geometry_diff',
) -> tuple[list[vtkProp], dict[str, Any]]:
    """
    Visualizes a Rev A (``old_bdf``) vs. Rev B (``new_bdf``) BDF diff in the
    headless GUI:
      - **Added elements** (green): in ``new_bdf`` only
      - **Removed elements** (red): in ``old_bdf`` only (drawn at old xyz)
      - **Property / Material changed elements** (orange): same element ID,
        but element type, PID, property card fields (e.g., PSHELL thickness,
        PCOMP plies), or referenced material card (e.g., MAT1 E/nu/rho) changed
      - **Moved nodes** (cyan arrows + markers): nodes displaced by > ``node_tol``
      - **Unchanged mesh**: ghosted to ``ghost_unchanged_opacity``

    Parameters
    ----------
    gui : MainWindow
        the headless GUI (typically with ``new_bdf`` loaded)
    old_bdf : str or BDF
        baseline (Rev A) BDF path or cross-referenced ``BDF`` object
    new_bdf : str or BDF; default=None
        revised (Rev B) BDF path or ``BDF``; defaults to ``gui.model`` or
        ``gui.infile_name``
    node_tol : float; default=1e-5
        minimum node movement distance (model units) to flag as moved
    prop_rtol : float; default=1e-6
        relative tolerance for comparing property/material numeric fields
    ghost_unchanged_opacity : float or None; default=0.15
        opacity applied to the main model so diff overlays stand out
        (None: leave main opacity unchanged)
    max_moved_arrows : int; default=500
        cap on drawn node-displacement arrows (largest movements kept)
    opacity : float; default=0.85
        opacity of added/removed/changed element patches
    name : str; default='headless_geometry_diff'
        named highlight set for ``gui.mark_actions.clear_highlight``

    Returns
    -------
    actors : list[vtkProp]
        the drawn diff actors
    summary : dict[str, Any]
        JSON-serializable diff report including ``counts``,
        ``added_element_ids``, ``removed_element_ids``,
        ``prop_mat_changed_element_ids``, ``connectivity_changed_element_ids``,
        ``changed_properties``, ``changed_materials``, ``moved_nodes``,
        ``added_node_ids``, ``removed_node_ids``
    """
    from pyNastran.bdf.bdf import read_bdf
    from pyNastran.gui.headless_view import set_opacity

    if isinstance(old_bdf, (str, os.PathLike)):
        bdf_old = read_bdf(str(old_bdf), log=gui.log)
    else:
        bdf_old = old_bdf
        if not getattr(bdf_old, '_xref', False):
            bdf_old.cross_reference()

    if new_bdf is None:
        new_bdf = getattr(gui, 'model', None) or getattr(gui, 'infile_name', None)
    if new_bdf is None:
        raise ValueError('draw_geometry_diff requires new_bdf (or a loaded Nastran model)')
    if isinstance(new_bdf, (str, os.PathLike)):
        bdf_new = read_bdf(str(new_bdf), log=gui.log)
    else:
        bdf_new = new_bdf
        if not getattr(bdf_new, '_xref', False):
            bdf_new.cross_reference()

    # 1. Material diff
    old_mats = getattr(bdf_old, 'materials', {})
    new_mats = getattr(bdf_new, 'materials', {})
    changed_materials: dict[int, dict[str, Any]] = {}
    for mid in sorted(set(old_mats) | set(new_mats)):
        m_old = old_mats.get(mid)
        m_new = new_mats.get(mid)
        if m_old is None:
            changed_materials[int(mid)] = {
                'status': 'added', 'old_type': None, 'new_type': m_new.type,
            }
        elif m_new is None:
            changed_materials[int(mid)] = {
                'status': 'removed', 'old_type': m_old.type, 'new_type': None,
            }
        elif (m_old.type != m_new.type or
              not _fields_equal(m_old.raw_fields(), m_new.raw_fields(), rtol=prop_rtol)):
            changed_materials[int(mid)] = {
                'status': 'modified', 'old_type': m_old.type, 'new_type': m_new.type,
            }

    # 2. Property diff (both direct property field changes and referenced material changes)
    old_props = getattr(bdf_old, 'properties', {})
    new_props = getattr(bdf_new, 'properties', {})
    changed_properties: dict[int, dict[str, Any]] = {}
    for pid in sorted(set(old_props) | set(new_props)):
        p_old = old_props.get(pid)
        p_new = new_props.get(pid)
        if p_old is None:
            changed_properties[int(pid)] = {
                'status': 'added', 'reason': 'added',
                'old_type': None, 'new_type': p_new.type, 'changed_mids': [],
            }
            continue
        if p_new is None:
            changed_properties[int(pid)] = {
                'status': 'removed', 'reason': 'removed',
                'old_type': p_old.type, 'new_type': None, 'changed_mids': [],
            }
            continue
        fields_diff = (
            p_old.type != p_new.type or
            not _fields_equal(p_old.raw_fields(), p_new.raw_fields(), rtol=prop_rtol)
        )
        mids_old = _property_material_ids(p_old)
        mids_new = _property_material_ids(p_new)
        mids_changed = [m for m in sorted(set(mids_old) | set(mids_new))
                        if m in changed_materials]
        if fields_diff or mids_changed:
            if fields_diff and mids_changed:
                reason = 'property_and_material'
            elif fields_diff:
                reason = 'property_fields'
            else:
                reason = 'material_changed'
            changed_properties[int(pid)] = {
                'status': 'modified',
                'reason': reason,
                'old_type': p_old.type,
                'new_type': p_new.type,
                'changed_mids': mids_changed,
            }

    # 3. Element diff
    old_elems = getattr(bdf_old, 'elements', {})
    new_elems = getattr(bdf_new, 'elements', {})
    old_eids_set = set(old_elems)
    new_eids_set = set(new_elems)
    added_eids = sorted(int(e) for e in (new_eids_set - old_eids_set))
    removed_eids = sorted(int(e) for e in (old_eids_set - new_eids_set))
    prop_mat_changed_eids: list[int] = []
    conn_changed_eids: list[int] = []

    for eid in sorted(old_eids_set & new_eids_set):
        e_old = old_elems[eid]
        e_new = new_elems[eid]
        pid_old = _elem_pid(e_old)
        pid_new = _elem_pid(e_new)
        if e_old.type != e_new.type or pid_old != pid_new or (
                pid_new is not None and pid_new in changed_properties):
            prop_mat_changed_eids.append(int(eid))
        if getattr(e_old, 'node_ids', None) != getattr(e_new, 'node_ids', None):
            conn_changed_eids.append(int(eid))

    # 4. Node diff
    old_nodes = getattr(bdf_old, 'nodes', {})
    new_nodes = getattr(bdf_new, 'nodes', {})
    added_nids = sorted(int(n) for n in (set(new_nodes) - set(old_nodes)))
    removed_nids = sorted(int(n) for n in (set(old_nodes) - set(new_nodes)))
    moved_entries: list[tuple[float, int, np.ndarray, np.ndarray]] = []
    for nid in sorted(set(old_nodes) & set(new_nodes)):
        xyz_old = np.asarray(old_nodes[nid].get_position(), dtype='float64')
        xyz_new = np.asarray(new_nodes[nid].get_position(), dtype='float64')
        delta = xyz_new - xyz_old
        dist = float(np.linalg.norm(delta))
        if dist > node_tol:
            moved_entries.append((dist, int(nid), xyz_old, delta))
    moved_entries.sort(key=lambda item: -item[0])

    # 5. Render overlays
    if ghost_unchanged_opacity is not None and 'main' in getattr(gui, 'geometry_actors', {}):
        set_opacity(gui, float(ghost_unchanged_opacity))

    actors: list[vtkProp] = []
    if added_eids:
        actors.extend(_draw_bdf_elements(
            gui, bdf_new, added_eids, GEOM_DIFF_COLORS['added'],
            opacity=opacity, name=name))
    if removed_eids:
        actors.extend(_draw_bdf_elements(
            gui, bdf_old, removed_eids, GEOM_DIFF_COLORS['removed'],
            opacity=opacity, name=name))
    if prop_mat_changed_eids:
        actors.extend(_draw_bdf_elements(
            gui, bdf_new, prop_mat_changed_eids, GEOM_DIFF_COLORS['prop_mat_changed'],
            opacity=opacity, name=name))
    if moved_entries:
        arrow_specs = [
            {'xyz': xyz_old, 'vector': delta, 'kind': 'force',
             'color': GEOM_DIFF_COLORS['moved_nodes']}
            for unused_dist, unused_nid, xyz_old, delta in moved_entries[:max_moved_arrows]
        ]
        actors.extend(draw_load_arrows(gui, arrow_specs, name=name))

    summary = {
        'counts': {
            'n_added_elements': len(added_eids),
            'n_removed_elements': len(removed_eids),
            'n_prop_mat_changed_elements': len(prop_mat_changed_eids),
            'n_connectivity_changed_elements': len(conn_changed_eids),
            'n_changed_properties': len(changed_properties),
            'n_changed_materials': len(changed_materials),
            'n_moved_nodes': len(moved_entries),
            'n_added_nodes': len(added_nids),
            'n_removed_nodes': len(removed_nids),
        },
        'added_element_ids': added_eids,
        'removed_element_ids': removed_eids,
        'prop_mat_changed_element_ids': prop_mat_changed_eids,
        'connectivity_changed_element_ids': conn_changed_eids,
        'changed_properties': changed_properties,
        'changed_materials': changed_materials,
        'moved_nodes': {
            'count': len(moved_entries),
            'max_displacement': float(moved_entries[0][0]) if moved_entries else 0.0,
            'top_node_ids': [nid for unused_d, nid, unused_x, unused_v in moved_entries[:50]],
        },
        'added_node_ids': added_nids,
        'removed_node_ids': removed_nids,
    }
    return actors, summary


def set_actor_scalars(gui: MainWindow, actor_name: str, values: np.ndarray,
                      title: str='',
                      colormap: Optional[str]=None,
                      min_value: Optional[float]=None,
                      max_value: Optional[float]=None,
                      ncolors: int=11,
                      data_format: str='%.3g',
                      nlabels: int=5,
                      show_legend: bool=True,
                      legend_position: tuple[float, float]=(0.02, 0.15),
                      hide_actors_list: Optional[list[str] | tuple[str, ...]]=None,
                      ) -> Any:
    """
    Colors an alternate geometry actor (e.g. ``'caero_boxes'``) by per-cell
    scalars and attaches a secondary scalar bar legend.
    """
    lut = gui.set_alt_grid_cell_scalars(
        actor_name, values,
        min_value=min_value, max_value=max_value,
        colormap=colormap, ncolors=ncolors,
        show_legend=show_legend, legend_title=title or actor_name,
        legend_format=data_format, nlabels=nlabels,
        legend_position=legend_position,
    )
    if not show_legend:
        gui.clear_actor_legend(actor_name)
    if actor_name in gui.geometry_actors:
        gui.geometry_actors[actor_name].SetVisibility(True)
    if hide_actors_list:
        for hname in hide_actors_list:
            if hname in gui.geometry_actors:
                gui.geometry_actors[hname].SetVisibility(False)
    return lut


def clear_actor_legend(gui: MainWindow, actor_name: Optional[str]=None) -> None:
    """Removes the secondary scalar bar for ``actor_name`` (or all if ``None``)."""
    gui.clear_actor_legend(actor_name)


def draw_oriented_glyphs(gui: MainWindow,
                         glyphs: list[dict[str, Any]],
                         name: Optional[str]=None,
                         default_length: Optional[float]=None,
                         declutter: bool=True,
                         ) -> list[vtkProp]:
    """
    Draws multi-item oriented 3D glyphs (uniaxial/triaxial sensor arrows,
    CBUSH fastener stack directions, mapped load vectors, SEA power-flow
    arrows, and optional origin marker spheres + decluttered labels).

    Each dict in ``glyphs`` supports:
    - ``xyz`` : (3,) origin, OR ``node_id`` : int, OR ``element_id`` : int
    - ``direction`` : (3,) vector, OR ``directions`` : list of (3,) vectors
    - ``length`` : float (optional; defaults to ``default_length`` or 6% of model diagonal)
    - ``scale_by_magnitude`` : bool (default False)
    - ``double_headed`` : bool (default False; draws opposing arrows from ``xyz``)
    - ``color`` : (r, g, b) in [0, 1], or ``colors`` : list of (r, g, b) per direction
    - ``marker_radius`` : float (optional; sphere at ``xyz``)
    - ``marker_color`` : (r, g, b) (optional; defaults to ``color``)
    - ``label`` : str (optional; 3D label near ``xyz``)
    """
    if not glyphs:
        return []

    node_xyz = get_node_xyz(gui)
    if default_length is None:
        if len(node_xyz):
            diag = float(np.linalg.norm(node_xyz.max(axis=0) - node_xyz.min(axis=0)))
            default_length = 0.06 * diag if diag > 0.0 else 1.0
        else:
            default_length = 1.0

    node_lookup: Optional[dict[int, np.ndarray]] = None
    elem_lookup: Optional[dict[int, np.ndarray]] = None

    by_color: dict[tuple[float, float, float], list[vtkPolyData]] = {}
    sphere_specs: list[dict[str, Any]] = []
    label_specs: list[tuple[str, np.ndarray, tuple[float, float, float]]] = []

    for item in glyphs:
        if 'xyz' in item and item['xyz'] is not None:
            origin = np.asarray(item['xyz'], dtype='float64').ravel()
        elif 'node_id' in item and item['node_id'] is not None:
            if node_lookup is None:
                node_lookup = _node_xyz_lookup(gui)
            nid = int(item['node_id'])
            if nid not in node_lookup:
                continue
            origin = node_lookup[nid]
        elif 'element_id' in item and item['element_id'] is not None:
            if elem_lookup is None:
                centroids = get_element_centroids(gui, node_xyz)
                elem_lookup = {int(eid): centroids[i] for i, eid in enumerate(gui.element_ids)}
            eid = int(item['element_id'])
            if eid not in elem_lookup:
                continue
            origin = elem_lookup[eid]
        else:
            raise ValueError("each glyph needs 'xyz', 'node_id', or 'element_id'")

        base_color = tuple(float(c) for c in item.get('color', (0.0, 0.7, 0.2)))
        double_headed = bool(item.get('double_headed', False))
        scale_by_mag = bool(item.get('scale_by_magnitude', False))
        base_len = float(item.get('length', default_length))

        if 'directions' in item and item['directions'] is not None:
            dirs = [np.asarray(d, dtype='float64').ravel() for d in item['directions']]
            dir_colors = item.get('colors')
            if dir_colors is not None:
                colors = [tuple(float(c) for c in col) for col in dir_colors]
            else:
                colors = [base_color] * len(dirs)
        elif 'direction' in item and item['direction'] is not None:
            dirs = [np.asarray(item['direction'], dtype='float64').ravel()]
            colors = [base_color]
        else:
            dirs = []
            colors = []

        for vec, col in zip(dirs, colors):
            mag = float(np.linalg.norm(vec))
            if not np.isfinite(mag) or mag <= 0.0:
                continue
            length = base_len * mag if scale_by_mag else base_len
            if length <= 0.0:
                continue
            poly = _arrow_polydata(origin, vec, length)
            by_color.setdefault(col, []).append(poly)
            if double_headed:
                poly_rev = _arrow_polydata(origin, -vec, length)
                by_color.setdefault(col, []).append(poly_rev)

        if item.get('marker_radius'):
            mcol = tuple(float(c) for c in item.get('marker_color', base_color))
            sphere_specs.append({
                'xyz': origin,
                'radius': float(item['marker_radius']),
                'color': mcol,
            })

        if item.get('label'):
            label_specs.append((str(item['label']), origin, base_color))

    actors: list[vtkProp] = []
    for col, polys in by_color.items():
        actor = _arrow_actor(gui, polys, col)
        gui.rend.AddActor(actor)
        actors.append(actor)

    if sphere_specs:
        actors.extend(draw_spheres(gui, sphere_specs, name=None))

    for text, xyz, col in label_specs:
        actors.append(_create_label(gui, text, xyz, col))
    if declutter and label_specs:
        declutter_labels(gui, actors)

    gui.mark_actions.add_highlight(name, actors)
    return actors
