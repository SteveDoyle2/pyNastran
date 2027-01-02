from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np

#from pyNastran.gui.vtk_interface import
#from vtk import (
    #vtkInteractorStyleRubberBandZoom,
    #vtkSelection, vtkSelectionNode, vtkPlanes,
    #vtkIdFilter,
    #vtkExtractPoints,
    #vtkExtractSelectedFrustum,
    #vtkExtractSelection,
    #vtkRenderedAreaPicker,
#)
from vtkmodules.vtkCommonDataModel import (
    vtkCellData, vtkDataObject, vtkPointData, vtkSelection, vtkSelectionNode, vtkPlanes)
from vtkmodules.vtkFiltersPoints import vtkExtractPoints
from vtkmodules.vtkFiltersGeneral import vtkExtractSelectedFrustum
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkFiltersExtraction import vtkExtractSelection
from vtkmodules.vtkRenderingCore import (
    vtkActor, vtkHardwareSelector, vtkPolyDataMapper)

from pyNastran.gui.vtk_rendering_core import vtkActor
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid

from pyNastran.gui.vtk_util import vtk_to_numpy
from pyNastran.gui.utils.vtk.vtk_utils import (
    create_unstructured_point_grid, numpy_to_vtk_points,
)
from pyNastran.gui.menus.highlight.vtk_utils import (
    create_highlighted_ugrids,
    create_highlighted_actors, get_ids_filter)

if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkCommonCore import vtkDataArray, vtkPoints, vtkIdTypeArray
    from vtkmodules.vtkRenderingCore import vtkAreaPicker
    from pyNastran.gui.main_window import MainWindow

def get_actors_by_area_picker(gui: MainWindow, area_picker: vtkAreaPicker,
                              model_name: str,
                              is_nids: bool=True, is_eids: bool=True,
                              representation: str='points',
                              add_actors: bool=False) -> tuple[list[vtkActor], list[int], list[int]]:
    """doesn't handle multiple actors yet..."""
    frustum: vtkPlanes = area_picker.GetFrustum()

    ugrid, eids, nids = get_depth_ids(
        gui, frustum, model_name=model_name,
        is_nids=is_nids, is_eids=is_eids,
        representation=representation)

    actors = []
    is_points = 'points' in representation
    is_wire = 'wire' in representation
    is_surface = 'surface' in representation

    if is_nids and is_points:
        actor = gui.create_highlighted_actor(
            ugrid, representation='points', add_actor=add_actors)
        actors.append(actor)

    if is_eids and is_wire:
        actor = gui.create_highlighted_actor(  # or surface
            ugrid, representation='wire', add_actor=add_actors)
        actors.append(actor)
    elif is_eids and is_surface:
        actor = gui.create_highlighted_actor(  # or surface
            ugrid, representation='surface', add_actor=add_actors)
        actors.append(actor)

    return actors, eids, nids


def get_depth_ids(gui: MainWindow,
                  frustum: vtkPlanes,
                  model_name: str='main',
                  is_nids: bool=True,
                  is_eids: bool=True,
                  representation: str='points') -> tuple[list[vtkActor], list[int], list[int]]:
    """
    Picks the nodes and/or elements.  Only one grid (e.g., the elements)
    is currently returned.
    """
    #len(gui.node_ids)
    #2675
    #len(gui.element_ids)
    #2657

    #Number Of Points: 2675
    #Number Of Cells: 2657
    grid = gui.get_grid(model_name)
    # the frustum is on all the cells, so the hidden ones (e.g., outside
    # the shown group) are removed by id below
    shown_eids, shown_nids = gui.get_shown_ids(model_name)

    #extract_ids = vtkExtractSelectedIds()
    #extract_ids.AddInputData(grid)

    ids = get_ids_filter(
        grid, idsname='Ids',
        is_nids=is_nids, is_eids=is_eids)

    ugrid, ugrid_flipped = grid_ids_frustum_to_ugrid_ugrid_flipped(
        grid, ids, frustum)

    eids = None
    if is_eids:
        #Number Of Points: 46
        #Number Of Cells: 31
        cells: vtkCellData = ugrid.GetCellData()
        if cells is not None:
            ids = cells.GetArray('Ids')  # local ids, not global...
            if ids is not None:
                cell_ids = vtk_to_numpy(ids)
                assert len(cell_ids) == len(np.unique(cell_ids))
                eids = gui.get_element_ids(model_name, cell_ids)
                if shown_eids is not None:
                    eids = np.intersect1d(eids, shown_eids)

    nids = None
    if is_nids:
        ugrid_points, nids = get_inside_point_ids(
            gui, ugrid, ugrid_flipped, model_name,
            representation=representation, shown_nids=shown_nids)
        ugrid = ugrid_points

    if is_eids and eids is not None and len(eids):
        # the highlighted element ugrid works for groups
        ugrid_node, ugrid_element = create_highlighted_ugrids(
            gui, grid,
            #all_nodes=None, nodes=None, set_node_scalars=True,
            all_elements=gui.element_ids, elements=eids, set_element_scalars=True)
        del ugrid_node
        ugrid = ugrid_element

    return ugrid, eids, nids


def get_inside_point_ids(gui, ugrid: vtkUnstructuredGrid,
                         ugrid_flipped: vtkUnstructuredGrid,
                         model_name: str,
                         representation: str='points',
                         shown_nids: Optional[np.ndarray]=None) -> tuple[vtkUnstructuredGrid, list[int]]:
    """
    The points that are returned from the frustum, despite being
    defined as inside are not all inside.  The cells are correct
    though.  If you determine the cells outside the volume and the
    points associated with that, and boolean the two, you can find
    the points that are actually inside.

    In other words, ``points`` corresponds to the points inside the
    volume and barely outside.  ``point_ids_flipped`` corresponds to
    the points entirely outside the volume.

    Parameters
    ==========
    ugrid : vtkUnstructuredGrid()
        the "inside" grid
    ugrid_flipped : vtkUnstructuredGrid()
        the outside grid
    shown_nids : (n, ) int ndarray; default=None -> all
        the nodes of the shown elements (e.g., a group)

    Returns
    =======
    ugrid : vtkUnstructuredGrid()
        an updated grid that has the correct points
    nids : (n, ) int ndarray
        the node_ids

    """
    nids = None
    points: vtkPointData = ugrid.GetPointData()
    if points is None:
        return ugrid, nids

    ids: vtkIdTypeArray = points.GetArray('Ids')
    if ids is None:
        return ugrid, nids

    # all points associated with the correctly selected cells are returned
    # but we get extra points for the cells that are inside and out
    point_ids = vtk_to_numpy(ids)

    # these are the points outside the box/frustum (and also include the bad point)
    points_flipped: vtkPointData = ugrid_flipped.GetPointData()
    ids_flipped: vtkIdTypeArray = points_flipped.GetArray('Ids')
    point_ids_flipped = vtk_to_numpy(ids_flipped)

    # setA - setB
    point_ids2 = np.setdiff1d(point_ids, point_ids_flipped)

    # convert form point_id to node_id
    nids2 = gui.get_node_ids(model_name, point_ids2)
    if shown_nids is not None:
        nids2 = np.intersect1d(nids2, shown_nids)

    #------------------
    if representation == 'points':
        # we need to filter the nodes that were filtered by the
        # numpy setdiff1d, so we don't show extra points
        nids = gui.get_node_ids(model_name, point_ids)
        ugrid = create_filtered_point_ugrid_from_nids(ugrid, nids, nids2)

    nids = nids2
    return ugrid, nids


def grid_ids_frustum_to_ugrid_ugrid_flipped(grid: vtkUnstructuredGrid,
                                            ids,
                                            frustum: vtkPlanes):
    if 1:
        selected_frustum = vtkExtractSelectedFrustum()
        #selected_frustum.ShowBoundsOn()
        #selected_frustum.SetInsideOut(1)
        selected_frustum.SetFrustum(frustum)
        # PreserveTopologyOn: return an insidedness array
        # PreserveTopologyOff: return a ugrid
        selected_frustum.PreserveTopologyOff()
        #selected_frustum.PreserveTopologyOn()
        selected_frustum.SetInputConnection(ids.GetOutputPort())  # was grid?
        selected_frustum.Update()
        ugrid = selected_frustum.GetOutput()

        # we make a second frustum to remove extra points
        selected_frustum_flipped = vtkExtractSelectedFrustum()
        selected_frustum_flipped.SetInsideOut(1)
        selected_frustum_flipped.SetFrustum(frustum)
        selected_frustum_flipped.PreserveTopologyOff()
        selected_frustum_flipped.SetInputConnection(ids.GetOutputPort())  # was grid?
        selected_frustum_flipped.Update()
        ugrid_flipped = selected_frustum_flipped.GetOutput()
    else:  # pragma: no cover
        unused_extract_points = vtkExtractPoints()
        selection_node = vtkSelectionNode()
        selection = vtkSelection()
        #selection_node.SetContainingCellsOn()
        selection_node.Initialize()
        selection_node.SetFieldType(vtkSelectionNode.POINT)
        selection_node.SetContentType(vtkSelectionNode.INDICES)

        selection.AddNode(selection_node)

        extract_selection = vtkExtractSelection()
        extract_selection.SetInputData(0, grid)
        extract_selection.SetInputData(1, selection) # vtk 6+
        extract_selection.Update()

        ugrid = extract_selection.GetOutput()
        ugrid_flipped = None
    return ugrid, ugrid_flipped

def create_filtered_point_ugrid_from_nids(
    ugrid: vtkUnstructuredGrid,
    nids: np.ndarray,
    nids2: np.ndarray) -> vtkUnstructuredGrid:
    """
    We need to filter the nodes that were filtered by the
    numpy setdiff1d, so we don't show extra points

    """
    #unused_pointsu = ugrid.GetPoints()
    point_data: vtkPoints = ugrid.GetPoints()
    output_data: vtkDataArray = point_data.GetData()
    points_array = vtk_to_numpy(output_data)  # yeah!

    isort_nids = np.argsort(nids)
    nids = nids[isort_nids]
    inids = np.searchsorted(nids, nids2)

    points_array_sorted = points_array[isort_nids, :]
    point_array2 = points_array_sorted[inids, :]
    points2: vtkPoints = numpy_to_vtk_points(point_array2)

    npoints = len(nids2)
    ugrid = create_unstructured_point_grid(points2, npoints)
    return ugrid

#def create_filtered_point_ugrid_from_inids(ugrid: vtkUnstructuredGrid,
                                           #inids: np.ndarray) -> vtkUnstructuredGrid:


def _build_highlight_actors(gui: MainWindow,
                            ugrid: vtkUnstructuredGrid,
                            is_nids: bool=True,
                            is_eids: bool=True,
                            representation: str='points',
                            add_actors: bool=False) -> list[vtkActor]:
    """Creates highlighted VTK actors from a picked ugrid."""
    actors: list[vtkActor] = []
    if ugrid is None or (ugrid.GetNumberOfPoints() == 0 and ugrid.GetNumberOfCells() == 0):
        return actors
    is_points = 'points' in representation or 'point' in representation
    is_wire = 'wire' in representation
    is_surface = 'surface' in representation

    if is_nids and is_points:
        actor = gui.create_highlighted_actor(
            ugrid, representation='points', add_actor=add_actors)
        actors.append(actor)

    if is_eids and is_wire:
        actor = gui.create_highlighted_actor(
            ugrid, representation='wire', add_actor=add_actors)
        actors.append(actor)
    elif is_eids and is_surface:
        actor = gui.create_highlighted_actor(
            ugrid, representation='surface', add_actor=add_actors)
        actors.append(actor)
    return actors


def world_to_display_coords(rend, xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Projects 3D world coordinates ``(n, 3)`` to 2D VTK display pixel
    coordinates ``(dx, dy)`` and NDC depth ``z_ndc`` in ``[-1, 1]``.
    """
    xyz = np.asarray(xyz, dtype=np.float64)
    if xyz.size == 0:
        empty = np.empty(0, dtype=np.float64)
        return empty, empty, empty

    rw = rend.GetRenderWindow()
    width, height = rw.GetSize()
    vp = rend.GetViewport()  # (xmin, ymin, xmax, ymax)
    vpw = (vp[2] - vp[0]) * width
    vph = (vp[3] - vp[1]) * height
    aspect = vpw / vph if vph > 0 else 1.0

    cam = rend.GetActiveCamera()
    mat_vtk = cam.GetCompositeProjectionTransformMatrix(aspect, -1.0, 1.0)
    mat = np.array(
        [[mat_vtk.GetElement(r, c) for c in range(4)] for r in range(4)],
        dtype=np.float64)

    hom = np.empty((len(xyz), 4), dtype=np.float64)
    hom[:, :3] = xyz
    hom[:, 3] = 1.0
    clip = hom @ mat.T

    w = clip[:, 3]
    safe_w = np.where(np.abs(w) > 1e-30, w, 1.0)
    ndc_x = clip[:, 0] / safe_w
    ndc_y = clip[:, 1] / safe_w
    ndc_z = np.where(np.abs(w) > 1e-30, clip[:, 2] / safe_w, np.nan)

    dx = (ndc_x + 1.0) * 0.5 * vpw + vp[0] * width
    dy = (ndc_y + 1.0) * 0.5 * vph + vp[1] * height
    return dx, dy, ndc_z


def points_in_polygon(px: np.ndarray, py: np.ndarray,
                      polygon: np.ndarray) -> np.ndarray:
    """
    Vectorized 2D ray-casting point-in-polygon test.

    Parameters
    ----------
    px, py : (n,) float ndarray
        2D query coordinates
    polygon : (m, 2) float ndarray
        ordered polygon vertices (m >= 3); implicitly closed

    Returns
    -------
    inside : (n,) bool ndarray
    """
    px = np.asarray(px, dtype=np.float64)
    py = np.asarray(py, dtype=np.float64)
    poly = np.asarray(polygon, dtype=np.float64)
    n = len(px)
    inside = np.zeros(n, dtype=bool)
    if n == 0 or len(poly) < 3:
        return inside

    xmin, ymin = poly.min(axis=0)
    xmax, ymax = poly.max(axis=0)
    in_bbox = (px >= xmin) & (px <= xmax) & (py >= ymin) & (py <= ymax)
    if not np.any(in_bbox):
        return inside

    idx = np.flatnonzero(in_bbox)
    qx = px[idx]
    qy = py[idx]
    res = np.zeros(len(idx), dtype=bool)

    x1 = poly[:, 0]
    y1 = poly[:, 1]
    x2 = np.roll(x1, -1)
    y2 = np.roll(y1, -1)
    for ax, ay, bx, by in zip(x1, y1, x2, y2):
        dy = by - ay
        if dy == 0.0:
            continue
        cond = (ay > qy) != (by > qy)
        if not np.any(cond):
            continue
        x_int = (bx - ax) * (qy[cond] - ay) / dy + ax
        res[cond] ^= (qx[cond] < x_int)

    inside[idx] = res
    return inside


def _build_ugrid_from_eids_nids(gui: MainWindow,
                                grid: vtkUnstructuredGrid,
                                eids: Optional[np.ndarray],
                                nids: Optional[np.ndarray],
                                is_eids: bool,
                                is_nids: bool,
                                representation: str) -> vtkUnstructuredGrid:
    """Builds the highlighted ugrid for the selected eids and/or nids."""
    if is_eids and eids is not None and len(eids):
        unused_ugrid_node, ugrid_element = create_highlighted_ugrids(
            gui, grid,
            all_elements=gui.element_ids, elements=eids, set_element_scalars=True)
        return ugrid_element

    if is_nids and nids is not None and len(nids):
        ugrid_node, unused_ugrid_element = create_highlighted_ugrids(
            gui, grid,
            all_nodes=gui.node_ids, nodes=nids, set_node_scalars=True)
        return ugrid_node

    return vtkUnstructuredGrid()


def get_visible_ids(gui: MainWindow,
                    xmin: int, ymin: int,
                    xmax: int, ymax: int,
                    model_name: str='main',
                    is_nids: bool=True,
                    is_eids: bool=True,
                    representation: str='points',
                    polygon: Optional[np.ndarray]=None,
                    ) -> tuple[vtkUnstructuredGrid, Optional[np.ndarray], Optional[np.ndarray]]:
    """
    Front-face (visible-only) area or polygon pick using ``vtkHardwareSelector``.

    Extracts the rendered surface of the active grid with pass-through cell
    and point IDs so that GPU Z-buffer occlusion selects only front-facing
    cells and their visible vertices, while mapping IDs cleanly back to
    ``gui.grid`` (including when a group or clipping plane is active).
    """
    main_gui = getattr(gui, 'gui', gui)
    grid = gui.get_grid(model_name)
    rend = gui.rend
    rw = rend.GetRenderWindow()
    width, height = rw.GetSize()
    if width <= 0 or height <= 0 or grid is None or grid.GetNumberOfCells() == 0:
        empty = np.array([], dtype=np.int32)
        return vtkUnstructuredGrid(), (empty if is_eids else None), (empty if is_nids else None)

    poly_arr: Optional[np.ndarray] = None
    if polygon is not None:
        poly_arr = np.asarray(polygon, dtype=np.float64)
        if len(poly_arr) < 3:
            empty = np.array([], dtype=np.int32)
            return vtkUnstructuredGrid(), (empty if is_eids else None), (empty if is_nids else None)
        poly_arr = poly_arr.copy()
        poly_arr[:, 0] = np.clip(poly_arr[:, 0], 0, width - 1)
        poly_arr[:, 1] = np.clip(poly_arr[:, 1], 0, height - 1)
        xmin = int(np.floor(poly_arr[:, 0].min()))
        ymin = int(np.floor(poly_arr[:, 1].min()))
        xmax = int(np.ceil(poly_arr[:, 0].max()))
        ymax = int(np.ceil(poly_arr[:, 1].max()))

    xmin = max(0, min(int(xmin), width - 1))
    xmax = max(0, min(int(xmax), width - 1))
    ymin = max(0, min(int(ymin), height - 1))
    ymax = max(0, min(int(ymax), height - 1))
    if xmin > xmax:
        xmin, xmax = xmax, xmin
    if ymin > ymax:
        ymin, ymax = ymax, ymin

    shown_eids, shown_nids = gui.get_shown_ids(model_name)
    active_grid = (
        main_gui.grid_selected
        if (model_name == 'main' and getattr(main_gui, 'grid_selected', None) is not None)
        else grid
    )
    geom_actor = getattr(main_gui, 'geom_actor', None)
    if geom_actor is None:
        empty = np.array([], dtype=np.int32)
        return vtkUnstructuredGrid(), (empty if is_eids else None), (empty if is_nids else None)

    surface_filter = vtkDataSetSurfaceFilter()
    surface_filter.SetInputData(active_grid)
    surface_filter.PassThroughCellIdsOn()
    surface_filter.PassThroughPointIdsOn()
    surface_filter.SetOriginalCellIdsName('_pick_surf_cell_ids')
    surface_filter.SetOriginalPointIdsName('_pick_surf_point_ids')
    surface_filter.Update()
    surface_pd = surface_filter.GetOutput()

    orig_mapper = geom_actor.GetMapper()
    poly_mapper = vtkPolyDataMapper()
    poly_mapper.SetInputData(surface_pd)
    poly_mapper.ScalarVisibilityOff()
    if orig_mapper is not None:
        clip_planes = orig_mapper.GetClippingPlanes()
        if clip_planes is not None:
            poly_mapper.SetClippingPlanes(clip_planes)

    surf_cell_ids_list: list[np.ndarray] = []
    geom_actor.SetMapper(poly_mapper)
    try:
        selector = vtkHardwareSelector()
        selector.SetRenderer(rend)
        selector.SetArea(xmin, ymin, xmax, ymax)
        selector.SetFieldAssociation(vtkDataObject.FIELD_ASSOCIATION_CELLS)
        if poly_arr is not None:
            ok = selector.CaptureBuffers()
            selection = None
            if ok:
                poly_int = np.rint(poly_arr).astype(np.int32).ravel().tolist()
                selection = selector.GeneratePolygonSelection(poly_int, len(poly_int))
        else:
            selection = selector.Select()

        if selection is not None:
            for inode in range(selection.GetNumberOfNodes()):
                snode = selection.GetNode(inode)
                prop = snode.GetProperties().Get(vtkSelectionNode.PROP())
                if prop is not None and prop is not geom_actor:
                    continue
                sel_list = snode.GetSelectionList()
                if sel_list is not None and sel_list.GetNumberOfTuples() > 0:
                    surf_cell_ids_list.append(vtk_to_numpy(sel_list).astype(np.int64, copy=False))
    finally:
        geom_actor.SetMapper(orig_mapper)

    if surf_cell_ids_list:
        surf_cell_ids = np.unique(np.concatenate(surf_cell_ids_list))
        ncells_surf = surface_pd.GetNumberOfCells()
        surf_cell_ids = surf_cell_ids[(surf_cell_ids >= 0) & (surf_cell_ids < ncells_surf)]
    else:
        surf_cell_ids = np.empty(0, dtype=np.int64)

    eids: Optional[np.ndarray] = None
    if is_eids:
        if len(surf_cell_ids):
            surf_orig_cids_arr = surface_pd.GetCellData().GetArray('_pick_surf_cell_ids')
            if surf_orig_cids_arr is not None:
                active_cids = np.unique(vtk_to_numpy(surf_orig_cids_arr)[surf_cell_ids])
            else:
                active_cids = surf_cell_ids

            if active_grid is not grid:
                grid_orig_cids_arr = active_grid.GetCellData().GetArray('vtkOriginalCellIds')
                if grid_orig_cids_arr is not None:
                    grid_cids = np.unique(vtk_to_numpy(grid_orig_cids_arr)[active_cids])
                else:
                    grid_cids = active_cids
            else:
                grid_cids = active_cids

            eids = gui.get_element_ids(model_name, grid_cids)
            if shown_eids is not None:
                eids = np.intersect1d(eids, shown_eids)
        else:
            eids = np.array([], dtype=np.int32)

    nids: Optional[np.ndarray] = None
    if is_nids:
        if len(surf_cell_ids):
            # Collect only the vertices belonging to the visible front-face surface polygons
            surf_pt_ids_set: set[int] = set()
            for scid in surf_cell_ids.tolist():
                cell = surface_pd.GetCell(scid)
                pt_ids = cell.GetPointIds()
                for k in range(pt_ids.GetNumberOfIds()):
                    surf_pt_ids_set.add(pt_ids.GetId(k))
            surf_pt_ids = np.fromiter(surf_pt_ids_set, dtype=np.int64, count=len(surf_pt_ids_set))

            surf_orig_pids_arr = surface_pd.GetPointData().GetArray('_pick_surf_point_ids')
            if surf_orig_pids_arr is not None:
                active_pids = np.unique(vtk_to_numpy(surf_orig_pids_arr)[surf_pt_ids])
            else:
                active_pids = surf_pt_ids

            if active_grid is not grid:
                grid_orig_pids_arr = active_grid.GetPointData().GetArray('vtkOriginalPointIds')
                if grid_orig_pids_arr is not None:
                    grid_pids = np.unique(vtk_to_numpy(grid_orig_pids_arr)[active_pids])
                else:
                    grid_pids = active_pids
            else:
                grid_pids = active_pids

            # Keep only vertices whose 2D display projection is inside the box / polygon
            all_xyz = vtk_to_numpy(grid.GetPoints().GetData())
            cand_xyz = all_xyz[grid_pids]
            dx, dy, _ = world_to_display_coords(rend, cand_xyz)
            if poly_arr is not None:
                in_region = points_in_polygon(dx, dy, poly_arr)
            else:
                in_region = (dx >= xmin) & (dx <= xmax) & (dy >= ymin) & (dy <= ymax)
            grid_pids = grid_pids[in_region]

            if len(grid_pids):
                nids = gui.get_node_ids(model_name, grid_pids)
                if shown_nids is not None:
                    nids = np.intersect1d(nids, shown_nids)
            else:
                nids = np.array([], dtype=np.int32)
        else:
            nids = np.array([], dtype=np.int32)

    ugrid = _build_ugrid_from_eids_nids(
        gui, grid, eids, nids, is_eids, is_nids, representation)
    return ugrid, eids, nids


def get_polygon_depth_ids(gui: MainWindow,
                          polygon: np.ndarray,
                          model_name: str='main',
                          is_nids: bool=True,
                          is_eids: bool=True,
                          representation: str='points',
                          ) -> tuple[vtkUnstructuredGrid, Optional[np.ndarray], Optional[np.ndarray]]:
    """
    Depth (through-model) polygon pick: selects all nodes and/or elements
    whose screen-space projection falls inside ``polygon``.
    """
    grid = gui.get_grid(model_name)
    poly_arr = np.asarray(polygon, dtype=np.float64)
    if grid is None or grid.GetNumberOfPoints() == 0 or len(poly_arr) < 3:
        empty = np.array([], dtype=np.int32)
        return vtkUnstructuredGrid(), (empty if is_eids else None), (empty if is_nids else None)

    shown_eids, shown_nids = gui.get_shown_ids(model_name)
    xyz = vtk_to_numpy(grid.GetPoints().GetData())
    dx, dy, z_ndc = world_to_display_coords(gui.rend, xyz)
    in_clip = np.isfinite(z_ndc) & (z_ndc >= -1.0) & (z_ndc <= 1.0)
    inside_pts = in_clip & points_in_polygon(dx, dy, poly_arr)

    nids: Optional[np.ndarray] = None
    if is_nids:
        point_ids = np.flatnonzero(inside_pts)
        if len(point_ids):
            nids = gui.get_node_ids(model_name, point_ids)
            if shown_nids is not None:
                nids = np.intersect1d(nids, shown_nids)
        else:
            nids = np.array([], dtype=np.int32)

    eids: Optional[np.ndarray] = None
    if is_eids:
        ncells = grid.GetNumberOfCells()
        if ncells > 0:
            vtk_cells = grid.GetCells()
            offsets = vtk_to_numpy(vtk_cells.GetOffsetsArray())
            conn = vtk_to_numpy(vtk_cells.GetConnectivityArray())
            npts_per_cell = np.diff(offsets)
            starts = offsets[:-1]
            valid_cell = npts_per_cell > 0
            selected_cells = np.zeros(ncells, dtype=bool)
            if np.any(valid_cell):
                vstarts = starts[valid_cell]
                vnpts = npts_per_cell[valid_cell]
                # Any vertex inside polygon
                has_vertex_inside = np.add.reduceat(
                    inside_pts[conn].astype(np.int32), vstarts) > 0
                # Also check cell centroids (catches large cells spanning the polygon)
                centroids = (
                    np.add.reduceat(xyz[conn].astype(np.float64), vstarts, axis=0)
                    / vnpts[:, np.newaxis]
                )
                cdx, cdy, cz = world_to_display_coords(gui.rend, centroids)
                centroid_inside = (
                    np.isfinite(cz) & (cz >= -1.0) & (cz <= 1.0)
                    & points_in_polygon(cdx, cdy, poly_arr)
                )
                selected_cells[valid_cell] = has_vertex_inside | centroid_inside

            cell_ids = np.flatnonzero(selected_cells)
            if len(cell_ids):
                eids = gui.get_element_ids(model_name, cell_ids)
                if shown_eids is not None:
                    eids = np.intersect1d(eids, shown_eids)
            else:
                eids = np.array([], dtype=np.int32)
        else:
            eids = np.array([], dtype=np.int32)

    ugrid = _build_ugrid_from_eids_nids(
        gui, grid, eids, nids, is_eids, is_nids, representation)
    return ugrid, eids, nids


def get_actors_by_visible_box(gui: MainWindow,
                              xmin: int, ymin: int,
                              xmax: int, ymax: int,
                              model_name: str,
                              is_nids: bool=True,
                              is_eids: bool=True,
                              representation: str='points',
                              add_actors: bool=False,
                              ) -> tuple[list[vtkActor], Optional[np.ndarray], Optional[np.ndarray]]:
    """Front-face (visible-only) rectangular area pick returning actors, eids, nids."""
    ugrid, eids, nids = get_visible_ids(
        gui, xmin, ymin, xmax, ymax,
        model_name=model_name,
        is_nids=is_nids, is_eids=is_eids,
        representation=representation,
        polygon=None)
    actors = _build_highlight_actors(
        gui, ugrid, is_nids=is_nids, is_eids=is_eids,
        representation=representation, add_actors=add_actors)
    return actors, eids, nids


def get_actors_by_polygon(gui: MainWindow,
                          polygon: np.ndarray,
                          model_name: str,
                          is_nids: bool=True,
                          is_eids: bool=True,
                          representation: str='points',
                          add_actors: bool=False,
                          pick_visible: bool=False,
                          ) -> tuple[list[vtkActor], Optional[np.ndarray], Optional[np.ndarray]]:
    """Polygon pick (depth or front-face visible-only) returning actors, eids, nids."""
    if pick_visible:
        ugrid, eids, nids = get_visible_ids(
            gui, 0, 0, 0, 0,
            model_name=model_name,
            is_nids=is_nids, is_eids=is_eids,
            representation=representation,
            polygon=polygon)
    else:
        ugrid, eids, nids = get_polygon_depth_ids(
            gui, polygon,
            model_name=model_name,
            is_nids=is_nids, is_eids=is_eids,
            representation=representation)
    actors = _build_highlight_actors(
        gui, ugrid, is_nids=is_nids, is_eids=is_eids,
        representation=representation, add_actors=add_actors)
    return actors, eids, nids
