from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np

#from vtk import (
    #vtkLODActor,
    #vtkLabeledDataMapper,
    #vtkCellCenters, vtkIdFilter,
    #vtkUnstructuredGridGeometryFilter,
    #vtkVertexGlyphFilter,
#)

from vtkmodules.vtkCommonCore import vtkPoints, vtkDataArray
from vtkmodules.vtkCommonDataModel import vtkCellData, vtkPointData, vtkPolyData
from vtkmodules.vtkRenderingCore import (
    vtkActor, vtkDataSetMapper, vtkActor2D,
    vtkPolyDataMapper, vtkRenderer)
from vtkmodules.vtkRenderingLOD import vtkLODActor
from vtkmodules.vtkRenderingLabel import vtkPointSetToLabelHierarchy, vtkLabelPlacementMapper
try:
    from vtkmodules.vtkFiltersCore import vtkCellCenters, vtkIdFilter
except ImportError:
    # VTK 9.6+ renamed vtkIdFilter to vtkGenerateIds
    from vtkmodules.vtkFiltersCore import vtkCellCenters, vtkGenerateIds as vtkIdFilter

#from pyNastran.gui.vtk_rendering_core import vtkActor, vtkActor2D, vtkRenderer, vtkPolyDataMapper
from pyNastran.utils.numpy_utils import index_of
from pyNastran.gui.vtk_util import vtk_to_numpy
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid
from pyNastran.gui.utils.vtk.vtk_utils import set_vtk_id_filter_name
#from pyNastran.gui.menus.menu_utils import eval_float_from_string

from pyNastran.gui.gui_objects.settings import Settings
from pyNastran.gui.utils.vtk.vtk_utils import (
    create_vtk_selection_node_by_cell_ids,
    extract_selection_node_from_grid_to_ugrid,
    create_unstructured_point_grid, numpy_to_vtk_points, numpy_to_vtk)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


def get_ids_filter(grid: vtkUnstructuredGrid | vtkPolyData,
                   idsname: str='Ids',
                   is_nids: bool=True,
                   is_eids: bool=True) -> vtkIdFilter:
    """
    get the vtkIdFilter associated with a grid and either
    nodes/elements or both

    """
    ids = vtkIdFilter()
    if grid is None:
        return ids

    if isinstance(grid, vtkUnstructuredGrid):
        # this is typically what's called in the gui
        ids.SetInputData(grid)
    elif isinstance(grid, vtkPolyData):  # pragma: no cover
        # this doesn't work...
        cell_data: vtkCellData = grid.GetCellData()
        point_data: vtkPointData = grid.GetPointData()
        ids.SetCellIds(cell_data)
        ids.SetPointIds(point_data)
    else:  # pragma: no cover
        raise NotImplementedError(type(grid))

    #self.is_eids = False
    #print('is_eids=%s is_nids=%s' % (is_eids, is_nids))
    #ids.FieldDataOn()

    if is_nids:
        set_vtk_id_filter_name(ids, idsname, is_points=True)
        ids.PointIdsOn()
    else:
        ids.PointIdsOff()

    if is_eids:
        set_vtk_id_filter_name(ids, idsname, is_cells=True)
        ids.CellIdsOn()
    else:
        ids.CellIdsOff()
    return ids


# (case-insensitive substring of the result legend title/name, priority mode)
# for the id labels; first match wins, no match -> 'abs'
#  - 'max' : the highest value wins (e.g., von Mises is >= 0, so -10 isn't critical)
#  - 'min' : the lowest value wins (e.g., the most compressive min principal)
#  - 'abs' : the most extreme value wins (e.g., sigma_xx, displacement Tx)
#  - None  : no priority (the result is an id/flag, not a response)
LABEL_PRIORITY_RULES: list[tuple[str, Optional[str]]] = [
    ('nodeid', None), ('elementid', None), ('element id', None), ('node id', None),
    ('propertyid', None), ('property id', None), ('materialid', None),
    ('min principal', 'min'), ('minprincipal', 'min'), ('minor', 'min'),
    ('abs principal', 'abs'), ('absprincipal', 'abs'),
    ('von mises', 'max'), ('von_mises', 'max'), ('ovm', 'max'), ('evm', 'max'),
    ('max shear', 'max'), ('max_shear', 'max'), ('octahedral', 'max'),
    ('max principal', 'max'), ('maxprincipal', 'max'), ('major', 'max'),
    ('magnitude', 'max'), ('strain energy', 'max'), ('energy', 'max'),
    ('failure index', 'max'), ('margin', 'min'), ('ms_', 'min'),  # MS_axial
]


def get_label_priority_mode(title: str) -> Optional[str]:
    """
    Gets how the id labels are prioritized for a result

    Parameters
    ----------
    title : str
        the legend title (or result name), e.g., 'von Mises Stress'

    Returns
    -------
    mode : str / None
        'max', 'min', 'abs' (default), or None (no priority);
        see ``LABEL_PRIORITY_RULES``
    """
    title_lower = title.lower()
    for word, mode in LABEL_PRIORITY_RULES:
        if word in title_lower:
            return mode
    return 'abs'


def get_label_priority(gui: MainWindow, ids: np.ndarray,
                       location: str) -> Optional[np.ndarray]:
    """
    Gets the label priority for node/element ids from the active fringe result

    Parameters
    ----------
    gui : MainWindow
        uses ``icase_fringe``, ``node_ids`` / ``element_ids`` and ``result_cases``
    ids : (n, ) int np.ndarray
        the labeled node/element ids
    location : str
        'node' or 'centroid'

    Returns
    -------
    priority : (n, ) float np.ndarray / None
        higher wins when labels overlap; None: no fringe, the result is at
        the other location, or the result type has no priority (e.g., NodeID)

    Notes
    -----
    The mode per result type is ``get_label_priority_mode`` of the legend
    title.  NaN (masked) values get the lowest priority.  Node labels on a
    centroidal result (and vice versa) aren't prioritized.
    """
    icase = getattr(gui, 'icase_fringe', None)
    # case_keys is a list; icase_fringe indexes it
    if icase is None or not 0 <= icase < len(gui.case_keys):
        return None
    case_key = gui.case_keys[icase]
    obj, (itime, res_name) = gui.result_cases[case_key]
    if obj.get_location(itime, res_name) != location:
        return None
    fringe, vector = obj.get_fringe_vector_result(itime, res_name)
    if fringe is None:
        if vector is None:
            return None
        fringe = np.linalg.norm(vector, axis=1)

    try:
        title = str(obj.get_legend_title(itime, res_name))
    except (AttributeError, NotImplementedError):
        # not every result object defines a legend title; use the name
        title = str(res_name)
    mode = get_label_priority_mode(title)
    if mode is None:
        return None

    all_ids = gui.node_ids if location == 'node' else gui.element_ids
    if len(fringe) != len(all_ids):
        return None
    # element_ids may be unsorted (e.g., nastran3)
    isort = np.argsort(all_ids)
    index = isort[np.searchsorted(all_ids, ids, sorter=isort)]
    values = np.asarray(fringe, dtype='float64')[index]
    if mode == 'abs':
        priority = np.abs(values)
    elif mode == 'max':
        priority = values.copy()
    else:  # 'min'
        priority = -values
    inan = ~np.isfinite(priority)
    if inan.all():
        return None
    priority[inan] = priority[~inan].min() - 1.
    return priority


def create_label_hierarchy_actor(points: vtkUnstructuredGrid | vtkPolyData,
                                 label_size: float=10.0,
                                 priority: Optional[np.ndarray]=None,
                                 target_label_count: int=100,
                                 use_depth_buffer: bool=False,
                                 label_array_name: Optional[str]=None) -> vtkActor2D:
    """
    Creates a single decluttered label actor for the point scalars
    (e.g., node/element ids)

    Parameters
    ----------
    points : vtkUnstructuredGrid / vtkPolyData
        the label anchor points; the point scalars (int or float) are the labels
        (or the ``label_array_name`` point array)
    label_size : float; default=10.0
        the font size
    priority : (npoints, ) float np.ndarray; default=None
        higher priority labels are placed first when labels overlap
        (see ``get_label_priority``); None: equal priority
    target_label_count : int; default=100
        the rough number of labels per octree node; higher shows more labels
        at once (denser, more overlap checks)
    use_depth_buffer : bool; default=False
        hide labels that are behind rendered geometry
    label_array_name : str; default=None
        the point array with the labels (e.g., a vtkStringArray);
        None: use the point scalars

    Returns
    -------
    label_actor : vtkActor2D
        one actor for all the labels

    Notes
    -----
    Unlike vtkLabeledDataMapper (draws every label every frame), the labels
    are put in an octree and only the ones that fit on the screen without
    overlapping are drawn; more appear as you zoom in.  You can't force a
    specific label to show.  100k labels: ~0.6 s to build, ~0.1 s per frame.

    The priority also picks which labels go in the coarse octree levels, so
    zoomed out, the high priority labels are the ones you see.

    The depth buffer test is off by default because labels anchored on a
    surface (nodes, shell centroids) can z-fight with it and flicker.
    """
    point_data: vtkPointData = points.GetPointData()
    if label_array_name is None:
        scalars = point_data.GetScalars()
        assert scalars is not None, 'the label points need scalars'
        if scalars.GetName() is None:
            scalars.SetName('labels')
        label_array_name = scalars.GetName()
    else:
        assert point_data.GetAbstractArray(label_array_name) is not None, label_array_name

    hierarchy = vtkPointSetToLabelHierarchy()
    hierarchy.SetInputData(points)
    hierarchy.SetLabelArrayName(label_array_name)
    if priority is not None:
        assert len(priority) == points.GetNumberOfPoints(), (
            f'npriority={len(priority)}; npoints={points.GetNumberOfPoints()}')
        priority_array = numpy_to_vtk(np.asarray(priority, dtype='float64'), deep=1)
        priority_array.SetName('label_priority')
        point_data.AddArray(priority_array)
        hierarchy.SetPriorityArrayName('label_priority')
    hierarchy.SetTargetLabelCount(target_label_count)
    text_prop = hierarchy.GetTextProperty()
    text_prop.SetFontSize(int(label_size))
    text_prop.ShadowOn()

    label_mapper = vtkLabelPlacementMapper()
    label_mapper.SetInputConnection(hierarchy.GetOutputPort())
    label_mapper.SetUseDepthBuffer(use_depth_buffer)

    label_actor = vtkActor2D()
    label_actor.SetMapper(label_mapper)
    return label_actor


def create_cell_label_actor(actor: vtkLODActor, rend: vtkRenderer,
                            label_size: float,
                            gui: Optional[MainWindow]=None) -> vtkActor2D:
    """
    Creates one decluttered label actor for the element ids, which are the
    cell scalars of the highlighted element actor

    gui : MainWindow; default=None
        prioritize the labels by the active fringe result (see
        ``get_label_priority``); None: equal priority
    """
    mapper = actor.GetMapper()
    mygrid = mapper.GetInput()

    # cell scalars (element ids) -> point scalars at the centroids
    cell_centers = vtkCellCenters()
    cell_centers.SetInputData(mygrid)
    cell_centers.Update()
    centers = cell_centers.GetOutput()
    priority = None
    if gui is not None:
        eids = vtk_to_numpy(centers.GetPointData().GetScalars())
        priority = get_label_priority(gui, eids, 'centroid')
    label_actor = create_label_hierarchy_actor(
        centers, label_size=label_size, priority=priority)
    return label_actor


def create_node_label_actor(actor: vtkLODActor, rend: vtkRenderer,
                            label_size: float,
                            gui: Optional[MainWindow]=None) -> vtkActor2D:
    """
    Creates one decluttered label actor for the node ids, which are the
    point scalars of the highlighted node actor

    gui : MainWindow; default=None
        prioritize the labels by the active fringe result (see
        ``get_label_priority``); None: equal priority
    """
    mapper = actor.GetMapper()
    mygrid = mapper.GetInput()
    priority = None
    if gui is not None:
        nids = vtk_to_numpy(mygrid.GetPointData().GetScalars())
        priority = get_label_priority(gui, nids, 'node')
    label_actor = create_label_hierarchy_actor(
        mygrid, label_size=label_size, priority=priority)
    return label_actor


def create_highlighted_ugrids(gui, grid: vtkUnstructuredGrid,
                              all_nodes=None, nodes=None, set_node_scalars: bool=True,
                              all_elements=None, elements=None, set_element_scalars: bool=True,
                              ) -> tuple[Optional[vtkUnstructuredGrid],
                                         Optional[vtkUnstructuredGrid]]:
    """
    Creates nodes & element highlighted objects

    Parameters
    ----------
    all_nodes / all_elements : None / (n,) np.ndarray
       all the nodes/elements
    nodes / elements : None / (n,) np.ndarray
       the subset of nodes/elements
    set_node_scalars / set_element_scalars : bool; default=True
        sets the node/element result because ???



    """
    ugrids = []
    nnodes = 0
    nelements = 0
    if nodes is not None:
        nnodes = len(nodes)
        assert len(all_nodes) >= nnodes

    if elements is not None:
        nelements = len(elements)
        assert len(all_elements) >= nelements
    assert nnodes + nelements > 0

    ugrid_node = None
    ugrid_element = None
    if nnodes:
        point_ids = index_of(all_nodes, nodes, name='node')
        point_data: vtkPoints = grid.GetPoints()
        output_data: vtkDataArray = point_data.GetData()
        points_array = vtk_to_numpy(output_data)  # yeah!

        point_array2 = points_array[point_ids, :]
        points2: vtkPoints = numpy_to_vtk_points(point_array2)

        ugrid = create_unstructured_point_grid(points2, nnodes)
        if set_node_scalars:
            point_ids_array: vtkDataArray = numpy_to_vtk(nodes)
            point_data2: vtkPointData = ugrid.GetPointData()
            point_data2.SetScalars(point_ids_array)
        ugrid_node = ugrid

    if nelements:
        cell_ids = index_of(all_elements, elements, name='element')

        selection_node = create_vtk_selection_node_by_cell_ids(cell_ids)
        ugrid = extract_selection_node_from_grid_to_ugrid(grid, selection_node)
        if set_element_scalars:
            element_ids_array: vtkDataArray = numpy_to_vtk(elements)
            point_data: vtkPointData = ugrid.GetPointData()
            cell_data: vtkCellData = ugrid.GetCellData()
            point_data.SetScalars(None)
            cell_data.SetScalars(element_ids_array)
        ugrid_element = ugrid
    return ugrid_node, ugrid_element


def create_highlighted_actors(gui, grid: vtkUnstructuredGrid,
                              all_nodes=None, nodes=None, set_node_scalars: bool=True,
                              all_elements=None, elements=None, set_element_scalars: bool=True,
                              add_actors: bool=False) -> list[vtkLODActor]:
    actors = []
    ugrid_node, ugrid_element = create_highlighted_ugrids(
        gui, grid,
        all_nodes=all_nodes, nodes=nodes, set_node_scalars=set_node_scalars,
        all_elements=all_elements, elements=elements, set_element_scalars=set_element_scalars)

    if nodes is not None:
        actor = create_highlighted_actor(
            gui, ugrid_node, representation='points',
            add_actor=add_actors)
        actors.append(actor)

    if elements is not None:
        actor = create_highlighted_actor(
            gui, ugrid_element, representation='wire',
            add_actor=add_actors)
        actors.append(actor)
    return actors


def create_highlighted_actors_old(gui, grid: vtkUnstructuredGrid,
                                  all_nodes=None, nodes=None, set_node_scalars: bool=True,
                                  all_elements=None, elements=None, set_element_scalars: bool=True,
                                  add_actors: bool=False) -> list[vtkLODActor]:
    """
    Creates nodes & element highlighted objects

    Parameters
    ----------
    all_nodes / all_elements : None / (n,) np.ndarray
       all the nodes/elements
    nodes / elements : None / (n,) np.ndarray
       the subset of nodes/elements
    set_node_scalars / set_element_scalars : bool; default=True
        sets the node/element result because ???
    add_actors : bool; default=True
        adds the actors to the renderer

    """
    actors = []
    nnodes = 0
    nelements = 0
    if nodes is not None:
        nnodes = len(nodes)
        assert len(all_nodes) >= nnodes

    if elements is not None:
        nelements = len(elements)
        assert len(all_elements) >= nelements
    assert nnodes + nelements > 0

    if nnodes:
        point_ids = index_of(all_nodes, nodes, name='node')
        point_data: vtkPoints = grid.GetPoints()
        output_data = point_data.GetData()
        points_array = vtk_to_numpy(output_data)  # yeah!

        point_array2 = points_array[point_ids, :]
        points2: vtkPoints = numpy_to_vtk_points(point_array2)

        ugrid = create_unstructured_point_grid(points2, nnodes)
        if set_node_scalars:
            point_ids_array: vtkDataArray = numpy_to_vtk(nodes)
            point_data: vtkPointData = ugrid.GetPointData()
            point_data.SetScalars(point_ids_array)
        actor = create_highlighted_actor(
            gui, ugrid, representation='points',
            add_actor=add_actors)
        actors.append(actor)

    if nelements:
        cell_ids = index_of(all_elements, elements, name='element')

        selection_node = create_vtk_selection_node_by_cell_ids(cell_ids)
        ugrid = extract_selection_node_from_grid_to_ugrid(grid, selection_node)
        if set_element_scalars:
            element_ids_array: vtkDataArray = numpy_to_vtk(elements)
            point_data: vtkPointData = ugrid.GetPointData()
            cell_data: vtkCellData = ugrid.GetCellData()
            point_data.SetScalars(None)
            cell_data.SetScalars(element_ids_array)
        actor = create_highlighted_actor(gui, ugrid, representation='wire',
                                         add_actor=add_actors)
        actors.append(actor)
    return actors


def create_highlighted_actor(gui: MainWindow, ugrid: vtkUnstructuredGrid,
                             representation: str='wire',
                             add_actor: bool=True) -> vtkLODActor:
    """creates a highlighted actor given a vtkUnstructuredGrid"""
    actor = vtkLODActor()
    mapper = vtkDataSetMapper()
    mapper.SetInputData(ugrid)
    # don't use a single color; makes setting prop values work
    mapper.ScalarVisibilityOff()
    actor.SetMapper(mapper)
    actor.SetPickable(0)

    settings: Settings = gui.settings
    prop = actor.GetProperty()
    prop.SetColor(settings.highlight_color)
    prop.SetOpacity(settings.highlight_opacity)
    if representation == 'surface':
        pass
    elif representation == 'points':
        prop.SetRepresentationToPoints()
        prop.RenderPointsAsSpheresOn()
        prop.SetLighting(False)
        #prop.SetInterpolationToFlat()
        prop.SetPointSize(settings.highlight_point_size)
    elif representation == 'wire':
        prop.SetRepresentationToWireframe()
        prop.SetLineWidth(settings.highlight_line_width)
    else:  # pragma: no cover
        raise NotImplementedError(f'representation={representation!r} and must be [points, wire, surface]')

    if add_actor:
        gui.rend.AddActor(actor)
    return actor
