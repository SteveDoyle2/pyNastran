"""
defines:
 - get_visible_group_element_ids
 - update_group_actors

Draws each group with ``is_visible=True`` as its own actor with the
group's display properties (color, opacity, representation, line width,
point size).  The main actor hides those elements, so a transparent or
wireframe group isn't covered by (or z-fighting with) the main model.
"""
from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np

from vtkmodules.vtkCommonDataModel import vtkSelection
from vtkmodules.vtkFiltersExtraction import vtkExtractSelection
from vtkmodules.vtkRenderingCore import vtkDataSetMapper, vtkProperty
from vtkmodules.vtkRenderingLOD import vtkLODActor

from pyNastran.gui.utils.vtk.vtk_utils import create_vtk_selection_node_by_cell_ids
from pyNastran.gui.menus.groups_modify.groups import Group
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


def get_visible_group_element_ids(groups: dict[str, Group],
                                  exclude_name: str='') -> np.ndarray:
    """
    Gets the element ids of the groups drawn as their own actor

    Parameters
    ----------
    groups : dict[name, Group]
        the groups
    exclude_name : str; default=''
        a group to skip (e.g., the active group)

    Returns
    -------
    eids : (n, ) int ndarray
        the sorted, unique element ids
    """
    eids_list = [group.element_ids for name, group in groups.items()
                 if name not in ('main', exclude_name) and
                 isinstance(group, Group) and group.is_visible]
    if len(eids_list) == 0:
        return np.array([], dtype='int32')
    return np.unique(np.hstack(eids_list))


def update_group_actors(gui: MainWindow, render: bool=True) -> None:
    """
    Rebuilds the actors of the groups with ``is_visible=True``

    Notes
    -----
    The actors are live pipelines (gui.grid -> vtkExtractSelection ->
    mapper), so a deflected shape or a new fringe reaches them without a
    rebuild.  A use_fringe group's mapper mirrors gui.grid_mapper (lookup
    table, scalar visibility, interpolation) through a ModifiedEvent
    observer, as the fringe's lookup table object changes (e.g., the
    sampled vtkLookupTable for a NaN fringe; see ScalarBar.model_lookup_table).

    TODO: the group actors aren't pickable, so picking ignores them.
    """
    remove_group_actors(gui, render=False)
    grid = gui.grid
    all_eids = gui.element_ids
    if grid is None or all_eids is None or len(all_eids) == 0:
        if render:
            gui.Render()
        return

    for name, group in gui.groups.items():
        if name == 'main' or not isinstance(group, Group) or not group.is_visible:
            continue
        # element_ids may be unsorted (nastran3 orders them by card type)
        icells = np.flatnonzero(np.isin(all_eids, group.element_ids))
        # keep the Clipping/CFD Regions menus' hidden cells hidden
        cfd_regions = gui.cfd_regions_obj
        if cfd_regions is not None:
            icells = cfd_regions.filter_ids_to_show(icells)
        icells = gui.clipping_obj.filter_ids_to_show(icells)
        if len(icells) == 0:
            continue
        actor = _create_group_actor(grid, icells, group)
        gui.rend.AddActor(actor)
        gui.group_actors[name] = actor

    if any(gui.groups[name].use_fringe for name in gui.group_actors):
        sync_group_fringe(gui)
        gui.group_fringe_observer = gui.grid_mapper.AddObserver(
            'ModifiedEvent', lambda unused_obj, unused_event: sync_group_fringe(gui))
    if render:
        gui.Render()


def remove_group_actors(gui: MainWindow, render: bool=True) -> None:
    """removes all the group actors"""
    for actor in gui.group_actors.values():
        gui.rend.RemoveActor(actor)
    gui.group_actors = {}
    if gui.group_fringe_observer is not None:
        gui.grid_mapper.RemoveObserver(gui.group_fringe_observer)
        gui.group_fringe_observer = None
    if render:
        gui.Render()


def sync_group_fringe(gui: MainWindow) -> None:
    """copies the fringe settings of gui.grid_mapper to the use_fringe group mappers"""
    main_mapper = gui.grid_mapper
    for name, actor in gui.group_actors.items():
        group = gui.groups.get(name)
        if group is None or not group.use_fringe:
            continue
        mapper = actor.GetMapper()
        mapper.SetLookupTable(main_mapper.GetLookupTable())
        mapper.SetUseLookupTableScalarRange(main_mapper.GetUseLookupTableScalarRange())
        mapper.SetScalarRange(main_mapper.GetScalarRange())
        mapper.SetScalarVisibility(main_mapper.GetScalarVisibility())
        mapper.SetInterpolateScalarsBeforeMapping(
            main_mapper.GetInterpolateScalarsBeforeMapping())


def _create_group_actor(grid, icells: np.ndarray, group: Group) -> vtkLODActor:
    """creates an actor for a subset of the cells of grid"""
    selection_node = create_vtk_selection_node_by_cell_ids(icells.astype('int64'))
    selection = vtkSelection()
    selection.AddNode(selection_node)

    extract_selection = vtkExtractSelection()
    extract_selection.SetInputData(0, grid)
    extract_selection.SetInputData(1, selection)

    mapper = vtkDataSetMapper()
    mapper.SetInputConnection(extract_selection.GetOutputPort())
    mapper.ScalarVisibilityOff()

    actor = vtkLODActor()
    actor.SetMapper(mapper)
    actor.DragableOff()
    actor.SetPickable(0)
    apply_group_properties(actor.GetProperty(), group)
    return actor


def apply_group_properties(prop: vtkProperty, group: Group) -> None:
    """applies the group's display properties to a vtkProperty"""
    prop.SetColor(*group.color)
    prop.SetOpacity(group.opacity)
    prop.SetLineWidth(group.line_width)
    prop.SetPointSize(group.point_size)
    representation = group.representation
    if representation == 'surface':
        prop.SetRepresentationToSurface()
        prop.RenderPointsAsSpheresOff()
    elif representation == 'wire':
        prop.SetRepresentationToWireframe()
        prop.RenderPointsAsSpheresOff()
    elif representation == 'points':
        prop.SetRepresentationToPoints()
        prop.RenderPointsAsSpheresOn()
    else:  # pragma: no cover
        raise NotImplementedError(f'representation={representation!r} and must be [surface, wire, points]')
