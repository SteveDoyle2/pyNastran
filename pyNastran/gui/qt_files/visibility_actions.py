"""
Element show/hide actions shared by the Area Pick popup, the Model Browser,
and the Go To ID dialog.

defines:
 - VisibilityActions
 - parse_id_string(ids_str)

The actions compose: hiding elements hides them from what's currently shown
(not from the whole model), so an area-pick hide, a Model Browser uncheck,
and a group can be combined.
"""
from __future__ import annotations
import re
from typing import Optional, TYPE_CHECKING

import numpy as np

from pyNastran.bdf.patran_utils.colon_syntax import parse_patran_syntax
from pyNastran.gui.menus.groups_modify.groups_modify import Group
from pyNastran.gui.utils.vtk.vtk_utils import get_cell_point_ids
from pyNastran.gui.vtk_util import vtk_to_numpy
from pyNastran.gui.headless_draw import highlight_ids
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

#: the highlight set name of the Go To ID labels
GOTO_HIGHLIGHT_NAME = 'goto_id'
#: Nastran 'THRU'/'BY' -> Patran ':'
THRU_REGEX = re.compile(r'\s*\b(THRU|BY)\b\s*', re.IGNORECASE)


def parse_id_string(ids_str: str) -> np.ndarray:
    """
    Parses a list of ids in Patran or Nastran syntax.

    Parameters
    ----------
    ids_str : str
        '1 5:8 10:20:5', '1, 5 THRU 8, 10 THRU 20 BY 5'

    Returns
    -------
    ids : (n, ) int ndarray
        the sorted unique ids

    Raises
    ------
    ValueError
        an empty or bad string
    """
    ids_str = THRU_REGEX.sub(':', ids_str.replace(',', ' ')).strip()
    if not ids_str:
        raise ValueError('no ids were given')
    try:
        ids = parse_patran_syntax(ids_str)
    except (ValueError, IndexError, SyntaxError) as error:
        raise ValueError(f'cannot parse ids={ids_str!r}; {error}')
    return np.unique(np.asarray(ids, dtype='int64'))


class VisibilityActions:
    """Shows/hides elements of the main model and creates groups from them"""
    def __init__(self, gui: MainWindow):
        self.gui: MainWindow = gui
        #: the elements of the last area pick (for the popup menu actions)
        self.last_picked_element_ids = np.zeros(0, dtype='int64')
        #: the number of 'Picked N' groups made so far
        self._npicked_groups = 0

    # ------------------------------------------------------------------
    # shown cells
    def get_shown_cells(self) -> np.ndarray:
        """
        Gets the shown cells (0-based) of the main model

        Returns
        -------
        icells : (n, ) int ndarray
            sorted; every cell when nothing is hidden; empty when no
            model is loaded
        """
        gui = self.gui
        if gui.element_ids is None:
            return np.zeros(0, dtype='int64')
        nelements = len(gui.element_ids)
        mask_key = (id(gui.grid), gui.nelements)
        if (gui._mask_ids is None or gui._mask_key != mask_key or
                gui.grid_selected is gui.grid):
            return np.arange(nelements, dtype='int64')
        return np.unique(gui._mask_ids)

    def show_cells(self, icells: np.ndarray) -> None:
        """
        Shows only the specified cells (0-based) of the main model

        The CFD Regions and Clipping menus' hidden cells stay hidden, and
        the Model Browser check boxes are updated.
        """
        gui = self.gui
        icells = np.unique(np.asarray(icells, dtype='int64'))
        cfd_regions = gui.cfd_regions_obj
        if cfd_regions is not None:
            icells = cfd_regions.filter_ids_to_show(icells)
        icells = gui.clipping_obj.filter_ids_to_show(icells)
        gui.show_ids_mask(icells)
        gui.model_browser_obj.refresh()

    def _element_ids_to_cells(self, element_ids: np.ndarray) -> np.ndarray:
        """element ids -> 0-based cells; ids not in the model are skipped"""
        return np.flatnonzero(np.isin(self.gui.element_ids, element_ids))

    # ------------------------------------------------------------------
    # element actions
    def hide_elements(self, element_ids: np.ndarray) -> None:
        """hides the elements; the hidden elements stay hidden"""
        icells = self._element_ids_to_cells(element_ids)
        shown = np.setdiff1d(self.get_shown_cells(), icells)
        self.show_cells(shown)
        self.gui.log_command(f'self.visibility_actions.hide_elements({_ids_str(element_ids)})')

    def show_elements(self, element_ids: np.ndarray) -> None:
        """shows the elements in addition to the shown elements"""
        icells = self._element_ids_to_cells(element_ids)
        shown = np.union1d(self.get_shown_cells(), icells)
        self.show_cells(shown)
        self.gui.log_command(f'self.visibility_actions.show_elements({_ids_str(element_ids)})')

    def isolate_elements(self, element_ids: np.ndarray) -> None:
        """shows only the elements"""
        icells = self._element_ids_to_cells(element_ids)
        if len(icells) == 0:
            self.gui.log_error('none of the elements are in the model; not isolating')
            return
        self.show_cells(icells)
        self.gui.log_command(f'self.visibility_actions.isolate_elements({_ids_str(element_ids)})')

    def show_all_elements(self) -> None:
        """shows every element (except the CFD Regions/Clipping hidden ones)"""
        gui = self.gui
        if gui.element_ids is None:
            gui.log_error('Show All Elements: no model is loaded')
            return
        self.show_cells(np.arange(len(gui.element_ids)))
        if 'main' in gui.groups:
            gui.group_active = 'main'
        gui.log_command('self.visibility_actions.show_all_elements()')

    def create_group_from_elements(self, element_ids: np.ndarray,
                                   name: Optional[str]=None) -> Optional[Group]:
        """
        Creates an editable group from elements (e.g., an area pick)

        Parameters
        ----------
        element_ids : (n, ) int ndarray
            the elements; ids not in the model are skipped
        name : str; default=None
            None: 'Picked 1', 'Picked 2', ...

        Returns
        -------
        group : Group or None
            None if none of the elements are in the model
        """
        gui = self.gui
        if 'main' not in gui.groups:
            gui.log_error('Cannot create a group as there is no main geometry')
            return None
        icells = self._element_ids_to_cells(element_ids)
        if len(icells) == 0:
            gui.log_error('none of the elements are in the model; no group was created')
            return None
        if name is None:
            while True:
                self._npicked_groups += 1
                name = f'Picked {self._npicked_groups}'
                if name not in gui.groups:
                    break
        name = ' '.join(name.split())

        main_group = gui.groups['main']
        group = Group(name, '', main_group.elements_pound,
                      '', main_group.nodes_pound, editable=True)
        group.element_ids = np.asarray(gui.element_ids)[icells]
        group.node_ids = np.asarray(gui.node_ids)[get_cell_point_ids(gui.grid, icells)]
        gui.groups[name] = group
        gui.log_info(f'created group={name!r} with {len(icells)} elements')
        gui.log_command(f'self.visibility_actions.create_group_from_elements('
                        f'{_ids_str(element_ids)}, name={name!r})')
        return group

    # ------------------------------------------------------------------
    # go to id
    def goto_ids(self, ids: np.ndarray, kind: str='element',
                 show_hidden: bool=True) -> np.ndarray:
        """
        Highlights/labels nodes or elements and centers the view on them

        Parameters
        ----------
        ids : (n, ) int ndarray
            the node/element ids
        kind : str; default='element'
            'node' or 'element'
        show_hidden : bool; default=True
            show the hidden elements (so a hidden element can be found)

        Returns
        -------
        found_ids : (nfound, ) int ndarray
            the ids that are in the model; the rest are logged

        Notes
        -----
        The previous Go To highlight is removed.  The focal point is moved
        to the center of the ids; the zoom isn't changed.
        """
        assert kind in {'node', 'element'}, f'kind={kind!r}'
        gui = self.gui
        ids = np.unique(np.asarray(ids, dtype='int64'))
        all_ids = gui.node_ids if kind == 'node' else gui.element_ids
        is_found = np.isin(all_ids, ids)
        index = np.flatnonzero(is_found)
        found_ids = np.unique(np.asarray(all_ids)[index])
        missing = np.setdiff1d(ids, found_ids)
        if len(missing):
            gui.log_warning(f'{len(missing)} {kind}s are not in the model: '
                            f'{missing[:20].tolist()}{" ..." if len(missing) > 20 else ""}')
        gui.mark_actions.clear_highlight(GOTO_HIGHLIGHT_NAME)
        if len(found_ids) == 0:
            gui.log_error(f'none of the {kind}s are in the model')
            return found_ids

        xyz = vtk_to_numpy(gui.grid.GetPoints().GetData())
        if kind == 'node':
            ipoints = index
            highlight_ids(gui, node_ids=found_ids, name=GOTO_HIGHLIGHT_NAME)
        else:
            if show_hidden:
                hidden = np.setdiff1d(index, self.get_shown_cells())
                if len(hidden):
                    self.show_cells(np.union1d(self.get_shown_cells(), hidden))
            ipoints = get_cell_point_ids(gui.grid, index)
            highlight_ids(gui, element_ids=found_ids, name=GOTO_HIGHLIGHT_NAME)

        center = xyz[ipoints, :].mean(axis=0)
        gui.view_actions.set_focal_point(center, render=False)
        gui.vtk_interactor.Render()
        gui.log_command(f'self.visibility_actions.goto_ids({_ids_str(found_ids)}, kind={kind!r})')
        return found_ids


def _ids_str(ids: np.ndarray) -> str:
    """
    A python list of ids for log_command

    More than 20 ids are written as 'ids' (the full list would flood the
    log), so that command can't be replayed as-is.
    """
    ids = np.asarray(ids).ravel().tolist()
    if len(ids) > 20:
        return 'ids'
    return str(ids)
