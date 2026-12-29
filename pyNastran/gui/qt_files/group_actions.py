from __future__ import annotations
import traceback
from typing import Any, Callable, Iterable, TYPE_CHECKING
import numpy as np

from pyNastran.gui.menus.groups_modify.groups_modify import Group
from pyNastran.gui.utils.group_utils import resolve_group_spec
from pyNastran.gui.utils.vtk.vtk_utils import (
    vtk_to_numpy, get_cell_point_ids, get_cell_point_ids_from_arrays)
from pyNastran.converters.nastran.gui.element_groups import (
    get_element_groups, get_element_groups_and_categories,
    get_model_group_element_groups, is_material_result_name,
    get_model_browser_categories)
if TYPE_CHECKING:
    from pyNastran.bdf.bdf_interface.model_group import ModelGroup
    from pyNastran.gui.main_window import MainWindow

class GroupActions:
    def __init__(self, gui: MainWindow):
        self.gui: MainWindow = gui

    def create_groups_by_visible_result(self, nlimit: int=50) -> int:
        """
        Creates group by the active result

        This should really only be called for integer results < 50-ish.
        """
        gui: MainWindow = self.gui
        log = gui.log
        ngroups = 0
        if gui.icase not in gui.result_cases:
            # icase=-1 when no result is active (e.g., right after loading)
            log.error(f'not creating groups; no active result (icase={gui.icase})')
            return ngroups
        try:
            #self.scalar_bar.title
            case_key = gui.icase # int for object
            obj, (i, res_name) = gui.result_cases[case_key]
            default_title = obj.get_default_legend_title(i, res_name)
            location = obj.get_location(i, res_name)
            if obj.data_format != '%i':
                log.error(f'not creating result={res_name!r}; must be an integer result')
                return 0
            if location != 'centroid':
                log.error(f'not creating result={res_name!r}; must be a centroidal result')
                return 0

            word = default_title
            prefix = default_title
            ngroups = self._create_groups_by_name(word, prefix, nlimit=nlimit)
            gui.log_command('self.create_groups_by_visible_result()'
                                 f' # created {ngroups:d} groups for result_name={res_name!r}')
        except Exception as error:
            gui.log_error('\n' + ''.join(traceback.format_stack()))
            #traceback.print_exc(file=self.log_error)
            gui.log_error(str(error))
            if gui.IS_GUI_TESTING:
                raise
        return ngroups

    def create_groups_by_property_id(self, nlimit: int=500) -> None:
        """
        Creates a group for each Property ID.

        As this is somewhat Nastran specific,
        create_groups_by_visible_result exists as well.
        """
        self._create_groups_by_name('PropertyID', 'property', nlimit=nlimit)
        self.gui.log_command('self.create_groups_by_property_id()')

    def _create_groups_by_name(self, name: str, prefix: str,
                               nlimit: int=500) -> int:
        """
        Helper method for `create_groups_by_visible_result` and
        `create_groups_by_property_id`
        """
        #eids = self.find_result_by_name('ElementID', restype='fringe')
        #elements_pound = eids.max()
        gui: MainWindow = self.gui
        log = gui.log
        try:
            group = gui.groups['main']
        except Exception as error:  # pragma: no cover
            log.error('Cannot create groups as there is no main geometry')
            log.error(str(error))
            if gui.IS_GUI_TESTING:
                raise
            return 0

        try:
            # the result order; group.element_ids is a sorted copy
            eids = np.asarray(gui.element_ids)
            elements_pound = group.elements_pound
            nodes_pound = group.nodes_pound
        except Exception as error:  # pragma: no cover
            log.error('Cannot create groups as there are no elements in the model')
            log.error(str(error))
            if gui.IS_GUI_TESTING:
                raise
            return 0

        result = gui.find_result_by_name(name, restype='fringe')
        order = np.argsort(result, kind='mergesort')
        sorted_res = result[order]
        ures, splits = np.unique(sorted_res, return_index=True)
        ngroups = len(ures)
        if ngroups > nlimit:
            gui.log.error(f'not creating result; {ngroups:d} new groups would be created; '
                          f'increase nlimit={nlimit:d} if you really want to')
            return 0

        node_ids = np.asarray(gui.node_ids)
        cells = gui.grid.GetCells()
        offsets = vtk_to_numpy(cells.GetOffsetsArray())
        connectivity = vtk_to_numpy(cells.GetConnectivityArray())
        ends = np.append(splits[1:], len(sorted_res))
        for uresi, s, e in zip(ures, splits.tolist(), ends.tolist()):
            ids = order[s:e]
            eidsi = eids[ids]
            nidsi = node_ids[get_cell_point_ids_from_arrays(offsets, connectivity, ids)]

            name = f'{prefix} {uresi}'
            element_str = ''
            node_str = ''
            group = Group(
                name,
                element_str, elements_pound,
                node_str, nodes_pound,
                editable=True)
            group.element_ids = eidsi
            group.node_ids = nidsi
            gui.log_info(f'creating group={name!r}')
            gui.groups[name] = group
        return ngroups

    def create_groups_by_model_group(self, model_groups: dict[str, ModelGroup]) -> int:
        """
        Creates a group for each ``$ group:`` comment (``model.model_groups``).

        A group's elements are its ``elements`` plus the elements of its
        ``properties``/``materials``; ids not in the model are dropped with a
        warning.  Node-only groups are skipped.
        """
        gui = self.gui
        if 'main' not in gui.groups:
            gui.log.error('Cannot create groups as there is no main geometry')
            return 0
        element_ids, pids, mids = self._get_element_property_material_ids()
        groups = get_model_group_element_groups(element_ids, pids, mids, model_groups, gui.log)
        ngroups = self._add_element_groups(groups)
        gui.log_command(f'# created {ngroups:d} groups = {list(groups)}\n'
                        f'ngroups = self.create_groups_by_model_group()')
        return ngroups

    def create_groups_by_nastran_model(self, property_names: dict[int, str],
                                       material_names: dict[int, str],
                                       model_groups: dict[str, ModelGroup],
                                       reset: bool=True) -> int:
        """
        Creates the groups a Nastran deck defines; called when it's loaded.

         - one per property: 'PID 2 PSHELL: skin'
         - one per material: 'MID 1 MAT1: Al_7075_T73'
         - one per ``$ group:`` comment

        The Model Browser's Property/Material/Model Group categories are
        set too.

        The elements come from the loaded property/material id results, so
        this works for any loader that makes them (BDF, vectorized BDF).

        Parameters
        ----------
        property_names / material_names : dict[int, str]
            id -> 'PSHELL: skin' (card type and Femap title)
        model_groups : dict[str, ModelGroup]
            the ``$ group:`` comments (``model.model_groups``)
        reset : bool; default=True
            remove the groups other than 'main' first; they're from the
            previous model

        """
        gui = self.gui
        main_group = gui.groups.get('main')
        if main_group is None:
            return 0
        if reset:
            gui.groups = {'main': main_group}
        element_ids, pids, mids = self._get_element_property_material_ids()
        groups, categories = get_element_groups_and_categories(
            element_ids, pids, mids,
            property_names, material_names, model_groups, gui.log)
        ngroups = self._add_element_groups(groups)
        gui.log_info(f'created {ngroups:d} property/material/model groups')
        gui.model_browser_obj.set_categories(categories)
        return ngroups

    def _get_element_property_material_ids(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the element -> property/material maps from the loaded results.

        Returns
        -------
        element_ids : (nelements, ) int ndarray
            ``gui.element_ids`` (the result order; not sorted)
        pids : (nelements, ) int ndarray
            the 'PropertyID' result; 0 if there isn't one
        mids : (nelements, nlayers) int ndarray
            every material id result (``is_material_result_name``)
            side by side; 0 is no material

        Notes
        -----
        Masked ids (mask_value=0 or -1) come back from the results as NaN
        floats; they become 0.
        """
        gui = self.gui
        element_ids = np.asarray(gui.element_ids)
        nelements = len(element_ids)
        pids_list = self._find_fringes(lambda name: name == 'PropertyID', nelements)
        mids_list = self._find_fringes(is_material_result_name, nelements)
        pids = pids_list[0] if pids_list else np.zeros(nelements, dtype='int64')
        mids = (np.column_stack(mids_list) if mids_list
                else np.zeros((nelements, 0), dtype='int64'))
        return element_ids, pids, mids

    def _find_fringes(self, is_name: Callable[[str], bool],
                      nelements: int) -> list[np.ndarray]:
        """Gets every centroidal int result whose name passes ``is_name`` (NaN -> 0)."""
        fringes = []
        for obj, (i, res_name) in self.gui.result_cases.values():
            if not isinstance(res_name, str) or not is_name(res_name):
                continue
            fringe, unused_vector = obj.get_fringe_vector_result(i, res_name)
            if fringe is None or len(fringe) != nelements:
                continue
            fringes.append(np.nan_to_num(fringe, nan=0.).astype('int64'))
        return fringes

    def _add_element_groups(self, groups: dict[str, np.ndarray]) -> int:
        """Adds element groups (name -> 0-based element indices) to ``gui.groups``."""
        gui = self.gui
        main_group = gui.groups['main']
        element_ids = np.asarray(gui.element_ids)
        node_ids = np.asarray(gui.node_ids)
        cells = gui.grid.GetCells()
        offsets = vtk_to_numpy(cells.GetOffsetsArray())
        connectivity = vtk_to_numpy(cells.GetConnectivityArray())
        for name, ielements in groups.items():
            group = Group(
                name,
                '', main_group.elements_pound,
                '', main_group.nodes_pound,
                editable=True)
            group.element_ids = element_ids[ielements]
            group.node_ids = node_ids[get_cell_point_ids_from_arrays(offsets, connectivity, ielements)]
            gui.groups[name] = group
        return len(groups)

    def create_group_from_spec(self, name: str, spec: dict[str, Any]) -> Group:
        """
        Creates and registers a ``Group`` in ``gui.groups[name]`` from a
        group specification dict (see ``group_utils.resolve_group_spec``).

        Parameters
        ----------
        name : str
            name of the new group
        spec : dict
            group specification using keys from ``group_utils.GROUP_KEYS``

        Returns
        -------
        group : Group
            the created group
        """
        gui = self.gui
        main_group = gui.groups.get('main')
        if main_group is None:
            raise ValueError('Cannot create group as there is no main geometry')

        eids = resolve_group_spec(gui, spec)
        element_ids = np.asarray(gui.element_ids, dtype='int64')
        ielements = np.where(np.isin(element_ids, eids))[0]
        if len(ielements):
            node_ids = np.asarray(gui.node_ids, dtype='int64')
            cells = gui.grid.GetCells()
            offsets = vtk_to_numpy(cells.GetOffsetsArray())
            connectivity = vtk_to_numpy(cells.GetConnectivityArray())
            nids = node_ids[get_cell_point_ids_from_arrays(offsets, connectivity, ielements)]
            valid_eids = element_ids[ielements]
        else:
            valid_eids = np.zeros(0, dtype='int64')
            nids = np.zeros(0, dtype='int64')

        group = Group(
            name,
            '', main_group.elements_pound,
            '', main_group.nodes_pound,
            editable=True)
        group.element_ids = np.unique(valid_eids).astype('int64')
        group.node_ids = np.unique(nids).astype('int64')
        gui.groups[name] = group
        gui.log_info(f'creating group={name!r} ({len(group.element_ids)} elements)')
        return group

    def union_groups(self, names: Iterable[str], new_name: str) -> Group:
        """Creates ``new_name`` as the union of existing groups ``names``."""
        return self.create_group_from_spec(new_name, {'union': list(names)})

    def intersect_groups(self, names: Iterable[str], new_name: str) -> Group:
        """Creates ``new_name`` as the intersection of existing groups ``names``."""
        return self.create_group_from_spec(new_name, {'intersect': list(names)})

    def subtract_groups(self, base_name: str, remove_names: str | Iterable[str],
                        new_name: str) -> Group:
        """Creates ``new_name`` as ``base_name`` minus ``remove_names``."""
        removes = [remove_names] if isinstance(remove_names, str) else list(remove_names)
        return self.create_group_from_spec(
            new_name, {'subtract': {'base': base_name, 'remove': removes}})

    def invert_group(self, name: str, new_name: str) -> Group:
        """Creates ``new_name`` as the complement of ``name`` (``main - name``)."""
        return self.create_group_from_spec(new_name, {'invert': name})
