from __future__ import annotations
import traceback
from typing import TYPE_CHECKING
import numpy as np

from pyNastran.gui.menus.groups_modify.groups_modify import Group
from pyNastran.converters.nastran.gui.element_groups import (
    get_element_groups, get_model_group_element_groups, get_group_node_ids)
if TYPE_CHECKING:
    from pyNastran.bdf.bdf import BDF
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
        try:
            #self.scalar_bar.title
            case_key = gui.case_keys[gui.icase] # int for object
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
            model = gui.models['main']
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
        ures = np.unique(result)
        ngroups = len(ures)
        if ngroups > nlimit:
            gui.log.error(f'not creating result; {ngroups:d} new groups would be created; '
                          f'increase nlimit={nlimit:d} if you really want to')
            return 0

        for uresi in ures:
            ids = np.where(uresi == result)[0]
            eidsi = eids[ids]
            nidsi = get_group_node_ids(model, eidsi)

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

    def create_groups_by_model_group(self, model: BDF) -> int:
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
        groups = get_model_group_element_groups(model, element_ids, pids, mids, gui.log)
        ngroups = self._add_element_groups(model, groups)
        gui.log_command(f'# created {ngroups:d} groups = {list(groups)}\n'
                        f'ngroups = self.create_groups_by_model_group()')
        return ngroups

    def create_groups_by_nastran_model(self, model: BDF,
                                       reset: bool=True) -> int:
        """
        Creates the groups a Nastran deck defines; called when it's loaded.

         - one per property: 'PID 2 PSHELL: skin'
         - one per material: 'MID 1 MAT1: Al_7075_T73'
         - one per ``$ group:`` comment

        The text after the colon is the Femap title (``$ Femap Property 2 :
        skin``), if there is one.

        Parameters
        ----------
        model : BDF
            the model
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
        groups = get_element_groups(model, element_ids, pids, mids, gui.log)
        ngroups = self._add_element_groups(model, groups)
        gui.log_info(f'created {ngroups:d} property/material/model groups')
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
            every 'MaterialID' result (PSHELL MID1-4, PCOMP plies, ...)
            side by side; 0 is no material

        Notes
        -----
        Masked ids (mask_value=0) come back from the results as NaN floats.
        """
        gui = self.gui
        element_ids = np.asarray(gui.element_ids)
        nelements = len(element_ids)
        pids_list = self._find_fringes_by_name('PropertyID', nelements)
        mids_list = self._find_fringes_by_name('MaterialID', nelements)
        pids = pids_list[0] if pids_list else np.zeros(nelements, dtype='int64')
        mids = (np.column_stack(mids_list) if mids_list
                else np.zeros((nelements, 0), dtype='int64'))
        return element_ids, pids, mids

    def _find_fringes_by_name(self, name: str, nelements: int) -> list[np.ndarray]:
        """Gets every centroidal int result called ``name`` (NaN -> 0)."""
        fringes = []
        for obj, (i, res_name) in self.gui.result_cases.values():
            if res_name != name:
                continue
            fringe, unused_vector = obj.get_fringe_vector_result(i, res_name)
            if fringe is None or len(fringe) != nelements:
                continue
            fringes.append(np.nan_to_num(fringe, nan=0.).astype('int64'))
        return fringes

    def _add_element_groups(self, model: BDF,
                            groups: dict[str, np.ndarray]) -> int:
        """Adds element groups (name -> eids) to ``gui.groups``."""
        gui = self.gui
        main_group = gui.groups['main']
        for name, eids in groups.items():
            group = Group(
                name,
                '', main_group.elements_pound,
                '', main_group.nodes_pound,
                editable=True)
            group.element_ids = eids
            group.node_ids = get_group_node_ids(model, eids)
            gui.groups[name] = group
        return len(groups)
