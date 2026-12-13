"""tests the automatic Nastran element groups (no vtk)"""
import unittest

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf_interface.model_group import ModelGroup
from pyNastran.converters.nastran.gui.element_groups import (
    get_element_groups, UNGROUPED_NAME)


class TestElementGroups(unittest.TestCase):
    def test_ungrouped_elements(self):
        """
        Tests the 'Ungrouped Elements' group (exact 0-based indices)

         - unnamed properties/materials still get groups ('PID 1', 'MID 7 MAT1')
         - elements with no property/material/'$ group:' group (pid=0 and
           mid=0, e.g., CONM2/CELAS2) go into 'Ungrouped Elements'
         - nothing ungrouped -> no group
         - everything ungrouped -> no group (it'd be the 'main' group)
         - a '$ group:' takes its elements out of the ungrouped ones
         - a '$ group:' named 'Ungrouped Elements' keeps its name; the
           automatic one is renamed
        """
        log = SimpleLogger(level='error')
        element_ids = np.array([10, 20, 30, 40, 50])
        pids = np.array([1, 1, 0, 2, 0])
        mids = np.array([[7], [7], [0], [0], [0]])
        groups = get_element_groups(element_ids, pids, mids,
                                    property_names={2: 'PSHELL'}, material_names={7: 'MAT1'},
                                    model_groups={}, log=log)
        self.assertEqual(list(groups), ['PID 1', 'PID 2 PSHELL', 'MID 7 MAT1', UNGROUPED_NAME])
        np.testing.assert_array_equal(groups[UNGROUPED_NAME], [2, 4])

        pids_all = np.array([1, 1, 3, 2, 3])
        groups = get_element_groups(element_ids, pids_all, mids, {}, {}, {}, log)
        self.assertNotIn(UNGROUPED_NAME, groups)

        zeros = np.zeros(5, dtype='int64')
        groups = get_element_groups(element_ids, zeros, zeros[:, np.newaxis], {}, {}, {}, log)
        self.assertEqual(groups, {})

        # a '$ group:' takes its elements out of the ungrouped ones
        model_groups = {'masses': ModelGroup('masses', elements=[(30, 30, 1)])}
        groups = get_element_groups(element_ids, pids, mids, {}, {}, model_groups, log)
        np.testing.assert_array_equal(groups['masses'], [2])
        np.testing.assert_array_equal(groups[UNGROUPED_NAME], [4])

        # a '$ group:' with the same name keeps it
        model_groups = {UNGROUPED_NAME: ModelGroup(UNGROUPED_NAME, elements=[(10, 10, 1)])}
        groups = get_element_groups(element_ids, pids, mids, {}, {}, model_groups, log)
        np.testing.assert_array_equal(groups[UNGROUPED_NAME], [0])
        np.testing.assert_array_equal(groups[UNGROUPED_NAME + ' (group)'], [2, 4])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
