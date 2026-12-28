"""
tests the Model Check menu (parts + coincident nodes) on a headless GUI
"""
import os
import tempfile
import unittest

import numpy as np

from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.menus.model_check.model_check import find_coincident_node_groups

#: plate A (eid 1, SPC on node 1) + plate C (eid 3, RBE2 to plate A's node 4)
#: and a free plate B (eid 2) whose nodes 11/14 are on top of A's nodes 2/3;
#: node 30 isn't on anything and node 31 only has a CONM2 (both free)
DECK = """SOL 101
CEND
SUBCASE 1
  SPC = 1
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
GRID,11,,1.,0.,0.
GRID,12,,2.,0.,0.
GRID,13,,2.,1.,0.
GRID,14,,1.,1.0001,0.
GRID,21,,0.,2.,0.
GRID,22,,1.,2.,0.
GRID,23,,1.,3.,0.
GRID,24,,0.,3.,0.
GRID,30,,5.,5.,0.
GRID,31,,6.,5.,0.
CONM2,200,31,,1.0
CQUAD4,1,1,1,2,3,4
CQUAD4,2,1,11,12,13,14
CQUAD4,3,1,21,22,23,24
RBE2,100,4,123456,21
SPC1,1,123456,1
PSHELL,1,1,0.1,1
MAT1,1,1.0e7,,0.3
ENDDATA
"""


class TestModelCheck(unittest.TestCase):
    def test_find_coincident_node_groups(self):
        """
        Tests find_coincident_node_groups (exact)

         - chained groups (a-b and b-c within tol, a-c not) are one group
         - tol is inclusive; tol=0 finds exact duplicates
         - fewer than 2 nodes -> []
        """
        xyz = np.array([[0., 0., 0.], [0.6, 0., 0.], [1.2, 0., 0.],
                        [5., 5., 5.], [5., 5., 5.], [9., 9., 9.]])
        node_ids = np.array([10, 20, 30, 40, 50, 60])
        groups = find_coincident_node_groups(xyz, node_ids, 0.6)
        self.assertEqual([group.tolist() for group in groups], [[10, 20, 30], [40, 50]])
        groups = find_coincident_node_groups(xyz, node_ids, 0.0)
        self.assertEqual([group.tolist() for group in groups], [[40, 50]])
        self.assertEqual(find_coincident_node_groups(xyz[:1], node_ids[:1], 1.0), [])

    def test_model_check_no_model_gui(self):
        """
        Tests the Model Check dialog with no model loaded (exact)

         - Find Parts/Coincident/Free Nodes log an error and find nothing
           (no crash on the None element_ids)
         - Model Check is in the Tools menu (not View) and Tools is enabled
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        self.assertIsNone(gui.element_ids)
        self.assertEqual(len(gui.visibility_actions.get_shown_cells()), 0)
        window = gui.model_check_obj.show_menu()
        self.assertEqual(window.on_find_parts(), [])
        self.assertEqual(window.on_find_coincident(), [])
        self.assertEqual(len(window.on_find_free()), 0)
        window.close()

        layout = gui.get_menu_layout()
        self.assertIn('model_check', layout['tools'])
        self.assertNotIn('model_check', layout['view'])

    def test_free_nodes_equivalence_gui(self):
        """
        Tests Find Free Nodes and Equivalence -> New Deck (nastran, nastranv; exact)

         - free nodes: 30 (on nothing) and 31 (CONM2 only); RBE2 node 21 isn't free
         - equivalence at tol=1e-3 merges 11->2 and 14->3 into tmp_model_check_equiv.bdf
           and loads it: then plates A, B, C are one constrained part and
           there are no coincident nodes
         - no coincident nodes (plate B hidden) writes nothing (None)
         - a bad tolerance is logged (None)
        """
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_model_check.bdf')
            with open(bdf_filename, 'w') as bdf_file:
                bdf_file.write(DECK)

            for geometry_format in ['nastran', 'nastranv']:
                gui = create_headless_gui(400, 300, default_settings=True)
                gui.on_load_geometry(bdf_filename, geometry_format=geometry_format)
                model_check = gui.model_check_obj
                window = model_check.show_menu()

                free_node_ids = window.on_find_free()
                self.assertEqual(free_node_ids.tolist(), [30, 31], msg=geometry_format)
                self.assertEqual(window.free_label.text(), 'Free nodes: 2 (30, 31)')

                gui.visibility_actions.hide_elements([2])
                self.assertIsNone(model_check.equivalence(1e-3, load=False))
                gui.visibility_actions.show_all_elements()
                window.tol_edit.setText('abc')
                self.assertIsNone(window.on_equivalence())

                window.tol_edit.setText('1e-3')
                bdf_filename_out = window.on_equivalence()
                self.assertEqual(bdf_filename_out,
                                 os.path.join(dirname, 'tmp_model_check_equiv.bdf'))
                self.assertTrue(os.path.exists(bdf_filename_out))
                self.assertEqual(gui.infile_name, bdf_filename_out)
                nids = np.asarray(gui.node_ids).tolist()
                self.assertNotIn(11, nids)
                self.assertNotIn(14, nids)
                parts = model_check.find_parts()
                self.assertEqual([part.element_ids.tolist() for part in parts], [[1, 2, 3]])
                self.assertTrue(parts[0].is_constrained)
                self.assertEqual(model_check.find_coincident_nodes(1e-3), [])
                window.close()

    def test_model_check_gui(self):
        """
        Tests the Model Check dialog on the nastran and nastranv formats (exact)

         - parts: the RBE2 joins plates A and C (constrained by the SPC1 on
           node 1); plate B is a separate unconstrained part
         - a 'Part ID' centroidal fringe is added (NaN for hidden elements)
         - the checks only use the shown elements: with plate A hidden,
           plate C is its own unconstrained part
         - coincident nodes: tol=1e-3 finds (2, 11) and (3, 14); tol=1e-5
           only (2, 11); with plate B hidden there are none
         - the distance is 1e-4 (1e-6 tolerance; the nastran format has float32 xyz)
        """
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_model_check.bdf')
            with open(bdf_filename, 'w') as bdf_file:
                bdf_file.write(DECK)

            for geometry_format in ['nastran', 'nastranv']:
                gui = create_headless_gui(400, 300, default_settings=True)
                gui.on_load_geometry(bdf_filename, geometry_format=geometry_format)
                model_check = gui.model_check_obj
                window = model_check.show_menu()

                parts = window.on_find_parts()
                parts_eids = [part.element_ids.tolist() for part in parts]
                self.assertEqual(parts_eids, [[1, 3], [2]], msg=geometry_format)
                self.assertEqual([part.is_constrained for part in parts], [True, False])
                self.assertEqual(parts[1].node_ids.tolist(), [11, 12, 13, 14])
                self.assertEqual(window.parts_table.item(1, 3).text(), 'NO (mechanism?)')

                gui.visibility_actions.hide_elements([1])
                parts = model_check.find_parts()
                self.assertEqual([part.element_ids.tolist() for part in parts], [[2], [3]])
                self.assertEqual([part.is_constrained for part in parts], [False, False])
                gui.visibility_actions.show_all_elements()

                window.tol_edit.setText('1e-3')
                groups = window.on_find_coincident()
                self.assertEqual([group.tolist() for group in groups], [[2, 11], [3, 14]])
                self.assertEqual(window.coincident_table.rowCount(), 2)
                self.assertAlmostEqual(float(window.coincident_table.item(1, 1).text()), 1e-4,
                                       delta=1e-6)  # the nastran xyz is float32
                groups = model_check.find_coincident_nodes(1e-5)
                self.assertEqual([group.tolist() for group in groups], [[2, 11]])
                gui.visibility_actions.hide_elements([2])
                self.assertEqual(model_check.find_coincident_nodes(1e-3), [])

                window.tol_edit.setText('-1')
                self.assertIsNone(window.on_find_coincident())
                window.tol_edit.setText('abc')
                self.assertIsNone(window.on_find_coincident())
                window.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
