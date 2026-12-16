"""
tests the Bar/Beam Force Diagrams plugin
"""
import os
import unittest

import numpy as np

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.beam_diagrams.beam_diagrams import (
    diagram_patches, get_element_stations, DIAGRAM_HIGHLIGHT_NAME)

PKG_PATH = pyNastran.__path__[0]
MODELS_PATH = os.path.join(PKG_PATH, '..', 'models')


class TestBeamDiagrams(unittest.TestCase):
    def test_diagram_patches(self):
        """
        Tests diagram_patches (exact up to 1e-12)

         - same-sign segment -> one quad with the tips at scale*value*direction
         - a sign change is split at the zero crossing into two triangles
         - a zero end -> a triangle; an all-zero segment is skipped
        """
        xyz_a = np.zeros(3)
        xyz_b = np.array([10., 0., 0.])
        direction = np.array([0., 1., 0.])

        patches = diagram_patches(xyz_a, xyz_b, direction, np.array([0., 1.]),
                                  np.array([2., 4.]), 0.5)
        self.assertEqual(len(patches), 1)
        corners, sign = patches[0]
        self.assertEqual(sign, 1)
        np.testing.assert_allclose(corners, [[0., 0., 0.], [10., 0., 0.],
                                             [10., 2., 0.], [0., 1., 0.]], atol=1e-12)

        # +3 -> -1: zero at s=0.75
        patches = diagram_patches(xyz_a, xyz_b, direction, np.array([0., 1.]),
                                  np.array([3., -1.]), 1.0)
        self.assertEqual([sign for _, sign in patches], [1, -1])
        np.testing.assert_allclose(patches[0][0], [[0., 0., 0.], [7.5, 0., 0.], [0., 3., 0.]],
                                   atol=1e-12)
        np.testing.assert_allclose(patches[1][0], [[7.5, 0., 0.], [10., 0., 0.],
                                                   [10., -1., 0.]], atol=1e-12)

        patches = diagram_patches(xyz_a, xyz_b, direction, np.array([0., 0.5, 1.]),
                                  np.array([0., 0., -2.]), 1.0)
        self.assertEqual(len(patches), 1)
        self.assertEqual(patches[0][0].shape, (3, 3))
        self.assertEqual(patches[0][1], -1)

    def test_beam_diagrams_gui(self):
        """
        Tests the dialog on static_solid_shell_bar (CBAR 13, CBEAM 12; nastran and nastran3)

         - M1 rows: end A/B are bending_moment_a1/b1 (CBAR) and the CBEAM
           bending_moment1 at SD=0/1 (exact); sorted by max |value|
         - V1: the CBAR shear is constant (end A == end B)
         - the diagram actors are in the 'beam_diagram' highlight; Clear removes them
         - only shown elements are drawn (CBAR 13 hidden -> CBEAM 12 only)
         - a bad scale is logged ([]); a fixed scale is accepted
         - the CBAR M1 changes sign (1.18 -> -1.91), so it's drawn as 2 triangles
        """
        model_path = os.path.join(MODELS_PATH, 'sol_101_elements')
        for geometry_format in ['nastran', 'nastran3']:
            gui = create_headless_gui(400, 300, default_settings=True)
            load_model(gui, os.path.join(model_path, 'static_solid_shell_bar.bdf'),
                       os.path.join(model_path, 'static_solid_shell_bar.op2'),
                       input_format=geometry_format)
            window = gui.modules['beam_diagrams'].set_menu()
            self.assertIsNotNone(window, msg=geometry_format)
            window.set_result(1)
            bar = window.tables[1]['CBAR']
            beam = window.tables[1]['CBEAM']

            window.component_combo.setCurrentText('Moment plane 1 (M1)')
            rows = window.on_show()
            by_eid = {row[0]: row for row in rows}
            self.assertEqual(sorted(by_eid), [12, 13], msg=geometry_format)
            self.assertEqual(by_eid[13][1:4], ('CBAR', bar.data[0, 0, 0], bar.data[0, 0, 2]))
            stations, values = get_element_stations(beam, 'CBEAM', 12, 'Moment plane 1 (M1)')
            self.assertEqual(stations.tolist(), [0., 1.])
            self.assertEqual(by_eid[12][2:4], (values[0], values[-1]))
            self.assertEqual([row[4] for row in rows], sorted([row[4] for row in rows],
                                                              reverse=True))
            self.assertEqual(window.table.rowCount(), 2)
            self.assertGreater(len(gui.mark_actions.highlights[DIAGRAM_HIGHLIGHT_NAME]), 0)

            window.component_combo.setCurrentText('Shear plane 1 (V1)')
            by_eid = {row[0]: row for row in window.on_show()}
            self.assertEqual(by_eid[13][2], by_eid[13][3])
            self.assertEqual(by_eid[13][2], bar.data[0, 0, 4])

            gui.visibility_actions.hide_elements([13])
            self.assertEqual([row[0] for row in window.on_show()], [12])
            gui.visibility_actions.show_all_elements()

            window.scale_edit.setText('abc')
            self.assertEqual(window.on_show(), [])
            window.scale_edit.setText('0.01')
            self.assertEqual(len(window.on_show()), 2)

            window.scale_edit.setText('auto')
            window.component_combo.setCurrentText('Moment plane 1 (M1)')
            window.on_show()
            actors = gui.mark_actions.highlights[DIAGRAM_HIGHLIGHT_NAME]
            self.assertGreater(len(actors), 1)  # +/- colors (and labels)

            window.on_clear()
            self.assertNotIn(DIAGRAM_HIGHLIGHT_NAME, gui.mark_actions.highlights)
            self.assertEqual(window.table.rowCount(), 0)
            window.close()


    def test_cbar100_stations_gui(self):
        """
        Tests the NX CBAR station table (RealCBar100ForceArray; exact)

         - bar_grid_point_forces: 9 CBARs (+1 CBEAM), M2 is 50 -> 40.5 on element 1 and
           0.5 at the tip of element 9 (station 1)
         - the table rows are sorted by max |value| (element 1 first)
        """
        model_path = os.path.join(MODELS_PATH, 'grid_point_forces')
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, os.path.join(model_path, 'bar_grid_point_forces.bdf'),
                   os.path.join(model_path, 'bar_grid_point_forces.op2'), input_format='nastran')
        window = gui.modules['beam_diagrams'].set_menu()
        window.set_result(1)
        bar = window.tables[1]['CBAR']
        self.assertEqual(bar.__class__.__name__, 'RealCBar100ForceArray')
        stations, values = get_element_stations(bar, 'CBAR', 1, 'Moment plane 2 (M2)')
        self.assertEqual(stations.tolist(), [0., 1.])
        self.assertEqual(values.tolist(), [50., 40.5])

        window.component_combo.setCurrentText('Moment plane 2 (M2)')
        rows = window.on_show()
        self.assertEqual(sum(row[1] == 'CBAR' for row in rows), 9)
        self.assertEqual(rows[0], (1, 'CBAR', 50., 40.5, 50.))
        by_eid = {row[0]: row for row in rows}
        self.assertEqual(by_eid[9][3], 0.5)
        window.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
