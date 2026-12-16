"""
tests the nastran3 Show Loads and Mass Properties plugins on a headless GUI

The totals are checked against the (non-vectorized) pyNastran
``sum_forces_moments`` and ``mass_properties``.
"""
import os
import tempfile
import unittest

import numpy as np

from pyNastran.bdf.bdf import read_bdf
from pyNastran.bdf.mesh_utils.loads import sum_forces_moments
from pyNastran.bdf.mesh_utils.mass_properties import mass_properties
from pyNastran.gui.headless import create_headless_gui
from pyNastran.dev.bdf_vectorized3.gui_plugins.loads_plugin import (
    get_load_arrows, get_pressure_fringe)
from pyNastran.dev.bdf_vectorized3.gui_plugins.mass_plugin import get_mass_summary

#: 2 plates; FORCE in a rotated frame (cid=1), MOMENT in cid=1, PLOAD4;
#: LOAD 10 = 2*(FORCE+MOMENT) + 3*PLOAD4
DECK = """SOL 101
CEND
SUBCASE 1
  LOAD = 10
SUBCASE 2
  LOAD = 3
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
GRID,5,,2.,0.,0.
GRID,6,,2.,1.,0.
CORD2R,1,0,0.,0.,0.,0.,1.,0.
,0.,0.,1.
CQUAD4,1,1,1,2,3,4
CQUAD4,2,2,2,5,6,3
CONM2,100,6,,5.0
PSHELL,1,1,0.1
PSHELL,2,1,0.2
MAT1,1,1.0e7,,0.3,0.1
FORCE,1,3,1,10.,1.,0.,0.
MOMENT,1,6,1,4.,0.,0.,1.
PLOAD4,3,1,2.0
PLOAD4,3,2,-1.0
LOAD,10,1.0,2.0,1,3.0,3
ENDDATA
"""


class TestNastran3Plugins(unittest.TestCase):
    def test_loads_and_mass_plugins(self):
        """
        Tests the Show Loads and Mass Properties dialogs (nastran3)

        Loads:
         - the load sets and the subcases that use them
         - arrows: the FORCE (cid=1 rotated) and MOMENT vectors in the basic
           frame times the LOAD scale (exact)
         - the PLOAD4 fringe is the scaled pressure; NaN without a PLOAD4
         - the total about the origin matches pyNastran's sum_forces_moments
           (atol=1e-10); this checks the r x F of a FORCE in a rotated frame
        Mass (rtol=1e-10 vs pyNastran's mass_properties):
         - all elements (plates + CONM2), shown elements, and a group
         - shown elements only has the drawn cells (the CONM2 isn't drawn)
         - an empty selection is 0 mass
        """
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_plugins.bdf')
            with open(bdf_filename, 'w') as bdf_file:
                bdf_file.write(DECK)
            model0 = read_bdf(bdf_filename, debug=None)

            gui = create_headless_gui(400, 300, default_settings=True)
            gui.on_load_geometry(bdf_filename, geometry_format='nastran3')

            # ---------------------------------------------------------------
            # loads
            window = gui.modules['show_loads'].set_menu()
            self.assertEqual(window.load_sets, {1: [], 3: [2], 10: [1]})
            window.set_load_id(10)
            self.assertTrue(window.on_show())

            # cid=1: x1 = z, y1 = x, z1 = y (basic)
            force_basic = 2.0 * 10. * np.array([0., 0., 1.])
            moment_basic = 2.0 * 4. * np.array([0., 1., 0.])
            arrows = get_load_arrows(window.model, 10)
            self.assertEqual([arrow['kind'] for arrow in arrows], ['force', 'moment'])
            np.testing.assert_allclose(arrows[0]['vector'], force_basic, atol=1e-12)
            np.testing.assert_allclose(arrows[1]['vector'], moment_basic, atol=1e-12)
            np.testing.assert_allclose(arrows[0]['xyz'], [1., 1., 0.])

            pressure = get_pressure_fringe(window.model, 10, np.array([1, 2, 100]))
            np.testing.assert_allclose(pressure[:2], [6.0, -3.0])
            self.assertTrue(np.isnan(pressure[2]))
            self.assertIsNotNone(window.icase)

            for load_id in [10, 1, 3]:
                window.set_load_id(load_id)
                window.on_show()
                forces, moments = sum_forces_moments(model0, np.zeros(3), load_id)
                np.testing.assert_allclose(window.resultant, np.hstack([forces, moments]),
                                           atol=1e-10, err_msg=f'load_id={load_id}')
            window.on_clear()
            window.close()

            # ---------------------------------------------------------------
            # mass
            window = gui.modules['mass_properties'].set_menu()
            mass0, cg0, inertia0 = mass_properties(model0)
            mass, cg, inertia, nelements = window.on_calculate()
            self.assertEqual(nelements, 3)
            np.testing.assert_allclose(mass, mass0, rtol=1e-10)
            np.testing.assert_allclose(cg, cg0, rtol=1e-10)
            np.testing.assert_allclose(inertia, inertia0, rtol=1e-10, atol=1e-12)

            gui.visibility_actions.hide_elements([2])
            window.scope_combo.setCurrentText('Shown Elements')
            mass, cg, inertia, unused_nelements = window.on_calculate()
            # the CONM2 isn't a cell, so it isn't shown
            mass1, cg1, inertia1 = mass_properties(model0, element_ids=[1], mass_ids=[])
            np.testing.assert_allclose([mass, *cg, *inertia], [mass1, *cg1, *inertia1],
                                       rtol=1e-10, atol=1e-12)
            gui.visibility_actions.show_all_elements()

            gui.visibility_actions.create_group_from_elements(np.array([2]), name='plate2')
            window.update_scopes()
            window.scope_combo.setCurrentText('Group: plate2')
            mass, cg, inertia, nelements = window.on_calculate()
            mass2, cg2, inertia2 = mass_properties(model0, element_ids=[2], mass_ids=[])
            self.assertEqual(nelements, 1)
            np.testing.assert_allclose([mass, *cg, *inertia], [mass2, *cg2, *inertia2],
                                       rtol=1e-10, atol=1e-12)

            self.assertEqual(get_mass_summary(window.model, np.array([], dtype='int64'))[0], 0.0)
            window.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
