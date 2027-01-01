"""
tests the Show Loads and Mass Properties plugins on a headless GUI
for both ``nastran`` and ``nastranv`` formats.

The totals are checked against the (non-vectorized) pyNastran
``sum_forces_moments``, ``mass_properties``, and ``mass_properties_nsm``.
"""
import os
import tempfile
import unittest

import numpy as np

from pyNastran.bdf.bdf import read_bdf
from pyNastran.bdf.mesh_utils.loads import sum_forces_moments
from pyNastran.bdf.mesh_utils.mass_properties import (
    mass_properties, mass_properties_nsm)
from pyNastran.gui.headless import create_headless_gui
from pyNastran.bdfv.gui_plugins.loads_plugin import (
    get_load_arrows, get_pressure_fringe)
from pyNastran.bdfv.gui_plugins.mass_plugin import (
    get_mass_summary, get_mass_breakdown)

#: 2 plates; FORCE in a rotated frame (cid=1), MOMENT in cid=1, PLOAD4, PLOAD2;
#: LOAD 10 = 2*(FORCE+MOMENT) + 3*PLOAD4; NSM1 set 7 on PSHELL 1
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
NSM1,7,PSHELL,0.05,1
FORCE,1,3,1,10.,1.,0.,0.
MOMENT,1,6,1,4.,0.,0.,1.
PLOAD4,3,1,2.0
PLOAD4,3,2,-1.0
PLOAD2,4,5.0,1
LOAD,10,1.0,2.0,1,3.0,3
ENDDATA
"""


class TestNastranPlugins(unittest.TestCase):
    def test_loads_and_mass_plugins(self):
        """
        Tests the Show Loads and Mass Properties dialogs for both ``nastran``
        and ``nastranv``.

        Loads:
         - the load sets and the subcases that use them
         - arrows: the FORCE (cid=1 rotated) and MOMENT vectors in the basic
           frame times the LOAD scale (exact, atol=1e-12)
         - the PLOAD4 and PLOAD2 pressure fringes; NaN without a pressure load
         - the total about [0, 0, 0] and about [1, 0, 0] matches pyNastran's
           sum_forces_moments (atol=1e-10)
         - LoadsPlugin.show_loads script method
        Mass (rtol=1e-10, atol=1e-12 vs pyNastran's mass_properties / mass_properties_nsm):
         - all elements (plates + CONM2), shown elements, and a group
         - shown elements without and with 'Include nodal masses'
         - NSM set 7 (NSM1 on PSHELL 1)
         - target mass delta label
         - mass/CG breakdown by Property (PID), Material (MID), and Element Type
         - MassPlugin.mass_properties script method
         - an empty selection is 0 mass
        """
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_plugins.bdf')
            with open(bdf_filename, 'w') as bdf_file:
                bdf_file.write(DECK)
            model0 = read_bdf(bdf_filename, debug=None)

            for geometry_format in ['nastran', 'nastranv']:
                with self.subTest(geometry_format=geometry_format):
                    gui = create_headless_gui(400, 300, default_settings=True)
                    gui.on_load_geometry(bdf_filename, geometry_format=geometry_format)

                    # -----------------------------------------------------------
                    # loads
                    window = gui.modules['show_loads'].set_menu()
                    self.assertIsNotNone(window)
                    self.assertEqual(window.load_sets, {1: [], 3: [2], 4: [], 10: [1]})
                    window.set_load_id(10)
                    # Labels are off by default so pressing Show doesn't clutter the scene
                    self.assertFalse(window.labels_checkbox.isChecked())
                    self.assertTrue(window.on_show())
                    from pyNastran.bdfv.gui_plugins.loads_plugin import LOADS_HIGHLIGHT_NAME
                    actors_no_labels = gui.mark_actions.highlights[LOADS_HIGHLIGHT_NAME]
                    # 2 arrows (force + moment), 0 label actors
                    self.assertEqual(len(actors_no_labels), 2)
                    # Enabling Labels adds the 2 label actors
                    window.labels_checkbox.setChecked(True)
                    self.assertTrue(window.on_show())
                    actors_with_labels = gui.mark_actions.highlights[LOADS_HIGHLIGHT_NAME]
                    self.assertEqual(len(actors_with_labels), 4)
                    window.labels_checkbox.setChecked(False)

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

                    pressure2 = get_pressure_fringe(window.model, 4, np.array([1, 2]))
                    np.testing.assert_allclose(pressure2[0], 5.0)
                    self.assertTrue(np.isnan(pressure2[1]))

                    for load_id in [10, 1, 3, 4]:
                        window.set_load_id(load_id)
                        window.ref_point_edit.setText('0, 0, 0')
                        window.on_show()
                        forces, moments = sum_forces_moments(model0, np.zeros(3), load_id)
                        np.testing.assert_allclose(
                            window.resultant, np.hstack([forces, moments]),
                            atol=1e-10, err_msg=f'{geometry_format} load_id={load_id}')

                    # Non-zero reference point
                    p0 = np.array([1.0, 0.0, 0.0])
                    window.set_load_id(10)
                    window.ref_point_edit.setText('1.0, 0.0, 0.0')
                    window.on_show()
                    forces_p0, moments_p0 = sum_forces_moments(model0, p0, 10)
                    np.testing.assert_allclose(
                        window.resultant, np.hstack([forces_p0, moments_p0]), atol=1e-10)

                    # Script method
                    script_res = gui.modules['show_loads'].show_loads(10, p0=[1.0, 0.0, 0.0])
                    np.testing.assert_allclose(
                        script_res['resultant'], np.hstack([forces_p0, moments_p0]), atol=1e-10)

                    # Coordinate system support (cid=1: x1=z, y1=x, z1=y in basic, origin=[0,0,0])
                    beta1 = model0.coords[1].beta()
                    origin1 = model0.coords[1].origin
                    p0_local = np.array([0.0, 1.0, 0.0])  # -> [1, 0, 0] in basic
                    p0_basic_1 = origin1 + beta1.T @ p0_local
                    f1_b, m1_b = sum_forces_moments(model0, p0_basic_1, 10)
                    expected_cid1 = np.hstack([beta1 @ f1_b, beta1 @ m1_b])
                    script_cid1 = gui.modules['show_loads'].show_loads(
                        10, p0=p0_local.tolist(), coord_id=1)
                    self.assertEqual(script_cid1['coord_id'], 1)
                    np.testing.assert_allclose(
                        script_cid1['resultant'], expected_cid1, atol=1e-10)

                    gui.modules['show_loads'].clear_loads()
                    window.close()

                    # -----------------------------------------------------------
                    # mass (nastranv GUI loads with fdtype='float32')
                    mass_rtol = 1e-6 if geometry_format == 'nastranv' else 1e-10
                    mass_atol = 1e-6 if geometry_format == 'nastranv' else 1e-12
                    window = gui.modules['mass_properties'].set_menu()
                    self.assertIsNotNone(window)
                    mass0, cg0, inertia0 = mass_properties(model0)
                    mass, cg, inertia, nelements = window.on_calculate()
                    self.assertEqual(nelements, 3)
                    np.testing.assert_allclose(mass, mass0, rtol=mass_rtol)
                    np.testing.assert_allclose(cg, cg0, rtol=mass_rtol)
                    np.testing.assert_allclose(inertia, inertia0, rtol=mass_rtol, atol=mass_atol)

                    # NSM set 7
                    nsm_idx = window.nsm_combo.findData(7)
                    self.assertGreaterEqual(nsm_idx, 0)
                    window.nsm_combo.setCurrentIndex(nsm_idx)
                    mass_n, cg_n, inertia_n, unused_n = window.on_calculate()
                    mass0_n, cg0_n, inertia0_n = mass_properties_nsm(model0, nsm_id=7)
                    np.testing.assert_allclose(mass_n, mass0_n, rtol=mass_rtol)
                    np.testing.assert_allclose(cg_n, cg0_n, rtol=mass_rtol)
                    np.testing.assert_allclose(inertia_n, inertia0_n, rtol=mass_rtol, atol=mass_atol)
                    window.nsm_combo.setCurrentIndex(0)

                    # Target mass delta
                    window.target_mass_edit.setText('5.0')
                    window.on_calculate()
                    self.assertIn('vs Target', window.target_label.text())
                    window.target_mass_edit.setText('')

                    # Breakdown by PID, MID, Element Type
                    for mode in ['Property (PID)', 'Material (MID)', 'Element Type']:
                        rows = get_mass_breakdown(window.model, mode=mode)
                        self.assertGreater(len(rows), 0)
                        np.testing.assert_allclose(
                            sum(row['mass'] for row in rows), mass0, rtol=mass_rtol)
                        np.testing.assert_allclose(
                            sum(row['percent'] for row in rows), 100.0, rtol=mass_rtol)

                    # Shown elements (hide plate 2 -> only plate 1 shown; CONM2 is on node 6 of plate 2)
                    gui.visibility_actions.hide_elements([2])
                    window.scope_combo.setCurrentText('Shown Elements')
                    mass, cg, inertia, unused_nelements = window.on_calculate()
                    mass1, cg1, inertia1 = mass_properties(model0, element_ids=[1], mass_ids=[])
                    np.testing.assert_allclose([mass, *cg, *inertia], [mass1, *cg1, *inertia1],
                                               rtol=mass_rtol, atol=mass_atol)
                    gui.visibility_actions.show_all_elements()

                    # Group: plate2 (without and with Include nodal masses -> picks up CONM2 on node 6)
                    gui.visibility_actions.create_group_from_elements(np.array([2]), name='plate2')
                    window.update_scopes()
                    window.scope_combo.setCurrentText('Group: plate2')
                    mass, cg, inertia, nelements = window.on_calculate()
                    mass2, cg2, inertia2 = mass_properties(model0, element_ids=[2], mass_ids=[])
                    self.assertEqual(nelements, 1)
                    np.testing.assert_allclose([mass, *cg, *inertia], [mass2, *cg2, *inertia2],
                                               rtol=mass_rtol, atol=mass_atol)

                    window.nodal_mass_checkbox.setChecked(True)
                    mass_wm, cg_wm, inertia_wm, nelements_wm = window.on_calculate()
                    mass2_wm, cg2_wm, inertia2_wm = mass_properties(
                        model0, element_ids=[2], mass_ids=[100])
                    self.assertEqual(nelements_wm, 2)
                    np.testing.assert_allclose(
                        [mass_wm, *cg_wm, *inertia_wm], [mass2_wm, *cg2_wm, *inertia2_wm],
                        rtol=mass_rtol, atol=mass_atol)
                    window.nodal_mass_checkbox.setChecked(False)

                    # Script method
                    script_mass = gui.modules['mass_properties'].mass_properties(
                        scope='All Elements', breakdown_by='Element Type')
                    np.testing.assert_allclose(script_mass['mass'], mass0, rtol=mass_rtol)
                    self.assertIn('breakdown', script_mass)

                    # Coordinate system support (cid=1)
                    beta1 = model0.coords[1].beta()
                    origin1 = model0.coords[1].origin
                    ixx, iyy, izz, ixy, ixz, iyz = inertia0
                    j_basic = np.array([
                        [ixx, -ixy, -ixz],
                        [-ixy, iyy, -iyz],
                        [-ixz, -iyz, izz],
                    ])
                    j_loc = beta1 @ j_basic @ beta1.T
                    expected_i1 = np.array([
                        j_loc[0, 0], j_loc[1, 1], j_loc[2, 2],
                        -j_loc[0, 1], -j_loc[0, 2], -j_loc[1, 2],
                    ])
                    expected_cg1 = beta1 @ (cg0 - origin1)
                    script_mass_cid1 = gui.modules['mass_properties'].mass_properties(
                        scope='All Elements', breakdown_by='Element Type', coord_id=1)
                    self.assertEqual(script_mass_cid1['coord_id'], 1)
                    np.testing.assert_allclose(script_mass_cid1['mass'], mass0, rtol=mass_rtol)
                    np.testing.assert_allclose(script_mass_cid1['cg'], expected_cg1, rtol=mass_rtol, atol=mass_atol)
                    np.testing.assert_allclose(script_mass_cid1['inertia'], expected_i1, rtol=mass_rtol, atol=mass_atol)
                    # Breakdown CGs are also transformed to cid=1
                    for row_b, row_1 in zip(script_mass['breakdown'], script_mass_cid1['breakdown']):
                        np.testing.assert_allclose(
                            row_1['cg'], beta1 @ (np.asarray(row_b['cg']) - origin1),
                            rtol=mass_rtol, atol=mass_atol)

                    self.assertEqual(
                        get_mass_summary(window.model, np.array([], dtype='int64'))[0], 0.0)
                    window.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
