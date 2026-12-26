"""Unit tests for ``pyNastran.bdfv.cards.elements.shell_properties``."""
import unittest
import numpy as np

from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.cards.elements.shell_properties import (
    nonlinear_thickness,
    get_mat_s33,
    get_2d_plate_transform,
)


class TestVectorShellProperties(unittest.TestCase):
    """Targeted tests for PSHELL, PCOMP, PCOMPG, PLPLANE, PSHLN1, PSHLN2, and helpers."""

    def test_pshell_methods(self):
        """Tests PSHELL z1/z2 setters, _filter_pcomp_pshells, mass_per_area, Qbar, write(size=16)."""
        model = BDF(debug=False)
        model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
        model.add_mat8(2, 1e7, 2e6, 0.3, g12=5e5, rho=0.05)
        model.add_pshell(1, mid1=1, t=0.1, nsm=0.02)
        model.add_pshell(2, mid1=2, t=0.2, nsm=0.01)
        model.add_pshell(10, mid1=1, t=0.1)
        model.add_pcomp(10, [1], [0.1], [0.0], ['YES'])
        model.pshell.parse_cards()
        model.pcomp.parse_cards()

        pshell = model.pshell
        # z1 / z2 setters
        pshell.z1 = np.array([-0.05, -0.1, -0.05])
        pshell.z2 = np.array([0.05, 0.1, 0.05])
        np.testing.assert_allclose(pshell.z1, [-0.05, -0.1, -0.05])
        np.testing.assert_allclose(pshell.z2, [0.05, 0.1, 0.05])

        # _filter_pcomp_pshells removes PID 10 that collides with PCOMP 10
        pshell._filter_pcomp_pshells()
        np.testing.assert_array_equal(pshell.property_id, [1, 2])
        # Second call with no overlap is a no-op
        pshell._filter_pcomp_pshells()
        np.testing.assert_array_equal(pshell.property_id, [1, 2])
        model.setup(run_geom_check=False)

        # mass_per_area and get_Qbar_matrix (MAT1 + MAT8)
        mpa = pshell.mass_per_area()
        np.testing.assert_allclose(mpa, [0.1 * 0.1 + 0.02, 0.05 * 0.2 + 0.01])

        qbar = pshell.get_Qbar_matrix(np.array([1, 2]), theta=np.radians(45.0))
        self.assertEqual(qbar.shape, (2, 3, 3))

        # write size=16
        out16 = pshell.write(size=16)
        self.assertIn('PSHELL*', out16)

        # nonlinear_thickness helper (expects property with .thickness attribute)
        dummy_prop = type('DummyProp', (), {'property_id': np.array([1, 2]), 'thickness': np.array([0.1, 0.2])})()
        t_nl = nonlinear_thickness(np.array([1, 2, 99]), [dummy_prop])
        np.testing.assert_allclose(t_nl[:2], [0.1, 0.2])
        self.assertTrue(np.isnan(t_nl[2]))

        # get_mat_s33 helper
        s33 = get_mat_s33(model, np.array([1, 2]), pshell.allowed_materials)
        self.assertEqual(s33.shape, (2, 3, 3))
        self.assertTrue(np.all(np.isfinite(s33)))

    def test_pcomp_and_composite_property_methods(self):
        """Tests PCOMP update_layers, convert, sb, failure_theory_int, sout_int, expanded_mass_material_id, breakdown, Qbar."""
        model = BDF(debug=False)
        model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
        model.add_mat8(2, 1e7, 2e6, 0.3, g12=5e5, rho=0.05)
        model.add_pcomp(1, [1, 2], [0.1, 0.2], [0., 45.], ['YES', 'NO'], nsm=0.05, sb=100., ft='HILL', tref=20.)
        model.add_pcomp(2, [1, 1], [0.05, 0.05], [0., 90.], ['YES', 'YES'], lam='SYM', ft='TSAI')
        model.setup(run_geom_check=False)

        pcomp = model.pcomp
        # sb getter/setter, failure_theory_int, sout_int, set_used
        np.testing.assert_allclose(pcomp.sb, [100., 0.])
        pcomp.sb = np.array([150., 50.])
        np.testing.assert_allclose(pcomp.sb, [150., 50.])
        self.assertEqual(len(pcomp.failure_theory_int), 2)
        self.assertEqual(len(pcomp.sout_int), 4)
        used = {'material_id': []}
        pcomp.set_used(used)
        self.assertEqual(len(used['material_id']), 1)

        # mass_per_area_breakdown & get_Qbar_matrix
        bd = pcomp.mass_per_area_breakdown()
        self.assertEqual(bd.shape, (2, 2))
        np.testing.assert_allclose(bd[0, 0], 0.05)
        qbar = pcomp.get_Qbar_matrix(np.array([1, 2]), theta=0.0)
        self.assertEqual(qbar.shape, (2, 3, 3))

        # expanded_mass_material_id & lookup (non-SYM succeeds, SYM raises NotImplementedError)
        p1 = pcomp.slice_card_by_property_id(np.array([1]))
        pids_exp, mids_exp = p1.expanded_mass_material_id()
        np.testing.assert_array_equal(pids_exp, [1, 1])
        np.testing.assert_array_equal(mids_exp, [1, 2])

        eids_exp, pids_l, mids_l = p1.expanded_mass_material_id_lookup(
            np.array([100, 101]), np.array([1, 1]))
        np.testing.assert_array_equal(eids_exp, [100, 100, 101, 101])
        np.testing.assert_array_equal(mids_l, [1, 2, 1, 2])

        with self.assertRaises(NotImplementedError):
            pcomp.expanded_mass_material_id()
        with self.assertRaises(NotImplementedError):
            pcomp.expanded_mass_material_id_lookup(np.array([100]), np.array([2]))

        # update_layers: scalar pid, all layers, subset ilayer, and too-many-dimensions error
        pcomp.update_layers(1, thickness=[0.15, 0.25], theta=[15., 60.])
        np.testing.assert_allclose(pcomp.thickness[:2], [0.15, 0.25])
        np.testing.assert_allclose(pcomp.theta[:2], [15., 60.])

        pcomp.update_layers(1, thickness=[0.3], theta=[30.], ilayer=np.array([0]))
        np.testing.assert_allclose(pcomp.thickness[0], 0.3)
        np.testing.assert_allclose(pcomp.theta[0], 30.)

        # theta-only update (thickness=None) for all layers and subset ilayer
        pcomp.update_layers(1, theta=[45., 75.])
        np.testing.assert_allclose(pcomp.theta[:2], [45., 75.])
        pcomp.update_layers(1, theta=[10.], ilayer=np.array([0]))
        np.testing.assert_allclose(pcomp.theta[0], 10.)

        with self.assertRaises(RuntimeError):
            pcomp.update_layers(1, thickness=[0.1, 0.2, 0.3])

        # convert
        t_before = pcomp.thickness.copy()
        pcomp.convert(xyz_scale=2.0, nsm_per_area_scale=3.0, temperature_scale=1.5)
        np.testing.assert_allclose(pcomp.thickness, t_before * 2.0)

    def test_pcompg_methods(self):
        """Tests PCOMPG add_card, _save append, set_used, convert, and write_file."""
        model = BDF(debug=False)
        model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
        model.add_card([
            'PCOMPG', '1', '', '0.02', '50.', 'HILL', '20.', '0.01', '',
            '10', '1', '0.1', '0.', 'YES', '', '', '',
            '20', '', '', '90.', 'NO', '', '', '',
        ], 'PCOMPG', comment='pcompg1')
        model.setup(run_geom_check=False)

        pcompg = model.pcompg
        self.assertEqual(pcompg.n, 1)
        self.assertEqual(pcompg.max_id, 20)

        # Append via add_card + parse_cards when already populated
        model.add_card([
            'PCOMPG', '2', '-0.1', '0.', '0.', '', '0.', '0.', '',
            '100', '1', '0.2', '45.', 'YES', '', '', '',
        ], 'PCOMPG')
        pcompg.parse_cards()
        self.assertEqual(pcompg.n, 2)
        self.assertEqual(len(pcompg.material_id), 3)

        used = {'material_id': []}
        pcompg.set_used(used)
        self.assertEqual(len(used['material_id']), 1)

        t_before = pcompg.thickness.copy()
        pcompg.convert(xyz_scale=2.0, nsm_per_area_scale=2.0, temperature_scale=2.0)
        np.testing.assert_allclose(pcompg.thickness, t_before * 2.0)

        out = pcompg.write(size=8)
        self.assertIn('PCOMPG', out)
        # Verify tref and ge are not swapped when written (tref=20*2=40., ge=0.01)
        model_rt = BDF(debug=False)
        model_rt.add_mat1(1, 1e7, None, 0.3, rho=0.1)
        for line_block in out.split('PCOMPG')[1:]:
            lines = ('PCOMPG' + line_block).strip().splitlines()
            card_fields = model_rt._process_card(lines)
            model_rt.add_card(card_fields, 'PCOMPG')
        model_rt.setup(run_geom_check=False)
        np.testing.assert_allclose(model_rt.pcompg.tref[0], 40.0)
        np.testing.assert_allclose(model_rt.pcompg.ge[0], 0.01)

    def test_plplane_pshln1_pshln2_and_plate_transform(self):
        """Tests PLPLANE, PSHLN1, PSHLN2 uncovered methods and get_2d_plate_transform."""
        model = BDF(debug=False)
        model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
        model.add_pshell(1, mid1=1, t=0.25)
        model.add_plplane(2, 1, cid=0, stress_strain_output_location='GRID')
        model.add_card(['PSHLN1', '1', '1', '1', 'NO', '', '', '', '',
                        'C4', 'DCT', 'L'], 'PSHLN1')
        model.add_card(['PSHLN2', '1', '1', '1', '0.1', '', '', '', '',
                        'C4', 'LDK', 'L'], 'PSHLN2')
        model.setup(run_geom_check=False)

        # PLPLANE
        plp = model.plplane
        self.assertEqual(plp.allowed_materials, [])
        self.assertEqual(len(plp.all_properties), 1)
        self.assertEqual(len(plp.allowed_properties), 1)
        self.assertEqual(len(plp.total_thickness()), 1)
        self.assertIn('PLPLANE*', plp.write(size=16))

        # PSHLN1: _save append, set_used, write_file, allowed_materials, mass_per_area
        ps1 = model.pshln1
        model.add_card(['PSHLN1', '2', '1', '1', 'NO', '', '', '', '',
                        'C4', 'DCT', 'L'], 'PSHLN1')
        ps1.parse_cards()
        self.assertEqual(ps1.n, 2)
        used = {'material_id': [], 'property_id': []}
        ps1.set_used(used)
        self.assertEqual(ps1.allowed_materials, [])
        np.testing.assert_array_equal(ps1.mass_per_area(), [0., 0.])
        self.assertIn('PSHLN1', ps1.write(size=8))

        # PSHLN2: add_card, allowed_materials, mass_per_area, write_file
        ps2 = model.pshln2
        self.assertEqual(ps2.n, 1)
        self.assertEqual(ps2.allowed_materials, [])
        np.testing.assert_array_equal(ps2.mass_per_area(), [0.])
        self.assertIn('PSHLN2', ps2.write(size=8))

        # get_2d_plate_transform: 0 deg -> identity, 90 deg -> swaps 1 & 2
        T = get_2d_plate_transform(np.radians([0.0, 90.0]))
        self.assertEqual(T.shape, (2, 3, 3))
        np.testing.assert_allclose(T[0], np.eye(3), atol=1e-12)
        np.testing.assert_allclose(T[1, 0, 1], 1.0, atol=1e-12)
        np.testing.assert_allclose(T[1, 1, 0], 1.0, atol=1e-12)
        np.testing.assert_allclose(T[1, 2, 2], -1.0, atol=1e-12)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
