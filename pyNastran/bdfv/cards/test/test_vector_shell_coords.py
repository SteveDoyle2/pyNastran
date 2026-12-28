"""Unit tests for ``pyNastran.bdfv.cards.elements.shell_coords``."""
import unittest
import numpy as np

from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.cards.elements.shell_coords import (
    get_shell_element_coordinate_system,
    get_shell_material_coordinate_system,
    material_coordinate_system,
    quad_element_coordinate_system,
    element_coordinate_system,
    rotate_by_thetad,
    _project_i_to_plane,
)


class TestShellCoords(unittest.TestCase):
    """Tests shell element and material coordinate system calculations and failure modes."""

    def test_empty_shell_model(self):
        """Empty model (no shells) returns empty arrays for element and material coords."""
        model = BDF(debug=False)
        model.add_grid(1, [0., 0., 0.])
        model.setup()

        for func in (get_shell_element_coordinate_system, get_shell_material_coordinate_system):
            eids, length, centroid, ielem, jelem = func(model)
            self.assertEqual(len(eids), 0)
            self.assertEqual(len(length), 0)
            self.assertEqual(centroid.shape, (0, 3))
            self.assertEqual(ielem.shape, (0, 3))
            self.assertEqual(jelem.shape, (0, 3))

    def test_project_i_to_plane_float32_and_stop_on_failure(self):
        """Tests _project_i_to_plane with float32, parallel vectors, and valid masks."""
        normal = np.array([[0., 0., 1.], [0., 0., 1.]], dtype=np.float32)
        i_ok = np.array([[1., 0., 0.], [0., 1., 0.]], dtype=np.float32)

        # valid=None, float32 fast path
        im, jm = _project_i_to_plane('elem', normal.astype(np.float64), i_ok.astype(np.float64),
                                     None, np.dtype(np.float32), True)
        self.assertEqual(im.dtype, np.float32)
        self.assertEqual(jm.dtype, np.float32)

        # valid=None, one parallel i_vec -> ValueError or NaN row
        i_bad = np.array([[1., 0., 0.], [0., 0., 1.]], dtype=np.float64)
        with self.assertRaises(ValueError):
            _project_i_to_plane('elem', normal.astype(np.float64), i_bad, None, np.dtype(np.float64), True)
        im, jm = _project_i_to_plane('elem', normal.astype(np.float64), i_bad,
                                     None, np.dtype(np.float32), False)
        self.assertEqual(im.dtype, np.float32)
        np.testing.assert_allclose(im[0], [1., 0., 0.])
        self.assertTrue(np.all(np.isnan(im[1])))

        # valid mask provided: all valid float32 fast path
        valid_all = np.array([True, True])
        im, jm = _project_i_to_plane('elem', normal.astype(np.float64), i_ok.astype(np.float64),
                                     valid_all, np.dtype(np.float32), True)
        self.assertEqual(im.dtype, np.float32)

        # valid mask provided + bad_j -> ValueError or NaN row
        with self.assertRaises(ValueError):
            _project_i_to_plane('elem', normal.astype(np.float64), i_bad, valid_all, np.dtype(np.float64), True)
        im, jm = _project_i_to_plane('elem', normal.astype(np.float64), i_bad,
                                     valid_all, np.dtype(np.float64), False)
        np.testing.assert_allclose(im[0], [1., 0., 0.])
        self.assertTrue(np.all(np.isnan(im[1])))

    def test_material_coord_curvilinear_and_mixed_paths(self):
        """Tests R-only with C/S in model, all-S MCID, singular C/S with stop_on_failure=False, mixed MCID+nonzero theta."""
        model = BDF(debug=False)
        model.add_cord2r(1, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.add_cord2c(2, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.add_cord2s(3, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.add_mat1(1, 1e7, None, 0.3)
        model.add_pshell(1, mid1=1, t=0.1)

        # Quad centered at (0, 0, 0) -> on cylindrical z-axis AND at spherical origin
        model.add_grid(1, [-1., -1., 0.])
        model.add_grid(2, [1., -1., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [-1., 1., 0.])
        # Quad centered at (3, 0, 0) -> valid for C and S
        model.add_grid(5, [2., -1., 0.])
        model.add_grid(6, [4., -1., 0.])
        model.add_grid(7, [4., 1., 0.])
        model.add_grid(8, [2., 1., 0.])

        # EID 1: R MCID (model has C/S coords but this slice only uses R)
        model.add_cquad4(1, 1, [5, 6, 7, 8], theta_mcid=1)
        # EID 2, 3: Cylindrical MCID (2 singular at origin, 3 valid)
        model.add_cquad4(2, 1, [1, 2, 3, 4], theta_mcid=2)
        model.add_cquad4(3, 1, [5, 6, 7, 8], theta_mcid=2)
        # EID 4, 5: Spherical MCID (4 singular at origin, 5 valid)
        model.add_cquad4(4, 1, [1, 2, 3, 4], theta_mcid=3)
        model.add_cquad4(5, 1, [5, 6, 7, 8], theta_mcid=3)
        # EID 6: nonzero theta=30.0 (for mixed MCID + all-nonzero-theta path)
        model.add_cquad4(6, 1, [5, 6, 7, 8], theta_mcid=30.0)
        model.setup()

        # 1. R-only MCID while C/S exist in model (lines 235-237)
        q_r = model.cquad4.slice_card_by_id([1])
        _, _, im_r, jm_r, _ = q_r.material_coordinate_system(stop_on_failure=True)
        np.testing.assert_allclose(im_r[0], [1., 0., 0.], atol=1e-12)

        # 2. All-spherical valid MCID (line 301)
        q_s_ok = model.cquad4.slice_card_by_id([5])
        _, _, im_s, _, _ = q_s_ok.material_coordinate_system(stop_on_failure=True)
        np.testing.assert_allclose(im_s[0], [1., 0., 0.], atol=1e-12)

        # 3. Cylindrical singular with stop_on_failure=False (lines 266-273)
        q_c = model.cquad4.slice_card_by_id([2, 3])
        with self.assertRaises(ValueError):
            q_c.material_coordinate_system(stop_on_failure=True)
        _, _, im_c, _, _ = q_c.material_coordinate_system(stop_on_failure=False)
        self.assertTrue(np.all(np.isnan(im_c[0])))
        np.testing.assert_allclose(im_c[1], [1., 0., 0.], atol=1e-12)

        # 4. Spherical singular with stop_on_failure=False (lines 294-297)
        q_s = model.cquad4.slice_card_by_id([4, 5])
        with self.assertRaises(ValueError):
            q_s.material_coordinate_system(stop_on_failure=True)
        _, _, im_sb, _, _ = q_s.material_coordinate_system(stop_on_failure=False)
        self.assertTrue(np.all(np.isnan(im_sb[0])))
        np.testing.assert_allclose(im_sb[1], [1., 0., 0.], atol=1e-12)

        # 5. Mixed MCID + all-nonzero theta (line 330)
        q_mix = model.cquad4.slice_card_by_id([1, 6])
        _, _, im_m, _, _ = q_mix.material_coordinate_system(stop_on_failure=True)
        np.testing.assert_allclose(im_m[0], [1., 0., 0.], atol=1e-12)
        np.testing.assert_allclose(im_m[1], [np.cos(np.radians(30.)), np.sin(np.radians(30.)), 0.], atol=1e-12)

    def test_quad_element_coordinate_system_edge_cases(self):
        """Tests quad_element_coordinate_system float32, degenerate diagonals, bisectors, and normals."""
        # Valid unit square in XY plane
        n_ok = np.array([[0., 0., 1.]], dtype=np.float32)
        p1 = np.array([[0., 0., 0.]], dtype=np.float32)
        p2 = np.array([[1., 0., 0.]], dtype=np.float32)
        p3 = np.array([[1., 1., 0.]], dtype=np.float32)
        p4 = np.array([[0., 1., 0.]], dtype=np.float32)

        # float32 fast path
        im, jm = quad_element_coordinate_system('quad', n_ok, p1, p2, p3, p4, stop_on_failure=True)
        self.assertEqual(im.dtype, np.float32)
        np.testing.assert_allclose(im[0], [1., 0., 0.], atol=1e-6)

        # Degenerate normal (jnorm == 0) mixed with valid quad
        n_bad = np.array([[0., 0., 1.], [0., 0., 0.]], dtype=np.float32)
        p1_2 = np.vstack([p1, p1])
        p2_2 = np.vstack([p2, p2])
        p3_2 = np.vstack([p3, p3])
        p4_2 = np.vstack([p4, p4])
        with self.assertRaises(ValueError):
            quad_element_coordinate_system('quad', n_bad, p1_2, p2_2, p3_2, p4_2, stop_on_failure=True)
        im, jm = quad_element_coordinate_system('quad', n_bad, p1_2, p2_2, p3_2, p4_2, stop_on_failure=False)
        self.assertEqual(im.dtype, np.float32)
        np.testing.assert_allclose(im[0], [1., 0., 0.], atol=1e-6)
        self.assertTrue(np.all(np.isnan(im[1])))

        # Degenerate diagonal bisector (d1_hat == d2_hat -> d1 - d2 == 0)
        n_2 = np.array([[0., 0., 1.], [0., 0., 1.]], dtype=np.float32)
        p1_b = np.array([[0., 0., 0.], [0., 0., 0.]], dtype=np.float32)
        p2_b = np.array([[1., 0., 0.], [0., 0., 0.]], dtype=np.float32)
        p3_b = np.array([[1., 1., 0.], [1., 1., 0.]], dtype=np.float32)
        p4_b = np.array([[0., 1., 0.], [1., 1., 0.]], dtype=np.float32)
        with self.assertRaises(ValueError):
            quad_element_coordinate_system('quad', n_2, p1_b, p2_b, p3_b, p4_b, stop_on_failure=True)
        im, jm = quad_element_coordinate_system('quad', n_2, p1_b, p2_b, p3_b, p4_b, stop_on_failure=False)
        self.assertEqual(im.dtype, np.float32)
        np.testing.assert_allclose(im[0], [1., 0., 0.], atol=1e-6)
        self.assertTrue(np.all(np.isnan(im[1])))

        # Degenerate diagonal (xyz1 == xyz3 -> n1 == 0)
        p3_d = np.array([[1., 1., 0.], [0., 0., 0.]], dtype=np.float32)
        with self.assertRaises(ValueError):
            quad_element_coordinate_system('quad', n_2, p1_b, p2_b, p3_d, p4_2, stop_on_failure=True)
        im, jm = quad_element_coordinate_system('quad', n_2, p1_b, p2_b, p3_d, p4_2, stop_on_failure=False)
        self.assertEqual(im.dtype, np.float32)
        np.testing.assert_allclose(im[0], [1., 0., 0.], atol=1e-6)
        self.assertTrue(np.all(np.isnan(im[1])))

    def test_element_coordinate_system_and_rotate_edge_cases(self):
        """Tests element_coordinate_system and rotate_by_thetad with float32 and degenerate inputs."""
        # float32 fast path
        n_ok = np.array([[0., 0., 1.]], dtype=np.float32)
        p1 = np.array([[0., 0., 0.]], dtype=np.float32)
        p2 = np.array([[1., 0., 0.]], dtype=np.float32)
        im, jm = element_coordinate_system('tri', n_ok, p1, p2, stop_on_failure=True)
        self.assertEqual(im.dtype, np.float32)
        np.testing.assert_allclose(im[0], [1., 0., 0.], atol=1e-6)

        # rotate_by_thetad float32
        im_r, jm_r = rotate_by_thetad(np.array([90.], dtype=np.float32), im, jm, n_ok)
        self.assertEqual(im_r.dtype, np.float32)
        np.testing.assert_allclose(im_r[0], [0., 1., 0.], atol=1e-6)

        # G1->G2 parallel to normal
        n_2 = np.array([[0., 0., 1.], [0., 0., 1.]], dtype=np.float32)
        p1_2 = np.array([[0., 0., 0.], [0., 0., 0.]], dtype=np.float32)
        p2_par = np.array([[1., 0., 0.], [0., 0., 1.]], dtype=np.float32)
        with self.assertRaises(ValueError):
            element_coordinate_system('tri', n_2, p1_2, p2_par, stop_on_failure=True)
        im, jm = element_coordinate_system('tri', n_2, p1_2, p2_par, stop_on_failure=False)
        self.assertEqual(im.dtype, np.float32)
        np.testing.assert_allclose(im[0], [1., 0., 0.], atol=1e-6)
        self.assertTrue(np.all(np.isnan(im[1])))

        # Degenerate G1 == G2 edge
        p2_deg = np.array([[1., 0., 0.], [0., 0., 0.]], dtype=np.float32)
        with self.assertRaises(ValueError):
            element_coordinate_system('tri', n_2, p1_2, p2_deg, stop_on_failure=True)
        im, jm = element_coordinate_system('tri', n_2, p1_2, p2_deg, stop_on_failure=False)
        self.assertEqual(im.dtype, np.float32)
        np.testing.assert_allclose(im[0], [1., 0., 0.], atol=1e-6)
        self.assertTrue(np.all(np.isnan(im[1])))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
