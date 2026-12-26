"""Unit tests for ``pyNastran.bdfv.cards.elements.solid_coords``."""
import unittest
import numpy as np

from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.cards.elements.solid_coords import (
    _W_CHEXA,
    _is_contiguous_ids,
    _node_indices_T,
    _solid_element_coordinate_system_from_nodes,
    _solid_centroid_from_nodes,
    _lookup_psolid_cordm,
    solid_material_coordinate_system,
    _solid_material_coordinate_system_from_nodes,
    chexa_element_coordinate_system,
    cpenta_element_coordinate_system,
    ctetra_element_coordinate_system,
    cpyram_element_coordinate_system,
)


def _make_unit_cube_model(psolids: list[tuple[int, int, int]]) -> BDF:
    """Creates a minimal BDFv model with a unit cube of 8 grids, rotated CORD2R, and PSOLIDs."""
    model = BDF(debug=False)
    # CORD2R 1: rotated 90 deg about Z (i=[0,1,0], j=[-1,0,0], k=[0,0,1])
    model.add_cord2r(1, [0., 0., 0.], [0., 0., 1.], [0., 1., 0.])
    # CORD2R 2: rotated 180 deg about Z (i=[-1,0,0], j=[0,-1,0], k=[0,0,1])
    model.add_cord2r(2, [0., 0., 0.], [0., 0., 1.], [-1., 0., 0.])
    coords = [
        (1, [0., 0., 0.]), (2, [1., 0., 0.]), (3, [1., 1., 0.]), (4, [0., 1., 0.]),
        (5, [0., 0., 1.]), (6, [1., 0., 1.]), (7, [1., 1., 1.]), (8, [0., 1., 1.]),
    ]
    for nid, xyz in coords:
        model.add_grid(nid, xyz)
    model.add_mat1(1, 1e7, None, 0.3)
    for pid, mid, cordm in psolids:
        model.add_psolid(pid, mid, cordm=cordm)
    model.setup(run_geom_check=False)
    return model


class TestSolidCoords(unittest.TestCase):
    """Tests solid element and material coordinate systems and helper edge cases."""

    def test_contiguous_ids_and_empty_nodes(self):
        """Tests _is_contiguous_ids, _node_indices_T matching dtype, and n==0 early returns."""
        self.assertFalse(_is_contiguous_ids(np.array([], dtype='int32')))
        self.assertTrue(_is_contiguous_ids(np.array([5], dtype='int32')))
        self.assertTrue(_is_contiguous_ids(np.array([1, 2, 3], dtype='int32')))
        self.assertFalse(_is_contiguous_ids(np.array([1, 3, 4], dtype='int32')))

        nid = np.array([10, 11, 12], dtype='int32')
        nodes = np.array([[10, 11], [11, 12]], dtype='int32')
        idx_T = _node_indices_T(nid, nodes)
        np.testing.assert_array_equal(idx_T, [[0, 1], [1, 2]])

        # Empty base_nodes (n == 0)
        xyz = np.zeros((3, 3), dtype=np.float64)
        empty_nodes = np.zeros((0, 8), dtype='int32')
        c, xe, ye, ze = _solid_element_coordinate_system_from_nodes(xyz, nid, empty_nodes, _W_CHEXA)
        self.assertEqual(c.shape, (0, 3))
        self.assertEqual(xe.shape, (0, 3))
        c_only = _solid_centroid_from_nodes(xyz, nid, empty_nodes, _W_CHEXA)
        self.assertEqual(c_only.shape, (0, 3))

    def test_lookup_psolid_cordm_and_material_coords(self):
        """Tests _lookup_psolid_cordm, solid_material_coordinate_system, and _from_nodes."""
        xe = np.array([[1., 0., 0.], [1., 0., 0.]], dtype=np.float64)
        ye = np.array([[0., 1., 0.], [0., 1., 0.]], dtype=np.float64)
        ze = np.array([[0., 0., 1.], [0., 0., 1.]], dtype=np.float64)
        centroid = np.array([[0.5, 0.5, 0.5], [0.5, 0.5, 0.5]], dtype=np.float64)
        eids = np.array([1, 2], dtype='int32')
        base_nodes = np.array([[1, 2, 3, 4, 5, 6, 7, 8], [1, 2, 3, 4, 5, 6, 7, 8]], dtype='int32')

        # 1. No PSOLIDs -> returns None
        m_none = _make_unit_cube_model([])
        self.assertEqual(_lookup_psolid_cordm(m_none, np.array([1], dtype='int32')), (None, None, None, None))
        xm, ym, zm = solid_material_coordinate_system(m_none, eids, np.array([1, 2]), centroid, xe, ye, ze, inplace=False)
        self.assertIsNot(xm, xe)
        np.testing.assert_allclose(xm, xe)
        xm_in, ym_in, zm_in = solid_material_coordinate_system(m_none, eids, np.array([1, 2]), centroid, xe, ye, ze, inplace=True)
        self.assertIs(xm_in, xe)

        # 2. Single PSOLID (pid=10, cordm=1)
        m_one = _make_unit_cube_model([(10, 1, 1)])
        # Unmatched PID -> None
        self.assertEqual(_lookup_psolid_cordm(m_one, np.array([99], dtype='int32')), (None, None, None, None))
        # All match
        xm, ym, zm = solid_material_coordinate_system(m_one, eids, np.array([10, 10]), centroid, xe, ye, ze)
        np.testing.assert_allclose(xm, [[0., 1., 0.], [0., 1., 0.]], atol=1e-12)
        # Partial match (inplace=False and _from_nodes)
        xm_p, ym_p, zm_p = solid_material_coordinate_system(m_one, eids, np.array([10, 99]), centroid, xe, ye, ze)
        np.testing.assert_allclose(xm_p[0], [0., 1., 0.], atol=1e-12)
        np.testing.assert_allclose(xm_p[1], [1., 0., 0.], atol=1e-12)

        _, xm_fn, ym_fn, zm_fn = _solid_material_coordinate_system_from_nodes(
            m_one, eids, np.array([10, 99], dtype='int32'), base_nodes, _W_CHEXA)
        np.testing.assert_allclose(xm_fn[0], [0., 1., 0.], atol=1e-12)
        np.testing.assert_allclose(xm_fn[1], [1., 0., 0.], atol=1e-12)

        # 3. Multiple PSOLIDs (pid=10 cordm=0, pid=11 cordm=1, pid=12 cordm=2)
        m_multi = _make_unit_cube_model([(10, 1, 0), (11, 1, 1), (12, 1, 2)])
        # Elements only reference pid=10 (cordm=0) -> None
        self.assertEqual(_lookup_psolid_cordm(m_multi, np.array([10, 10], dtype='int32')), (None, None, None, None))
        # All have cordm > 0
        xm_a, ym_a, zm_a = solid_material_coordinate_system(m_multi, eids, np.array([11, 12]), centroid, xe, ye, ze)
        np.testing.assert_allclose(xm_a[0], [0., 1., 0.], atol=1e-12)
        np.testing.assert_allclose(xm_a[1], [-1., 0., 0.], atol=1e-12)
        # Partial (pid=10 has cordm=0, pid=12 has cordm=2)
        xm_m, ym_m, zm_m = solid_material_coordinate_system(m_multi, eids, np.array([10, 12]), centroid, xe, ye, ze)
        np.testing.assert_allclose(xm_m[0], [1., 0., 0.], atol=1e-12)
        np.testing.assert_allclose(xm_m[1], [-1., 0., 0.], atol=1e-12)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
