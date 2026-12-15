"""tests the Jacobian ratio quality check"""
import unittest

import numpy as np

from pyNastran.dev.bdf_vectorized3.bdf import BDF
from pyNastran.dev.bdf_vectorized3.cards.elements.solid_volume import volume_chexa20, volume_cpenta15

HEXA_CORNERS = np.array([
    [0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.],
    [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.],
])
# NX QRG order: G9-G12 bottom, G13-G16 vertical, G17-G20 top
HEXA20_EDGES = [(0, 1), (1, 2), (2, 3), (3, 0),
                (0, 4), (1, 5), (2, 6), (3, 7),
                (4, 5), (5, 6), (6, 7), (7, 4)]
PENTA_CORNERS = np.array([
    [0., 0., 0.], [1., 0., 0.], [0., 1., 0.],
    [0., 0., 1.], [1., 0., 1.], [0., 1., 1.],
])
# NX QRG order: G7-G9 bottom, G10-G12 vertical, G13-G15 top
PENTA15_EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5), (3, 4), (4, 5), (5, 3)]
TETRA_CORNERS = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
TETRA10_EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]


def _midsides(corners: np.ndarray, edges: list[tuple[int, int]]) -> np.ndarray:
    return np.array([(corners[a] + corners[b]) / 2. for a, b in edges])


def _add_grids(model: BDF, xyz: np.ndarray, nid0: int) -> list[int]:
    nids = []
    for i, xyzi in enumerate(xyz):
        nid = nid0 + i
        model.add_grid(nid, xyzi.tolist())
        nids.append(nid)
    return nids


class TestJacobianRatio(unittest.TestCase):
    def test_quadratic_volume_nastran_order(self):
        """
        CHEXA20/CPENTA15 volume with NX QRG midside order

        Regression: the shape functions used Abaqus order (top edges before
        vertical), so a unit cube CHEXA20 had a volume of -0.23.
        tol=1e-10 (exact for straight edges)
        """
        xyz = np.vstack([HEXA_CORNERS, _midsides(HEXA_CORNERS, HEXA20_EDGES)])[np.newaxis]
        assert np.isclose(volume_chexa20(xyz)[0], 1.0, atol=1e-10)
        xyz = np.vstack([PENTA_CORNERS, _midsides(PENTA_CORNERS, PENTA15_EDGES)])[np.newaxis]
        assert np.isclose(volume_cpenta15(xyz)[0], 0.5, atol=1e-10)

    def test_jacobian_ratio_solids(self):
        """
        Jacobian ratio for CHEXA/CPENTA/CTETRA/CPYRAM through BDF.jacobian_ratio

        Tests (tol=1e-10 unless noted):
        - ideal linear and straight quadratic elements -> 1.0
        - partially quadratic CHEXA (some midside nodes blank) -> 1.0
        - sheared hex (parallelepiped) -> 1.0
        - trapezoidal hex (top face x in [0.25, 0.75]) -> 0.5
        - CTETRA10 with a midside node at the quarter point -> 0.0 (tol=1e-8)
        - inverted hex (top/bottom swapped) -> -1.0
        - CONM2 -> nan (no Jacobian)
        """
        model = BDF(debug=None)
        model.add_psolid(1, 1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        expected = {}
        nid0 = 1

        def add_hexa(eid: int, corners: np.ndarray, midside: bool, ratio: float) -> None:
            nonlocal nid0
            xyz = np.vstack([corners, _midsides(corners, HEXA20_EDGES)]) if midside else corners
            nids = _add_grids(model, xyz, nid0)
            nid0 += 100
            model.add_chexa(eid, 1, nids)
            expected[eid] = ratio

        add_hexa(1, HEXA_CORNERS, False, 1.0)
        add_hexa(2, HEXA_CORNERS, True, 1.0)
        sheared = HEXA_CORNERS.copy()
        sheared[4:, 0] += 0.7
        add_hexa(3, sheared, False, 1.0)
        trapezoid = HEXA_CORNERS.copy()
        trapezoid[[4, 7], 0] = 0.25
        trapezoid[[5, 6], 0] = 0.75
        add_hexa(4, trapezoid, False, 0.5)
        add_hexa(5, HEXA_CORNERS[[4, 5, 6, 7, 0, 1, 2, 3]], False, -1.0)

        # partially quadratic: blank G13-G20
        xyz = np.vstack([HEXA_CORNERS, _midsides(HEXA_CORNERS, HEXA20_EDGES[:4])])
        nids = _add_grids(model, xyz, nid0)
        nid0 += 100
        model.add_chexa(6, 1, nids + [0] * 8)
        expected[6] = 1.0

        for eid, midside in [(11, False), (12, True)]:
            xyz = np.vstack([PENTA_CORNERS, _midsides(PENTA_CORNERS, PENTA15_EDGES)]) if midside else PENTA_CORNERS
            model.add_cpenta(eid, 1, _add_grids(model, xyz, nid0))
            nid0 += 100
            expected[eid] = 1.0

        for eid, midside in [(21, False), (22, True)]:
            xyz = np.vstack([TETRA_CORNERS, _midsides(TETRA_CORNERS, TETRA10_EDGES)]) if midside else TETRA_CORNERS
            model.add_ctetra(eid, 1, _add_grids(model, xyz, nid0))
            nid0 += 100
            expected[eid] = 1.0
        quarter = np.vstack([TETRA_CORNERS, _midsides(TETRA_CORNERS, TETRA10_EDGES)])
        quarter[4] = [0.25, 0., 0.]  # G5 on edge G1-G2 at the quarter point
        model.add_ctetra(23, 1, _add_grids(model, quarter, nid0))
        nid0 += 100
        expected[23] = 0.0

        pyram = np.array([[-1., -1., 0.], [1., -1., 0.], [1., 1., 0.], [-1., 1., 0.], [0., 0., 1.]])
        model.add_cpyram(31, 1, _add_grids(model, pyram, nid0))
        nid0 += 100
        expected[31] = 1.0

        model.add_conm2(41, 1, 1.0)
        expected[41] = np.nan
        model.setup()

        element_id, ratio = model.jacobian_ratio()
        actual = dict(zip(element_id.tolist(), ratio.tolist()))
        for eid, ratio_expected in expected.items():
            if np.isnan(ratio_expected):
                assert np.isnan(actual[eid]), (eid, actual[eid])
                continue
            assert np.isclose(actual[eid], ratio_expected, atol=1e-8), (eid, actual[eid], ratio_expected)

        # same element ordering as quality()
        element_id_quality = model.quality()[0]
        assert np.array_equal(element_id, element_id_quality)

    def test_jacobian_ratio_shells(self):
        """
        Jacobian ratio for CQUAD4/CQUAD8/CQUADR/CTRIA3/CTRIA6

        Tests (tol=1e-10):
        - unit square CQUAD4/CQUADR, straight CQUAD8 -> 1.0
        - CQUAD8 with blank midside nodes -> 1.0
        - trapezoid (0,0),(2,0),(1.5,1),(0.5,1) -> 0.25/0.5 = 0.5
        - concave quad (node 3 pulled inside) -> negative
        - out-of-plane square (z=1 plane, rotated) -> 1.0
        - CTRIA3, straight CTRIA6 -> 1.0
        """
        model = BDF(debug=None)
        model.add_pshell(1, mid1=1, t=0.1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        square = np.array([[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]])
        mid = np.array([(square[a] + square[b]) / 2. for a, b in [(0, 1), (1, 2), (2, 3), (3, 0)]])
        trapezoid = np.array([[0., 0., 0.], [2., 0., 0.], [1.5, 1., 0.], [0.5, 1., 0.]])
        concave = np.array([[0., 0., 0.], [2., 0., 0.], [0.4, 0.4, 0.], [0., 2., 0.]])
        rotated = np.array([[0., 0., 1.], [0., 1., 1.], [-1., 1., 1.], [-1., 0., 1.]])

        model.add_cquad4(1, 1, _add_grids(model, square, 1))
        model.add_cquadr(2, 1, _add_grids(model, square, 11))
        model.add_cquad8(3, 1, _add_grids(model, np.vstack([square, mid]), 21))
        model.add_cquad8(4, 1, _add_grids(model, square, 31) + [0, 0, 0, 0])
        model.add_cquad4(5, 1, _add_grids(model, trapezoid, 41))
        model.add_cquad4(6, 1, _add_grids(model, concave, 51))
        model.add_cquad4(7, 1, _add_grids(model, rotated, 61))
        model.add_ctria3(8, 1, _add_grids(model, square[:3], 71))
        tri_mid = np.array([(square[a] + square[b]) / 2. for a, b in [(0, 1), (1, 2), (2, 0)]])
        model.add_ctria6(9, 1, _add_grids(model, np.vstack([square[:3], tri_mid]), 81))
        model.setup()

        element_id, ratio = model.jacobian_ratio()
        actual = dict(zip(element_id.tolist(), ratio.tolist()))
        for eid in [1, 2, 3, 4, 7, 8, 9]:
            assert np.isclose(actual[eid], 1.0, atol=1e-10), (eid, actual[eid])
        assert np.isclose(actual[5], 0.5, atol=1e-10), actual[5]
        assert actual[6] < 0., actual[6]


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
