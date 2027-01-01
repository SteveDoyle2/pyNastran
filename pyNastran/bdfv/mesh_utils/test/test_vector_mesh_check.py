from io import StringIO
import unittest
import numpy as np
try:
    import scipy
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False

from pyNastran.bdf.field_writer_16 import print_card_16
from pyNastran.bdf.bdf import read_bdf as read_bdf_classic
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.bdf_interface.breakdowns import get_quantity_breakdown
from pyNastran.bdfv.mesh_utils.mesh_check import (
    find_coincident_nodes,
    find_unconnected_nodes,
    find_duplicate_elements,
    mesh_check,
)


def _sample_deck() -> str:
    cards = [
        ['PARAM', 'WTMASS', 0.5],
        # Coords: rect (10), cyl (20), sph (30)
        ['CORD2R', 10, 0, 1., 2., 3., 1., 2., 4., 2., 2., 3.],
        ['CORD2C', 20, 0, 0., 0., 0., 0., 0., 1., 1., 0., 0.],
        ['CORD2S', 30, 0, 0., 0., 0., 0., 0., 1., 1., 0., 0.],
        # Shell quad (1-2-3-4) + duplicate quad + coincident node 5 + unconnected node 6
        ['GRID', 1, None, 0., 0., 0.],
        ['GRID', 2, None, 2., 0., 0.],
        ['GRID', 3, None, 2., 1., 0.],
        ['GRID', 4, None, 0., 1., 0.],
        ['GRID', 5, None, 0., 0., 1e-8],
        ['GRID', 6, None, 9., 9., 9.],
        # Solid nodes for a unit hex (11..18)
        ['GRID', 11, None, 0., 0., 0.],
        ['GRID', 12, None, 1., 0., 0.],
        ['GRID', 13, None, 1., 1., 0.],
        ['GRID', 14, None, 0., 1., 0.],
        ['GRID', 15, None, 0., 0., 1.],
        ['GRID', 16, None, 1., 0., 1.],
        ['GRID', 17, None, 1., 1., 1.],
        ['GRID', 18, None, 0., 1., 1.],
        ['CQUAD4', 101, 1, 1, 2, 3, 4],
        ['CQUAD4', 102, 1, 4, 3, 2, 1],
        ['CBAR', 201, 2, 1, 2, 0., 0., 1.],
        ['CHEXA', 301, 3, 11, 12, 13, 14, 15, 16, 17, 18],
        ['CONM2', 401, 1, None, 10.0],
        ['PSHELL', 1, 1, 0.25],
        ['PBAR', 2, 2, 0.5, 1., 1., 1.],
        ['PSOLID', 3, 1],
        ['MAT1', 1, 1e7, None, 0.3, 2.0],
        ['MAT1', 2, 1e7, None, 0.3, 4.0],
    ]
    return 'SOL 101\nCEND\nBEGIN BULK\n' + ''.join(print_card_16(c) for c in cards) + 'ENDDATA\n'


class TestVectorMeshCheckAndBreakdowns(unittest.TestCase):
    def test_coord_transform_rect_cyl_sph(self):
        deck = _sample_deck()
        mv = read_bdf(StringIO(deck), debug=False)
        mc = read_bdf_classic(StringIO(deck), xref=True, debug=False)

        xyz0 = mv.grid.xyz_cid0()
        for cid, expected_type in ((10, 'CORD2R'), (20, 'CORD2C'), (30, 'CORD2S')):
            xyz_local, xyz_rect, card_type, coord_type = (
                mv.coord.transform_global_xyz_to_local_and_rect_coord_id(xyz0, cid))
            self.assertEqual(card_type, expected_type)
            self.assertEqual(coord_type, expected_type[-1])
            ref = mc.coords[cid]
            ref_local = ref.transform_node_to_local_array(xyz0)
            ref_rect = (xyz0 - ref.origin) @ ref.beta().T
            np.testing.assert_allclose(xyz_local, ref_local, atol=1e-10)
            np.testing.assert_allclose(xyz_rect, ref_rect, atol=1e-10)
            # transform_global_xyz_to_local_coord_id matches
            np.testing.assert_allclose(
                mv.coord.transform_global_xyz_to_local_coord_id(xyz0, cid),
                ref_local, atol=1e-10)

        with self.assertRaises(KeyError):
            mv.coord.transform_global_xyz_to_local_coord_id(xyz0, 999)

    def test_quantity_breakdown(self):
        mv = read_bdf(StringIO(_sample_deck()), debug=False)
        # Mass by property (WTMASS=0.5):
        # 2x CQUAD4: area=2, t=0.25, rho=2 -> 1.0 each * 0.5 = 0.5 each -> PID 1 = 1.0
        # 1x CBAR: L=2, A=0.5, rho=4 -> 4.0 * 0.5 = 2.0 -> PID 2 = 2.0
        # 1x CHEXA: V=1, rho=2 -> 2.0 * 0.5 = 1.0 -> PID 3 = 1.0
        # 1x CONM2: 10.0 * 0.5 = 5.0 -> CONM2 = 5.0
        res = get_quantity_breakdown(mv, quantity='mass', group_by='property')
        self.assertAlmostEqual(res['wtmass'], 0.5)
        self.assertAlmostEqual(res['total'], 9.0, places=6)
        self.assertAlmostEqual(res['groups']['PID 1']['value'], 1.0, places=6)
        self.assertEqual(res['groups']['PID 1']['count'], 2)
        np.testing.assert_allclose(res['groups']['PID 1']['centroid'], [1.0, 0.5, 0.0], atol=1e-6)
        self.assertAlmostEqual(res['groups']['PID 2']['value'], 2.0, places=6)
        self.assertAlmostEqual(res['groups']['PID 3']['value'], 1.0, places=6)
        self.assertAlmostEqual(res['groups']['CONM2']['value'], 5.0, places=6)

        # Group by material
        res_mat = get_quantity_breakdown(mv, quantity='mass', group_by='material')
        self.assertAlmostEqual(res_mat['groups']['MID 1']['value'], 2.0, places=6)
        self.assertAlmostEqual(res_mat['groups']['MID 2']['value'], 2.0, places=6)
        self.assertAlmostEqual(res_mat['groups']['CONM2']['value'], 5.0, places=6)

        # Area, volume, length
        res_area = get_quantity_breakdown(mv, quantity='area', group_by='element_type')
        self.assertAlmostEqual(res_area['groups']['CQUAD4']['value'], 4.0, places=6)
        res_vol = get_quantity_breakdown(mv, quantity='volume', group_by='property')
        self.assertAlmostEqual(res_vol['groups']['PID 3']['value'], 1.0, places=6)
        res_len = get_quantity_breakdown(mv, quantity='length', group_by='property')
        self.assertAlmostEqual(res_len['groups']['PID 2']['value'], 2.0, places=6)

    def test_mesh_check(self):
        mv = read_bdf(StringIO(_sample_deck()), debug=False)
        unconn = find_unconnected_nodes(mv)
        self.assertEqual(unconn.tolist(), [5, 6])

        dups = find_duplicate_elements(mv)
        self.assertEqual(dups.tolist(), [[101, 102]])

        if not IS_SCIPY:
            return
        pairs, dists, tol = find_coincident_nodes(mv, tol=1e-6)
        # (1, 5), (1, 11), (5, 11) are all at/near (0,0,0)
        pair_set = {tuple(p) for p in pairs.tolist()}
        self.assertIn((1, 5), pair_set)
        self.assertIn((1, 11), pair_set)
        self.assertAlmostEqual(tol, 1e-6)
        self.assertEqual(len(dists), len(pairs))

        mc = mesh_check(mv, coincident_tol=1e-6, free_edges=True, quality=True)
        self.assertEqual(mc['ngrids'], 14)
        self.assertEqual(mc['nelements'], 5)
        self.assertEqual(mc['unconnected_grids'].tolist(), [5, 6])
        self.assertEqual(mc['duplicate_elements'].tolist(), [[101, 102]])
        # Two stacked quads share all 4 edges -> 0 free edges
        self.assertEqual(len(mc['free_edges']), 0)
        self.assertIn('quality', mc)
        self.assertIn('max_aspect_ratio', mc['quality'])
        # CQUAD4 2x1 has aspect ratio 2.0
        q = mc['quality']
        idx = np.where(q['element_id'] == 101)[0][0]
        self.assertAlmostEqual(q['max_aspect_ratio'][idx], 2.0, places=6)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
