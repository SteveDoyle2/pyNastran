import unittest
from io import StringIO
import numpy as np

from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdfv.bdf import BDF


def _roundtrip(model: BDF, size: int=8) -> BDF:
    buf = StringIO()
    model.write_bdf(buf, size=size, close=False)
    buf.seek(0)
    model2 = BDF(debug=False)
    model2.read_bdf(buf, punch=True)
    return model2


class TestVectorNewCards(unittest.TestCase):
    def test_cweld_pweld(self):
        model = BDF(debug=False)
        model.grid.add(1, [0., 0., 0.])
        model.grid.add(2, [1., 0., 0.])
        model.grid.add(3, [0.5, 0., 0.])
        model.mat1.add(10, 3.0e7, None, 0.3, rho=0.1)
        model.pweld.add(100, 10, 0.25)
        model.pweld.add(101, 10, 0.50, mset='ON', connect_type='SPOT', ldmin=0.2, ldmax=5.0)
        model.cweld.add(1, 100, None, 'ELEMID', ga=1, gb=2, shida=11, shidb=12)
        model.cweld.add(2, 101, 3, 'ELPAT', ga=1, gb=2, shida=11, shidb=12, x=[0.1, 0.2, 0.3])
        model.cweld.add(3, 101, None, 'PARTPAT', ga=1, gb=2, pida=21, pidb=22, x=[1.0, 2.0, 3.0])
        model.cweld.add(4, 100, None, 'ALIGN', ga=1, gb=2)
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.pweld.n, 2)
        self.assertEqual(model2.cweld.n, 4)
        np.testing.assert_allclose(model2.pweld.diameter, [0.25, 0.50])
        self.assertEqual(model2.pweld.mset.tolist(), ['OFF', 'ON'])
        self.assertEqual(model2.pweld.connect_type.tolist(), ['', 'SPOT'])
        np.testing.assert_allclose(model2.pweld.ldmin[1], 0.2)
        np.testing.assert_allclose(model2.pweld.ldmax[1], 5.0)
        self.assertEqual(model2.cweld.connect_type.tolist(), ['ELEMID', 'ELPAT', 'PARTPAT', 'ALIGN'])
        np.testing.assert_allclose(model2.cweld.xyz[1], [0.1, 0.2, 0.3])
        np.testing.assert_allclose(model2.cweld.xyz[2], [1.0, 2.0, 3.0])
        self.assertEqual(model2.cweld.ids[2].tolist(), [21, 22])

        # slice check
        sub = model2.cweld.slice_card_by_index(np.array([0, 2]))
        self.assertEqual(sub.n, 2)
        self.assertEqual(sub.element_id.tolist(), [1, 3])

    def test_rsscon(self):
        model = BDF(debug=False)
        for nid in [11, 12, 13, 14, 15, 16, 31, 74, 75]:
            model.grid.add(nid, [float(nid), 0., 0.])
        model.rsscon.add(110, 'GRID', shell_grids=[11, 14], a_solid_grids=[12, 15], b_solid_grids=[13, 16])
        model.rsscon.add(111, 'GRID', shell_grids=[31], a_solid_grids=[74], b_solid_grids=[75])
        model.rsscon.add(115, 'ELEM', shell_eid=311, solid_eid=741)
        model.rsscon.add(116, 'INTC', shell_grids=[2, 1, 3])
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.rsscon.n, 4)
        self.assertEqual(model2.rsscon.rigid_type.tolist(), ['GRID', 'GRID', 'ELEM', 'INTC'])
        self.assertEqual(model2.rsscon.shell_grids[0, :2].tolist(), [11, 14])
        self.assertEqual(model2.rsscon.a_solid_grids[0].tolist(), [12, 15])
        self.assertEqual(model2.rsscon.b_solid_grids[0].tolist(), [13, 16])
        self.assertEqual(model2.rsscon.shell_eid[2], 311)
        self.assertEqual(model2.rsscon.solid_eid[2], 741)
        self.assertEqual(model2.rsscon.shell_grids[3].tolist(), [2, 1, 3])

        sub = model2.rsscon.slice_card_by_index(np.array([1, 2]))
        self.assertEqual(sub.element_id.tolist(), [111, 115])

    def test_cbush2d_pbush2d(self):
        model = BDF(debug=False)
        model.grid.add(1, [0., 0., 0.])
        model.grid.add(2, [1., 0., 0.])
        model.pbush2d.add(10, 1.0e4, 2.0e4, 10.0, 20.0, 0.5, 0.6)
        model.pbush2d.add(11, 1.0e5, 2.0e5, 1.0, 2.0, 0.1, 0.2,
                          cross_flag='CROSS', k12=3.0e3, k21=4.0e3,
                          b12=0.3, b21=0.4, m12=0.01, m21=0.02)
        model.cbush2d.add(1, 10, [1, 2], cid=0, plane='XY')
        model.cbush2d.add(2, 11, [1, 2], cid=0, plane='YZ', sptid=5)
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.cbush2d.n, 2)
        self.assertEqual(model2.pbush2d.n, 2)
        self.assertEqual(model2.cbush2d.plane.tolist(), ['XY', 'YZ'])
        self.assertEqual(model2.cbush2d.sptid.tolist(), [0, 5])
        self.assertEqual(model2.pbush2d.cross_flag.tolist(), ['', 'CROSS'])
        np.testing.assert_allclose(model2.pbush2d.k11, [1.0e4, 1.0e5])
        np.testing.assert_allclose(model2.pbush2d.k12[1], 3.0e3)
        np.testing.assert_allclose(model2.pbush2d.k21[1], 4.0e3)
        self.assertTrue(np.isnan(model2.pbush2d.k12[0]))

    def test_matcid(self):
        model = BDF(debug=False)
        model.coord.add_cord2r(10, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.matcid.add(10, eids=[1, 2, 5])
        model.matcid.add(10, eids=[7])
        model.matcid.add(10, start=10, end=20)
        model.matcid.add(10, start=30, end=50, by=2)
        model.matcid.add(10, start=1, end=-1, by=1)  # ALL
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.matcid.n, 5)
        self.assertEqual(model2.matcid.element_id.tolist(), [1, 2, 5, 7])
        self.assertEqual(model2.matcid.nelement.tolist(), [3, 1, 0, 0, 0])
        self.assertEqual(model2.matcid.start[2], 10)
        self.assertEqual(model2.matcid.end[2], 20)
        self.assertEqual(model2.matcid.by[3], 2)
        self.assertTrue(model2.matcid.is_all[4])

        sub = model2.matcid.slice_card_by_index(np.array([0, 3, 4]))
        self.assertEqual(sub.n, 3)
        self.assertEqual(sub.element_id.tolist(), [1, 2, 5])

    def test_matt11(self):
        model = BDF(debug=False)
        model.mat11.add(1, 1e7, 2e7, 3e7, 0.3, 0.2, 0.1, 4e6, 5e6, 6e6, rho=0.1)
        model.matt11.add(
            1,
            e1_table=101, e2_table=102, e3_table=103,
            nu12_table=104, nu13_table=105, nu23_table=106,
            g12_table=107, g13_table=108, g23_table=109,
            rho_table=110,
            a1_table=111, a2_table=112, a3_table=113,
            ge_table=114,
        )
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.matt11.n, 1)
        self.assertEqual(model2.matt11.material_id.tolist(), [1])
        self.assertEqual(model2.matt11.e1_table[0], 101)
        self.assertEqual(model2.matt11.g23_table[0], 109)
        self.assertEqual(model2.matt11.rho_table[0], 110)
        self.assertEqual(model2.matt11.a3_table[0], 113)
        self.assertEqual(model2.matt11.ge_table[0], 114)

    def test_pgplsn_and_cplstn_cplsts(self):
        model = BDF(debug=False)
        model.grid.add(1, [0., 0., 0.])
        model.grid.add(2, [1., 0., 0.])
        model.grid.add(3, [1., 1., 0.])
        model.grid.add(4, [0., 1., 0.])
        model.grid.add(99, [0., 0., 1.])  # control grid
        model.mat1.add(1, 1.0e7, None, 0.3, rho=2.0)
        model.pgplsn.add(10, 1, 99, 0.5, kn=100.0, kr1=200, kr2=0.0)
        model.pplane.add(11, 1, t=0.25, nsm=0.0)
        model.cplstn3.add(1, 10, [1, 2, 3])
        model.cplstn4.add(2, 10, [1, 2, 3, 4])
        model.cplsts3.add(3, 11, [1, 2, 3])
        model.cplsts4.add(4, 11, [1, 2, 3, 4])
        model.setup()

        # verify mass & thickness through PGPLSN on CPLSTN
        np.testing.assert_allclose(model.cplstn3.total_thickness(), [0.5])
        np.testing.assert_allclose(model.cplstn3.mass(), [0.5 * 0.5 * 2.0])
        np.testing.assert_allclose(model.cplstn4.mass(), [1.0 * 0.5 * 2.0])
        np.testing.assert_allclose(model.cplsts4.mass(), [1.0 * 0.25 * 2.0])

        model2 = _roundtrip(model)
        self.assertEqual(model2.pgplsn.n, 1)
        self.assertEqual(model2.pgplsn.control_grid_id[0], 99)
        np.testing.assert_allclose(model2.pgplsn.thickness[0], 0.5)
        np.testing.assert_allclose(model2.pgplsn.kn[0], 100.0)
        self.assertEqual(model2.pgplsn.kn_table[0], 0)
        self.assertEqual(model2.pgplsn.kr1_table[0], 200)
        self.assertTrue(np.isnan(model2.pgplsn.kr1[0]))
        self.assertEqual(model2.cplstn3.n, 1)
        self.assertEqual(model2.cplstn4.n, 1)
        self.assertEqual(model2.cplsts3.n, 1)
        self.assertEqual(model2.cplsts4.n, 1)

    def test_cbear_pbear_rotorb(self):
        bdf_text = ''.join([
            print_card_8(['GRID', 1, 0, 0.0, 0.0, 0.0]),
            print_card_8(['GRID', 2, 0, 0.0, 0.0, 0.0]),
            print_card_8(['GRID', 3, 0, 1.0, 0.0, 0.0]),
            print_card_8(['GRID', 4, 0, 1.0, 0.0, 0.0]),
            print_card_8(['CBEAR', 90011, 789, 1, 2]),
            print_card_8(['CBEAR', 90012, 790, 3, 4]),
            print_card_8(['PBEAR', 789, 'K', 7891, 7892, 7893, 7894, None, None,
                          None, 'KZ', None, None, None, None, 7899]),
            print_card_8(['PBEAR', 790, 'KD', 1, 2, 2, 1, None, 0.1578,
                          None, 'KDZ', None, None, None, None, 3, 0.0,
                          None, 'COM', 1.0, 0.0, 0.1578, None, None, None,
                          None, 'COMZ', 0.0, 1.0, 0.0]),
            'ROTORB  11      1       THRU    3                                       +RB1\n',
            '+RB1    4\n',
        ])
        model = BDF(debug=False)
        model.read_bdf(StringIO(bdf_text), punch=True)
        self.assertEqual(model.cbear.n, 2)
        self.assertEqual(model.pbear.n, 2)
        self.assertEqual(model.rotorb.n, 1)
        self.assertEqual(model.rotorb.node_id.tolist(), [1, 2, 3, 4])

        model2 = _roundtrip(model)
        self.assertEqual(model2.cbear.n, 2)
        self.assertEqual(model2.pbear.n, 2)
        self.assertEqual(model2.rotorb.n, 1)
        self.assertEqual(model2.rotorb.node_id.tolist(), [1, 2, 3, 4])
        self.assertEqual(model2.pbear.flags.tolist(), ['K', 'KZ', 'KD', 'KDZ', 'COM', 'COMZ'])
        self.assertEqual(model2.pbear.tables[0, :4].tolist(), [7891, 7892, 7893, 7894])
        self.assertEqual(model2.pbear.tables[1, 4], 7899)
        np.testing.assert_allclose(model2.pbear.values[2, 5], 0.1578)
        np.testing.assert_allclose(model2.pbear.values[4, :3], [1.0, 0.0, 0.1578])

        sub = model2.pbear.slice_card_by_index(np.array([1]))
        self.assertEqual(sub.n, 1)
        self.assertEqual(sub.flags.tolist(), ['KD', 'KDZ', 'COM', 'COMZ'])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
