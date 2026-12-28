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

    def test_dynred(self):
        model = BDF(debug=False)
        model.dynred.add(1, 15.0, nit=8, idir=2, auto='YES')
        model.dynred.add(23, 67.0, nit=10, nqdes=30)
        model.dynred.add(24, 160.0, nirv=6, nit=10, auto='YES')
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.dynred.n, 3)
        self.assertEqual(model2.dynred.sid.tolist(), [1, 23, 24])
        np.testing.assert_allclose(model2.dynred.fmax, [15.0, 67.0, 160.0])
        self.assertEqual(model2.dynred.nirv.tolist(), [6, 6, 6])
        self.assertEqual(model2.dynred.nit.tolist(), [8, 10, 10])
        self.assertEqual(model2.dynred.idir.tolist(), [2, 0, 0])
        self.assertEqual(model2.dynred.nqdes.tolist(), [0, 30, 0])
        self.assertEqual(model2.dynred.auto.tolist(), ['YES', '', 'YES'])

        sub = model2.dynred.slice_card_by_index(np.array([0, 2]))
        self.assertEqual(sub.sid.tolist(), [1, 24])

    def test_cvisc_pvisc_pelas_fixes(self):
        bdf_text = ''.join([
            print_card_8(['GRID', 1, 0, 0.0, 0.0, 0.0]),
            print_card_8(['GRID', 2, 0, 1.0, 0.0, 0.0]),
            print_card_8(['CVISC', 10, 20, 1, 2]),
            print_card_8(['PVISC', 20, None, 5.0, None, 21, None, 6.0]),
            print_card_8(['PELAS', 30, 100.0, 0.01, 0.0, 31, 200.0, 0.02, 0.5]),
        ])
        model = BDF(debug=False)
        model.read_bdf(StringIO(bdf_text), punch=True)

        # 1) CVISC reads G2 from field 4
        self.assertEqual(model.cvisc.nodes.tolist(), [[1, 2]])
        # 2) PELAS splits 2-entry card into 2 cards and writes 2 separate PELAS lines
        self.assertEqual(model.pelas.n, 2)
        self.assertEqual(model.pelas.property_id.tolist(), [30, 31])
        np.testing.assert_allclose(model.pelas.k, [100.0, 200.0])
        buf = StringIO()
        model.pelas.write_file(buf)
        pelas_lines = [l for l in buf.getvalue().splitlines() if l.startswith('PELAS')]
        self.assertEqual(len(pelas_lines), 2)
        # 3) PVISC allows blank CE (default 0.0)
        self.assertEqual(model.pvisc.n, 2)
        np.testing.assert_allclose(model.pvisc.ce, [0.0, 0.0])
        np.testing.assert_allclose(model.pvisc.cr, [5.0, 6.0])

    def test_pgap_sol_defaults(self):
        deck_101 = (
            'SOL 101\nCEND\nBEGIN BULK\n'
            + print_card_8(['PGAP', 1, 0.0, 0.0, None, None, None, 0.2])
            + 'ENDDATA\n'
        )
        m101 = BDF(debug=False)
        m101.read_bdf(StringIO(deck_101))
        self.assertTrue(np.isnan(m101.pgap.ka[0]))
        self.assertTrue(np.isnan(m101.pgap.kb[0]))
        self.assertTrue(np.isnan(m101.pgap.kt[0]))
        # round-trip keeps blank KA/KB/KT as NaN (not 'nan')
        buf = StringIO()
        m101.pgap.write_file(buf)
        self.assertNotIn('nan', buf.getvalue().lower())

        deck_106 = (
            'SOL 106\nCEND\nBEGIN BULK\n'
            + print_card_8(['PGAP', 1, 0.0, 0.0, None, None, None, 0.2])
            + 'ENDDATA\n'
        )
        m106 = BDF(debug=False)
        m106.read_bdf(StringIO(deck_106))
        np.testing.assert_allclose(m106.pgap.ka[0], 1.0e8)
        np.testing.assert_allclose(m106.pgap.kb[0], 1.0e-6)
        np.testing.assert_allclose(m106.pgap.kt[0], 0.2e8)

    def test_bolt_nx_and_boltfor_fixes(self):
        bdf_text = ''.join([
            print_card_8(['BOLT', 1, 1, 10, 11]),
            print_card_8(['BOLT', 2, 2, 5, 3, 101, 102, 103]),
            print_card_8(['BOLT', 3, 3, 6, 2, 50, None, None, None,
                          201, 202, 203, 204, 205, 206, 207, 208]),
            print_card_8(['BOLTFOR', 100, 1500.0, 1, 2, 3]),
        ])
        model = BDF(debug=False, mode='nx')
        model.read_bdf(StringIO(bdf_text), punch=True)
        self.assertEqual(model.bolt.n, 3)
        self.assertEqual(model.bolt.element_type.tolist(), [1, 2, 3])
        self.assertEqual(model.bolt.csid.tolist(), [0, 5, 6])
        self.assertEqual(model.bolt.idir.tolist(), [0, 3, 2])
        self.assertEqual(model.bolt.gp.tolist(), [0, 0, 50])
        self.assertEqual(model.bolt.num_ids.tolist(), [2, 3, 8])
        np.testing.assert_allclose(model.boltfor.preload_force, [1500.0])

        # round-trip in NX mode
        buf = StringIO()
        model.write_bdf(buf, close=False)
        buf.seek(0)
        model2 = BDF(debug=False, mode='nx')
        model2.read_bdf(buf, punch=True)
        self.assertEqual(model2.bolt.element_type.tolist(), [1, 2, 3])
        self.assertEqual(model2.bolt.csid.tolist(), [0, 5, 6])
        self.assertEqual(model2.bolt.idir.tolist(), [0, 3, 2])
        self.assertEqual(model2.bolt.gp.tolist(), [0, 0, 50])
        np.testing.assert_allclose(model2.boltfor.preload_force, [1500.0])

    def test_tempp1_fixes(self):
        bdf_text = print_card_8([
            'TEMPP1', 10, 1, 100.0, None, None, None, None, None,
            2, 'THRU', 4, 7,
        ])
        model = BDF(debug=False)
        model.read_bdf(StringIO(bdf_text), punch=True)
        self.assertEqual(model.tempp1.n, 5)
        self.assertEqual(model.tempp1.element_id.tolist(), [1, 2, 3, 4, 7])
        np.testing.assert_allclose(model.tempp1.tbar, [100.0] * 5)
        np.testing.assert_allclose(model.tempp1.tprime, [0.0] * 5)
        self.assertTrue(np.all(np.isnan(model.tempp1.t1)))
        self.assertTrue(np.all(np.isnan(model.tempp1.t2)))

        model2 = _roundtrip(model)
        self.assertEqual(model2.tempp1.n, 5)
        self.assertTrue(np.all(np.isnan(model2.tempp1.t1)))
        self.assertTrue(np.all(np.isnan(model2.tempp1.t2)))

    def test_nx_rotor_cards(self):
        bdf_text = ''.join([
            print_card_8(['GRID', 1, 0, 0.0, 0.0, 0.0]),
            print_card_8(['GRID', 2, 0, 0.0, 0.0, 1.0]),
            print_card_8(['GRID', 11, 0, 0.0, 0.0, 0.0]),
            print_card_8(['GRID', 12, 0, 0.0, 0.0, 1.0]),
            print_card_8(['CORD2R', 5, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0,
                          1.0, 0.0, 0.0]),
            print_card_8(['ROTORG', 11, 1, 2]),
            print_card_8([
                'ROTORD', 99, 0.0, 200.0, 50, 'FIX', -1.0, 'RPM', 'HZ',
                'NO', 1.0e-5, 2, 1, 1, 1.0, 0.02, 10,
                1, 11, 1.0, 5, 0.0, 0.0, 12, 101,
                2, 12, 500, 0, 0.1, 0.2, None, None,
            ]),
            print_card_8([
                'ROTPARM', 99, 'SEFILT', 'YES', 'KEFILT', 'YES', 'SETHRSH', 10.0, None,
                'KETHRSH', 0.1, 'REFROT', 1, 'ROTSEKE', 'YES',
            ]),
            print_card_8(['OMEGA1', 101, 0.0, 5000.0, 20]),
            print_card_8(['CBEAR2', 1, 18, 1, 11, 5]),
            print_card_8(['CBEAR2', 2, 18, 2, 12, 0]),
            print_card_8([
                'PBEAR2', 18, 'BEAR', None, None, None, None, None, None,
                'ROTF', 1, 'K11', 4.378e7, 'K22', 4.378e7, 'C11', 2627.0,
                'C22', 2627.0,
            ]),
            print_card_8([
                'RFORCE2', 12, 1, 5, 4.0, 2.0, 0.0, 0.0, 2,
                4.0, 0, 1,
            ]),
            print_card_8([
                'RFORCE2', 13, 2, 0, 5.0, 0.0, 1.0, 0.0, 1,
                5.0, 0, 2,
            ]),
        ])
        model = BDF(debug=False, mode='nx')
        model.read_bdf(StringIO(bdf_text), punch=True)
        self.assertEqual(model.rotord.n, 1)
        self.assertEqual(model.rotparm.n, 1)
        self.assertEqual(model.omega1.n, 1)
        self.assertEqual(model.cbear2.n, 2)
        self.assertEqual(model.pbear2.n, 1)
        self.assertEqual(model.rforce2.n, 2)

        model2 = _roundtrip(model)
        # ROTORD
        self.assertEqual(model2.rotord.n, 1)
        self.assertEqual(model2.rotord.sid.tolist(), [99])
        self.assertEqual(model2.rotord.refsys.tolist(), ['FIX'])
        self.assertEqual(model2.rotord.nrotor.tolist(), [2])
        self.assertEqual(model2.rotord.rid.tolist(), [1, 2])
        self.assertEqual(model2.rotord.rset.tolist(), [11, 12])
        np.testing.assert_allclose(model2.rotord.rspeed[0], 1.0)
        self.assertTrue(np.isnan(model2.rotord.rspeed[1]))
        self.assertEqual(model2.rotord.rspeed_table.tolist(), [0, 500])
        self.assertEqual(model2.rotord.rcord.tolist(), [5, 0])
        self.assertEqual(model2.rotord.rforce.tolist(), [12, 0])
        self.assertEqual(model2.rotord.brgset.tolist(), [101, 0])

        # ROTPARM
        self.assertEqual(model2.rotparm.n, 1)
        self.assertEqual(model2.rotparm.sid.tolist(), [99])
        self.assertEqual(
            model2.rotparm.param_names.tolist(),
            ['SEFILT', 'KEFILT', 'SETHRSH', 'KETHRSH', 'REFROT', 'ROTSEKE'],
        )
        self.assertEqual(model2.rotparm.value_types.tolist(), ['s', 's', 'f', 'f', 'i', 's'])
        self.assertEqual(model2.rotparm.str_values[0], 'YES')
        np.testing.assert_allclose(model2.rotparm.float_values[2], 10.0)
        self.assertEqual(model2.rotparm.int_values[4], 1)

        # OMEGA1
        self.assertEqual(model2.omega1.n, 1)
        self.assertEqual(model2.omega1.sid.tolist(), [101])
        np.testing.assert_allclose(model2.omega1.omega1, [0.0])
        np.testing.assert_allclose(model2.omega1.domega, [5000.0])
        self.assertEqual(model2.omega1.ndomega.tolist(), [20])

        # CBEAR2 / PBEAR2
        self.assertEqual(model2.cbear2.n, 2)
        self.assertEqual(model2.cbear2.coord_id.tolist(), [5, 0])
        self.assertEqual(model2.pbear2.n, 1)
        self.assertEqual(model2.pbear2.bear_type.tolist(), ['BEAR'])
        self.assertEqual(model2.pbear2.param_names.tolist(), ['ROTF', 'K11', 'K22', 'C11', 'C22'])
        self.assertEqual(model2.pbear2.int_values[0], 1)
        np.testing.assert_allclose(model2.pbear2.float_values[1:5], [4.378e7, 4.378e7, 2627.0, 2627.0])

        # RFORCE2
        self.assertEqual(model2.rforce2.n, 2)
        self.assertEqual(model2.rforce2.load_id.tolist(), [12, 13])
        self.assertEqual(model2.rforce2.gyrop.tolist(), [1, 2])
        np.testing.assert_allclose(model2.rforce2.scale, [4.0, 5.0])
        np.testing.assert_allclose(model2.rforce2.r[0], [2.0, 0.0, 0.0])

        # Slice checks
        self.assertEqual(model2.rotord.slice_card_by_index(np.array([0])).n, 1)
        self.assertEqual(model2.rotparm.slice_card_by_index(np.array([0])).n, 1)
        self.assertEqual(model2.omega1.slice_card_by_index(np.array([0])).n, 1)
        self.assertEqual(model2.cbear2.slice_card_by_index(np.array([1])).element_id.tolist(), [2])
        self.assertEqual(model2.pbear2.slice_card_by_index(np.array([0])).n, 1)
        self.assertEqual(model2.rforce2.slice_card_by_index(np.array([1])).gyrop.tolist(), [2])

    def test_extrn(self):
        model = BDF(debug=False)
        model.add_extrn([1001, 1120, 1201], [123, '123456', 0])
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.extrn.n, 3)
        self.assertEqual(model2.extrn.node_id.tolist(), [1001, 1120, 1201])
        self.assertEqual(model2.extrn.component.tolist(), [123, 123456, 0])
        self.assertEqual(model2.extrn.slice_card_by_index(np.array([0, 2])).node_id.tolist(), [1001, 1201])

        # THRU syntax from raw BDF text
        bdf_text = 'EXTRN   10      123     20      THRU    22      123456\n'
        m3 = BDF(debug=False)
        m3.read_bdf(StringIO(bdf_text), punch=True)
        self.assertEqual(m3.extrn.node_id.tolist(), [10, 20, 21, 22])
        self.assertEqual(m3.extrn.component.tolist(), [123, 123456, 123456, 123456])

    def test_sol401_402_nonlinear_control(self):
        model = BDF(debug=False)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])

        model.add_nlcntl(1, {'MAXITER': 30, 'CONV': 'UPW', 'MAXDIV': 2, 'SOLVER': 'ELEMITER'})
        model.add_nlcntl2(2, {'LVAR': 'RAMP', 'TVAR': 'RAMP', 'DIPR': 1})
        model.add_nlcntlg({'STRMEAS': 0, 'STROUT': 0, 'RESO': 5})
        model.add_nlarcl(3, {'TYPE': 'CRIS', 'MINALR': 0.25, 'MAXALR': 4.0, 'SCALE': 0.0})
        model.add_slvcntl(110, {'USOLVER': 'PARDISO', 'MSGLVL': 1})
        model.add_bctpar2(101, {'NSIDE': 1, 'INIPENE': 1, 'SEGNORM': 0,
                                'ACTIVE': 1, 'DISP': 1, 'TIED': 0, 'FRICMOD': 5})
        model.add_imperf(10, [1, 2], [[-0.008, 0.0367, 0.234], [0.001, -0.0005, 0.067]], coord_id=0)
        model.add_impradd(20, 1.0, [1.0, 2.0], [10, 11])
        model.add_nlrgap(21, 1, 2, plane='XY', tabk=3, tabg=10, tabu=6, radius=1.6)
        model.add_outmgt(100, 'NODE', 654, 'ACCEL', comp='Y', coord_id=103)
        model.add_outmgt(101, 'ELEM', 25, 'CBEAR2', params={'K11': 1, 'C11': 1, 'DISP': 123456})
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.nlcntl.n, 1)
        self.assertEqual(model2.nlcntl.get_params_dict(0)['MAXITER'], 30)
        self.assertEqual(model2.nlcntl.get_params_dict(0)['SOLVER'], 'ELEMITER')

        self.assertEqual(model2.nlcntl2.n, 1)
        self.assertEqual(model2.nlcntl2.get_params_dict(0)['LVAR'], 'RAMP')

        self.assertEqual(model2.nlcntlg.n, 3)
        self.assertEqual(model2.nlcntlg.get_params_dict()['RESO'], 5)

        self.assertEqual(model2.nlarcl.n, 1)
        self.assertEqual(model2.nlarcl.get_params_dict(0)['TYPE'], 'CRIS')
        np.testing.assert_allclose(model2.nlarcl.get_params_dict(0)['MINALR'], 0.25)

        self.assertEqual(model2.slvcntl.n, 1)
        self.assertEqual(model2.slvcntl.get_params_dict(0)['USOLVER'], 'PARDISO')

        self.assertEqual(model2.bctpar2.n, 1)
        self.assertEqual(model2.bctpar2.get_params_dict(0)['FRICMOD'], 5)
        self.assertEqual(model2.bctpar2.nparam.tolist(), [7])

        self.assertEqual(model2.imperf.n, 1)
        self.assertEqual(model2.imperf.node_id.tolist(), [1, 2])
        np.testing.assert_allclose(model2.imperf.dxyz[0], [-0.008, 0.0367, 0.234])

        self.assertEqual(model2.impradd.n, 1)
        self.assertEqual(model2.impradd.imperf_ids.tolist(), [10, 11])
        np.testing.assert_allclose(model2.impradd.scale_factors, [1.0, 2.0])

        self.assertEqual(model2.nlrgap.n, 1)
        self.assertEqual(model2.nlrgap.plane.tolist(), ['XY'])
        np.testing.assert_allclose(model2.nlrgap.radius, [1.6])

        self.assertEqual(model2.outmgt.n, 2)
        self.assertEqual(model2.outmgt.coord_id.tolist(), [103, 0])
        self.assertEqual(model2.outmgt.param_names.tolist(), ['K11', 'C11', 'DISP'])

        # Slice checks
        self.assertEqual(model2.outmgt.slice_card_by_index(np.array([1])).outmgt_id.tolist(), [101])
        self.assertEqual(model2.bctpar2.slice_card_by_index(np.array([0])).n, 1)
        self.assertEqual(model2.imperf.slice_card_by_index(np.array([0])).n, 1)

    def test_nx_acoustics(self):
        model = BDF(debug=False)
        model.add_grid(1, [0., 0., 0.])

        model.add_acadapt('FINE')
        model.add_acorder('MINIMUM', 2)
        model.add_acorder('MAXIMUM', 8)
        model.add_acduct(200, 300, [[1, 2]], [[0.1, 60.0]], form='PHASE')
        model.add_acnduct(201, 300)
        model.add_pacduct(300, 400, 10.0, 10.0, gtype='RECTANG', loc=[10., 0., 0.], vec=[1., 0., 0.])
        model.add_acfan(210, 111, 25, 3, 2, window='RECTANG', coord_id=2)
        model.add_pacfan(111, fan_type='TONAL', rpm=200.0, nblades=2)
        model.add_acrads(301, 'POTEN', 201, ftype=0, lcid=2, ldidp=101, ldidv=201, coord_id=101)
        model.add_acspo2(220, 112, 2, 25, 100, 3)
        model.add_pacspo2(112, flow_type='INCOMP', edge='YES')
        model.add_actemp(50, 8.313e3, 1.38, 89, 'SS&P', tid1=100, tid2=101)
        model.add_actrad(310, pid=410, bids=5, bidt=6, sdist=0.001, angle=30.0)
        model.add_pactrad(410, [0.3, 0.3, 0.4, 0.4, 0.5, 0.5, 0.6, 0.6, 0.1, 0.1, 0.2, 0.2])
        model.add_actrtm(320, 420, 5, 6)
        model.add_pactrtm(420, [0.3, 0.3, 0.4, 0.4, 0.5, 0.5, 0.6, 0.6], form=0)
        model.add_acupole(330, 1, source_type='VVEL')
        model.add_acvpo4(999, 89, 2, samp='NO', smin=1, smax=1500, trunc=1.5e-3)
        model.add_pacvpo4(89, 89, 2, length='M', time='S', window='HANNING', did=999)
        model.add_acvstt(1, 1000, 1, method='LRF', section='RECT', dim1=66.0, dim2=77.0, maxfreq=88.0)
        model.add_atvbulk(25, eoffset=10000, goffset=100000, poffset=100)
        model.add_atvfs(100, [201, 202])
        model.add_vatvbk(201)
        model.add_vatvfs(101, sid1=4, sid2=3)
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.acadapt.rule.tolist(), ['FINE'])
        self.assertEqual(model2.acorder.order.tolist(), ['MINIMUM', 'MAXIMUM'])
        self.assertEqual(model2.acorder.number.tolist(), [2, 8])
        self.assertEqual(model2.acduct.form.tolist(), ['PHASE'])
        self.assertEqual(model2.acduct.modes.tolist(), [[1, 2]])
        self.assertEqual(model2.acnduct.property_id.tolist(), [300])
        self.assertEqual(model2.pacduct.gtype.tolist(), ['RECTANG'])
        np.testing.assert_allclose(model2.pacduct.loc[0], [10., 0., 0.])
        self.assertEqual(model2.acfan.window.tolist(), ['RECTANG'])
        self.assertEqual(model2.pacfan.nblades.tolist(), [2])
        self.assertEqual(model2.acrads.coord_id.tolist(), [101])
        self.assertEqual(model2.acspo2.lunf.tolist(), [25])
        self.assertEqual(model2.pacspo2.edge.tolist(), ['YES'])
        self.assertEqual(model2.actemp.datacode.tolist(), ['SS&P'])
        np.testing.assert_allclose(model2.actrad.angle, [30.0])
        np.testing.assert_allclose(model2.pactrad.coeffs[0, :4].astype(float), [0.3, 0.3, 0.4, 0.4])
        self.assertEqual(model2.actrtm.ssid.tolist(), [6])
        np.testing.assert_allclose(model2.pactrtm.coeffs[0, 6:].astype(float), [0.6, 0.6])
        self.assertEqual(model2.acupole.source_type.tolist(), ['VVEL'])
        self.assertEqual(model2.acvpo4.smax.tolist(), [1500])
        self.assertEqual(model2.pacvpo4.window.tolist(), ['HANNING'])
        self.assertEqual(model2.acvstt.section.tolist(), ['RECT'])
        self.assertEqual(model2.atvbulk.eoffset.tolist(), [10000])
        self.assertEqual(model2.atvfs.ids.tolist(), [201, 202])
        self.assertEqual(model2.vatvbk.unitno.tolist(), [201])
        self.assertEqual(model2.vatvfs.sid1.tolist(), [4])
        self.assertEqual(model2.vatvfs.sid2.tolist(), [3])

        # Slice check
        self.assertEqual(model2.acorder.slice_card_by_index(np.array([1])).number.tolist(), [8])

    def test_sesup_rotse_sedamp_sename(self):
        model = BDF(debug=False)
        model.add_sesup(5, [16, 17], [215, '123456'])
        model.add_rotse(5, 'CX', 1001, [101, 106, 111, 46, 23])
        model.add_rotse(6, 'RL', 1002)
        model.add_sedamp(10, alpha2=0.03, alpha1=0.05, ge=0.02)
        model.add_sedamp(11, alpha2=50, alpha1=0.01, ge=0.0)
        model.add_sename(10, 15)
        model.setup()

        model2 = _roundtrip(model)
        self.assertEqual(model2.sesup.n, 1)
        self.assertEqual(model2.sesup.seid.tolist(), [5])
        self.assertEqual(model2.sesup.node_id.tolist(), [16, 17])
        self.assertEqual(model2.sesup.component.tolist(), [215, 123456])

        self.assertEqual(model2.rotse.n, 2)
        self.assertEqual(model2.rotse.reduction_type.tolist(), ['CX', 'RL'])
        self.assertEqual(model2.rotse.evid.tolist(), [1001, 1002])
        self.assertEqual(model2.rotse.node_id.tolist(), [101, 106, 111, 46, 23])

        self.assertEqual(model2.sedamp.n, 2)
        np.testing.assert_allclose(float(model2.sedamp.alpha2[0]), 0.03)
        self.assertEqual(model2.sedamp.alpha2[1], 50)
        np.testing.assert_allclose(model2.sedamp.alpha1, [0.05, 0.01])
        np.testing.assert_allclose(model2.sedamp.ge, [0.02, 0.0])

        self.assertEqual(model2.sename.n, 1)
        self.assertEqual(model2.sename.seid.tolist(), [10])
        self.assertEqual(model2.sename.did.tolist(), [15])

        # Slice checks
        self.assertEqual(model2.rotse.slice_card_by_index(np.array([1])).evid.tolist(), [1002])
        self.assertEqual(model2.sedamp.slice_card_by_index(np.array([1])).seid.tolist(), [11])
        self.assertEqual(model2.sename.slice_card_by_index(np.array([0])).did.tolist(), [15])

        # ROTSE THRU / BY syntax
        bdf_text = (
            'ROTSE   5       CX      1001\n'
            '        101     THRU    111     BY      5\n'
            '        46      23\n'
        )
        m3 = BDF(debug=False)
        m3.read_bdf(StringIO(bdf_text), punch=True)
        self.assertEqual(m3.rotse.node_id.tolist(), [101, 106, 111, 46, 23])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
