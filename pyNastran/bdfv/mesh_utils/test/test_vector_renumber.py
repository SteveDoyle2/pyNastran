"""Tests for vectorized BDF renumbering (``pyNastran.bdfv.mesh_utils.bdf_renumber``)."""
from io import StringIO
import os
import tempfile
import unittest

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.mesh_utils.bdf_renumber import (
    bdf_renumber,
    get_renumber_starting_ids_from_model,
    get_starting_ids_dict_from_mapper,
)
from pyNastran.bdfv.mesh_utils.mass_properties import mass_properties

LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'
PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


def _total_mass_props(model: BDF, nsm_id: int=0) -> tuple[float, np.ndarray, np.ndarray]:
    """Returns (total_mass, cg, total_inertia) from vectorized mass_properties."""
    _, mass_arr, cg_arr, inertia_arr = mass_properties(model, nsm_id=nsm_id)
    total_mass = float(np.nansum(mass_arr))
    if total_mass > 0:
        cg = np.nansum(mass_arr[:, np.newaxis] * cg_arr, axis=0) / total_mass
    else:
        cg = np.zeros(3, dtype='float64')
    total_inertia = np.nansum(inertia_arr, axis=0)
    return total_mass, cg, total_inertia


def _roundtrip(model: BDF, log: SimpleLogger, size: int=8,
               is_double: bool=False, punch: bool=False) -> BDF:
    """Writes a model to a StringIO buffer and reads it back."""
    buf = StringIO()
    model.write_bdf(buf, size=size, is_double=is_double, interspersed=False, close=False)
    buf.seek(0)
    model2 = BDF(log=log)
    model2.read_bdf(buf, punch=punch, xref=True)
    return model2


class TestVectorRenumber(unittest.TestCase):
    def setUp(self):
        self.log = SimpleLogger(level=LOG_LEVEL)

    def test_renumber_basic_and_spoints(self):
        """Renumbers GRIDs skipping SPOINTs, plus shells, constraints, and rigid elements."""
        msg = (
            'CEND\n'
            'BEGIN BULK\n'
            'GRID,10,,1.0,1.0,0.0\n'
            'GRID,30,,3.0,2.0,0.0\n'
            'GRID,20,,2.0,3.0,0.0\n'
            'GRID,33,,3.3,4.0,0.0\n'
            'GRID,34,,3.4,5.0,0.0\n'
            'GRID,35,,3.5,6.0,0.0\n'
            'GRID,36,,3.6,7.0,0.0\n'
            'SPOINT,4,THRU,8\n'
            'SPOINT,11\n'
            'CTRIA3,10,8,30,20,10\n'
            'PSHELL,8,4,0.1\n'
            'MAT1,4,3.0e7,,0.3\n'
            'MPC,10,20,1,1.0,10,2,1.0\n'
            'SPC,2,30,3,-2.6\n'
            'SPC1,313,12456,33,THRU,34\n'
            'SPC,314,30,3,-2.6,36,3,-2.6\n'
            'SPCD,100,33,436,-2.6,10,2,0.9\n'
            'SPCD,101,34,436,-2.6\n'
            'RBAR,5,10,20,123456\n'
            'RBAR1,9,20,10,123,6.5-7\n'
            'RBE1        1001    33    123456\n'
            '              UM    20       123    35       123    34       123\n'
            '                    10       123\n'
            'RBE2        1002    33    123456    34      35\n'
            'RBE3       12225           33     123456      1.     123    34      36\n'
            '            20      10\n'
            'ENDDATA\n'
        )
        out_buf = StringIO()
        model, mapper = bdf_renumber(StringIO(msg), out_buf, log=self.log)

        # SPOINTs 4..8 and 11 must be untouched and skipped by GRID renumbering
        np.testing.assert_array_equal(model.spoint.ids, [4, 5, 6, 7, 8, 11])
        expected_nids = [1, 2, 3, 9, 10, 12, 13]
        np.testing.assert_array_equal(model.grid.node_id, expected_nids)
        self.assertEqual(mapper['nodes'], {
            10: 1, 20: 2, 30: 3, 33: 9, 34: 10, 35: 12, 36: 13,
        })

        # Element, property, material IDs start from 1
        np.testing.assert_array_equal(model.pshell.property_id, [1])
        np.testing.assert_array_equal(model.mat1.material_id, [1])
        self.assertEqual(model.ctria3.nodes[0].tolist(), [3, 2, 1])

        # Rigid elements remapped
        self.assertEqual(model.rbar.nodes[0].tolist(), [1, 2])
        self.assertEqual(model.rbe2.independent_node[0], 9)
        self.assertEqual(model.rbe2.dependent_nodes.tolist(), [10, 12])
        self.assertEqual(model.rbe3.ref_grid[0], 9)
        self.assertEqual(model.rbe3.independent_nodes.tolist(), [10, 13, 2, 1])

        # Round-trip write + read
        out_buf.seek(0)
        model2 = BDF(log=self.log)
        model2.read_bdf(out_buf, xref=True)
        np.testing.assert_array_equal(model2.grid.node_id, expected_nids)
        np.testing.assert_array_equal(model2.spoint.ids, [4, 5, 6, 7, 8, 11])

    def test_renumber_starting_id_dict_and_partial(self):
        """Tests custom starting_id_dict and partial renumbering (None skips a category)."""
        model = BDF(log=self.log)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [1., 0., 0.])
        model.add_grid(30, [1., 1., 0.])
        model.add_grid(40, [0., 1., 0.])
        model.add_cquad4(55, 77, [10, 20, 30, 40])
        model.add_pshell(77, mid1=88, t=0.25)
        model.add_mat1(88, 3.0e7, None, 0.3, rho=0.1)
        model.add_spc1(99, '123456', [10, 40])
        model.add_force(111, 20, 100.0, [0., 0., 1.])
        model.setup()

        starting = {
            'nid': 100,
            'eid': 200,
            'pid': 300,
            'mid': 400,
            'spc_id': 500,
            'load_id': 600,
        }
        starting_copy = dict(starting)
        model, mapper = bdf_renumber(model, None, starting_id_dict=starting, log=self.log)
        # Caller's dict should not be mutated
        self.assertEqual(starting, starting_copy)

        np.testing.assert_array_equal(model.grid.node_id, [100, 101, 102, 103])
        np.testing.assert_array_equal(model.cquad4.element_id, [200])
        np.testing.assert_array_equal(model.cquad4.property_id, [300])
        np.testing.assert_array_equal(model.cquad4.nodes[0], [100, 101, 102, 103])
        np.testing.assert_array_equal(model.pshell.property_id, [300])
        self.assertEqual(int(model.pshell.material_id[0, 0]), 400)
        np.testing.assert_array_equal(model.mat1.material_id, [400])
        np.testing.assert_array_equal(model.spc1.spc_id, [500])
        np.testing.assert_array_equal(model.spc1.node_id, [100, 103])
        np.testing.assert_array_equal(model.force.load_id, [600])
        np.testing.assert_array_equal(model.force.node_id, [101])

        # Partial renumbering: keep nid, eid, pid unchanged; only renumber mid -> 900
        model, mapper2 = bdf_renumber(
            model, None,
            starting_id_dict={'nid': None, 'eid': None, 'pid': None, 'mid': 900,
                              'spc_id': None, 'load_id': None},
            log=self.log,
        )
        np.testing.assert_array_equal(model.grid.node_id, [100, 101, 102, 103])
        np.testing.assert_array_equal(model.cquad4.element_id, [200])
        np.testing.assert_array_equal(model.pshell.property_id, [300])
        np.testing.assert_array_equal(model.mat1.material_id, [900])
        self.assertEqual(int(model.pshell.material_id[0, 0]), 900)
        self.assertEqual(mapper2['materials'], {400: 900})

    def test_renumber_round_ids(self):
        """Tests round_ids=True assigns rounded starting IDs per category."""
        model = BDF(log=self.log)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [1., 0., 0.])
        model.add_grid(30, [0., 1., 0.])
        model.add_ctria3(50, 60, [10, 20, 30])
        model.add_pshell(60, mid1=70, t=0.1)
        model.add_mat1(70, 1.0e7, None, 0.3, rho=0.1)
        model.setup()

        model, mapper = bdf_renumber(model, None, round_ids=True, log=self.log)
        np.testing.assert_array_equal(model.grid.node_id, [1, 2, 3])
        # Elements rounded up past nodes (1001), props past elements (2001), mats past props (3001)
        self.assertEqual(int(model.ctria3.element_id[0]), 1001)
        self.assertEqual(int(model.pshell.property_id[0]), 2001)
        self.assertEqual(int(model.mat1.material_id[0]), 3001)

        model2 = _roundtrip(model, self.log, punch=True)
        self.assertEqual(int(model2.ctria3.element_id[0]), 1001)
        self.assertEqual(int(model2.pshell.property_id[0]), 2001)
        self.assertEqual(int(model2.mat1.material_id[0]), 3001)

    def test_renumber_coords_and_cid_invariance(self):
        """Verifies CORD2R/CORD2C/CORD1R, cid=0, cid=-1, mcid, and xyz_cid0 invariance."""
        model = BDF(log=self.log)
        # Reference coord 10 (in basic 0), nested coord 20 (in 10), and CORD1R 30 (from nodes)
        model.add_cord2r(10, [1.0, 2.0, 3.0], [1.0, 2.0, 4.0], [2.0, 2.0, 3.0], rid=0)
        model.add_cord2c(20, [0.5, 0.0, 0.0], [0.5, 0.0, 1.0], [1.5, 0.0, 0.0], rid=10)

        model.add_grid(101, [0., 0., 0.], cp=0, cd=0)
        model.add_grid(102, [2., 0., 0.], cp=10, cd=10)
        model.add_grid(103, [2., 90., 1.], cp=20, cd=20)
        model.add_grid(104, [0., 2., 0.], cp=0, cd=10)
        model.add_cord1r(30, 101, 102, 104)

        # Shell with mcid=10 and shell with theta (mcid=-1)
        model.add_cquad4(201, 50, [101, 102, 103, 104], theta_mcid=10)
        model.add_ctria3(202, 50, [101, 102, 103], theta_mcid=30.0)
        model.add_pshell(50, mid1=60, t=0.1)
        model.add_mat1(60, 1.0e7, None, 0.3, rho=0.2)

        # CONM2 with cid=-1 (absolute basic) and cid=10
        model.add_conm2(203, 102, 5.0, cid=-1, X=[0.1, 0.2, 0.3])
        model.add_conm2(204, 103, 3.0, cid=10, X=[0.1, 0.0, 0.0])

        # CBUSH with cid=10 and ocid=-1
        model.add_cbush(205, 51, [101, 102], x=None, g0=None, cid=10, ocid=-1)
        model.add_pbush(51, k=[1e4, 1e4, 1e4, 0., 0., 0.], b=[0.] * 6, ge=[0.] * 6)

        # Force in coord 10
        model.add_force(300, 102, 50.0, [1., 0., 0.], cid=10)
        model.setup()

        xyz0_before = model.grid.xyz_cid0().copy()
        mass_before, cg_before, inertia_before = _total_mass_props(model)

        model, mapper = bdf_renumber(
            model, None,
            starting_id_dict={'cid': 5, 'nid': 1, 'eid': 1, 'pid': 1, 'mid': 1, 'load_id': 1},
            log=self.log,
        )

        # cid=0 stays 0; 10->5, 20->6, 30->7
        self.assertEqual(mapper['coords'], {0: 0, 10: 5, 20: 6, 30: 7})
        np.testing.assert_array_equal(model.coord.coord_id, [0, 5, 6, 7])
        # Nested rid: old cid=20 (now 6) references old cid=10 (now 5)
        idx6 = int(np.flatnonzero(model.coord.coord_id == 6)[0])
        self.assertEqual(int(model.coord.ref_coord_id[idx6]), 5)
        # CORD1R (now cid=7) nodes remapped 101->1, 102->2, 104->4
        idx7 = int(np.flatnonzero(model.coord.coord_id == 7)[0])
        self.assertEqual(model.coord.nodes[idx7].tolist(), [1, 2, 4])

        # mcid=10 -> 5; mcid=-1 stays -1
        self.assertEqual(int(model.cquad4.mcid[0]), 5)
        self.assertEqual(int(model.ctria3.mcid[0]), -1)

        # CONM2 cid=-1 stays -1; cid=10 -> 5
        self.assertEqual(model.conm2.coord_id.tolist(), [-1, 5])
        # CBUSH cid=10 -> 5, ocid=-1 stays -1
        self.assertEqual(int(model.cbush.coord_id[0]), 5)
        self.assertEqual(int(model.cbush.ocid[0]), -1)
        # FORCE cid=10 -> 5
        self.assertEqual(int(model.force.coord_id[0]), 5)

        # Geometry and mass properties are invariant
        xyz0_after = model.grid.xyz_cid0()
        np.testing.assert_allclose(xyz0_after, xyz0_before, atol=1e-12)
        mass_after, cg_after, inertia_after = _total_mass_props(model)
        self.assertAlmostEqual(mass_after, mass_before, places=10)
        np.testing.assert_allclose(cg_after, cg_before, atol=1e-10)
        np.testing.assert_allclose(inertia_after, inertia_before, atol=1e-10)

        # Round-trip write + read preserves geometry and mass
        model2 = _roundtrip(model, self.log, size=16, punch=True)
        np.testing.assert_allclose(model2.grid.xyz_cid0(), xyz0_before, atol=1e-10)
        mass_rt, cg_rt, inertia_rt = _total_mass_props(model2)
        self.assertAlmostEqual(mass_rt, mass_before, places=8)
        np.testing.assert_allclose(cg_rt, cg_before, atol=1e-8)
        np.testing.assert_allclose(inertia_rt, inertia_before, atol=1e-8)

    def test_renumber_mass_cg_forces_and_case_control(self):
        """
        Comprehensive model with shells, solids, bars, rods, PCOMP, CONM2, NSM,
        RBE2/RBE3, FORCE/MOMENT/PLOAD2/PLOAD4/GRAV/LOAD, SPC/SPC1/SPCADD,
        MPC/MPCADD, EIGRL, and CaseControlDeck. Verifies mass/CG/inertia and
        resultant forces/moments invariance before/after renumbering and round-trip.
        """
        bdf_str = (
            'SOL 101\n'
            'CEND\n'
            'TITLE = RENUMBER INVARIANCE TEST\n'
            'SET 10 = 100, 101, 102\n'
            'SET 20 = 200, 201\n'
            'SUBCASE 1\n'
            '  SPC = 500\n'
            '  MPC = 600\n'
            '  LOAD = 700\n'
            '  NSM = 800\n'
            '  METHOD = 900\n'
            '  DISPLACEMENT = 10\n'
            '  STRESS = 20\n'
            'BEGIN BULK\n'
            'CORD2R,15,0,0.0,0.0,0.0,0.0,0.0,1.0,\n'
            ',1.0,0.0,0.0\n'
            'GRID,100,,0.0,0.0,0.0\n'
            'GRID,101,,2.0,0.0,0.0\n'
            'GRID,102,,2.0,2.0,0.0\n'
            'GRID,103,,0.0,2.0,0.0\n'
            'GRID,104,,0.0,0.0,1.0\n'
            'GRID,105,,2.0,0.0,1.0\n'
            'GRID,106,,2.0,2.0,1.0\n'
            'GRID,107,,0.0,2.0,1.0\n'
            'GRID,108,,1.0,1.0,2.0\n'
            'CQUAD4,200,300,100,101,102,103\n'
            'CTRIA3,201,301,104,105,106\n'
            'CHEXA,202,302,100,101,102,103,104,105,\n'
            ',106,107\n'
            'CBAR,203,303,100,104,101\n'
            'CROD,204,304,101,105\n'
            'CONROD,205,102,106,400,0.5,0.1,0.0,0.02\n'
            'CONM2,206,108,0,2.5,0.1,0.2,0.0\n'
            'RBE2,207,108,123456,104,105,106,107\n'
            'PSHELL,300,400,0.1,400,,400\n'
            'PCOMP,301,,,,,,,\n'
            ',401,0.05,0.0,YES,401,0.05,90.0,YES\n'
            'PSOLID,302,400,15\n'
            'PBAR,303,400,0.2,0.01,0.01,0.02\n'
            'PROD,304,400,0.3,0.01\n'
            'MAT1,400,3.0e7,,0.3,0.28\n'
            'MAT8,401,2.0e7,1.5e6,0.3,7.0e5,,,0.06\n'
            'NSM,801,PSHELL,300,0.05\n'
            'NSMADD,800,801\n'
            'SPC,501,100,123456,0.0\n'
            'SPC1,502,123,103\n'
            'SPCADD,500,501,502\n'
            'MPC,601,101,1,1.0,102,1,-1.0\n'
            'MPCADD,600,601\n'
            'FORCE,701,105,0,100.0,1.0,0.0,0.0\n'
            'MOMENT,701,106,0,50.0,0.0,1.0,0.0\n'
            'PLOAD2,702,10.0,200\n'
            'PLOAD4,703,201,5.0\n'
            'GRAV,704,0,386.4,0.0,0.0,-1.0\n'
            'LOAD,700,1.0,1.0,701,2.0,702,1.0,703,\n'
            ',1.0,704\n'
            'EIGRL,900,,,5\n'
            'ENDDATA\n'
        )
        model = BDF(log=self.log)
        model.read_bdf(StringIO(bdf_str), xref=True)

        mass0, cg0, inertia0 = _total_mass_props(model, nsm_id=800)
        _, subcase_loads0 = model.sum_forces_moments()
        f0 = subcase_loads0[1].copy()

        model, mapper = bdf_renumber(
            model, None,
            starting_id_dict={
                'nid': 10, 'eid': 20, 'pid': 30, 'mid': 40, 'cid': 5,
                'spc_id': 50, 'mpc_id': 60, 'load_id': 70, 'nsm_id': 80, 'method_id': 90,
            },
            log=self.log,
        )

        # Verify Case Control updates
        sub1 = model.case_control_deck.subcases[1]
        self.assertEqual(sub1.get_parameter('SPC')[0], mapper['spcs'][500])
        self.assertEqual(sub1.get_parameter('MPC')[0], mapper['mpcs'][600])
        self.assertEqual(sub1.get_parameter('LOAD')[0], mapper['LOAD'][700])
        self.assertEqual(sub1.get_parameter('NSM')[0], mapper['NSM'][800])
        self.assertEqual(sub1.get_parameter('METHOD')[0], mapper['METHOD'][900])

        # Verify Case Control SET 10 (nodal) and SET 20 (elemental)
        set10_vals, _ = model.case_control_deck.subcases[0].get_parameter('SET 10')
        self.assertEqual(set10_vals, [mapper['nodes'][100], mapper['nodes'][101], mapper['nodes'][102]])
        set20_vals, _ = model.case_control_deck.subcases[0].get_parameter('SET 20')
        self.assertEqual(set20_vals, [mapper['elements'][200], mapper['elements'][201]])

        # Verify CBAR g0 was remapped (old 101 -> new)
        self.assertEqual(int(model.cbar.g0[0]), mapper['nodes'][101])
        # Verify PSOLID cordm was remapped (old 15 -> 5)
        self.assertEqual(int(model.psolid.coord_id[0]), 5)
        # Verify NSM pid_eid was remapped (old 300 -> new)
        self.assertEqual(int(model.nsm.pid_eid[0]), mapper['properties'][300])

        # Mass, CG, inertia invariance (including NSM!)
        new_nsm_id = mapper['NSM'][800]
        mass1, cg1, inertia1 = _total_mass_props(model, nsm_id=new_nsm_id)
        self.assertAlmostEqual(mass1, mass0, places=10)
        np.testing.assert_allclose(cg1, cg0, atol=1e-10)
        np.testing.assert_allclose(inertia1, inertia0, atol=1e-10)

        # Force & moment invariance
        _, subcase_loads1 = model.sum_forces_moments()
        np.testing.assert_allclose(subcase_loads1[1], f0, rtol=1e-10, atol=1e-10)

        # Round-trip write + read preserves mass, CG, inertia, forces, and case control
        model2 = _roundtrip(model, self.log, size=16)
        mass2, cg2, inertia2 = _total_mass_props(model2, nsm_id=new_nsm_id)
        self.assertAlmostEqual(mass2, mass0, places=8)
        np.testing.assert_allclose(cg2, cg0, atol=1e-8)
        np.testing.assert_allclose(inertia2, inertia0, atol=1e-8)
        _, subcase_loads2 = model2.sum_forces_moments()
        np.testing.assert_allclose(subcase_loads2[1], f0, rtol=1e-8, atol=1e-8)

    def test_renumber_dynamic_tables_suport_and_dmig(self):
        """Tests dynamic cards, tables, MATT1, SUPORT/SUPORT1, PARAM,GRDPNT, and DMIG."""
        model = BDF(log=self.log)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [1., 0., 0.])
        model.add_spoint([100])
        model.add_crod(50, 60, [10, 20])
        model.add_prod(60, 70, 1.0)
        model.add_mat1(70, 1.0e7, None, 0.3, rho=0.1)
        model.add_tablem1(800, [0., 100.], [1.0, 0.9])
        model.add_matt1(70, e_table=800)
        model.add_tabled1(801, [0., 1.], [0., 1.])
        model.add_darea(900, 20, 1, 10.0)
        model.add_tload1(950, 900, 801)
        model.add_dload(960, 1.0, [1.0], [950])
        model.add_eigrl(1000, nd=3)
        model.add_freq1(1100, 1.0, 1.0, 5)
        model.add_tstep(1200, [10], [0.01], [1])
        model.add_nlparm(1300, ninc=10)
        model.add_suport([10], ['123'])
        model.add_suport1(1400, [20], ['123'])
        model.add_param('GRDPNT', [10])
        GCj = [(10, 1), (10, 1), (20, 1), (100, 0)]
        GCi = [(10, 1), (20, 1), (20, 1), (100, 0)]
        dmig = model.add_dmig('KDMIG', 6, 2, None, GCj, GCi, [1.e4, -1.e4, 1.e4, 5.])
        K0 = dmig.get_matrix(apply_symmetry=True)[0]
        model.setup()

        model, mapper = bdf_renumber(model, None, log=self.log)

        # Nodes: 10->1, 20->2; SPOINT 100 untouched
        np.testing.assert_array_equal(model.grid.node_id, [1, 2])
        np.testing.assert_array_equal(model.spoint.ids, [100])
        # PARAM,GRDPNT updated 10->1
        self.assertEqual(model.params['GRDPNT'].values[0], 1)

        # Tables renumbered consistently on MATT1 and TLOAD1
        new_t800 = mapper['tables'][800]
        new_t801 = mapper['tables'][801]
        self.assertIn(new_t800, model.tables_m)
        self.assertIn(new_t801, model.tables_d)
        self.assertEqual(int(model.matt1.e_table[0]), new_t800)
        self.assertEqual(int(model.tload1.tabled_id[0]), new_t801)

        # DAREA & TLOAD1 & DLOAD consistency
        new_darea = mapper['LOAD'][900]
        new_tload = mapper['DLOAD'][950]
        new_dload = mapper['DLOAD'][960]
        self.assertEqual(int(model.darea.load_id[0]), new_darea)
        self.assertEqual(int(model.tload1.excite_id[0]), new_darea)
        self.assertEqual(int(model.tload1.load_id[0]), new_tload)
        self.assertEqual(int(model.dload._idi[0]), new_dload)
        self.assertEqual(int(model.dload._ids_data[0]), new_tload)

        # Dicts re-keyed properly
        self.assertIn(1, model.methods)
        self.assertIn(1, model.frequencies)
        self.assertIn(1, model.tsteps)
        self.assertIn(1, model.nlparms)

        # SUPORT (id=0) preserved; SUPORT1 (1400->1) remapped
        self.assertEqual(model.suport.suport_id.tolist(), [0, 1])
        self.assertEqual(model.suport.node_id.tolist(), [1, 2])

        # DMIG GCi/GCj remapped and matrix identical
        dmig_new = model.dmig['KDMIG']
        self.assertEqual(dmig_new.GCj.tolist(), [[1, 1], [1, 1], [2, 1], [100, 0]])
        self.assertEqual(dmig_new.GCi.tolist(), [[1, 1], [2, 1], [2, 1], [100, 0]])
        K1, _, _ = dmig_new.get_matrix(apply_symmetry=True)
        np.testing.assert_array_equal(K1, K0)

        # Round-trip
        model2 = _roundtrip(model, self.log, punch=True)
        self.assertEqual(model2.dmig['KDMIG'].GCj.tolist(), [[1, 1], [1, 1], [2, 1], [100, 0]])

    def test_renumber_aero_caero_spline(self):
        """Tests CAERO1, PAERO1, SPLINE1 box shifting, SET1, FLFACT, and FLUTTER."""
        model = BDF(log=self.log)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [1., 0., 0.])
        model.add_grid(30, [1., 2., 0.])
        model.add_grid(40, [0., 2., 0.])
        model.add_cquad4(100, 200, [10, 20, 30, 40])
        model.add_pshell(200, mid1=300, t=0.1)
        model.add_mat1(300, 1.0e7, None, 0.3, rho=0.1)

        # CAERO1 with 2x3 = 6 boxes: box IDs 1000..1005
        model.add_card(['PAERO1', 500], 'PAERO1')
        model.add_caero1(1000, 500, 1, [0., 0., 0.], 1.0, [0., 2., 0.], 1.0,
                         nspan=3, nchord=2)
        model.add_set1(700, [10, 20, 30, 40])
        model.add_spline1(800, 1000, 1000, 1005, 700)
        model.add_flfact(901, [1.0])
        model.add_flfact(902, [0.5])
        model.add_flfact(903, [100.0, 200.0])
        model.add_flutter(950, 'PK', 901, 902, 903)
        model.setup()

        model, mapper = bdf_renumber(
            model, None,
            starting_id_dict={'caero_id': 10, 'spline_id': 20, 'set_id': 30,
                              'flfact_id': 40, 'flutter_id': 50},
            log=self.log,
        )
        self.assertEqual(int(model.caero1.element_id[0]), 10)
        self.assertEqual(int(model.caero1.property_id[0]), 1)
        self.assertEqual(int(model.spline1.spline_id[0]), 20)
        self.assertEqual(int(model.spline1.caero_id[0]), 10)
        self.assertEqual(model.spline1.box_id[0].tolist(), [10, 15])
        self.assertEqual(int(model.spline1.set_id[0]), 30)
        self.assertEqual(int(model.set1.set_id[0]), 30)
        self.assertEqual(model.set1.ids.tolist(), [1, 2, 3, 4])
        self.assertEqual(int(model.flutter.flutter_id[0]), 50)
        self.assertEqual(int(model.flutter.density_flfact_id[0]), 40)
        self.assertEqual(int(model.flutter.mach_flfact_id[0]), 41)
        self.assertEqual(int(model.flutter.rfreq_velocity_flfact_id[0]), 42)

        model2 = _roundtrip(model, self.log, punch=True)
        self.assertEqual(model2.spline1.box_id[0].tolist(), [10, 15])

    def test_renumber_real_models(self):
        """Tests renumbering real repository models and verifies mass invariance."""
        model_files = [
            os.path.join(MODEL_PATH, 'unit', 'cbush', 'cbush.dat'),
            os.path.join(MODEL_PATH, 'complex', 'tet10', 'Simple_Example.bdf'),
            os.path.join(MODEL_PATH, 'iSat', 'ISat_Dploy_Sm.dat'),
            os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.bdf'),
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            for idx, bdf_filename in enumerate(model_files):
                if not os.path.exists(bdf_filename):
                    continue
                orig = read_bdf(bdf_filename, log=self.log)
                mass0, cg0, _ = _total_mass_props(orig)

                out_file = os.path.join(tmpdir, f'renumbered_{idx}.bdf')
                renum, mapper = bdf_renumber(bdf_filename, out_file, size=16, log=self.log)
                mass1, cg1, _ = _total_mass_props(renum)
                self.assertAlmostEqual(mass1, mass0, places=6, msg=bdf_filename)
                if mass0 > 0:
                    np.testing.assert_allclose(cg1, cg0, rtol=1e-6, atol=1e-6)

                reloaded = read_bdf(out_file, log=self.log)
                mass2, cg2, _ = _total_mass_props(reloaded)
                self.assertAlmostEqual(mass2, mass0, places=5, msg=bdf_filename)
                if mass0 > 0:
                    np.testing.assert_allclose(cg2, cg0, rtol=1e-5, atol=1e-5)

    def test_renumber_helpers_and_validation(self):
        """Tests helper functions and invalid starting_id_dict validation."""
        model = BDF(log=self.log)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [1., 0., 0.])
        model.add_crod(50, 60, [10, 20])
        model.add_prod(60, 70, 1.0)
        model.add_mat1(70, 1.0e7, None, 0.3)
        model.setup()

        starts = get_renumber_starting_ids_from_model(model)
        self.assertEqual(starts['nid'], 21)
        self.assertEqual(starts['eid'], 51)
        self.assertEqual(starts['pid'], 61)
        self.assertEqual(starts['mid'], 71)
        self.assertEqual(starts['cid'], 1)

        _, mapper = bdf_renumber(model, None, starting_id_dict=starts, log=self.log)
        next_starts = get_starting_ids_dict_from_mapper(model, mapper)
        self.assertEqual(next_starts['nid'], 23)
        self.assertEqual(next_starts['eid'], 52)
        self.assertEqual(next_starts['pid'], 62)
        self.assertEqual(next_starts['mid'], 72)

        with self.assertRaises(KeyError):
            bdf_renumber(model, None, starting_id_dict={'bad_key': 1}, log=self.log)
        with self.assertRaises(TypeError):
            bdf_renumber(model, None, starting_id_dict={'nid': 'abc'}, log=self.log)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
