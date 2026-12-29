"""Unit tests for ``pyNastran.bdfv.to_bdf`` (BDF <-> BDFv conversion)."""
import unittest
import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.bdfv.bdf import BDF as BDFv
from pyNastran.bdfv.to_bdf import (
    CardStorageWriter,
    bdf_to_bdf_vectorized,
    bdf_vectorized_to_bdf,
)


def _build_rich_bdf() -> BDF:
    """Builds a non-vectorized BDF covering geometry, elements, properties, loads, SPCs, thermal, acoustic, aero."""
    model = BDF(debug=False)
    model.add_param('POST', -1)
    model.add_eigrl(10, nd=5)
    model.add_tabled1(100, [0., 1.], [0., 1.])
    model.add_nlparm(1, ninc=10)
    model.add_mkaero1([0.5], [0.1, 0.2])
    model.add_aero(100., 1.0, 1.225)

    model.add_cord2r(1, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
    coords = [
        (1, [0., 0., 0.]), (2, [1., 0., 0.]), (3, [1., 1., 0.]), (4, [0., 1., 0.]),
        (5, [0., 0., 1.]), (6, [1., 0., 1.]), (7, [1., 1., 1.]), (8, [0., 1., 1.]),
        (9, [0.5, 0., 0.]), (10, [1., 0.5, 0.]), (11, [0.5, 1., 0.]), (12, [0., 0.5, 0.]),
        (13, [0.5, 0.5, 0.]), (14, [0.5, 0.5, 2.]),
    ]
    for nid, xyz in coords:
        model.add_grid(nid, xyz, cp=0, cd=0)

    model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
    model.add_pshell(1, mid1=1, t=0.1, nsm=0.01)
    model.add_pcomp(2, [1, 1], [0.05, 0.05], [0., 90.], ['YES', 'NO'], lam='SYM', ft='HILL')
    model.add_pcompg(3, [10, 20], [1, 1], [0.05, 0.05], [0., 45.], ['YES', 'NO'])
    model.add_psolid(4, 1)
    model.add_pshear(5, 1, 0.1)
    model.add_pbar(6, 1, 0.5, 0.1, 0.1, 0.1)

    # Shells & shear
    model.add_cquad4(1, 1, [1, 2, 3, 4], theta_mcid=0.0, zoffset=0.05, T1=0.1, T2=0.1, T3=0.1, T4=0.1)
    model.add_cquad8(2, 1, [1, 2, 3, 4, 9, 10, 11, 12])
    model.add_cquadr(3, 2, [1, 2, 3, 4], theta_mcid=1)
    model.add_ctria3(4, 1, [1, 2, 3], T1=0.1, T2=0.1, T3=0.1)
    model.add_ctria6(5, 1, [1, 2, 3, 9, 10, None])
    model.add_ctriar(6, 3, [1, 2, 3])
    model.add_cshear(7, 5, [1, 2, 3, 4])
    model.add_cbar(8, 6, [1, 2], [0., 1., 0.], None)

    # Solids (linear and quadratic)
    model.add_chexa(10, 4, [1, 2, 3, 4, 5, 6, 7, 8])
    model.add_ctetra(11, 4, [1, 2, 3, 5])
    model.add_ctetra(12, 4, [1, 2, 3, 5, 9, 10, 13, None, None, None])
    model.add_cpenta(13, 4, [1, 2, 3, 5, 6, 7])
    model.add_cpyram(14, 4, [1, 2, 3, 4, 14])

    # Rigid elements
    model.add_rbe2(20, 1, '123456', [2, 3])
    model.add_rbe3(21, 14, '123', [1.0], ['123'], [[1, 2, 3, 4]], Gmi=[5], Cmi=['1'])

    # Loads & SPCs & TIC & SUPORT1 & ASET
    model.add_force(1, 3, 10., [1., 0., 0.], cid=0)
    model.add_moment(1, 4, 5., [0., 0., 1.], cid=1)
    model.add_pload2(2, 3.0, [1])
    model.add_pload4(3, [1], [2.0, 2.0, 2.0, 2.0], cid=0, nvector=[0., 0., 1.])
    model.add_spc(10, [1], ['123456'], [0.0])
    model.add_spc1(11, '123', [2, 3])
    model.add_spcd(12, [4], ['1'], [0.01])
    model.add_tic(13, [1], [1], u0=0.0, v0=1.0)
    model.add_suport1(14, [1], ['123'])
    model.add_aset([1, 2], '123')

    # Monitor point & acoustic
    model.add_monpnt1('MP1', 'LABEL1', 1, '123456', [0., 0., 0.], cp=0, cd=0)
    model.add_acmodl('NONE', 1, 2)
    model.add_amlreg(1, 2, 'AML_NAME', [10])
    model.add_micpnt(1, 1, 'MIC_NAME')
    return model


class TestToBDF(unittest.TestCase):
    """Tests BDF <-> BDFv conversion in pyNastran.bdfv.to_bdf."""

    def test_card_storage_writer(self):
        """Tests CardStorageWriter splitting, comments, continuations, writelines, and debug."""
        writer = CardStorageWriter(debug=True)
        writer.write('$ comment line\n\nGRID           1       0      0.      0.      0.\n')
        writer.writelines([
            'CORD2R*                1               0              0.              0.\n',
            '*                     0.              0.              0.              1.\n',
            '               1.      0.      0.\n',
        ])
        cards = writer.cards
        self.assertEqual(len(cards), 2)
        self.assertTrue(cards[0].startswith('GRID'))
        self.assertTrue(cards[1].startswith('CORD2R*'))
        self.assertEqual(len(cards[1].strip().splitlines()), 3)

    def test_bdf_to_bdfv_and_back_roundtrip(self):
        """Tests bdf_to_bdf_vectorized and bdf_vectorized_to_bdf (with and without clean_parent / include_grid)."""
        model0 = _build_rich_bdf()
        modelv = bdf_to_bdf_vectorized(model0, clean_parent=False)

        self.assertEqual(modelv.grid.n, 14)
        self.assertEqual(modelv.cquad4.n, 1)
        self.assertEqual(modelv.chexa.n, 1)
        self.assertEqual(modelv.rbe2.n, 1)
        self.assertEqual(modelv.rbe3.n, 1)
        self.assertEqual(modelv.acmodl.n, 1)
        self.assertEqual(modelv.amlreg.n, 1)
        self.assertEqual(modelv.micpnt.n, 1)
        self.assertEqual(modelv.monpnt1.n, 1)

        # Convert back to BDF (include_grid=True, clean_parent=False)
        model1 = bdf_vectorized_to_bdf(modelv, clean_parent=False, include_grid=True)
        self.assertEqual(len(model1.nodes), 14)
        self.assertIn(1, model1.elements)
        self.assertIn(10, model1.elements)
        self.assertIn(20, model1.rigid_elements)
        self.assertIn(21, model1.rigid_elements)
        self.assertIsNotNone(model1.acmodl)
        self.assertIn(1, model1.amlreg)
        self.assertIn(1, model1.micpnt)
        self.assertEqual(len(model1.monitor_points), 1)
        self.assertIn(1, model1.nlparms)
        self.assertEqual(len(model1.mkaeros), 1)

        # include_grid=False skips GRID/CORDx
        model_nogrid = bdf_vectorized_to_bdf(modelv, clean_parent=False, include_grid=False)
        self.assertEqual(len(model_nogrid.nodes), 0)
        self.assertIn(1, model_nogrid.elements)

        # clean_parent=True on both directions
        model_clean_src = _build_rich_bdf()
        modelv_clean = bdf_to_bdf_vectorized(model_clean_src, clean_parent=True)
        self.assertFalse(hasattr(model_clean_src, 'nodes'))

        model_back_clean = bdf_vectorized_to_bdf(modelv_clean, clean_parent=True, include_grid=True)
        self.assertFalse(hasattr(modelv_clean, 'grid'))
        self.assertEqual(len(model_back_clean.nodes), 14)

    def test_v2b_thermal_cards(self):
        """Tests _v2b_thermal conversion of all thermal/radiation cards from BDFv to BDF."""
        modelv = BDFv(debug=False)
        for nid in range(1, 9):
            modelv.add_grid(nid, [float(nid), 0., 0.])
        modelv.add_mat4(1, 1.0)
        modelv.add_phbdy(1, 1.0)
        modelv.add_pconv(1, 1)
        modelv.add_pconvm(2, 1, coeff=0.023)
        modelv.add_pshell(1, mid1=1, t=0.1)
        modelv.add_cquad4(1, 1, [1, 2, 3, 4])

        modelv.add_chbdye(10, 1, 1, iview_front=0, iview_back=0, rad_mid_front=0, rad_mid_back=0)
        modelv.add_chbdyg(11, 'AREA4', [1, 2, 3, 4])
        modelv.add_chbdyp(12, 1, 'LINE', 1, 2)
        modelv.add_temp(1, {1: 100.0, 2: 200.0})
        modelv.add_qbdy1(2, 5.0, [10])
        modelv.add_qbdy2(3, 10, [1.0, 2.0, 3.0, 4.0])
        modelv.add_qbdy3(4, 2.5, [10], control_node=0)
        modelv.add_qhbdy(5, 'AREA4', 1.5, [1, 2, 3, 4], area_factor=1.0)
        modelv.add_qvol(6, 10.0, 0, [1])
        modelv.add_conv(10, 1, [1, 2, 3, 4, 0, 0, 0, 0], film_node=0, control_node=0)
        modelv.add_convm(11, 2, 1, film_node=0, cntmdot=0, ta2=2, mdot=1.0)
        modelv.add_radbc(1, 0.5, 0, [10])
        modelv.add_radmtx(1, 1, [0.2, 0.3])
        modelv.add_radlst(1, [10], matrix_type=1)
        modelv.setup(run_geom_check=False)

        model = bdf_vectorized_to_bdf(modelv, clean_parent=False)
        self.assertIn(10, model.elements)
        self.assertIn(11, model.elements)
        self.assertIn(12, model.elements)
        self.assertIn(1, model.loads)
        self.assertIn(2, model.loads)
        self.assertIn(3, model.loads)
        self.assertIn(4, model.loads)
        self.assertIn(5, model.loads)
        self.assertIn(6, model.loads)
        self.assertIn(10, model.bcs)
        self.assertIn(11, model.bcs)
        self.assertIn((1, 1), model.radmtx)
        self.assertIn(1, model.radlsts)

    def test_initial_superelement_models_roundtrip(self):
        """Tests _copy_common converts initial_superelement_models without infinite recursion."""
        parent = BDF(debug=False)
        parent.add_grid(1, [0., 0., 0.])
        child = BDF(debug=False)
        child.add_grid(10, [1., 2., 3.])
        parent.initial_superelement_models.append(child)

        parent_v = bdf_to_bdf_vectorized(parent, clean_parent=False)
        self.assertEqual(len(parent_v.initial_superelement_models), 1)
        self.assertEqual(len(parent.initial_superelement_models), 1)
        np.testing.assert_array_equal(parent_v.initial_superelement_models[0].grid.node_id, [10])

        parent_back = bdf_vectorized_to_bdf(parent_v, clean_parent=False)
        self.assertEqual(len(parent_back.initial_superelement_models), 1)
        self.assertIn(10, parent_back.initial_superelement_models[0].nodes)

    def test_to_bdfv_to_bdf_methods_and_cross_class_obj_load(self):
        """Tests BDF.to_bdfv / BDFv.to_bdf and cross-class .obj load without cross-imports."""
        import tempfile
        from pathlib import Path
        from pyNastran.bdfv.to_bdf import bdf_to_bdfv, bdfv_to_bdf

        model_leg = BDF(debug=None)
        model_leg.case_control_deck = 'SUBCASE 1\n  DISP = ALL\n'
        model_leg.add_grid(1, [1.23456789012345, 2.5, 3.75])
        model_leg.add_grid(2, [4.0, 5.0, 6.0])

        # Method-based conversion in both directions
        model_vec = model_leg.to_bdfv()
        self.assertIsInstance(model_vec, BDFv)
        self.assertIs(model_vec.to_bdfv(), model_vec)
        np.testing.assert_array_equal(model_vec.grid.node_id, [1, 2])
        self.assertEqual(model_vec.grid.xyz[0, 0], 1.23456789012345)
        self.assertIn(1, model_vec.subcases)

        model_back = model_vec.to_bdf()
        self.assertIsInstance(model_back, BDF)
        self.assertIs(model_back.to_bdf(), model_back)
        self.assertEqual(model_back.nodes[1].xyz[0], 1.23456789012345)

        # Functional aliases
        self.assertIsInstance(bdf_to_bdfv(model_back, clean_parent=False), BDFv)
        self.assertIsInstance(bdfv_to_bdf(model_vec, clean_parent=False), BDF)

        # Cross-class .obj save/load in both directions
        with tempfile.TemporaryDirectory() as tmpdir:
            leg_obj = Path(tmpdir) / 'legacy.obj'
            vec_obj = Path(tmpdir) / 'vector.obj'
            model_leg.save(str(leg_obj), unxref=True)
            model_vec.save(str(vec_obj), unxref=True)

            loaded_vec = BDFv(debug=False)
            loaded_vec.load(str(leg_obj))
            np.testing.assert_array_equal(loaded_vec.grid.node_id, [1, 2])
            self.assertEqual(loaded_vec.grid.xyz[0, 0], 1.23456789012345)

            loaded_leg = BDF(debug=False)
            loaded_leg.load(str(vec_obj))
            self.assertEqual(sorted(loaded_leg.nodes.keys()), [1, 2])
            self.assertEqual(loaded_leg.nodes[1].xyz[0], 1.23456789012345)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
