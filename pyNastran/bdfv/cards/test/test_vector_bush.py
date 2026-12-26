"""
Unit tests for ``pyNastran.bdfv.cards.elements.bush``:
 - CBUSH, PBUSH, PBUSHT
 - CBUSH1D, PBUSH1D
"""
from io import StringIO
import unittest

import numpy as np

from pyNastran.bdfv.bdf import BDF, BDFCard
from pyNastran.bdfv.cards.elements.bush import (
    _set_fields_pbush,
    read_pbush_rcv,
    read_pbush1d_spring,
    read_pbush1d_damper,
    read_pbush1d_shock,
    read_pbush1d_gener,
)


def _make_base_model() -> BDF:
    """Creates a minimal BDFv model with grids, R/C/S coords, and default PBUSH."""
    model = BDF(debug=False)
    model.add_cord2r(1, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
    model.add_cord2c(2, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
    model.add_cord2s(3, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
    model.add_grid(1, [0., 0., 0.], cp=0)
    model.add_grid(2, [2., 0., 0.], cp=1)
    model.add_grid(3, [1., 1., 0.], cp=2)
    model.add_grid(4, [1., 0., 1.], cp=3)
    return model


def _make_cbush_model() -> BDF:
    model = _make_base_model()
    model.add_pbush(10, k=[1e4, 2e4, 3e4, 0., 0., 0.], b=[0.] * 6, ge=[0.] * 6, mass=2.5)
    return model


class TestVectorBush(unittest.TestCase):
    """Comprehensive tests for CBUSH, PBUSH, PBUSHT, CBUSH1D, PBUSH1D."""

    def test_cbush_add_parse_geometry_and_convert(self):
        """Tests CBUSH add, add_card, parse_cards, _save append, slice, set_used, geometry, convert."""
        model = _make_base_model()
        model.add_pbush(10, k=[1e4, 2e4, 3e4, 0., 0., 0.], b=[0.] * 6, ge=[0.] * 6, mass=2.5)

        # Direct add() with g0, x, cid, s, ocid, si
        model.cbush.add(1, 10, [1, 2], x=[0., 1., 0.], g0=None, cid=None, s=0.5, ocid=-1, si=[np.nan, np.nan, np.nan])
        model.cbush.add(2, 10, [1, 2], x=None, g0=3, cid=-1, s=0.25, ocid=1, si=[0.1, 0.2, 0.3])
        model.cbush.add(3, 10, [2, 3], x=[1., 0., 0.], g0=None, cid=1, s=0.5, ocid=-1, si=[np.nan, np.nan, np.nan])
        model.cbush.add(4, 10, [3, 4], x=[1., 2., 3.], g0=None, cid=-1, s=0.5, ocid=-1, si=[np.nan, np.nan, np.nan])
        model.cbush.add(5, 10, [4, 1], x=[1., 2., 3.], g0=None, cid=-1, s=0.5, ocid=-1, si=[np.nan, np.nan, np.nan])

        # add_card() with x vector, g0, and blank x1_g0
        model.add_card(['CBUSH', '6', '10', '1', '2', '0.', '1.', '0.', '', '0.4', '1', '0.1', '0.2', '0.3'], 'CBUSH')
        model.add_card(['CBUSH', '7', '10', '1', '2', '3', '', '', '0'], 'CBUSH')
        model.add_card(['CBUSH', '8', '10', '1', '2', '', '', '', '1'], 'CBUSH')

        model.setup()
        cbush = model.cbush
        self.assertEqual(cbush.n, 8)
        self.assertEqual(cbush.max_id, 10)
        self.assertTrue(np.any(cbush.is_x))
        self.assertTrue(np.any(cbush.is_g0))
        # Verify g0 convention: 0 for x-defined, >0 for g0-defined, -1 for blank/cid-only
        self.assertEqual(cbush.g0[0], 0)   # eid 1: x=[0,1,0]
        self.assertEqual(cbush.g0[1], 3)   # eid 2: g0=3
        self.assertEqual(cbush.g0[7], -1)  # eid 8: blank x1_g0, cid=1
        self.assertTrue(cbush.is_x[0] and not cbush.is_g0[0])
        self.assertTrue(cbush.is_g0[1] and not cbush.is_x[1])
        self.assertTrue(not cbush.is_x[7] and not cbush.is_g0[7])

        # Verify x vector is written (not dropped as blank) in both size=8 and size=16
        out8 = cbush.slice_card_by_id([1]).write(size=8)
        out16 = cbush.slice_card_by_id([1]).write(size=16)
        self.assertIn('1.', out8)
        self.assertIn('1.', out16)

        # si property getter/setter
        si_orig = cbush.si.copy()
        cbush.si = si_orig
        np.testing.assert_array_equal(cbush.si, si_orig)

        # Append via _save when already populated
        cbush.add(9, 10, [1, 2], x=None, g0=3, cid=0, s=0.5, ocid=-1, si=[np.nan, np.nan, np.nan])
        cbush.parse_cards()
        self.assertEqual(cbush.n, 9)

        # Slicing
        sliced = cbush.slice_card_by_id([1, 2, 7])
        self.assertEqual(sliced.n, 3)
        np.testing.assert_array_equal(sliced.element_id, [1, 2, 7])

        # set_used and geom_check
        used_dict = {'node_id': [], 'property_id': [], 'coord_id': []}
        cbush.set_used(used_dict)
        self.assertTrue(len(used_dict['node_id']) == 1)
        self.assertTrue(len(used_dict['property_id']) == 1)
        self.assertTrue(len(used_dict['coord_id']) == 1)
        missing = {}
        cbush.geom_check(missing)

        # mass, length, centroid, get_xyz, get_bar_vector, get_axes
        np.testing.assert_allclose(cbush.mass(), np.full(9, 2.5))
        lengths = cbush.length()
        self.assertEqual(len(lengths), 9)
        np.testing.assert_allclose(lengths[0], 2.0)
        centroids = cbush.centroid()
        self.assertEqual(centroids.shape, (9, 3))
        np.testing.assert_allclose(centroids[0], [1., 0., 0.])

        xyz1, xyz2 = cbush.get_xyz()
        self.assertEqual(xyz1.shape, (9, 3))
        self.assertEqual(xyz2.shape, (9, 3))

        # Test get_bar_vector / get_axes on elements with both cid==-1 and cid>=0
        sub = cbush.slice_card_by_id([1, 2, 3, 7])
        sxyz1, sxyz2 = sub.get_xyz()
        v, ihat, yhat, zhat, wa, wb = sub.get_axes(sxyz1, sxyz2)
        self.assertEqual(ihat.shape, (4, 3))
        np.testing.assert_allclose(ihat[0], [1., 0., 0.], atol=1e-12)
        np.testing.assert_allclose(yhat[0], [0., 1., 0.], atol=1e-12)
        np.testing.assert_allclose(zhat[0], [0., 0., 1.], atol=1e-12)
        np.testing.assert_array_equal(wa, np.zeros((4, 3)))
        np.testing.assert_array_equal(wb, np.zeros((4, 3)))

        # convert() scales x (R, C, S coords), s, and si
        s_before = cbush.s.copy()
        x_before = cbush.x.copy()
        cbush.convert(xyz_scale=2.0)
        np.testing.assert_allclose(cbush.s, s_before * 2.0)
        # Element 1 has ga=1 (cp=0, R) -> all 3 components scaled by 2
        np.testing.assert_allclose(cbush.x[0], x_before[0] * 2.0)
        # Element 4 has ga=3 (cp=2, C) -> r and z scaled, theta unchanged
        np.testing.assert_allclose(cbush.x[3], [2., 2., 6.])
        # Element 5 has ga=4 (cp=3, S) -> r scaled, theta and phi unchanged
        np.testing.assert_allclose(cbush.x[4], [2., 2., 3.])

    def test_cbush_write_file_variants(self):
        """Tests CBUSH write_file_8 and write_file(size=16) across all formatting branches."""
        # 1. Empty card -> writes nothing
        m_empty = _make_base_model()
        buf = StringIO()
        m_empty.cbush.write_file_8(buf)
        self.assertEqual(buf.getvalue(), '')

        # 2. Single-line no_cid, all_g0_none
        m1 = _make_cbush_model()
        m1.cbush.add(1, 10, [1, 2], x=None, g0=-1, cid=-1, s=0.5, ocid=-1, si=[np.nan]*3)
        m1.setup()
        out = m1.cbush.write(size=8)
        self.assertIn('CBUSH', out)

        # 3. Single-line no_cid, all_g0_pos
        m2 = _make_cbush_model()
        m2.cbush.add(1, 10, [1, 2], x=None, g0=3, cid=-1, s=0.5, ocid=-1, si=[np.nan]*3)
        m2.setup()
        out2 = m2.cbush.write(size=8)
        self.assertIn('CBUSH', out2)

        # 4. Single-line with cid and mixed g0 / x (g0=0 triggers use_x branch)
        m3 = _make_cbush_model()
        m3.cbush.add(1, 10, [1, 2], x=None, g0=3, cid=1, s=0.5, ocid=-1, si=[np.nan]*3)
        m3.cbush.add(2, 10, [1, 2], x=[0., 1., 0.], g0=None, cid=-1, s=0.5, ocid=-1, si=[np.nan]*3)
        m3.setup()
        m3.cbush.g0[1] = 0
        out3 = m3.cbush.write(size=8)
        self.assertIn('CBUSH', out3)

        # 5. Multiline: all have line 2 (n_line2 == m) + all_g0_pos
        m4 = _make_cbush_model()
        m4.cbush.add(1, 10, [1, 2], x=None, g0=3, cid=1, s=0.25, ocid=1, si=[0.1, 0.2, 0.3])
        m4.setup()
        out4 = m4.cbush.write(size=8)
        self.assertEqual(len(out4.strip().splitlines()), 2)

        # 6. Multiline: mixed line1-only and line1+line2 + mixed g0/x
        m5 = _make_cbush_model()
        m5.cbush.add(1, 10, [1, 2], x=None, g0=3, cid=1, s=0.5, ocid=-1, si=[np.nan]*3)
        m5.cbush.add(2, 10, [1, 2], x=[0., 1., 0.], g0=None, cid=-1, s=0.3, ocid=1, si=[0.1, 0.2, 0.3])
        m5.cbush.add(3, 10, [1, 2], x=None, g0=-1, cid=-1, s=0.5, ocid=-1, si=[np.nan]*3)
        m5.setup()
        m5.cbush.g0[1] = 0
        out5 = m5.cbush.write(size=8)
        self.assertEqual(len(out5.strip().splitlines()), 4)

        # 7. Size=16 with g0==-1, g0>0, g0==0 (x), and si
        out16 = m5.cbush.write(size=16)
        self.assertIn('CBUSH*', out16)

        # 8. max_id >= 100_000_000 auto-promotes write_file_8 to size=16
        m6 = _make_cbush_model()
        m6.cbush.add(100_000_001, 10, [1, 2], x=None, g0=-1, cid=-1, s=0.5, ocid=-1, si=[np.nan]*3)
        m6.setup()
        buf6 = StringIO()
        m6.cbush.write_file_8(buf6)
        self.assertIn('CBUSH*', buf6.getvalue())

        # 9. NaN in s raises RuntimeError
        m7 = _make_cbush_model()
        m7.cbush.add(1, 10, [1, 2], x=None, g0=-1, cid=-1, s=np.nan, ocid=-1, si=[np.nan]*3)
        m7.setup()
        with self.assertRaises(RuntimeError):
            m7.cbush.write_file_8(StringIO())

    def test_pbush_and_pbusht(self):
        """Tests PBUSH (add, add_card, _save, slice, convert, write_file, errors) and PBUSHT."""
        model = _make_base_model()

        # PBUSH.add with scalar float k/b/ge
        model.pbush.add(1, k=100., b=2.0, ge=0.05, rcv=[1., 1., 1., 1.], mass=0.0,
                        alpha=np.nan, tref=np.nan, coincident_length=np.nan, comment='scalar')

        # PBUSH.add_card with K, B, GE, RCV, M, T
        card_fields = [
            'PBUSH', '2', 'K', '1.0', '2.0', '3.0', '4.0', '5.0', '6.0',
            '', 'B', '0.1', '0.2', '0.3', '0.4', '0.5', '0.6',
            '', 'GE', '0.01', '0.02', '0.03', '0.04', '0.05', '0.06',
            '', 'RCV', '1.5', '2.5', '3.5', '4.5', '', '',
            '', 'M', '3.5', '', '', '', '', '',
            '', 'T', '1.2e-5', '20.0', '0.01',
        ]
        model.add_card(card_fields, 'PBUSH', comment='full')

        # Unsupported PBUSH pname raises RuntimeError
        with self.assertRaises(RuntimeError):
            model.pbush.add_card(BDFCard(['PBUSH', '99', 'BAD', '1.0']), ifile=0)

        # read_pbush_rcv directly
        rcv = read_pbush_rcv(model, BDFCard(['PBUSH', '3', 'RCV', '2.0', '', '4.0', '']), 2)
        self.assertEqual(rcv, (2.0, 1.0, 4.0, 1.0))

        model.setup()
        pbush = model.pbush
        self.assertEqual(pbush.n, 2)
        self.assertEqual(pbush.max_id, 2)
        np.testing.assert_allclose(pbush.mass(), [0.0, 3.5])

        # _save with 1D ge_fields, None defaults, and append
        pbush._save(
            np.array([3], dtype='int32'),
            np.ones((1, 6)),
            np.zeros((1, 6)),
            np.array([0.02]),
            np.ones((1, 4)),
            _mass=None, alpha=None, tref=None, coincident_length=None,
        )
        self.assertEqual(pbush.n, 3)

        # Slicing, set_used, geom_check, convert
        pslice = pbush.slice_card_by_id([1, 2])
        self.assertEqual(pslice.n, 2)
        used_dict = {'pbusht_id': []}
        pbush.set_used(used_dict)
        pbush.geom_check({})
        k_orig = pbush.k_fields.copy()
        pbush.convert(
            xyz_scale=2.0, mass_scale=3.0, temperature_scale=4.0,
            linear_stiffness_scale=10.0, rotational_stiffness_scale=20.0,
            linear_damping_scale=5.0, rotational_damping_scale=6.0, alpha_scale=7.0,
        )
        np.testing.assert_allclose(pbush.k_fields[:, :3], k_orig[:, :3] * 10.0)
        np.testing.assert_allclose(pbush.k_fields[:, 3:], k_orig[:, 3:] * 20.0)

        # write_file (else branch: has rcv/t/mass)
        out_else = pbush.write(size=8)
        self.assertIn('PBUSH', out_else)
        self.assertIn('RCV', out_else)

        # write_file (no_rcv and no_t and no_mass branch)
        m_simple = BDF(debug=False)
        m_simple.pbush.add(1, k=[1., 2., 3., 4., 5., 6.], b=[0.]*6, ge=[0.]*6,
                           rcv=[1., 1., 1., 1.], mass=1.0, alpha=1.0, tref=1.0, coincident_length=1.0)
        m_simple.setup()
        out_simple = m_simple.pbush.write(size=8)
        self.assertIn('PBUSH', out_simple)

        # _set_fields_pbush edge case: all-None/NaN fields writes nothing, 7-field row pads 1 None
        lf = ['PBUSH', 1]
        _set_fields_pbush(lf, 'K', [None, np.nan])
        self.assertEqual(lf, ['PBUSH', 1])
        _set_fields_pbush(lf, 'K', [1., 2., 3., 4., 5., 6.])
        self.assertEqual(len(lf) % 8, 2)

        # PBUSHT: add, add_card, parse_cards, _save append, slice, set_used, geom_check, max_id, write_file
        pbusht_fields = [
            'PBUSHT', '1', 'K', '10', '11', '', '', '', '',
            '', 'B', '20', '', '', '', '', '',
            '', 'GE', '30', '', '', '', '', '',
            '', 'KN', '40', '', '', '', '', '',
        ]
        model.add_card(pbusht_fields, 'PBUSHT')
        model.pbusht.add(2, k_tables=[10, 0, 0, 0, 0, 0], b_tables=[20, 0, 0, 0, 0, 0],
                         ge_tables=[30, 0, 0, 0, 0, 0], kn_tables=[40, 0, 0, 0, 0, 0])
        model.setup()
        pbusht = model.pbusht
        self.assertEqual(pbusht.n, 2)
        self.assertEqual(pbusht.max_id, 40)

        # Append to existing PBUSHT via _save
        pbusht._save(
            np.array([3], dtype='int32'),
            np.array([[50, 0, 0, 0, 0, 0]], dtype='int32'),
            np.zeros((1, 6), dtype='int32'),
            np.zeros((1, 6), dtype='int32'),
            np.zeros((1, 6), dtype='int32'),
        )
        self.assertEqual(pbusht.n, 3)
        self.assertEqual(pbusht.slice_card_by_id([1, 3]).n, 2)
        used_t = {'tabled_id': []}
        pbusht.set_used(used_t)
        self.assertEqual(len(used_t['tabled_id']), 4)
        pbusht.geom_check({})
        out_t = pbusht.write(size=8)
        self.assertIn('PBUSHT', out_t)
        self.assertIn('KN', out_t)

    def test_cbush1d_and_pbush1d(self):
        """Tests CBUSH1D and PBUSH1D parsing, helpers, slicing, geom_check, and write_file."""
        model = _make_base_model()

        # CBUSH1D add() and add_card() (add PBUSH1D before setup so geom_check passes)
        model.pbush1d.add(10, k=100., c=5., m=1.0, sa=1., se=2.)
        model.cbush1d.add(1, 10, [1, 2], cid=None)
        model.cbush1d.add(2, 10, [2, 3], cid=1)
        model.add_card(['CBUSH1D', '3', '10', '1', '2', '0'], 'CBUSH1D')
        model.setup()

        cb1d = model.cbush1d
        self.assertEqual(cb1d.n, 3)
        self.assertEqual(cb1d.max_id, 10)

        # Append to CBUSH1D
        cb1d.add(4, 10, [1, 2], cid=-1)
        cb1d.parse_cards()
        self.assertEqual(cb1d.n, 4)

        self.assertEqual(cb1d.slice_card_by_id([1, 3]).n, 2)
        used = {'property_id': [], 'coord_id': []}
        cb1d.set_used(used)
        np.testing.assert_allclose(cb1d.length()[0], 2.0)
        np.testing.assert_allclose(cb1d.centroid()[0], [1., 0., 0.])
        self.assertIn('CBUSH1D', cb1d.write(size=8))

        # PBUSH1D add_card() with SPRING (TABLE/EQUAT), DAMPER (TABLE/EQUAT), SHOCKA (TABLE), GENER
        model_pb = _make_base_model()
        model_pb.pbush1d.add(10, k=100., c=5., m=1.0, sa=1., se=2.)
        model_pb.add_card([
            'PBUSH1D', '11', '200.', '10.', '2.0', '', '1.0', '2.0', '',
            'SPRING', 'TABLE', '101', '102', '103', '104', '', '',
            'DAMPER', 'EQUAT', '201', '202', '203', '204', '', '',
            'GENER', '', '301', '302', '303', '304', '305', '306',
        ], 'PBUSH1D')
        model_pb.add_card([
            'PBUSH1D', '12', '300.', '15.', '3.0', '', '0.5', '0.5', '',
            'SPRING', 'EQUAT', '111', '112', '113', '114', '', '',
            'DAMPER', 'TABLE', '211', '212', '213', '214', '', '',
            'SHOCKA', 'TABLE', '1.0', '2.0', '1.5', '1.5', '401', '',
        ], 'PBUSH1D')
        model_pb.setup()

        pb1d = model_pb.pbush1d
        self.assertEqual(pb1d.n, 3)
        self.assertEqual(pb1d.max_id, 401)
        np.testing.assert_allclose(pb1d.mass(), [1.0, 2.0, 3.0])

        # Append to existing PBUSH1D via _save (tests np.vstack on 2D arrays)
        pb1d.add(13, k=400., c=20., m=4.0, sa=0.1, se=0.2)
        pb1d.parse_cards()
        self.assertEqual(pb1d.n, 4)
        np.testing.assert_allclose(pb1d.mass(), [1.0, 2.0, 3.0, 4.0])

        self.assertEqual(pb1d.slice_card_by_id([10, 12]).n, 2)
        pb1d.geom_check({})
        pb1d.set_used({})
        cb1d.geom_check({})
        self.assertIn('PBUSH1D', pb1d.write(size=8))

        # Direct helper tests for EQUAT SHOCKA and invalid types
        istart, shock_eq = read_pbush1d_shock(
            model,
            BDFCard(['PBUSH1D', '13', '', '', '', '', '', '', '',
                     'SHOCKA', 'EQUAT', '1.0', '2.0', '1.0', '1.0', '', '', '',
                     '501', '502', '503', '504']),
            9,
        )
        self.assertEqual(shock_eq[0], 'EQUAT')
        self.assertEqual(shock_eq[-2], 503)  # shockIDETSD (istart + 11)
        self.assertEqual(shock_eq[-1], 504)  # shockIDECSD (istart + 12)
        self.assertEqual(istart, 17)

        with self.assertRaises(RuntimeError):
            read_pbush1d_spring(BDFCard(['PBUSH1D', '1', '', '', '', '', '', '', '', 'SPRING', 'BAD', '1']), 9)
        with self.assertRaises(RuntimeError):
            read_pbush1d_damper(model, BDFCard(['PBUSH1D', '1', '', '', '', '', '', '', '', 'DAMPER', 'BAD', '1']), 9)
        with self.assertRaises(RuntimeError):
            read_pbush1d_shock(model, BDFCard(['PBUSH1D', '1', '', '', '', '', '', '', '', 'SHOCKA', 'BAD', '1.0']), 9)
        gen = read_pbush1d_gener(BDFCard(['PBUSH1D', '1', '', '', '', '', '', '', '', 'GENER', '', '1', '', '2', '', '3', '']), 9)
        self.assertEqual(gen, (1, 1, 2, 2, 3, 3))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
