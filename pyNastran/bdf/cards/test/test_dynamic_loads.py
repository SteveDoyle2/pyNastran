"""
Regression tests for the dynamic load cards (DAREA, RLOAD1, RLOAD2, TLOAD1,
TLOAD2, ACSRCE, RANDPS) using NX 2412 QRG semantics.
"""
import unittest
from io import StringIO

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.case_control_deck import CaseControlDeck


def _model() -> BDF:
    """makes a small model with a DAREA (sid=3) and 2 tables"""
    model = BDF(log=SimpleLogger('error'))
    model.add_grid(1, [0., 0., 0.])
    model.add_grid(2, [1., 0., 0.])
    model.add_darea(3, 1, 2, 1.0)
    model.add_tabled1(7, [0., 10.], [1., 2.])    # 1 + 0.1 x
    model.add_tabled1(8, [0., 100.], [0., 90.])  # phi(f) in degrees
    return model


class TestDynamicLoads(unittest.TestCase):
    def test_darea_two_triples(self) -> None:
        """
        DAREA with 2 (P, C, A) triples keeps both triples (exact) and
        round trips through write/read.
        """
        deck = (
            'BEGIN BULK\n'
            'GRID,1,,0.,0.,0.\n'
            'GRID,2,,1.,0.,0.\n'
            'GRID,3,,2.,0.,0.\n'
            'DAREA,3,1,2,8.2,2,1,10.1\n'
            'DAREA,3,3,3,5.0\n'
            'ENDDATA\n')
        model = read_bdf(StringIO(deck), log=SimpleLogger('error'))
        darea = model.dareas[3]
        assert darea.nodes == [1, 2, 3], darea.nodes
        assert darea.components == [2, 1, 3], darea.components
        assert darea.scales == [8.2, 10.1, 5.0], darea.scales

        bdf_file = StringIO()
        model.write_bdf(bdf_file, close=False)
        bdf_file.seek(0)
        model2 = read_bdf(bdf_file, log=SimpleLogger('error'))
        darea2 = model2.dareas[3]
        assert darea2.nodes == [1, 2, 3], darea2.nodes
        assert darea2.scales == [8.2, 10.1, 5.0], darea2.scales

    def test_rload_get_load_at_freq(self) -> None:
        """
        RLOAD1: (C + iD) exp(i (theta - 2 pi f tau));
        RLOAD2: B exp(i (phi + theta - 2 pi f tau)), phi/theta in degrees.
        Real and card-id DELAY/DPHASE; per-DOF DELAY raises.
        Tolerance: np.allclose defaults.
        """
        model = _model()
        model.add_delay(5, [1], [2], [0.001])
        model.add_dphase(4, [1], [2], [90.])
        model.add_delay(6, [1, 2], [2, 2], [0.001, 0.002])  # per-DOF
        f = np.array([100.])
        r1a = model.add_rload1(101, 3, dphase=90., tc=1.0)
        r1b = model.add_rload1(102, 3, delay=0.001, tc=1.0)
        r1c = model.add_rload1(103, 3, delay=5, dphase=4, tc=1.0)
        r1d = model.add_rload1(104, 3, tc=7, td=2.0)
        r1e = model.add_rload1(105, 3, delay=6, tc=1.0)
        r2a = model.add_rload2(201, 3, tb=2.0, tp=90.)
        r2b = model.add_rload2(202, 3, tb=2.0, dphase=90.)
        r2c = model.add_rload2(203, 3, tb=2.0, delay=5)
        r2d = model.add_rload2(204, 3, tb=7, tp=8)
        model.cross_reference()

        assert np.allclose(r1a.get_load_at_freq(f), 1j)
        assert np.allclose(r1b.get_load_at_freq(f), np.exp(-2j * np.pi * 0.1))
        assert np.allclose(r1c.get_load_at_freq(f, scale=2.),
                           2. * np.exp(1j * (np.pi / 2 - 2 * np.pi * 0.1)))
        assert np.allclose(r1d.get_load_at_freq([5.]), 1.5 + 2.j)
        with self.assertRaises(NotImplementedError):
            r1e.get_load_at_freq(f)

        assert np.allclose(r2a.get_load_at_freq(f), 2j)
        assert np.allclose(r2b.get_load_at_freq(f), 2j)
        assert np.allclose(r2c.get_load_at_freq(f), 2. * np.exp(-2j * np.pi * 0.1))
        # B(50) = 6; phi(50) = 45 deg
        assert np.allclose(r2d.get_load_at_freq([50.]), 6. * np.exp(1j * np.pi / 4))
        assert np.allclose(r2d.get_load_at_freq([50.], fdtype='complex128'),
                           6. * np.exp(1j * np.pi / 4))

    def test_tload_get_load_at_time(self) -> None:
        """
        TLOAD1: F(t - tau) incl. t < tau (table extrapolation), DELAY id.
        TLOAD2: t~ = t - T1 - tau; P in degrees; DELAY id; P real only;
        T2 required; T2 > T1; uncross clears dphase_ref.
        Tolerance: np.allclose defaults.
        """
        model = _model()
        model.add_delay(5, [1], [2], [0.001])
        t1a = model.add_tload1(301, 3, 7, delay=5)
        t1b = model.add_tload1(302, 3, 7, delay=2.0)
        t2a = model.add_tload2(401, 3, T1=1.0, T2=2.0, b=1.)
        t2b = model.add_tload2(402, 3, T1=0.25, T2=10., frequency=1., phase=90.)
        t2c = model.add_tload2(403, 3, delay=5, T1=0., T2=10.)
        model.cross_reference()

        # F(t) = 1 + 0.1 t; tau = 0.001
        assert np.allclose(t1a.get_load_at_time([0., 1.]), [0.9999, 1.0999])
        # tau = 2: F(-1) = 0.9 (linear extrapolation; not zeroed), F(1) = 1.1
        assert np.allclose(t1b.get_load_at_time([1., 3.], scale=2.), [1.8, 2.2])

        assert np.allclose(t2a.get_load_at_time([0.5, 1., 1.5, 2., 2.5]),
                           [0., 0., 0.5, 1., 0.])
        assert np.allclose(t2b.get_load_at_time([0.25, 0.5]), [0., -1.])
        # tau = 0.001: zero before T1 + tau, 1.0 after
        assert np.allclose(t2c.get_load_at_time([0., 0.0005, 0.002]), [0., 0., 1.])

        t2c.uncross_reference()
        assert t2c.delay_ref is None and t2c.dphase_ref is None
        assert t2c.delay == 5

        t2d = model.add_tload2(404, 3, T1=2., T2=1.)
        with self.assertRaises(AssertionError):
            t2d.validate()

        model2 = BDF(log=SimpleLogger('critical'))
        with self.assertRaises(SyntaxError):
            # P is Real only (not a DPHASE id)
            model2.add_card(['TLOAD2', 22, 3, None, None, 0.1, 0.5, 10.0, '45'],
                            'TLOAD2', is_list=True)
        model3 = BDF(log=SimpleLogger('critical'))
        with self.assertRaises(SyntaxError):
            # T2 is required
            model3.add_card(['TLOAD2', 23, 3, None, None, '0.1', None, '10.0', '45.'],
                            'TLOAD2', is_list=True)

    def test_dynamic_load_xref(self) -> None:
        """
        safe_cross_reference stores missing EXCITEID/TABLED in xref_errors
        (no raise); EXCITEID refs don't overwrite model lists; ACSRCE
        evaluation and write; RANDPS k_ref with a real TID.
        Tolerance: np.allclose defaults.
        """
        model = _model()
        model.add_tload1(1, 999, 7)          # missing EXCITEID
        model.add_rload1(2, 3, tc=77)        # missing TABLED
        model.add_rload2(4, 3, tb=77)        # missing TABLED
        model.add_tload2(5, 999, T1=0., T2=1.)
        xref_errors = {}
        for loads in model.dload_entries.values():
            for load in loads:
                load.safe_cross_reference(model, xref_errors)
        assert sorted(xref_errors['excite_id']) == [(1, 999), (5, 999)], xref_errors
        assert sorted(xref_errors['tabled']) == [(2, 77), (4, 77)], xref_errors
        model.safe_cross_reference()

        # EXCITEID in load_combinations + LSEQ: the LOAD list is not mutated
        model = _model()
        model.add_force(70, 1, 1., [1., 0., 0.])
        model.add_load(60, 1., [1.], [70])
        model.add_lseq(50, 60, 70)
        model.add_rload1(10, 60, tc=7)
        model.case_control_deck = CaseControlDeck(
            ['LOADSET = 50', 'SUBCASE 1', '  DLOAD = 10'], log=model.log)
        model.cross_reference()
        assert [card.type for card in model.load_combinations[60]] == ['LOAD']

        # ACSRCE
        model = _model()
        model.add_delay(5, [1], [2], [0.01])
        model.add_dphase(4, [1], [2], [30.])
        acsrce = model.add_acsrce(30, 3, 1.2, 1.4e5, delay=5, dphase=4, power=7)
        acsrce2 = model.add_acsrce(31, 3, 1.2, 1.4e5, delay=0.01, power=12.5)
        model.cross_reference()
        freq = 10.
        C = np.sqrt(1.4e5 / 1.2)
        expected = (1. / (2 * np.pi * freq) * np.sqrt(8 * np.pi * C * 2.0 / 1.2)
                    * np.exp(1j * (np.radians(30.) + 2 * np.pi * freq * 0.01)))
        assert np.allclose(acsrce.get_load_at_freq(freq), expected)
        assert acsrce.raw_fields()[3:6] == [5, 4, 7], acsrce.raw_fields()
        assert acsrce2.raw_fields()[3:6] == [0.01, 0, 12.5], acsrce2.raw_fields()
        acsrce.write_card()
        acsrce2.write_card()
        acsrce.uncross_reference()
        assert (acsrce.delay, acsrce.dphase, acsrce.power) == (5, 4, 7)

        # RANDPS k_ref is set even when TID is real
        model = _model()
        model.case_control_deck = CaseControlDeck(
            ['SUBCASE 1', '  DLOAD = 5', 'SUBCASE 2', '  DLOAD = 6'], log=model.log)
        randps = model.add_randps(6, 1, 2, 1.0, 0.0, 0.5)
        model.cross_reference()
        assert randps.k_ref == 6, randps.k_ref

    def test_dynamic_load_review_fixes(self) -> None:
        """
        Regression tests (exact) for:
         - DLOAD/LOAD safe_cross_reference with a missing load keeps the
           scale factors with their loads (they used to shift)
         - DAREA safe_cross_reference with a missing node keeps every triple
         - an RLOAD1 and a RANDPS with the same id (different namespaces:
           DLOAD vs RANDOM) xref and write
         - TLOAD1/TLOAD2 US0/VS0: blank and 0.0 are kept apart
           (QRG Remark 13); only one given -> the other is 0.0
         - a DELAY/DPHASE card that misses an EXCITEID DAREA DOF raises
        """
        log = SimpleLogger('error')
        # DLOAD: L2=99 is missing; L3=5 keeps S3=4.0
        model = _model()
        model.add_tload1(1, 3, 7)
        model.add_tload1(5, 3, 7)
        dload = model.add_dload(10, 1., [2., 3., 4.], [1, 99, 5])
        model.add_force(20, 1, 1., [1., 0., 0.])
        model.add_force(21, 2, 1., [1., 0., 0.])
        load = model.add_load(30, 1., [2., 3., 4.], [20, 98, 21])
        model.safe_cross_reference()
        assert dload.raw_fields() == ['DLOAD', 10, 1., 2., 1, 3., 99, 4., 5], dload.raw_fields()
        assert load.raw_fields() == ['LOAD', 30, 1., 2., 20, 3., 98, 4., 21], load.raw_fields()
        model.uncross_reference()
        assert dload.raw_fields() == ['DLOAD', 10, 1., 2., 1, 3., 99, 4., 5], dload.raw_fields()

        # DAREA: node 99 is missing
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_darea(7, 99, 1, 1.)
        model.add_darea(7, 1, 2, 2.)
        darea = model.dareas[7]
        model.safe_cross_reference()
        assert darea.raw_fields() == ['DAREA', 7, 99, 1, 1., 1, 2, 2.], darea.raw_fields()

        # RLOAD1 sid=1 and RANDPS sid=1
        model = _model()
        model.case_control_deck = CaseControlDeck(
            ['SUBCASE 1', '  DLOAD = 2', '  RANDOM = 1'], log=model.log)
        model.add_tabrnd1(11, [1., 1000.], [1., 1.])
        rload = model.add_rload1(1, 3, tc=7)
        dload = model.add_dload(2, 1., [1.], [1])
        model.add_randps(1, 1, 1, x=1., tid=11)
        model.cross_reference()
        assert dload.get_load_ids() == [1], dload.get_load_ids()
        assert dload.load_ids_ref == [[rload]], dload.load_ids_ref
        dloads, scales = model.get_reduced_dloads(2)
        assert dloads == [rload] and scales == [1.0], (dloads, scales)
        dload.write_card()

        # TLOAD1/TLOAD2 US0/VS0
        model = BDF(log=log)
        tload1a = model.add_tload1(1, 2, 3)
        tload1b = model.add_tload1(2, 2, 3, us0=0., vs0=0.)
        tload2 = model.add_tload2(3, 2, T2=1., us0=1.)
        assert tload1a.repr_fields()[-2:] == [None, None], tload1a.repr_fields()
        assert tload1b.repr_fields()[-2:] == [0., 0.], tload1b.repr_fields()
        assert tload2.repr_fields()[-2:] == [1., 0.], tload2.repr_fields()
        model.add_card(['TLOAD1', 4, 2, None, None, 3], 'TLOAD1')
        model.add_card(['TLOAD1', 5, 2, None, None, 3, 0., 0.], 'TLOAD1')
        assert model.dload_entries[4][0].us0 is None
        assert model.dload_entries[5][0].write_card().split()[-2:] == ['0.', '0.']

        # DELAY/DPHASE that misses (2, 1) of the DAREA
        model = BDF(log=log)
        for nid in (1, 2):
            model.add_grid(nid, [0., 0., 0.])
        model.add_darea(5, 1, 1, 1.)
        model.add_darea(5, 2, 1, 1.)
        model.add_tabled1(10, [0., 1e3], [1., 1.])
        model.add_delay(7, [1], [1], [0.1])
        model.add_delay(8, [1, 2], [1, 1], [0.1, 0.1])
        model.add_dphase(9, [1], [1], [10.])
        partial = model.add_tload1(1, 5, 10, delay=7)
        full = model.add_tload1(2, 5, 10, delay=8)
        rload = model.add_rload1(3, 5, tc=10, dphase=9)
        model.cross_reference()
        assert full.get_delay_at_time(np.zeros(1)) == 0.1
        with self.assertRaises(NotImplementedError):
            partial.get_delay_at_time(np.zeros(1))
        with self.assertRaises(NotImplementedError):
            rload.get_phase_at_freq(np.zeros(1))
        model.uncross_reference()
        assert partial.excite_dofs_ref is None


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
