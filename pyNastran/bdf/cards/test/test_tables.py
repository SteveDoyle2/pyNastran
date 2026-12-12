import unittest
import numpy as np
from cpylog import SimpleLogger
from pyNastran.bdf.bdf import BDF, BDFCard
from pyNastran.bdf.cards.bdf_tables import (
    TABLED1, TABLED2, TABLED3, TABLED4,
    TABLEM1, TABLEM2, TABLEM3, TABLEM4,
    TABDMP1, #TABLES1, TABLEST, TABRND1, TABRNDG,
)
from pyNastran.bdf.cards.test.utils import save_load_deck
from pyNastran import IS_CI

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if IS_CI else 'warning'

class TestTables(unittest.TestCase):

    def test_tabled1_interp(self):
        table_id = 42
        table = TABLED1(
            table_id, [0., 1., 1.0, 2.],
                      [2., 2., 1.0, 0.5])
        time = np.linspace(0., 2., num=3)

        y_expected = [2., 1.5, 0.5]

        y = table.atvalue(time)
        assert np.allclose(y, y_expected), f't={time} y={y} y_expected={y_expected}'

        y2 = table.atvalue(time)
        assert np.allclose(y2, y_expected), f't={time} y2={y2} y_expected={y_expected}'

        #---------------------------------------------------
        time = [0., 3.]
        y3_expected = [2., 0.]
        y3 = table.atvalue(time)
        #y3 = table.interpolate(time)
        assert np.allclose(y3, y3_expected), f't={time} y3={y3} y3_expected={y3_expected}'

        y3 = table.atvalue(time)
        #y3 = table.interpolate(time)
        assert np.allclose(y3, y3_expected), f't={time} y3={y3} y3_expected={y3_expected}'

    def test_tabled1_extrap(self):
        # extrap
        table_id = 42
        table4 = TABLED1(
            table_id, [0.,  1., 1.0, 2.],
                      [1.5, 2., 1.0, 0.5])
        time = [-1., 3., 4.]
        y4_expected = [1.,  0., -0.5]
        assert table4.extrap == 0, table.extrap
        #print(f'time4 = {time}')
        y4 = table4.atvalue(time)
        assert np.allclose(y4, y4_expected), f't={time} y4={y4} y4_expected={y4_expected}'
        
        # extrap const
        #print('extrap const')
        table4.extrap = 1
        y5_expected = [1.5,  0.5, 0.5]
        table4.low_extrap = -0.1
        table4.high_extrap = 0.12
        #print(f'time4 = {time}')
        y5 = table4.atvalue(time)
        assert np.allclose(y5, y5_expected), f't={time} y5={y5} y5_expected={y5_expected}'

        #print('extrap low/high')
        # extrap low/high
        table4.extrap = 2
        y6_expected = [-0.1,  0.12, 0.12]
        table4.low_extrap = -0.1
        table4.high_extrap = 0.12
        #print(f'time4 = {time}')
        y6 = table4.atvalue(time)
        assert np.allclose(y6, y6_expected), f't={time} y6={y6} y6_expected={y6_expected}'

    def test_tabrndg(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        tid = 101
        #1 : von Karman
        #2 : Dryden
        psd_type = 1
        LU = 2.17
        wg = 3.14
        table = model.add_tabrndg(tid, psd_type, LU, wg, comment='')
        str(table)
        table = model.add_tabrndg(tid+1, psd_type+1, LU, wg, comment='')
        str(table)
        save_load_deck(model, run_convert=False, run_quality=False, run_remove_unused=False)

    def test_tables1(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        tid = 101
        #1 : von Karman
        #2 : Dryden
        Type = 1
        LU = 2.17
        wg = 3.14
        x = [1., 2., 3.]
        y = [10., 20., 30.]
        table = model.add_tables1(tid, x, y, Type=1, comment='tables1')
        str(table)
        tid = 110
        y = [10, 20, 30]
        table = model.add_tablest(tid, x, y, comment='tablest')
        str(table)
        save_load_deck(
            model, run_convert=False, run_quality=False,
            run_remove_unused=False,
            run_save_load_hdf5=False)

    def test_tabdmp1_01(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = ['TABDMP1,100,,,,,,,,+',
                 '+,1e-3,.02,200.,.02,ENDT',]
        card = model._process_card(lines)
        card = BDFCard(card)
        #print(card)
        table = TABDMP1.add_card(card, comment='table')
        table.raw_fields()
        str(table)

        table.write_card(size=8)
        table.write_card_16(is_double=False)
        table.write_card_16(is_double=True)

        assert table._comment == '$table\n', '%r' % table._comment
        assert table.comment == '$table\n', '%r' % table.comment
        fields = table.raw_fields()
        msg = table.write_card(size=8).rstrip()
        #print(msg)
        lines_expected = [
            '$table',
            'TABDMP1      100       G',
            '            .001     .02    200.     .02    ENDT']
            #'            1E-3    0.02   200.0    0.02    ENDT']
        lines_actual = msg.rstrip().split('\n')
        msg = '\n%s\n\n%s\n' % ('\n'.join(lines_expected), msg)
        msg += 'nlines_actual=%i nlines_expected=%i' % (len(lines_actual), len(lines_expected))
        self.assertEqual(len(lines_actual), len(lines_expected), msg)
        for actual, expected in zip(lines_actual, lines_expected):
            self.assertEqual(actual, expected, msg)

        msg = table.write_card(size=16).rstrip()
        #print(msg)
        lines_expected = [
            '$table',
            'TABDMP1*             100               G',
            '*',
            '*                   .001             .02            200.             .02',
            '*                   ENDT'
        ]
        lines_actual = [line.rstrip() for line in msg.rstrip().split('\n')]
        msg = '\n%r\n\n%r\n' % ('\n'.join(lines_expected), msg)
        msg += 'nlines_actual=%i nlines_expected=%i' % (len(lines_actual), len(lines_expected))
        self.assertEqual(len(lines_actual), len(lines_expected), msg)
        for actual, expected in zip(lines_actual, lines_expected):
            self.assertEqual(actual, expected, msg)

        x = [1., 2., 3.]
        y = [10., 20., 30.]
        model.add_tabdmp1(100, x, y)
        save_load_deck(model, run_convert=False, run_quality=False, run_remove_unused=False)

    def test_tabled1(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLED1, 32',
            ',-2.0, 6.0, 2.0, 5.0, 3.0, 5.6, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLED1.add_card(card, comment='table')
        table.raw_fields()
        str(table)

        table.write_card(size=8)
        table.write_card_16(is_double=False)
        table.write_card_16(is_double=True)

        interp = table.interpolate(0.)
        assert np.allclose(interp, [5.5]), interp
        interp = table.interpolate([0., 5.])

        x = [1., 2., 3.]
        y = [10., 20., 30.]
        model.add_tabled1(101, x, y, xaxis='LINEAR', yaxis='LINEAR', extrap=0, comment='')
        model.add_tabled1(102, x, y, xaxis='LOG', yaxis='LOG', extrap=0, comment='')
        model.add_tabled1(103, x, y, xaxis='LINEAR', yaxis='LOG', extrap=1, comment='')
        save_load_deck(model, run_convert=False, run_quality=False, run_remove_unused=False)

    def test_tabled2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLED2, 15, -10.5',
            ',1.0, -4.5, 2.0, -4.2, 2.0, 2.8, 7.0, 6.5',
            ',SKIP, SKIP, 9.0, 6.5, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLED2.add_card(card, comment='table')
        table.raw_fields()
        str(table)

        table.write_card(size=8)
        table.write_card_16(is_double=False)
        table.write_card_16(is_double=True)

        # y = yT(x - X1), X1 = -10.5 (the old code ignored X1 and gave -5.875)
        interp = table.interpolate(-9.)            # x - X1 = 1.5
        assert np.isclose(interp, -4.35), interp
        interp = table.interpolate([0., -8.5])     # 10.5 > xmax: EXTRAP=0 from (7, 6.5), (9, 6.5)
        assert np.allclose(interp, [6.5, -0.7]), interp  # 2.0 is a jump: (-4.2 + 2.8) / 2

        x = [1., 2., 3.]
        y = [10., 20., 30.]
        x1 = 2.0
        model.add_tabled2(101, x1, x, y, extrap=0, comment='')
        x1 = 3.0
        model.add_tabled2(102, x1, x, y, extrap=1, comment='')
        save_load_deck(model, run_convert=False, run_quality=False, run_remove_unused=False)

    def test_tabled3(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLED3, 62, 126.9, 30.0',
            ',2.9, 2.9, 3.6, 4.7, 5.2, 5.7, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLED3.add_card(card, comment='table')
        table.raw_fields()
        str(table)

        #interp = table.interpolate(0.)
        #print('interp =', interp, type(interp))
        #assert np.allclose(interp, [5.5]), interp

        x = [1., 2., 3.]
        y = [10., 20., 30.]
        x1 = 2.0
        x2 = 3.0
        model.add_tabled3(101, x1, x2, x, y, extrap=0, comment='')
        x1 = 12.0
        x2 = 13.0
        model.add_tabled3(102, x1, x2, x, y, extrap=1, comment='')
        save_load_deck(model, run_convert=False, run_quality=False, run_remove_unused=False)

    def test_tabled4(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLED4, 28, 0.0, 1.0, 0.0, 100.',
            ',2.91, -0.0329, 6.51-5, 0.0, -3.4-7, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLED4.add_card(card)
        msg = table.write_card(size=8)
        # the coefficients must be written (the x/y fast writer used to drop them)
        assert '2.91' in msg and '-.0329' in msg, msg
        table.write_card_16(is_double=False)
        table.write_card_16(is_double=True)
        table.raw_fields()
        str(table)

        interp = table.interpolate(5.)
        assert np.allclose(interp, [2.746915]), interp
        x = np.array([-1., 5., 200.])
        interp = table.interpolate(x)                     # clamped to [X3, X4] = [0, 100]
        a = [2.91, -0.0329, 6.51e-5, 0.0, -3.4e-7]
        expected = [sum(ai * xi ** i for i, ai in enumerate(a)) for xi in (0., 5., 100.)]
        assert np.allclose(interp, expected), (interp, expected)
        assert np.array_equal(x, [-1., 5., 200.]), x      # input not clamped in place

    #def test_tableht(self):
        #lines = [
            #'TABLEHT, 85',
            #'10.0, 101, 25.0, 102, 40.0, 110, ENDT',
        #]
        #card = model._process_card(lines)
        #card = BDFCard(card)
        #card2 = TABLEHT.add_card(card)
        x1 = 2.0
        x2 = 3.0
        x3 = 4.0
        x4 = 5.0
        a = [4., 5., 6.]
        model.add_tabled4(101, x1, x2, x3, x4, a, comment='tabled4')

        x1 = 12.0
        x2 = 13.0
        x3 = 14.0
        x4 = 15.0
        a = [40., 50., 60.]
        model.add_tabled4(102, x1, x2, x3, x4, a, comment='')
        save_load_deck(model, run_convert=False, run_quality=False, run_remove_unused=False)


    def test_tableh1(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLEH1, 32',
            '-3.0, 6.9, 2.0, 5.6, 3.0, 5.6, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLEM1.add_card(card, comment='table')
        table.raw_fields()
        str(table)

        table.write_card(size=8)
        table.write_card_16(is_double=False)
        table.write_card_16(is_double=True)

        x = [1., 2., 3.]
        y = [4., 5., 6.]
        model.add_tableh1(101, x, y, comment='tableh1')
        model.add_tableht(102, x, y, comment='tableht')
        save_load_deck(model)

    def test_tablem1(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLEM1, 32',
            '-3.0, 6.9, 2.0, 5.6, 3.0, 5.6, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLEM1.add_card(card, comment='table')
        table.raw_fields()
        str(table)

        x = [1., 2., 3.]
        y = [10., 20., 30.]
        model.add_tablem1(101, x, y, xaxis='LINEAR', yaxis='LINEAR', extrap=0, comment='')
        model.add_tablem1(102, x, y, xaxis='LOG', yaxis='LOG', extrap=0, comment='')
        model.add_tablem1(103, x, y, xaxis='LINEAR', yaxis='LOG', extrap=1, comment='')
        save_load_deck(model)

        #interp = table.interpolate(0.)
        #print('interp =', interp, type(interp))
        #assert np.allclose(interp, [5.5]), interp

    def test_tablem2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLEM2, 15, -10.5',
            ',1.0, -4.5, 2.0, -4.5, 2.0, 2.8, 7.0, 6.5',
            ',SKIP, SKIP, 9.0, 6.5, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLEM2.add_card(card)
        table.raw_fields()
        str(table)
        table.write_card(size=8)
        table.write_card_16(is_double=False)
        table.write_card_16(is_double=True)

        x = [1., 2., 3.]
        y = [10., 20., 30.]
        x1 = 2.0
        model.add_tablem2(101, x1, x, y, extrap=0, comment='')
        x1 = 3.0
        model.add_tablem2(102, x1, x, y, extrap=1, comment='')
        save_load_deck(model, run_convert=False, run_quality=False, run_remove_unused=False)

        save_load_deck(model)

        #interp = table.interpolate(0.)
        #print('interp =', interp, type(interp))
        #assert np.allclose(interp, [5.5]), interp

    def test_tablem3(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLEM3, 62, 126.9, 30.0',
            ',2.9, 2.9, 3.6, 4.7, 5.2, 5.7, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLEM3.add_card(card, comment='table')
        table.raw_fields()
        str(table)

        table.write_card(size=8)
        table.write_card_16(is_double=False)
        table.write_card_16(is_double=True)

        x = [1., 2., 3.]
        y = [10., 20., 30.]
        x1 = 2.0
        x2 = 3.0
        model.add_tabled3(101, x1, x2, x, y, extrap=0, comment='')
        x1 = 12.0
        x2 = 13.0
        model.add_tabled3(102, x1, x2, x, y, extrap=1, comment='')
        save_load_deck(model, run_convert=False, run_quality=False, run_remove_unused=False)

        save_load_deck(model)

        #interp = table.interpolate(0.)
        #print('interp =', interp, type(interp))
        #assert np.allclose(interp, [5.5]), interp

    def test_tablem4(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'TABLEM4, 28, 0.0, 1.0, 0.0, 100.',
            ',2.91, -0.0329, 6.51-5, 0.0, -3.4-7, ENDT',
        ]
        card = model._process_card(lines)
        card = BDFCard(card)
        table = TABLEM4.add_card(card, comment='table')
        table.raw_fields()
        str(table)
        table.raw_fields()
        table.write_card(size=8)
        table.write_card_16(is_double=False)
        table.write_card_16(is_double=True)

        x = [1., 2., 3.]
        y = [10., 20., 30.]

        x1 = 2.0
        x2 = 3.0
        x3 = 4.0
        x4 = 5.0
        a = [4., 5., 6.]
        model.add_tablem4(101, x1, x2, x3, x4, a, comment='tabled4')

        x1 = 12.0
        x2 = 13.0
        x3 = 14.0
        x4 = 15.0
        a = [40., 50., 60.]
        model.add_tablem4(102, x1, x2, x3, x4, a, comment='')

        save_load_deck(model)

        #interp = table.interpolate(0.)
        #print('interp =', interp, type(interp))
        #assert np.allclose(interp, [5.5]), interp

    def test_tabdmp1_interpolate_type_g(self):
        """TABDMP1 Type=G: interpolate returns g directly."""
        freqs = np.array([1.0, 10.0, 50.0, 100.0])
        g_vals = np.array([0.01, 0.02, 0.05, 0.03])
        card = TABDMP1(tid=10, x=freqs, y=g_vals, Type='G')

        # At breakpoints: exact values
        for f, g_expected in zip(freqs, g_vals):
            g = card.interpolate(f)
            assert np.isclose(g, g_expected), f'At {f} Hz: {g} != {g_expected}'

        # Linear interpolation at midpoint: (10+50)/2=30 Hz → g=(0.02+0.05)/2=0.035
        g_mid = card.interpolate(30.0)
        assert np.isclose(g_mid, 0.035), f'At 30 Hz: {g_mid} != 0.035'

    def test_tabdmp1_interpolate_type_crit(self):
        """TABDMP1 Type=CRIT: interpolate converts ζ to g=2ζ."""
        freqs = np.array([0.0, 100.0])
        zeta_vals = np.array([0.01, 0.05])
        card = TABDMP1(tid=11, x=freqs, y=zeta_vals, Type='CRIT')

        # g = 2*zeta
        g_0 = card.interpolate(0.0)
        assert np.isclose(g_0, 0.02), f'At 0 Hz: g={g_0}, expected 0.02'

        g_100 = card.interpolate(100.0)
        assert np.isclose(g_100, 0.10), f'At 100 Hz: g={g_100}, expected 0.10'

        # Midpoint: ζ=0.03, g=0.06
        g_50 = card.interpolate(50.0)
        assert np.isclose(g_50, 0.06), f'At 50 Hz: g={g_50}, expected 0.06'

    def test_tabdmp1_interpolate_type_q(self):
        """TABDMP1 Type=Q: interpolate converts Q-factor to g=1/Q."""
        freqs = np.array([1.0, 100.0])
        q_vals = np.array([50.0, 20.0])  # Q=50 → g=0.02, Q=20 → g=0.05
        card = TABDMP1(tid=12, x=freqs, y=q_vals, Type='Q')

        g_1 = card.interpolate(1.0)
        assert np.isclose(g_1, 0.02), f'At 1 Hz: g={g_1}, expected 0.02'

        g_100 = card.interpolate(100.0)
        assert np.isclose(g_100, 0.05), f'At 100 Hz: g={g_100}, expected 0.05'

    def test_tabdmp1_interpolate_array(self):
        """interpolate_array matches element-wise interpolate calls."""
        freqs = np.array([0.0, 50.0, 100.0])
        g_vals = np.array([0.01, 0.04, 0.02])
        card = TABDMP1(tid=13, x=freqs, y=g_vals, Type='G')

        query = np.array([0.0, 10.0, 25.0, 50.0, 75.0, 100.0])
        g_arr = card.interpolate_array(query)

        for i, f in enumerate(query):
            g_scalar = card.interpolate(f)
            assert np.isclose(g_arr[i], g_scalar), (
                f'Mismatch at {f} Hz: array={g_arr[i]}, scalar={g_scalar}')

    def test_tabdmp1_interpolate_extrapolation(self):
        """
        TABDMP1 per QRG remarks 7-8 (tolerance 1e-12):
         - outside the table: line through the two end points (not clamped)
         - a discontinuity: the average of the two values
         - descending frequencies are allowed
        """
        freqs = np.array([10.0, 100.0])
        g_vals = np.array([0.02, 0.05])
        card = TABDMP1(tid=14, x=freqs, y=g_vals, Type='G')
        assert np.isclose(card.interpolate(0.0), 0.02 - 10 * 0.03 / 90)
        assert np.isclose(card.interpolate(200.0), 0.05 + 100 * 0.03 / 90)

        jump = TABDMP1(tid=15, x=[0., 10., 10., 20.], y=[0.01, 0.01, 0.03, 0.03], Type='G')
        assert np.allclose(jump.interpolate_array([5., 10., 15.]), [0.01, 0.02, 0.03])

        down = TABDMP1(tid=16, x=[20., 10.], y=[0.02, 0.01], Type='CRIT')
        assert np.isclose(down.interpolate(15.), 2 * 0.015)

    def test_interpolate_tabled(self):
        """
        TABLED1/2/3 lookups vs hand values (tolerance 1e-12): in range, a jump
        (average), below/above the table for EXTRAP 0/1/2/-1, LOG axes, and
        TABLED3 (x - X1) / X2.
        """
        t1 = TABLED1(1, [0., 1., 2.], [0., 10., 20.])
        assert np.allclose(t1.interpolate([0.5, 3.0, -1.0]), [5., 30., -10.])
        assert isinstance(t1.interpolate(0.5), float)
        tri = TABLED1(2, [0., 1., 2.], [0., 10., 0.])
        assert np.allclose(tri.interpolate([-1., 0.5, 3.]), [-10., 5., -10.])
        jump = TABLED1(3, [0., 1., 1., 2.], [2., 2., 1., 0.])
        assert np.allclose(jump.interpolate([0., 1., 1.5, 3.]), [2., 1.5, 0.5, -1.])
        # a k*dt time that misses the jump by round-off still gets the average
        assert np.isclose(jump.interpolate(3 * (1 / 3)), 1.5)
        for extrap, expected in ((1, [0., 20.]), (2, [-7., 7.]), (-1, [0., 0.])):
            t1x = TABLED1(4, [0., 1., 2.], [0., 10., 20.], extrap=extrap,
                          low_extrap=-7., high_extrap=7.)
            assert np.allclose(t1x.interpolate([-1., 3.]), expected), (extrap, t1x.interpolate([-1., 3.]))

        # y = b x^m is exact in log-log; y = b e^(m x) in LINEAR/LOG; y = a + b ln x in LOG/LINEAR
        loglog = TABLED1(5, [1., 10.], [2., 200.], xaxis='LOG', yaxis='LOG')
        assert np.allclose(loglog.interpolate([3., 100.]), [2 * 9., 2e4])
        linlog = TABLED1(6, [0., 1.], [1., np.e], xaxis='LINEAR', yaxis='LOG')
        assert np.allclose(linlog.interpolate([0.5, 2.]), [np.exp(0.5), np.exp(2.)])
        loglin = TABLED1(7, [1., 10.], [0., 1.], xaxis='LOG', yaxis='LINEAR')
        assert np.allclose(loglin.interpolate([np.sqrt(10.), 100.]), [0.5, 2.])
        with self.assertRaises(ValueError):
            loglog.interpolate(0.)

        t3 = TABLED3(8, 2.0, 4.0, [0., 1.], [0., 10.])
        assert np.allclose(t3.interpolate([4., 10.]), [5., 20.])  # u = 0.5, 2.0 (EXTRAP=0)

    def test_tabled23_loext_hiext(self):
        """TABLED2/TABLED3 keep LOEXT/HIEXT (fields 4-5 / 5-6) through add_card and write."""
        model = BDF(debug=None)
        for lines in (['TABLED2, 20, -10.5, 2, -5.0, 7.0', ',0., 0., 1., 1., ENDT'],
                      ['TABLED3, 21, 0., 1., 2, -5.0, 7.0', ',0., 0., 1., 1., ENDT']):
            card = BDFCard(model._process_card(lines))
            cls = TABLED2 if lines[0].startswith('TABLED2') else TABLED3
            table = cls.add_card(card)
            assert (table.extrap, table.low_extrap, table.high_extrap) == (2, -5., 7.)
            assert np.allclose(table.interpolate([-1e3, 1e3]), [-5., 7.])
            msg = table.write_card(size=8)
            assert '-5.' in msg and '7.' in msg, msg


    def test_table_missing_endt(self):
        """
        A table without ENDT keeps its last (x, y) pair (it was dropped);
        with ENDT and with SKIP the points are unchanged (exact).
        """
        header = ['TABLED1', 1] + [None] * 7
        for tail, x, y in [
                (['0.', '1.', '1.', '2.'], [0., 1.], [1., 2.]),
                (['0.', '1.', '1.', '2.', 'ENDT'], [0., 1.], [1., 2.]),
                (['0.', '1.', 'SKIP', 'SKIP', '1.', '2.', 'ENDT'], [0., 1.], [1., 2.]),
                (['0.', '1.'], [0.], [1.]), ]:
            model = BDF(log=SimpleLogger('error'))
            model.add_card(header + tail, 'TABLED1')
            table = model.tables_d[1]
            assert np.array_equal(table.x, x), (tail, table.x)
            assert np.array_equal(table.y, y), (tail, table.y)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
