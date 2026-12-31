"""tests dynamic cards and dynamic load cards"""
import unittest

from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.cards.test.utils import save_load_deck


class TestMethods(unittest.TestCase):
    """
    The cards tested are:
     * TSTEP
    """
    def test_eigb(self):
        """tests an EIGB card"""
        model = BDF(debug=None)

        sid = 42
        L1 = 2.
        L2 = 42.
        nep = 1
        ndp = 31
        ndn = 3
        norm = 'cat'
        G = 31
        C = 4256
        method = 'INV'
        eigb = model.add_eigb(sid, method, L1, L2, nep, ndp, ndn, norm, G, C,
                              comment='eigb')
        eigb.raw_fields()

        sid = 43
        L1 = 2.
        L2 = -2.
        #nep = 1
        #ndp = 31
        #ndn = 3
        #norm = 'cat'
        #G = 31
        #C = 4256
        method = 'INV'
        with self.assertRaises(RuntimeError):
            eigb = model.add_eigb(sid, method, L1, L2, nep, ndp, ndn, norm, G, C,
                                  comment='eigb')

        model.pop_parse_errors()
        eigb.raw_fields()
        model.validate()
        save_load_deck(model)

    def test_eigp(self):
        """tests an EIGP card"""
        model = BDF(debug=False)

        sid = 15
        alpha1 = -5.2
        omega1 = 0.0
        m1 = 2

        alpha2 = 6.3
        omega2 = 5.5
        m2 = 3
        eigp = model.add_eigp(sid, alpha1, omega1, m1, alpha2, omega2, m2, comment='eigp')
        eigp.raw_fields()

        unused_eigp2 = model.CMethod(sid)
        model.validate()
        save_load_deck(model)

    def test_eigr(self):
        """tests an EIGR card"""
        model = BDF(debug=False)
        sid = 1
        nd = -42
        eigr = model.add_eigr(sid, method='LAN', f1=None, f2=None, ne=None, nd=nd,
                              norm='MASS', G=None, C=None, comment='eigr')

        sid = 2
        eigr = model.add_eigr(sid, method='SINV', f1=None, f2=None, ne=None, nd=None,
                              norm='MASS', G=None, C=None, comment='')

        sid = 3
        ne = -42
        eigr = model.add_eigr(sid, method='INV', f1=None, f2=None, ne=ne, nd=None,
                              norm='MASS', G=None, C=None, comment='')

        sid = 4
        eigr = model.add_eigr(sid, method='GIV', f1=None, f2=None, ne=None, nd=None,
                              norm='MASS', G=None, C=None, comment='')

        sid = 5
        eigr = model.add_eigr(sid, method='MGIV', f1=None, f2=None, ne=None, nd=None,
                              norm='MASS', G=None, C=None, comment='')

        sid = 6
        eigr = model.add_eigr(sid, method='HOU', f1=None, f2=None, ne=None, nd=None,
                              norm='MASS', G=None, C=None, comment='')

        sid = 7
        eigr = model.add_eigr(sid, method='MHOU', f1=None, f2=None, ne=None, nd=None,
                              norm='MASS', G=None, C=None, comment='')

        sid = 8
        nd = -6
        G = -42
        C = 123456
        eigr = model.add_eigr(sid, method='LAN', f1=None, f2=None, ne=None, nd=nd,
                              norm='POINT', G=G, C=C, comment='')

        sid = 9
        nd = -1
        eigr = model.add_eigr(sid, method='LAN', f1=None, f2=None, ne=None, nd=nd,
                              norm='MAX', G=None, C=None, comment='')

        model.pop_parse_errors()
        eigr.raw_fields()
        model.validate()
        save_load_deck(model)

    def test_eigrl(self):
        """tests an EIGRL card"""
        model = BDF(debug=False)
        sid = 1
        eigrl = model.add_eigrl(sid, v1=None, v2=None, nd=None, msglvl=0,
                                maxset=None, shfscl=None, norm=None,
                                options=None, values=None, comment='')
        eigrl.raw_fields()

        lines = [
            'EIGRL          2      0.    800.       6       4',
            '          NUMS=4',
        ]
        model.add_card_lines(lines, 'EIGRL', comment='eigrl')
        eigrl = model.methods[1]
        str(eigrl)

        model.pop_parse_errors()
        model.validate()
        save_load_deck(model)

    def test_eigrl_continuations(self):
        """tests EIGRL continuation parsing, validation, and round-trip"""
        model = BDF(debug=False)

        # Single continuation line with multiple space-separated options
        model.add_card_lines([
            'EIGRL         10      0.   5000.               1       7     50.',
            '        NORM=MAX NUMS=2',
        ], 'EIGRL')
        e10 = model.methods[10]
        assert e10.options == ['NORM', 'NUMS'], e10.options
        assert e10.values == ['MAX', 2], e10.values

        # Explicit Fi boundaries split across 8-char fixed fields
        model.add_card_lines([
            'EIGRL         20      0.   5000.                                    MASS',
            '        NUMS=3 F1=500. F2=2000.',
        ], 'EIGRL')
        e20 = model.methods[20]
        assert e20.options == ['NUMS', 'F1', 'F2'], e20.options
        assert e20.values == [3, 500.0, 2000.0], e20.values

        # Spaces around '=' (including '=' landing in the next 8-char field)
        model.add_card_lines([
            'EIGRL         30      0.   5000.                                    MASS',
            '        NUMS = 2 ALPH = 0.8',
        ], 'EIGRL')
        e30 = model.methods[30]
        assert e30.options == ['NUMS', 'ALPH'], e30.options
        assert e30.values == [2, 0.8], e30.values

        model.add_card_lines([
            'EIGRL         31      0.   5000.                                    MASS',
            '        NUMS = 2 MSGLVL = 1',
        ], 'EIGRL')
        e31 = model.methods[31]
        assert e31.options == ['NUMS', 'MSGLVL'], e31.options
        assert e31.values == [2, 1], e31.values

        # Multiple continuation lines
        model.add_card_lines([
            'EIGRL         40      0.   5000.                                    MASS',
            '        NUMS=3 F1=500.',
            '        F2=2000.',
        ], 'EIGRL')
        e40 = model.methods[40]
        assert e40.options == ['NUMS', 'F1', 'F2'], e40.options
        assert e40.values == [3, 500.0, 2000.0], e40.values

        # Long continuation line wraps cleanly at 64 chars (cols 9-72)
        e50 = model.add_eigrl(
            50, v1=0.0, v2=10000.0, norm='MASS',
            options=['NUMS', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'F7', 'F8'],
            values=[9, 100.0, 200.0, 400.0, 800.0, 1600.0, 3200.0, 6400.0, 8000.0],
        )
        written = e50.write_card(size=8).splitlines()
        assert len(written) >= 3, written
        for line in written[1:]:
            assert len(line) <= 72, line

        # size=16 with options falls back to small-field EIGRL (Nastran rejects EIGRL* + options)
        # and formats scientific-notation floats with uppercase 'E'
        e60 = model.add_eigrl(
            60, v1=0.0, v2=5000.0, norm='MASS',
            options=['NUMS', 'ALPH'], values=[2, 1e-5],
        )
        w16 = e60.write_card(size=16)
        assert w16.startswith('EIGRL '), w16
        assert 'ALPH=1E-05' in w16, w16

        model.pop_parse_errors()
        model.validate()
        save_load_deck(model, run_test_bdf=False)

        # Strict validation: reject unknown/generic options, bad ranges, conflicts
        bad_cases = [
            dict(sid=101, options=['FOO'], values=[1]),
            dict(sid=102, options=['NUMS'], values=[0]),
            dict(sid=103, options=['NUMS'], values=[17]),
            dict(sid=104, options=['ALPH'], values=[0.0]),
            dict(sid=105, options=['ALPH'], values=[1.5]),
            dict(sid=106, norm='MASS', options=['NORM'], values=['MAX']),
            dict(sid=107, v1=0.0, v2=1000.0, options=['NUMS', 'F1', 'F2'], values=[3, 500.0, 400.0]),
            dict(sid=108, v1=0.0, v2=1000.0, options=['NUMS', 'F1', 'F2'], values=[2, 200.0, 500.0]),
            dict(sid=109, v1=100.0, v2=1000.0, options=['NUMS', 'F1'], values=[2, 50.0]),
            dict(sid=110, options=['NUMS', 'NUMS'], values=[2, 3]),
        ]
        for kwargs in bad_cases:
            bad_model = BDF(debug=False)
            bad_model.add_eigrl(**kwargs)
            with self.assertRaises(ValueError, msg=f'expected ValueError for {kwargs}'):
                bad_model.validate()

    def test_eigc_clan_minimal(self):
        """EIGC CLAN needs only the shifts and NJi (MBLKSZ/IBLKSZ/KSTEPS default
        to 7/2/5 and are written blank); round trip is exact."""
        model = BDF(debug=None)
        eigc = model.add_eigc(7, 'CLAN', alphaAjs=[0.0], omegaAjs=[1000.], NJIs=[20])
        assert eigc.mblkszs == [7.0] and eigc.iblkszs == [2.0] and eigc.ksteps == [5]
        lines = eigc.write_card().splitlines()
        assert lines[1].split() == ['1000.', '20'], lines
        with self.assertRaises(ValueError):
            model.add_eigc(8, 'CLAN', alphaAjs=[0.0, 0.0], omegaAjs=[1., 2.], NJIs=[20])
        save_load_deck(model, run_test_bdf=False)

    def test_eigc_1(self):
        """tests the EIGC"""
        model = BDF(debug=True, log=None, mode='msc')
        lines = [
            'EIGC    10      CLAN    MAX                     1.E-12',
            '                                                        20',
        ]
        model.add_card_lines(lines, 'EIGC', comment='', has_none=True)
        model.pop_parse_errors()
        eigc = model.cMethods[10]
        str(eigc)

    def test_eigc_2(self):
        """tests the EIGC"""
        model = BDF(debug=True, log=None, mode='msc')
        lines = [
            'EIGC    40      CLAN    MAX                     1.E-12',
            '        0.0     0.0                                     5',
            '        0.0      5.0                                    5',
            '        0.0     10.0                                    5',
            '        5.0      5.0                                    5',
            '        0.0     20.0                                    5',
            '        20.0    10.0                                    5',
            '        10.0    10.0                                    5',
        ]
        eigc = model.add_card_lines(lines, 'EIGC', comment='', has_none=True)
        model.pop_parse_errors()
        eigc = model.cMethods[40]
        str(eigc)

    def test_eigc_all_methods_and_edge_cases(self):
        """tests EIGC across INV (multi-row), CLAN, ISRR, HESS, DET, IRAM, ARNO, and NORM=POINT/MAX"""
        model = BDF(debug=False)

        # Multi-row INV (regression for 9 + 7*irow + 5 indexing bug)
        model.add_card_lines([
            'EIGC    10      INV     MAX                     1.E-4',
            '        -10.0   0.0     10.0    30.0    10.0    2       4',
            '        -10.0   30.0    10.0    80.0    12.0    3       5',
        ], 'EIGC')
        e10 = model.cMethods[10]
        assert e10.NEJs == [2, 3], e10.NEJs
        assert e10.NDJs == [4, 5], e10.NDJs
        assert e10.LJs == [10.0, 12.0], e10.LJs

        # CLAN: no continuation line
        model.add_card_lines(['EIGC,11,CLAN,MAX,,,,4'], 'EIGC')
        assert model.cMethods[11].neigenvalues == 4

        # CLAN: blank NDj with ND0 on parent line
        model.add_card_lines([
            'EIGC    12      CLAN    MAX                     1.E-8   4',
            '        0.0     10.0',
        ], 'EIGC')
        assert model.cMethods[12].NJIs == [None]

        # CLAN: integer MBLKSZ/IBLKSZ and float KSTEPS (Nastran IFP accepts int or float)
        model.add_card_lines([
            'EIGC    13      CLAN    MAX                     1.E-8',
            '        0.0     10.0    10      3       6.0             4',
        ], 'EIGC')
        e13 = model.cMethods[13]
        assert e13.mblkszs == [10] and e13.iblkszs == [3] and e13.ksteps == [6.0]

        # CLAN: omegaAjs only (alphaAjs=None) via add_eigc
        e14 = model.add_eigc(14, 'CLAN', omegaAjs=[1000.], NJIs=[20])
        assert e14.alphaAjs == [0.0] and e14.omegaAjs == [1000.]
        assert e14.raw_fields() == [
            'EIGC', 14, 'CLAN', 'MAX', 0, 0, None, None, None,
            0.0, 1000.0, 7.0, 2.0, 5, None, 20, None,
        ], e14.raw_fields()
        assert e14.repr_fields() == [
            'EIGC', 14, 'CLAN', 'MAX', None, None, None, None, None,
            None, 1000.0, None, None, None, None, 20, None,
        ], e14.repr_fields()

        # ISRR: no continuation line
        model.add_card_lines(['EIGC,20,ISRR,MAX,,,,4'], 'EIGC')
        assert model.cMethods[20].shift_r1 == []

        # ISRR: blank ND1 with ND0 on parent line
        model.add_card_lines([
            'EIGC    21      ISRR    MAX                     1.E-8   4',
            '        0.0     0.0                             0',
        ], 'EIGC')
        assert model.cMethods[21].nd1 == [None]

        # ISRR: multi-row
        model.add_card_lines([
            'EIGC    22      ISRR    MAX                     1.E-8',
            '        0.0     0.0                             0       2',
            '        0.0     50.0                            1       3',
        ], 'EIGC')
        e22 = model.cMethods[22]
        assert e22.shift_i1 == [0.0, 50.0] and e22.isrr_flag == [0, 1] and e22.nd1 == [2, 3]

        # IRAM & ARNO & DET
        model.add_card_lines(['EIGC,30,IRAM,MAX,,,,4'], 'EIGC')
        model.add_card_lines(['EIGC,31,ARNO,MAX,,,,4'], 'EIGC')
        model.add_card_lines([
            'EIGC    32      DET     MAX                     1.E-4',
            '        -10.0   0.0     10.0    30.0    10.0    2       4',
        ], 'EIGC')

        # NORM='POINT' (int component from card, str component cast to int in add_eigc)
        model.add_card_lines(['EIGC,40,HESS,POINT,2,1,,4'], 'EIGC')
        e40 = model.cMethods[40]
        assert e40.G == 2 and e40.C == 1 and isinstance(e40.C, int)

        e41 = model.add_eigc(41, 'HESS', neigenvalues=4, norm='POINT', grid=2, component='3')
        assert e41.C == 3 and isinstance(e41.C, int)

        # NORM='MAX' ignores non-blank G, C on input card
        model.add_card_lines(['EIGC,42,HESS,MAX,2,1,,4'], 'EIGC')
        e42 = model.cMethods[42]
        assert e42.G == 0 and e42.C == 0

        model.pop_parse_errors()
        model.validate()
        save_load_deck(model, run_test_bdf=False)

        # Invalid NORM='POINT' components (blank, 0, -1, 7) must raise SyntaxError
        for bad_line in [
            'EIGC,50,HESS,POINT,100,,,4',
            'EIGC,51,HESS,POINT,100,0,,4',
            'EIGC,52,HESS,POINT,100,-1,,4',
            'EIGC,53,HESS,POINT,2,7,,4',
        ]:
            bad_model = BDF(debug=False)
            bad_model.set_error_storage(nparse_errors=0, stop_on_parsing_error=True)
            with self.assertRaises(SyntaxError, msg=f'expected SyntaxError for {bad_line}'):
                bad_model.add_card_lines([bad_line], 'EIGC')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
