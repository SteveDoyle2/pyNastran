"""defines various Material card tests"""
import unittest
from io import StringIO
import numpy as np

from cpylog import get_logger
from pyNastran.bdf.bdf import BDF, BDFCard, MAT1, MAT8, MAT11
from pyNastran.bdf.cards.material_deps import MATT5
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.cards.test.utils import save_load_deck
from pyNastran import IS_CI

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if IS_CI else 'warning'


class TestMaterials(unittest.TestCase):
    """tests MAT1"""
    def test_mat1_01(self):
        """tests MAT1 initialization from a BDFCard"""
        #
        #MAT5           1    700.    300.    900.    400.    200.    600.     90.+
        #+             .1
        mid = 1
        E = 2e7
        G = 3e7
        nu = 0.4
        rho = 1e-50
        fields = ['MAT1', mid, E, G, nu, rho]

        card = BDFCard(fields)

        mat1 = MAT1.add_card(card)
        self.assertEqual(mid, mat1.Mid())
        self.assertEqual(E, mat1.E())
        self.assertEqual(G, mat1.G())
        self.assertEqual(nu, mat1.Nu())
        self.assertEqual(rho, mat1.Rho())

        size = 8
        msg = mat1.write_card(size, 'dummy')
        self.assertEqual(msg,
                         'MAT1           1    2.+7    3.+7      .4   1.-50\n')

        size = 16
        expected = 'MAT1*                  1       20000000.       30000000.              .4\n*                  1.-50\n'
        actual = mat1.write_card(size, is_double=False)
        msg = 'actual=\n%s\nexpected=\n%s' % (actual, expected)
        self.assertEqual(actual, expected, msg)

    def test_mat1_02(self):
        """tests MAT1, MATT1"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        #k = 1000.
        E = 3.0e7
        G = 4.0e6
        nu = 0.2
        mat1 = model.add_mat1(mid, E, G, nu, comment='mat1')
        mat1.write_card(size=16, is_double=False)
        mat1.validate()

        e_table = 1
        g_table = 2
        nu_table = 3
        rho_table = 4
        a_table = 4
        ge_table = 4
        st_table = 4
        sc_table = 4
        ss_table = 4
        matt1 = model.add_matt1(mid, e_table, g_table, nu_table, rho_table,
                                a_table, ge_table, st_table, sc_table, ss_table,
                                comment='matt1')
        matt1.validate()

        x = np.linspace(1., 10.)
        y = np.sin(x) + 5.
        tablem1 = model.add_tablem1(1, x, y, comment='tablem1')
        tablem1.write_card()

        x1 = 1.0
        tablem2 = model.add_tablem2(2, x1, x, y, comment='tablem2')
        tablem2.write_card()

        x2 = 2.0
        tablem3 = model.add_tablem3(3, x1, x2, x, y, comment='tablem3')
        tablem3.write_card()

        #x1 = 1.0
        #x2 = 2.0
        x3 = 3.0
        x4 = 4.0
        a = [5.0]
        tablem4 = model.add_tablem4(4, x1, x2, x3, x4, a, comment='tablem4')
        tablem4.write_card()

        model.validate()
        model.cross_reference()
        model.pop_xref_errors()
        matt1.write_card(size=16, is_double=False)

        save_load_deck(model)

    def test_creep(self):
        """tests MAT1/CREEP"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        #k = 1000.
        E = 3.0e7
        G = 4.0e6
        nu = 0.2
        mat1 = model.add_mat1(mid, E, G, nu, comment='mat1')
        mat1.write_card(size=16, is_double=False)

        T0 = 42.
        exp = 1.
        form = 'cat'
        tidkp = 42
        tidcp = 43
        tidcs = 44
        thresh = 6.
        Type = 7
        a = 8.
        b = 9.
        c = 10.
        d = 11.
        e = 12.
        f = 13.
        g = 14.
        creep = model.add_creep(
            mid, T0, exp, form, tidkp, tidcp, tidcs, thresh, Type,
            a, b, c, d, e, f, g,
            comment='creep')
        model.pop_parse_errors()
        creep.raw_fields()
        model.cross_reference()
        model.pop_xref_errors()
        model.uncross_reference()
        unused_model2 = save_load_deck(model)

    def test_mat2_01(self):
        """tests MAT2, MATT2"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        G11 = G22 = G12 = G13 = G22 = G23 = G33 = 1.0
        #nuxth = nuthz = nuzx = 0.3
        mat2 = model.add_mat2(mid, G11, G12, G13, G22, G23, G33, rho=0.,
                              a1=None, a2=None, a3=None, tref=0.,
                              ge=0., St=None, Sc=None, Ss=None,
                              mcsid=None, comment='mat2')
        mat2.raw_fields()
        mat2.write_card(size=16, is_double=False)
        mat2.validate()

        g11_table = 1
        g12_table = 2
        g13_table = 3
        g22_table = 4
        g23_table = 5
        g33_table = 6
        rho_table = 7
        a1_table = 8
        a2_table = 9
        a3_table = 10
        ge_table = 11
        st_table = 12
        sc_table = 13
        ss_table = 14
        matt2 = model.add_matt2(mid, g11_table, g12_table, g13_table, g22_table,
                                g23_table, g33_table, rho_table,
                                a1_table, a2_table, a3_table,
                                ge_table, st_table, sc_table, ss_table,
                                comment='matt2')
        matt2.validate()

        x = np.linspace(1., 10.)
        y = np.sin(x) + 5.
        for tid in [1, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]:
            tablem1 = model.add_tablem1(tid, x, y, comment='tablem1')
            tablem1.write_card()

        x1 = 1.0
        tablem2 = model.add_tablem2(2, x1, x, y, comment='tablem2')
        tablem2.write_card()

        x2 = 2.0
        tablem3 = model.add_tablem3(3, x1, x2, x, y, comment='tablem3')
        tablem3.write_card()

        #x1 = 1.0
        #x2 = 2.0
        x3 = 3.0
        x4 = 4.0
        a = [5.0]
        tablem4 = model.add_tablem4(4, x1, x2, x3, x4, a, comment='tablem4')
        tablem4.write_card()

        model.validate()
        model.cross_reference()
        model.pop_xref_errors()
        matt2.write_card(size=16, is_double=False)
        save_load_deck(model)

    def test_mat3_01(self):
        """tests MAT3"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        ex = 3.0e7
        eth = 6.0e7
        ez = 6e4
        nuxth = nuthz = nuzx = 0.3
        mat3 = model.add_mat3(mid, ex, eth, ez, nuxth, nuthz, nuzx, rho=0.0,
                              gzx=None, ax=0.,
                              ath=0., az=0.,
                              tref=0., ge=0.,
                              comment='mat3')
        mat3.write_card(size=16, is_double=False)
        mat3.Rho()
        mat3.raw_fields()
        mat3.validate()

        matt3 = model.add_matt3(
            mid, ex_table=1, eth_table=2, ez_table=3,
            nuxth_table=2, nuth_table=4, nuxz_table=1, rho_table=1,
            gzx_table=1, ax_table=1, ath_table=1,
            az_table=1, ge_table=1, comment='matt3')
        matt3.validate()
        matt3.write_card()

        x = np.linspace(1., 10.)
        y = np.sin(x) + 5.
        tablem1 = model.add_tablem1(1, x, y, comment='tablem1')
        tablem1.write_card()

        x1 = 1.0
        tablem2 = model.add_tablem2(2, x1, x, y, comment='tablem2')
        tablem2.write_card()

        x2 = 2.0
        tablem3 = model.add_tablem3(3, x1, x2, x, y, comment='tablem3')
        tablem3.write_card()

        #x1 = 1.0
        #x2 = 2.0
        x3 = 3.0
        x4 = 4.0
        a = [5.0]
        tablem4 = model.add_tablem4(4, x1, x2, x3, x4, a, comment='tablem4')
        tablem4.write_card()

        model.validate()
        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()
        #matt3.write_card(size=16, is_double=False)

        save_load_deck(model)

    def test_matt_fields(self):
        """tests that each table is read from and written to its own field"""
        # every table id is the number of its field
        expected = {
            'MATT1': {
                'e_table': 2, 'g_table': 3, 'nu_table': 4, 'rho_table': 5, 'a_table': 6,
                'ge_table': 8, 'st_table': 9, 'sc_table': 10, 'ss_table': 11},
            'MATT2': {
                'g11_table': 2, 'g12_table': 3, 'g13_table': 4, 'g22_table': 5,
                'g23_table': 6, 'g33_table': 7, 'rho_table': 8,
                'a1_table': 9, 'a2_table': 10, 'a3_table': 11,
                'ge_table': 13, 'st_table': 14, 'sc_table': 15, 'ss_table': 16},
            'MATT3': {
                'ex_table': 2, 'eth_table': 3, 'ez_table': 4,
                'nuxth_table': 5, 'nuth_table': 6, 'nuxz_table': 7, 'rho_table': 8,
                'gzx_table': 11, 'ax_table': 12, 'ath_table': 13, 'az_table': 14,
                'ge_table': 16},
            'MATT4': {
                'k_table': 2, 'cp_table': 3, 'h_table': 5, 'mu_table': 6, 'hgen_table': 7},
            'MATT5': {
                'kxx_table': 2, 'kxy_table': 3, 'kxz_table': 4,
                'kyy_table': 5, 'kyz_table': 6, 'kzz_table': 7,
                'cp_table': 8, 'hgen_table': 10},
            'MATT8': {
                'e1_table': 2, 'e2_table': 3, 'nu12_table': 4,
                'g12_table': 5, 'g1z_table': 6, 'g2z_table': 7, 'rho_table': 8,
                'a1_table': 9, 'a2_table': 10,
                'xt_table': 12, 'xc_table': 13, 'yt_table': 14, 'yc_table': 15,
                's_table': 16, 'ge_table': 17, 'f12_table': 18},
            'MATT9': {
                'g11_table': 2, 'g12_table': 3, 'g13_table': 4, 'g14_table': 5,
                'g15_table': 6, 'g16_table': 7, 'g22_table': 8, 'g23_table': 9,
                'g24_table': 10, 'g25_table': 11, 'g26_table': 12, 'g33_table': 13,
                'g34_table': 14, 'g35_table': 15, 'g36_table': 16, 'g44_table': 17,
                'g45_table': 18, 'g46_table': 19, 'g55_table': 20, 'g56_table': 21,
                'g66_table': 22, 'rho_table': 23,
                'a1_table': 24, 'a2_table': 25, 'a3_table': 26,
                'a4_table': 27, 'a5_table': 28, 'a6_table': 29, 'ge_table': 31},
            'MATT11': {
                'e1_table': 2, 'e2_table': 3, 'e3_table': 4,
                'nu12_table': 5, 'nu13_table': 6, 'nu23_table': 7, 'g12_table': 8,
                'g13_table': 9, 'g23_table': 10, 'rho_table': 11,
                'a1_table': 12, 'a2_table': 13, 'a3_table': 14, 'ge_table': 16},
        }
        mid = 100
        for card_type, tables in expected.items():
            fields = [card_type, mid] + [None] * (max(tables.values()) - 1)
            for ifield in tables.values():
                fields[ifield] = ifield

            with self.subTest(card_type=card_type):
                model = BDF(debug=None)
                model.add_card(fields, card_type)
                mat = getattr(model, card_type)[mid]
                actual = {name: getattr(mat, name) for name in tables}
                self.assertEqual(actual, tables)
                self.assertEqual(mat.raw_fields(), fields)

                for size in [8, 16]:
                    bdf_file = StringIO()
                    model.write_bdf(bdf_file, size=size, close=False)
                    bdf_file.seek(0)
                    model2 = BDF(debug=None)
                    model2.read_bdf(bdf_file, punch=True, xref=False)
                    mat2 = getattr(model2, card_type)[mid]
                    actual = {name: getattr(mat2, name) for name in tables}
                    self.assertEqual(actual, tables)

    def test_matt5_no_tables(self):
        """tests a MATT5 where only some of the tables are defined"""
        model = BDF(debug=None)
        matt5 = model.add_matt5(1, kxx_table=2)
        self.assertEqual(matt5.raw_fields(), ['MATT5', 1, 2, 0, 0, 0, 0, 0, 0, None, 0])

        # the OP2 uses 0 for a blank table
        matt5 = MATT5.add_op2_data((1, 2, 0, 0, 0, 0, 0, 0, 0, 3))
        self.assertEqual(matt5.raw_fields(), ['MATT5', 1, 2, 0, 0, 0, 0, 0, 0, None, 3])

    def test_mat4_01(self):
        """tests MAT4, MATT4"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        k = 1000.
        mat4 = model.add_mat4(mid, k, cp=0.0, rho=1.0, H=None, mu=None,
                              hgen=1.0, ref_enthalpy=None, tch=None, tdelta=None, qlat=None,
                              comment='mat4')
        mat4.raw_fields()
        mat4.write_card(size=16, is_double=False)
        mat4.validate()

        k_table = 1
        cp_table = 2
        h_table = 3
        mu_table = 4
        hgen_table = 3
        matt4 = model.add_matt4(mid, k_table, cp_table, h_table, mu_table,
                                hgen_table, comment='matt4')
        matt4.validate()
        matt4.write_card()

        x = np.linspace(1., 10.)
        y = np.sin(x) + 5.
        tablem1 = model.add_tablem1(1, x, y, comment='tablem1')
        tablem1.write_card()

        x1 = 1.0
        tablem2 = model.add_tablem2(2, x1, x, y, comment='tablem2')
        tablem2.write_card()

        x2 = 2.0
        tablem3 = model.add_tablem3(3, x1, x2, x, y, comment='tablem3')
        tablem3.write_card()

        #x1 = 1.0
        #x2 = 2.0
        x3 = 3.0
        x4 = 4.0
        a = [5.0]
        tablem4 = model.add_tablem4(4, x1, x2, x3, x4, a, comment='tablem4')
        tablem4.write_card()

        model.validate()
        model.cross_reference()
        model.pop_xref_errors()
        matt4.write_card(size=16, is_double=False)

        save_load_deck(model)

    def test_mat5_01(self):
        """tests MAT5, MATT5"""
        #
        #MAT5           1    700.    300.    900.    400.    200.    600.     90.+
        #+             .1
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        mat5 = model.add_mat5(mid, kxx=0., kxy=0., kxz=0., kyy=0., kyz=0.,
                              kzz=0., cp=0.,
                              rho=1., hgen=1., comment='mat5')
        mat5.K()
        mat5.get_density()
        mat5.Rho()
        mat5.write_card(size=16, is_double=False)
        mat5.validate()

        kxx_table = 1
        kxy_table = 2
        kxz_table = 3
        kyy_table = 4
        kyz_table = 4
        kzz_table = 4
        cp_table = 4
        hgen_table = 4
        matt5 = model.add_matt5(mid, kxx_table, kxy_table, kxz_table,
                                kyy_table, kyz_table, kzz_table, cp_table, hgen_table,
                                comment='matt5')
        matt5.validate()
        matt5.write_card()

        x = np.linspace(1., 10.)
        y = np.sin(x) + 5.
        tablem1 = model.add_tablem1(1, x, y, comment='tablem1')
        tablem1.write_card()

        x1 = 1.0
        tablem2 = model.add_tablem2(2, x1, x, y, comment='tablem2')
        tablem2.write_card()

        x2 = 2.0
        tablem3 = model.add_tablem3(3, x1, x2, x, y, comment='tablem3')
        tablem3.write_card()

        #x1 = 1.0
        #x2 = 2.0
        x3 = 3.0
        x4 = 4.0
        a = [5.0]
        tablem4 = model.add_tablem4(4, x1, x2, x3, x4, a, comment='tablem4')
        tablem4.write_card()

        model.validate()
        model.cross_reference()
        model.pop_xref_errors()
        matt5.write_card(size=16, is_double=False)

        save_load_deck(model)

    def test_mat8_01(self):  # should fail...
        """tests MAT8"""
        #lines = [  # fails???
        #    'MAT8*    4700007        1675.47         1675.47         .33             *   LHIG',
        #    '*   LHIG28.2            210000.         78000.                          *   LHIH',
        #    '*   LHIH1.32-5          1.32-5          75.             1.943           *   LHII',
        #    '*   LHII1.943           1.943           1.943           3.35',
        #]
        lines = [  # fails
            'MAT8*    4700010        2.83+6          1.14+6          .55             *   LHIJ',
            '*   LHIJ717000.         285194.         285194.                         *   LHIK',
            '*   LHIK9.17-6          2.606-5         70.                             *   LHIL',
            '*   LHIL',
        ]
        lines_expected = [
            'MAT8*            4700010        2830000.        1140000.             .55',
            '*                717000.         285194.         285194.',
            '*              .00000917       .00002606             70.',
            '*',
        ]

        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        card = model._process_card(lines)
        #print(print_card_8(card))
        cardi = BDFCard(card)
        card2 = MAT8.add_card(cardi)

        fields = card2.raw_fields()
        msg = print_card_8(fields)
        size = 16
        msg = card2.write_card(size, 'dummy')

        lines_actual = msg.rstrip().split('\n')
        msg = '\n%s\n\n%s' % ('\n'.join(lines_expected), msg)
        msg += 'nlines_actual=%i nlines_expected=%i' % (len(lines_actual), len(lines_expected))
        #print(msg)
        self.assertEqual(len(lines_actual), len(lines_expected), msg)
        for actual, expected in zip(lines_actual, lines_expected):
            msg = 'actual   = %r\n' % actual
            msg += 'expected = %r' % expected
            self.assertEqual(actual, expected, msg)

    def test_mat8_02(self):
        """tests MAT8, MATT8"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        e11 = 3.0e7
        e22 = 6.0e7
        nu12 = 0.3
        mat8 = model.add_mat8(mid, e11, e22, nu12)
        mat8.write_card(size=16, is_double=False)
        mat8.validate()

        matt8 = model.add_matt8(
            mid, e1_table=1, e2_table=2, nu12_table=3,
            g12_table=4, g1z_table=1, g2z_table=1, rho_table=1,
            a1_table=1, a2_table=1,
            xt_table=1, xc_table=1, yt_table=1, yc_table=1,
            s_table=1, ge_table=1, f12_table=1, comment='matt8')
        matt8.validate()
        matt8.write_card()

        x = np.linspace(1., 10.)
        y = np.sin(x) + 5.
        tablem1 = model.add_tablem1(1, x, y, comment='tablem1')
        tablem1.write_card()

        x1 = 1.0
        tablem2 = model.add_tablem2(2, x1, x, y, comment='tablem2')
        tablem2.write_card()

        x2 = 2.0
        tablem3 = model.add_tablem3(3, x1, x2, x, y, comment='tablem3')
        tablem3.write_card()

        #x1 = 1.0
        #x2 = 2.0
        x3 = 3.0
        x4 = 4.0
        a = [5.0]
        tablem4 = model.add_tablem4(4, x1, x2, x3, x4, a, comment='tablem4')
        tablem4.write_card()

        model.validate()
        model.cross_reference()
        model.pop_xref_errors()
        matt8.write_card(size=16, is_double=False)
        save_load_deck(model)

    def test_mat9(self):
        """tests MAT9"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        #e11 = 3.0e7
        #e22 = 6.0e7
        #nu12 = 0.3
        mat9 = model.add_mat9(mid, G11=0., G12=0., G13=0., G14=0., G15=0.,
                              G16=0., G22=0., G23=0., G24=0.,
                              G25=0., G26=0., G33=0., G34=0.,
                              G35=0., G36=0., G44=0., G45=0.,
                              G46=0., G55=0., G56=0., G66=0.,
                              rho=0., A=None, tref=0., ge=0.,
                              comment='mat9')
        mat9.write_card(size=16, is_double=False)
        mat9.Rho()
        mat9.validate()

        matt9 = model.add_matt9(
            mid,
            g11_table=1, g12_table=1, g13_table=1, g14_table=1, g15_table=1, g16_table=1,
            g22_table=1, g23_table=1, g24_table=1, g25_table=1, g26_table=1,
            g33_table=1, g34_table=1, g35_table=1, g36_table=1,
            g44_table=1, g45_table=1, g46_table=1,
            g55_table=1, g56_table=1, g66_table=1,
            rho_table=2,
            a1_table=3, a2_table=3, a3_table=3, a4_table=3, a5_table=3, a6_table=3,
            ge_table=4, comment='')
        matt9.validate()

        model.validate()
        model.cross_reference()
        model.pop_xref_errors()
        #matt8.write_card(size=16, is_double=False)
        save_load_deck(model)

    def test_mat11_01(self):
        """tests MAT11"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        lines = [
            'MAT11          1    1.+75000000. 700000.      .1     .13     .267000000.+',
            '+       9000000.3000000.      .1    1.-5    7.-6    8.-6     50.',
        ]
        lines_expected = [
            'MAT11          1    1.+75000000. 700000.      .1     .13     .267000000.',
            '        9000000.3000000.      .1  .00001 .000007 .000008     50.'
        ]
        card = model._process_card(lines)
        cardi = BDFCard(card)
        mat = MAT11.add_card(cardi)

        fields = mat.raw_fields()
        msg = print_card_8(fields)
        #f = StringIO.StringIO()
        size = 8
        msg = mat.write_card(size, 'dummy')
        #msg = f.getvalue()
        #print(msg)

        lines_actual = msg.rstrip().split('\n')
        msg = '\n%s\n\n%s' % ('\n'.join(lines_expected), msg)
        msg += 'nlines_actual=%i nlines_expected=%i' % (len(lines_actual), len(lines_expected))
        #print(msg)
        self.assertEqual(len(lines_actual), len(lines_expected), msg)
        for actual, expected in zip(lines_actual, lines_expected):
            msg = '\nactual   = %r\n' % actual
            msg += 'expected =  %r' % expected
            self.assertEqual(actual, expected, msg)

        save_load_deck(model, xref='standard', punch=True,
                       run_remove_unused=False)

    def test_mat11_02(self):
        model = BDF(debug=None)
        mid = 1
        e1 = e2 = e3 = 1000.
        nu12 = nu13 = nu23 = 0.3
        g12 = g13 = g23 = 3000.
        model.add_mat11(mid, e1, e2, e3, nu12, nu13, nu23, g12, g13, g23)
        tid = 42
        x = [1., 2.]
        y = [3., 4.]
        model.add_matt11(mid, e1_table=tid)
        model.add_tablem1(tid, x, y)
        save_load_deck(model, xref='standard', punch=True,
                       run_remove_unused=False)

    def test_matcid_01(self):
        """tests MATCID"""
        model = BDF()
        cid = 0
        eids = [1, 2, 3]
        model.add_matcid(cid, eids)
        model.add_matcid(cid, eids=None, start=1, thru=2)
        model.add_matcid(cid, eids=None, start=1, thru=2, by=1)
        model.add_matcid(cid, eids=None, start=1, thru=-1)
        save_load_deck(model, xref='standard', punch=True,
                       run_remove_unused=False)

    def test_mat3d(self):
        """tests MAT3D"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        e1 = 1.
        e2 = 2.
        e3 = 3.
        nu12 = 12.
        nu13 = 13.
        nu23 = 23.
        g12 = 112.
        g13 = 113.
        g23 = 123.
        mat3d = model.add_mat3d(
            mid,
            e1, e2, e3, nu12, nu13, nu23, g12, g13, g23,
            rho=1.0, comment='mat3d')
        mat3d.raw_fields()
        mat3d.write_card(size=8, is_double=False)
        mat3d.write_card(size=16, is_double=False)
        mat3d.write_card(size=16, is_double=True)
        save_load_deck(model, xref='standard', punch=True,
                       run_remove_unused=False)
        #mat = MAT11(mid, e1, e2, e3, nu12, nu13, nu23, g12, g13, g23,
                    #rho=0.0, a1=0.0, a2=0.0, a3=0.0, tref=0.0, ge=0.0, comment='')

    def test_mats1(self):
        """tests MATS1"""
        log = get_logger(level=LOG_LEVEL)

        # MAT1 card properties
        mid = 10
        E = 3.0e7
        G = None
        nu = 0.3

        # MATS1 card properties
        tid = 0
        nl_type = 'NLELAST'
        h = None
        hr = None
        yf = None
        limit1 = None
        limit2 = None

        # Test model with and without STRMEAS entry
        for strmeas in ('ENG', None):
            model = BDF(log=log)
            model.add_mat1(mid, E, G, nu)
            model.add_mats1(mid, nl_type, h, hr, yf, limit1, limit2, strmeas, tid=tid, comment='mats1')
            deck = save_load_deck(model, xref='standard', punch=True, run_remove_unused=False)

            self.assertEqual(strmeas, deck.MATS1[mid].strmeas)

    def test_matdmg(self):
        """tests MATDMG"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)

        mid = 10
        e1 = 1.3e8
        e2 = 7707000.0
        e3 = 7707000.0
        nu12 = 0.234
        nu13 = 0.234
        nu23 = 0.391
        g12 = 4154800.0
        g13 = 4154800.0
        g23 = 2770000.0
        model.add_mat11(mid, e1, e2, e3, nu12, nu13, nu23, g12, g13, g23, 0.0, comment="mat11")

        ppf_model = "UD"
        y012 = 22.5
        yc12 = 8526.4
        ys12 = 1918.0
        ys22 = 490.0
        y11limt = 15840.0
        y11limc = 15840.0
        ksit = None
        ksic = None
        b2 = 2.5
        b3 = 0.733
        a = 0.5
        litk = 20000.0
        bigk = 518810.0
        expn = 0.3648
        tau = 0.0025
        adel = 1.0
        plyuni = 0
        tid = None
        hbar = 0.0001
        dmax = 0.999
        pe = 0
        user = None
        r01 = None
        ds = None
        gic = None
        giic = None
        giiic = None

        model.add_matdmg(mid, ppf_model,
                      y012, yc12, ys12, ys22, y11limt, y11limc, ksit, ksic,
                      b2, b3, a, litk, bigk, expn, tau, adel,
                      plyuni, tid, hbar, dmax, pe,
                      user, r01, ds, gic, giic, giiic,
                      comment='matdmg')

        save_load_deck(model, xref='standard', punch=True, run_remove_unused=False)

    def test_multiple_materials(self):
        """tests multiple materials"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        E = 3.0e7
        G = None
        nu = 0.3
        mat1 = model.add_mat1(1, E, G, nu)
        e11 = e22 = 3.0e7
        nu12 = 0.3
        model.add_mat8(8, e11, e22, nu12)

        model.add_mat4(4, 10.0)
        mat5 = model.add_mat5(5)
        mat9 = model.add_mat9(9, G11=0., G12=0., G13=0., G14=0., G15=0.,
                              G16=0., G22=0.,
                              G23=0., G24=0.,
                              G25=0., G26=0.,
                              G33=0., G34=0.,
                              G35=0., G36=0.,
                              G44=0., G45=0.,
                              G46=0., G55=0.,
                              G56=0., G66=0.,
                              rho=0., A=None,
                              tref=0., ge=0.,
                              comment='mat9')

        bulk = 0.3
        rho = 0.2
        c = None
        model.add_mat10(10, bulk, rho, c)

        e1 = 1.
        e2 = 2.
        e3 = 3.
        nu13 = 0.3
        nu23 = 0.3
        g12 = 12.
        g13 = 13.
        g23 = 23.
        mat11 = model.add_mat11(11, e1, e2, e3, nu12, nu13, nu23, g12, g13, g23,
                                rho=0.0, a1=0.0, a2=0.0,
                                a3=0.0, tref=0.0, ge=0.0,
                                comment='mat11')

        mat1.raw_fields()
        mat5.raw_fields()
        mat9.raw_fields()
        mat11.raw_fields()

        structural_material_ids = model.get_structural_material_ids()
        assert len(structural_material_ids) == 5, structural_material_ids

        thermal_material_ids = model.get_thermal_material_ids()
        assert len(thermal_material_ids) == 2, thermal_material_ids

        mats = model.Materials(1)
        assert len(mats) == 1, mats
        mats = model.Materials([1, 4, 5])
        assert len(mats) == 3, mats

        with self.assertRaises(KeyError):
            model.Material(-1)
        with self.assertRaises(KeyError):
            model.StructuralMaterial(-1)
        with self.assertRaises(KeyError):
            model.ThermalMaterial(-1)
        save_load_deck(model)

    def test_mathe(self):
        """tests the MATHE"""
        log = get_logger(level=LOG_LEVEL)
        bdf_model = BDF(log=log)

        mid = 10
        bulk = 1.
        mus = []
        alphas = []
        betas = []
        mooney = []
        sussbat = []
        aboyce = []
        gent = []
        model = 'JUNK'
        mat_mooney = bdf_model.add_mathe(mid, model, bulk, mus, alphas, betas,
                                         mooney, sussbat, aboyce, gent,
                                         rho=0., texp=0., tref=0., ge=0., comment='mathe')
        with self.assertRaises(ValueError):
            mat_mooney.validate()

        #MOONEY, OGDEN, FOAM, ABOYCE, SUSSBAT, ABOYCE, GENT
        mat_mooney.model = 'MOONEY'
        with self.assertRaises(AssertionError):
            mat_mooney.validate()
        #mooney = [
            #c10, c01,
            #c20, c11, c02,
            #c30, c21, c12, c03,
        #]
        mat_mooney.mooney = [1., 2., 3., 4., 5., 6., 7., 8., 9.]
        mat_mooney.validate()

        model = 'OGDEN'
        mid = 11
        mat_ogden = bdf_model.add_mathe(mid, model, bulk, mus, alphas, betas,
                                        mooney, sussbat, aboyce, gent,
                                        rho=0., texp=0., tref=0., ge=0., comment='mathe')
        mat_ogden.validate()

        model = 'FOAM'
        mid = 12
        mat_foam = bdf_model.add_mathe(mid, model, bulk, mus, alphas, betas,
                                       mooney, sussbat, aboyce, gent,
                                       rho=0., texp=0., tref=0., ge=0., comment='mathe')
        mat_foam.validate()


        model = 'SUSSBAT'
        mid = 13

        sussbat = [1, 'PIG', 3.14] # #(tab1, sstype, relerr)
        mat_sussbat = bdf_model.add_mathe(mid, model, bulk, mus, alphas, betas,
                                          mooney, sussbat, aboyce, gent,
                                          rho=0., texp=0., tref=0., ge=0., comment='mathe')
        mat_sussbat.validate()

        model = 'ABOYCE'
        mid = 14
        aboyce = [1.1, 2.2] # (nkt, n)
        mat_aboyce = bdf_model.add_mathe(mid, model, bulk, mus, alphas, betas,
                                         mooney, sussbat, aboyce, gent,
                                         rho=0., texp=0., tref=0., ge=0., comment='mathe')
        mat_aboyce.validate()

        model = 'GENT'
        mid = 15
        gent = [1.11, 2.22, 3.33, 4.44, 5.55, 6.66, 7.77, 8.88]  # (nkt, n, im, d1, d2, d3, d4, d5)
        mat_gent = bdf_model.add_mathe(mid, model, bulk, mus, alphas, betas,
                                       mooney, sussbat, aboyce, gent,
                                       rho=0., texp=0., tref=0., ge=0., comment='mathe')
        mat_gent.validate()

        mat_mooney.raw_fields()
        mat_foam.raw_fields()
        mat_ogden.raw_fields()
        mat_sussbat.raw_fields()
        mat_aboyce.raw_fields()
        mat_gent.raw_fields()
        bdf_model.pop_parse_errors()

        save_load_deck(bdf_model) # , run_remove_unused=False

    def test_matg(self):
        """tests the MATG"""
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 10
        idmem = 2
        behav = 3
        tabld = 4
        tablu = [50, 51, 52, 53]
        yprs = 6.
        epl = 7.
        gpl = 8.
        matg = model.add_matg(mid, idmem, behav, tabld, tablu, yprs, epl, gpl,
                              gap=0., tab_yprs=None, tab_epl=None, tab_gpl=None, tab_gap=None,
                              comment='matg')
        matg.validate()
        matg.raw_fields()
        save_load_deck(model, run_convert=False, run_op2_writer=False, run_remove_unused=False)

    def test_nxstrat(self):
        """tests the NXSTRAT"""
        params = {
            #'AUTO' : 1,
            #'MAXITE' : 30,
            'RTOL' : 0.005,
            #'ATSNEXT' : 3,
            'A' : 1,
            'B' : 2,
            'C' : 3,
            'D' : 4,
            'E' : 5,
            'F' : 6,
            'G' : 7,
            'H' : 8,
        }
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        nxstrat = model.add_nxstrat(42, params)
        nxstrat.raw_fields()
        save_load_deck(model) # , run_remove_unused=False

if __name__ == '__main__':  # pragma: no cover
    unittest.main()
