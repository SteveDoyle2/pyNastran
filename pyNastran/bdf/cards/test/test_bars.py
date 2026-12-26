import os
import unittest
from io import StringIO

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF, BDFCard, CBAR, PBAR, PBARL, GRID, MAT1
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.mesh_utils.mass_properties import (
    mass_properties, mass_properties_nsm)  #mass_properties_breakdown
from pyNastran.bdf.cards.test.utils import save_load_deck
from pyNastran.bdf.cards.properties.bars import section_shear_center
from pyNastran.bdf.mesh_utils.loads import sum_forces_moments, sum_forces_moments_elements
from pyNastran import IS_CI

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if IS_CI else 'warning'

# One-element CBAR/CBEAM/CBUSH cases with GA/GB in non-basic CD frames.
# The expected basic-frame v/wa/wb were verified with NX Nastran 2412: each
# CD-frame deck was rerun with GA/GB in CD=0, OFFT='BGG' and these vectors,
# and the GB displacements matched to <3e-6 (the fixed-axes reading of a
# CORD2C/CORD2S was off by 5-240%).
# Frames: 10/11/12 = CORD2R/C/S (rotated + translated, rid=0)
#         20 -> 21 (CORD2R, rid=20) -> 22/23 (CORD2C/S, rid=21): 2 levels deep
BAR_CD_FRAME_DECK = """
CORD2R,10,,1.,2.,3.,1.2,2.3,4.
,2.,1.6,3.1
CORD2C,11,,1.,2.,3.,1.2,2.3,4.
,2.,1.6,3.1
CORD2S,12,,1.,2.,3.,1.2,2.3,4.
,2.,1.6,3.1
CORD2R,20,,1.,-2.,0.5,1.3,-1.8,1.5
,2.,-2.4,0.6
CORD2R,21,20,0.5,1.,-1.,0.4,1.5,0.
,1.5,0.7,-1.2
CORD2C,22,21,-1.,0.5,2.,-0.8,0.2,3.
,0.,0.9,2.1
CORD2S,23,21,-1.,0.5,2.,-0.8,0.2,3.
,0.,0.9,2.1
MAT1,1,1.e7,,0.3
PBAR,1,1,1.,1.,10.,1.
PBEAM,2,1,1.,1.,10.,0.,1.
PBUSH,3,K,1.e4,2.e4,3.e4,4.e4,5.e4,6.e4
GRID,9999,,3.,1.,8.
"""
# eid: (etype, cd1, cd2, offt, x, g0, wa, wb)
_X = [0.3, 0.5, 0.8]
_WA = [0.4, -0.2, 0.3]
_WB = [-0.3, 0.1, 0.5]
BAR_CD_FRAME_CASES = {
    1: ('CBAR', 10, 10, 'GGG', _X, None, None, None),
    2: ('CBAR', 10, 10, 'BGG', _X, None, None, None),
    3: ('CBAR', 0, 11, 'GGG', _X, None, None, None),
    4: ('CBAR', 11, 12, 'GGG', None, 9999, None, None),
    5: ('CBAR', 11, 11, 'GGG', _X, None, None, None),
    6: ('CBAR', 12, 12, 'GGG', _X, None, None, None),
    7: ('CBAR', 11, 11, 'GGG', _X, None, _WA, _WB),
    8: ('CBAR', 12, 12, 'GGG', _X, None, _WA, _WB),
    9: ('CBAR', 11, 11, 'GOO', _X, None, _WA, _WB),
    10: ('CBEAM', 11, 11, 'GGG', _X, None, _WA, _WB),
    11: ('CBEAM', 12, 12, 'GGG', _X, None, None, None),
    12: ('CBAR', 21, 21, 'GGG', _X, None, _WA, _WB),
    13: ('CBAR', 22, 22, 'GGG', _X, None, _WA, _WB),
    14: ('CBAR', 23, 21, 'GGG', _X, None, _WA, _WB),
    15: ('CBEAM', 22, 23, 'GGG', _X, None, _WA, _WB),
    16: ('CBUSH', 11, 11, '', _X, None, None, None),
    17: ('CBUSH', 10, 10, '', _X, None, None, None),
    18: ('CBAR', 11, 11, 1, _X, None, _WA, _WB),
    19: ('CBAR', 11, 11, 0, _X, None, _WA, _WB),
    20: ('CBAR', 11, 11, 100, _X, None, _WA, _WB),
    21: ('CBEAM', 11, 11, 1, _X, None, _WA, _WB),
}
_V_RECT = [0.611700366297, 0.531499857663, 0.56862163446]
_V_CYL = [-0.00611243074156, 0.771604190018, 0.620152894162]
_V_SPH = [-0.423899724324, 0.657623456926, -0.606498485257]
_WA_CYL = [0.468465743785, 0.210394193822, 0.162092967478]
_WB_CYL = [-0.168943331805, -0.00550051964511, 0.566946112891]
_V_NCYL = [-0.062517678776, 0.688569339246, 0.708494040124]
_WA_NCYL = [0.396296000409, 0.361028212292, 0.0510696582009]
_WB_NRECT = [-0.0494001971775, 0.51356479694, 0.289500984218]
# eid: expected basic v, wa, wb (None = not checked)
BAR_CD_FRAME_EXPECTED = {
    1: (_V_RECT, None, None),
    2: (_X, None, None),  # OFFT='B..': x is basic
    3: (_X, None, None),  # only GA's CD matters
    4: ([-1., -4., 6.], None, None),  # G0 - GA; CD ignored
    5: (_V_CYL, None, None),
    6: (_V_SPH, None, None),
    7: (_V_CYL, _WA_CYL, _WB_CYL),
    8: (_V_SPH,
        [0.0832950871285, 0.52553331716, 0.08292563545],
        [-0.571217897953, 0.0944920072189, -0.121578672593]),
    9: (_V_CYL, None, None),  # wa/wb are in the element frame
    10: (_V_CYL, _WA_CYL, _WB_CYL),
    11: (_V_SPH, None, None),
    12: ([0.720423524782, 0.635411489019, 0.239253389868],
         [0.37169999608, -0.147976863476, 0.360474632658],
         _WB_NRECT),
    13: (_V_NCYL, _WA_NCYL,
         [-0.00461557303519, -0.0543198565765, 0.589090867072]),
    14: ([-0.618957060257, 0.756259607582, -0.157998618655],
         [-0.0676974458708, 0.369087146738, 0.386253458153],
         _WB_NRECT),
    15: (_V_NCYL, _WA_NCYL,
         [-0.586893239655, 0.0287122390632, -0.0687890440032]),
    16: (_V_CYL, None, None),
    17: (_V_RECT, None, None),
    # Integer OFFT is accepted by NX Nastran 2412 and behaves identically to 'GGG'
    18: (_V_CYL, _WA_CYL, _WB_CYL),
    19: (_V_CYL, _WA_CYL, _WB_CYL),
    20: (_V_CYL, _WA_CYL, _WB_CYL),
    21: (_V_CYL, _WA_CYL, _WB_CYL),
}


def bar_cd_frame_deck() -> str:
    """
    Builds the BAR_CD_FRAME_CASES bulk data (free field; read with punch=True).
    Element eid uses GA=100*eid+1 at (4,5,2) and GB=100*eid+2 at (7,9,3)
    (CP=0, so only the CD frames differ).
    """
    lines = [BAR_CD_FRAME_DECK.strip()]
    for eid, (etype, cd1, cd2, offt, x, g0, wa, wb) in BAR_CD_FRAME_CASES.items():
        ga = 100 * eid + 1
        gb = 100 * eid + 2
        lines.append(f'GRID,{ga},,4.,5.,2.,{cd1}')
        lines.append(f'GRID,{gb},,7.,9.,3.,{cd2}')
        x123 = f'{g0},,' if x is None else ','.join(f'{xi}' for xi in x)
        pid = {'CBAR': 1, 'CBEAM': 2, 'CBUSH': 3}[etype]
        line = f'{etype},{eid},{pid},{ga},{gb},{x123},{offt}'
        if wa is not None:
            wab = ','.join(f'{wi}' for wi in wa + wb)
            line += f'\n,,,{wab}'
        lines.append(line)
    lines.append('ENDDATA')
    return '\n'.join(lines) + '\n'


class TestBars(unittest.TestCase):
    """test CBAR/PBAR/PBARL classes"""
    def test_bar_cd_frame_vectors(self):
        """
        Tests the CBAR/CBEAM/CBUSH orientation vector (v) and CBAR/CBEAM
        offsets (wa/wb) when GA/GB use rectangular, cylindrical, spherical
        and nested (2 levels deep) CD frames, OFFT='GGG'/'BGG'/'GOO', and G0.

        Expected values are NX Nastran 2412 verified
        (see BAR_CD_FRAME_EXPECTED); atol=1e-9 on the basic-frame vectors.
        """
        model = BDF(debug=None)
        model.read_bdf(StringIO(bar_cd_frame_deck()), punch=True)
        for eid, (v_expected, wa_expected, wb_expected) in BAR_CD_FRAME_EXPECTED.items():
            elem = model.elements[eid]
            msg = f'eid={eid} {BAR_CD_FRAME_CASES[eid]}'
            if elem.type == 'CBUSH':
                v = elem.orientation_vector()
                assert np.allclose(v, v_expected, atol=1e-9), f'{msg}\nv={v}'
                continue
            is_failed, (v, ihat, yhat, zhat, wa, wb) = elem.get_axes(model)
            assert not is_failed, msg
            assert np.allclose(v, v_expected, atol=1e-9), f'{msg}\nv={v}'
            if wa_expected is not None:
                assert np.allclose(wa, wa_expected, atol=1e-9), f'{msg}\nwa={wa}'
                assert np.allclose(wb, wb_expected, atol=1e-9), f'{msg}\nwb={wb}'

    def test_pbar_1(self):
        """tests the PBAR BDF add"""
        area = 0.0
        i11 = 4.9e-2
        i22 = 5.5e-2
        i12 = 6.6e-2
        j = 7.7e-2
        nsm = 1.0
        fields = [
            u'PBAR', 1510998, 1520998, area, i11,
            i22, j, nsm, None, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, None, None, i12,
        ]
        card = print_card_8(fields)
        #print(card)
        card = print_card_8(fields)
        lines = card.split('\n')
        model = BDF(debug=False)
        card = model._process_card(lines)
        cardi = BDFCard(card)
        pbar = PBAR.add_card(cardi)
        pbar.raw_fields()
        self.assertEqual(pbar.A, area)
        self.assertEqual(pbar.i1, i11)
        self.assertEqual(pbar.i2, i22)
        self.assertEqual(pbar.i12, i12)
        self.assertEqual(pbar.j, j)
        self.assertEqual(pbar.k1, None)
        self.assertEqual(pbar.k2, None)
        self.assertEqual(pbar.nsm, nsm)
        assert np.allclose(pbar.Area(), area)
        assert np.allclose(pbar.I11(), i11)
        assert np.allclose(pbar.I22(), i22)
        assert np.allclose(pbar.I12(), i12)
        assert np.allclose(pbar.J(), j)
        assert np.allclose(pbar.Nsm(), nsm)

    def test_pbar_2(self):
        """tests the PBAR BDF add"""
        pid = 1
        mid = 2
        A = None
        I1 = I2 = None
        J = None
        nsm = None
        c1 = c2 = d1 = d2 = e1 = e2 = f1 = f2 = None
        k1 = k2 = None
        i12 = 3.
        fields = [
            'PBAR', pid, mid, A, I1, I2, J, nsm, None,
            c1, c2, d1, d2, e1, e2, f1, f2,
            k1, k2, i12
        ]
        card = print_card_8(fields)
        lines = card.split('\n')
        model = BDF(debug=False)
        card = model._process_card(lines)
        cardi = BDFCard(card)

        pbar = PBAR.add_card(cardi)
        self.assertEqual(pbar.pid, 1)
        self.assertEqual(pbar.mid, 2)
        self.assertEqual(pbar.A, 0.0)
        self.assertEqual(pbar.i1, 0.0)
        self.assertEqual(pbar.i2, 0.0)
        self.assertEqual(pbar.j, 0.0)
        self.assertEqual(pbar.nsm, 0.0)
        self.assertEqual(pbar.i12, 3.0)
        self.assertEqual(pbar.c1, 0.0)
        self.assertEqual(pbar.c2, 0.0)
        self.assertEqual(pbar.d1, 0.0)
        self.assertEqual(pbar.d2, 0.0)
        self.assertEqual(pbar.e1, 0.0)
        self.assertEqual(pbar.e2, 0.0)
        self.assertEqual(pbar.k1, None)
        self.assertEqual(pbar.k2, None)

        #--------------------------------------------------------
        A = 6.
        I1 = 5.
        I2 = 4.
        J = 3.
        nsm = 2.
        c1 = c2 = d1 = d2 = e1 = e2 = f1 = f2 = None
        k1 = k2 = 1e2
        i12 = 0.
        fields = [
            'PBAR', pid, mid, A, I1, I2, J, nsm, None,
            c1, c2, d1, d2, e1, e2, f1, f2,
            k1, k2, i12]
        card = print_card_8(fields)
        lines = card.split('\n')
        model = BDF(debug=False)
        card = model._process_card(lines)

        cardi = BDFCard(card)
        pbar = PBAR.add_card(cardi)

        self.assertEqual(pbar.pid, 1)
        self.assertEqual(pbar.mid, 2)
        self.assertEqual(pbar.A, 6.0)
        self.assertEqual(pbar.i1, 5.0)
        self.assertEqual(pbar.i2, 4.0)
        self.assertEqual(pbar.j, 3.0)
        self.assertEqual(pbar.nsm, 2.0)
        self.assertEqual(pbar.i12, 0.0)
        self.assertEqual(pbar.c1, 0.0)
        self.assertEqual(pbar.c2, 0.0)
        self.assertEqual(pbar.d1, 0.0)
        self.assertEqual(pbar.d2, 0.0)
        self.assertEqual(pbar.e1, 0.0)
        self.assertEqual(pbar.e2, 0.0)
        self.assertEqual(pbar.k1, 1e2)
        self.assertEqual(pbar.k2, 1e2)

    def test_pbar_3(self):
        """tests the PBAR validate"""
        log = SimpleLogger(level=LOG_LEVEL)
        pid = 42
        mid = 10
        i1 = -1.
        i2 = -2.
        i12 = -3.
        j = -4.
        pbar = PBAR(pid, mid, A=0., i1=i1, i2=i2, i12=i12, j=j, nsm=0., c1=0., c2=0.,
                    d1=0., d2=0., e1=0., e2=0., f1=0., f2=0., k1=1.e8,
                    k2=1.e8, comment='pbar')
        with self.assertRaises(ValueError):
            pbar.validate()

        pbar.i1 = 1.
        with self.assertRaises(ValueError):
            pbar.validate()

        pbar.i2 = 2.
        with self.assertRaises(ValueError):
            pbar.validate()

        pbar.j = 4.
        with self.assertRaises(ValueError):
            pbar.validate()
        pbar.A = 3.14
        pbar.validate()

        model = BDF(debug=False, log=log)
        pbar = model.add_pbar(pid, mid, A=0.1, i1=2., i2=2., i12=1., j=4., nsm=0., c1=0., c2=0.,
                              d1=0., d2=0., e1=0., e2=0., f1=0., f2=0., k1=1.e8,
                              k2=1.e8, comment='pbar')
        pbar.validate()
        nids = [100, 101]
        eid = 1000
        x = [0., 0., 1.]
        g0 = None
        model.add_cbar(eid, pid, nids, x, g0, comment='cbar')
        model.add_grid(100, [0., 0., 0.])
        model.add_grid(101, [1., 0., 0.])
        model.add_mat1(mid, 3.0e7, None, 0.3)
        save_load_deck(model)

    def test_cbar_g0(self):
        """modification of test_cbeam_01"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log)
        pid = 200
        mid = 6
        model.add_pbar(pid, mid, A=0.1, i1=2., i2=2., i12=1., j=4., nsm=0., c1=0., c2=0.,
                       d1=0., d2=0., e1=0., e2=0., f1=0., f2=0., k1=1.e8,
                       k2=1.e8, comment='pbar')

        eid = 100
        nids = [10, 20]
        x = None
        g0 = 30
        cbar = model.add_cbar(eid, pid, nids, x, g0, comment='cbar')
        cbar.write_card_16(is_double=False)

        E = 1.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [0., 1., 0.])
        model.add_grid(30, [0., 2., 0.])
        model.cross_reference()

        save_load_deck(model)

    def test_pbarl_1(self):
        """tests the PBARL"""
        model = BDF(log=None, debug=False)
        pid = 4
        mid = 40
        group = 'group'
        Type = 'bad_type'
        dim = 42
        nsm = 0.5
        pbarl = PBARL(pid, mid, Type, dim, group=group, nsm=nsm, comment='comment')
        with self.assertRaises(ValueError): # Type
            pbarl.validate()

        pbarl.Type = 'TUBE'
        with self.assertRaises(TypeError): # dim
            pbarl.validate()

        pbarl.dim = [20.]
        with self.assertRaises(RuntimeError):
            pbarl.validate()

        pbarl.dim = [2., 1.]
        #with self.assertRaises(ValueError):
            #pbarl.validate()
        #pbarl.group = 'MSCBML0'

        pbarl.validate()
        str(pbarl)
        pbarl.write_card(size=8, is_double=False)
        pbarl.write_card(size=16, is_double=False)
        pbarl.write_card(size=16, is_double=True)
        model.properties[pid] = pbarl

        nid1 = 52
        xyz1 = [0., 0., 0.]
        model.nodes[nid1] = GRID(nid1, cp=0, xyz=xyz1)

        nid2 = 53
        xyz2 = [1., 0., 0.]
        model.nodes[nid2] = GRID(nid2, cp=0, xyz=xyz2)

        E = 30.0e7
        G = None
        nu = 0.3
        mat = MAT1(mid, E, G, nu, rho=1.0)
        model.materials[mid] = mat

        eid = 42
        x = None
        g0 = None
        cbar = CBAR(eid, pid, [nid1, nid2], x, g0, offt='GGG',
                    pa=0, pb=0, wa=None, wb=None, comment='')
        with self.assertRaises(ValueError):
            cbar.validate()
        cbar.x = [0., 1., 2.]
        cbar.validate()
        model.elements[eid] = cbar
        pbarl._verify(xref=False)

        model.validate()
        model.cross_reference()
        pbarl._verify(xref=True)
        assert np.allclose(cbar.Mass(), 9.9247779608), cbar.Mass()

        mat.rho = 0.
        assert np.allclose(cbar.Mass(), 0.5), cbar.Mass()

        scale = 'FR'
        x = [0.2, 0.4, 0.6, 0.8]
        model.add_cbarao(eid, scale, x, comment='cbarao')
        model.add_card(['CBARAO', eid+1, 'RF', 6, 0.1, 0.2], 'CBARAO')
        save_load_deck(model, run_quality=False, run_test_bdf=False)

    def test_bar_mass_1(self):
        """tests CBAR/PBAR mass"""
        model = BDF(debug=False)
        #model.case_control_deck = CaseControlDeck(case_control_lines)
        spc = ['SPC1', 123456, 123456, 1]
        grid1 = ['GRID', 1, None, 0., 0., 0.]
        grid2 = ['GRID', 2, None, 1., 0., 0.]
        #grid3 = ['GRID', 3, None, 1., 0., 0.]
        force = ['FORCE', 100, 1, 0, 2., 3., 4.]
        pid = 11
        mid = 12
        cbar = [
            'CBAR', 10, pid, 1, 2, 0., 1., 0., None,
        ]
        k1 = k2 = None
        area = 2.0
        rho = 3.
        nu = 0.3
        i1 = 2.1
        i2 = 1.2
        i12 = 0.1
        j = None
        nsm = 0.1
        pbar = [
            'PBAR', pid, mid, area, i1, i2, j, nsm,
            None, None, None, None, None, None, None, None,
            k1, k2, i12
        ]

        mat1 = ['MAT1', mid, 3.0e7, None, nu, rho]
        model.add_card(grid1, 'GRID')
        model.add_card(grid2, 'GRID')
        model.add_card(cbar, 'CBAR')
        model.add_card(pbar, 'PBAR')
        model.add_card(mat1, 'MAT1')
        model.add_card(spc, 'SPC1')
        model.add_card(force, 'FORCE')
        model.validate()
        model.cross_reference()

        mass, unused_cg, unused_I = mass_properties(
            model,
            element_ids=None, mass_ids=None,
            reference_point=None,
            sym_axis=None,
            scale=None)
        #print('cg* =', cg)
        L = 1.0
        mass_per_length = area * rho + nsm
        mass = L * mass_per_length

        #xcg = (0.0 * mass_a + 1.0 * mass_b) / (mass_a + mass_b)
        #print(mass_a, mass_b, xcg, mass_a + mass_b)
        #print('mass =', mass)
        #cbar = CBEAM()
        cbar = model.elements[10]
        pbar = model.properties[11]
        assert pbar.Nu() == nu, 'pbar.Nu()=%s nu=%s' % (pbar.Nu(), nu)
        assert pbar.Rho() == rho, 'pbar.Rho()=%s rho=%s' % (pbar.Rho(), rho)
        assert np.allclose(cbar.Length(), 1.0), cbar.Length()
        #assert np.allclose(cbar.Mass(), 10.25), cbar.Mass()
        #assert np.allclose(cbar.MassPerLength(), 10.25), cbar.MassPerLength()
        #assert np.allclose(mass, 10.25), mass

        case_control_lines = (
            'SOL 101\n'
            'CEND\n'
            'SUBCASE 1\n'
            '    STRESS(PLOT,SORT1,REAL) = ALL\n'
            '    SPC = 123456\n'
            '    LOAD = 100\n'
            'BEGIN BULK\n'
            'PARAM,GRDPNT,0\n'
            'PARAM,POST,-1\n'
            'PARAM   POSTEXT YES\n'
        )
        with open('cbar.bdf', 'w') as bdf_file:
            bdf_file.write(case_control_lines)
            model.write_bdf(bdf_file, enddata=True)
        model2 = BDF(debug=False)
        model2.read_bdf('cbar.bdf')

        model2._verify_bdf(xref=True)
        if not os.path.exists('cbar.op2') and 0:
            os.system('nastran scr=yes bat=no old=no cbar.bdf')
        os.remove('cbar.bdf')

        if 0:  # pragma: no cover
            from pyNastran.op2.op2 import OP2
            op2 = OP2()
            op2.read_op2('cbar.op2')
            #os.remove('cbar.op2')
            gpw = op2.grid_point_weight
            op2_mass = gpw.mass.max()
            assert np.allclose(op2_mass, mass), 'op2_mass=%s mass=%s' % (op2_mass, mass)
            #print('op2_mass=%s mass=%s' % (op2_mass, mass))
            unused_op2_cg = gpw.cg

            unused_cg = np.array([0.5, 0., 0.], dtype='float32')
            #print('cg =', op2_cg)

    def test_bar_mass_2(self):
        """CBAR/PBARL"""
        model = BDF(debug=False)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [0., 1., 0.])

        mid = 1
        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=1.)

        #---------------------------------------------------------------
        eid = 1
        pid = 101
        nids = [1, 2]
        x = [0., 0., 1.]
        g0 = None
        unused_cbar = model.add_cbar(eid, pid, nids, x, g0, offt='GGG',
                                     pa=0, pb=0, wa=None, wb=None,
                                     comment='CBAR')
        Type = 'BOX'
        dim = [1., 2., 0.1, 0.1]
        #pbeaml = model.add_pbeaml(pid, mid, Type, xxb, dims, nsm=None,
                                  #so=None, comment='PBEAML')
        unused_pbarl = model.add_pbarl(pid, mid, Type, dim, group='MSCBML0', nsm=0.,
                                       comment='PBARL')
        #---------------------------------------------------------------
        eid = 2
        pid = 102
        x = None
        g0 = 3
        cbar = model.add_cbar(eid, pid, nids, x, g0, offt='GGG',
                              pa=0, pb=0, wa=None, wb=None,
                              comment='CBAR')
        with self.assertRaises(RuntimeError):
            cbar.Mid()
        with self.assertRaises(RuntimeError):
            cbar.E()
        with self.assertRaises(RuntimeError):
            cbar.G()
        with self.assertRaises(RuntimeError):
            cbar.Nu()
        with self.assertRaises(RuntimeError):
            cbar.Rho()
        with self.assertRaises(RuntimeError):
            cbar.Area()
        with self.assertRaises(RuntimeError):
            cbar.I1()
        with self.assertRaises(RuntimeError):
            cbar.I2()
        with self.assertRaises(RuntimeError):
            cbar.J()
        with self.assertRaises(RuntimeError):
            cbar.Centroid()
        with self.assertRaises(RuntimeError):
            cbar.MassPerLength()
        with self.assertRaises(RuntimeError):
            cbar.Nsm()
        with self.assertRaises(RuntimeError):
            cbar.Mass()

        Type = 'BOX'
        dim = [1., 2., 0.1, 0.1]
        unused_pbarl = model.add_pbarl(pid, mid, Type, dim, group='MSCBML0', nsm=0.,
                                       comment='PBARL')
        #---------------------------------------------------------------
        eid = 3
        pid = 103
        #cbar = model.add_cbar(eid, pid, nids, x, g0, offt='GGG',
                              #pa=42, pb=5, wa=None, wb=None,
                              #comment='CBAR')
        unused_pbar = model.add_pbar(pid, mid, A=1., i1=0., i2=0., i12=0., j=0., nsm=0.1,
                                     c1=0., c2=0.,
                                     d1=0., d2=0.,
                                     e1=0., e2=0.,
                                     f1=0., f2=0.,
                                     k1=1.e8, k2=1.e8,
                                     comment='pbar')

        #G = 3.0e7
        #E = None
        #nu = 0.3
        #model.add_mat1(mid, E, G, nu, rho=0.0, a=0.0, tref=0.0, ge=0.0,
                       #St=0.0, Sc=0.0, Ss=0.0, mcsid=0,
                       #comment='')
        #---------------------------------------------------------------
        model.validate()
        model.pop_parse_errors()
        model._verify_bdf(xref=False)

        model.cross_reference()
        model.pop_xref_errors()
        cbar.Mid()
        cbar.E()
        cbar.G()
        cbar.Nu()
        cbar.Rho()
        cbar.Area()
        cbar.I1()
        cbar.I2()
        cbar.J()
        cbar.Centroid()
        cbar.MassPerLength()
        cbar.Nsm()
        cbar.Mass()


        model._verify_bdf(xref=True)
        model.uncross_reference()

    def test_pbar_nsm(self):
        model = BDF(debug=False)
        pid = 1
        mid = 1
        nsm = 1.
        area = 2.0
        pbar = model.add_pbar(pid, mid, A=area, i1=0., i2=0., i12=0., j=0.,
                              nsm=nsm,
                              c1=0., c2=0., d1=0., d2=0.,
                              e1=0., e2=0., f1=0., f2=0.,
                              k1=1.e8, k2=1.e8,
                              comment='')

        E = 1.0
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu)

        #----------------
        card_lines = [
            'PBAR           2       1      2.                              1.',
        ]
        model.add_card(card_lines, 'PBAR', comment='', is_list=False,
                       has_none=True)
        pbar2 = model.properties[2]
        #------------------
        model.cross_reference()

        assert pbar.Nsm() == 1.0
        assert pbar.Area() == 2.0

        # mass/L = area*rho + nsm
        assert pbar.MassPerLength() == 1.0

        # area = 2.0
        mat1.rho = 10.0
        assert pbar.MassPerLength() == 21.0, pbar.MassPerLength()
        assert pbar2.MassPerLength() == 21.0, pbar2.MassPerLength()

    def test_section_torsion_constant_vs_nx(self):
        """
        PBARL/PBEAML J() vs NX 2412 (J = T L / (G theta) from the twist of a
        unit-torque cantilever, L=1, G=2.7e10; one CBAR and one CBEAM per
        section, default PARAM,PBRPROP,NO hard-coded section formulas)

        Tolerances
        ----------
        - every section but H/CHAN1: rel 1e-6 (measured <= 7e-8; NX values
          come from float32 OP2 displacements)
        - H, CHAN1: rel 2e-4 (measured <= 1e-4; empirical Roark fit)
        - tapered PBEAML (2 stations): J() = mean of the linear J(x); the NX
          end-to-end torsional stiffness = 3-point Gauss quadrature of
          int(dx / J(x)), rel 1e-6 (measured <= 3.5e-8)
        - HEXA (NX value ~0.70 of the exact J, formula unknown) and DBOX
          (not in NX 2412): NotImplementedError
        """
        model = BDF(debug=None)
        model.add_mat1(1, 7e10, 2.7e10, None)
        nx_j = [
            ('ROD', [0.05], 9.8174770e-06),
            ('TUBE', [0.05, 0.04], 5.7962383e-06),
            ('BAR', [0.05, 0.1], 2.8610027e-06),
            ('BOX', [0.1, 0.2, 0.01, 0.01], 2.0886428e-05),
            ('BOX1', [0.1, 0.2, 0.01, 0.012, 0.014, 0.016], 2.5243083e-05),
            ('I', [0.2, 0.1, 0.12, 0.01, 0.015, 0.02], 4.9333331e-07),
            ('I1', [0.045, 0.01, 0.17, 0.2], 1.8541666e-07),
            ('CHAN', [0.1, 0.2, 0.01, 0.015], 2.7541665e-07),
            ('CHAN1', [0.09, 0.01, 0.17, 0.2], 2.4580443e-07),
            ('CHAN2', [0.01, 0.012, 0.2, 0.1], 1.8117334e-07),
            ('T', [0.1, 0.2, 0.015, 0.01], 1.7666666e-07),
            ('T1', [0.2, 0.1, 0.01, 0.015], 1.8479166e-07),
            ('T2', [0.1, 0.2, 0.015, 0.01], 1.7666666e-07),
            ('L', [0.1, 0.2, 0.01, 0.012], 1.4365333e-07),
            ('CROSS', [0.1, 0.02, 0.2, 0.03], 1.4333333e-06),
            ('H', [0.1, 0.02, 0.2, 0.03], 8.5904500e-07),
            ('Z', [0.045, 0.01, 0.17, 0.2], 1.8041666e-07),
            ('HAT', [0.1, 0.01, 0.1, 0.03], 1.1333333e-07),
            ('HAT1', [0.2, 0.1, 0.1, 0.01, 0.012], 7.8371609e-06),
            ('H', [.15, .03, .1, .04], 2.8661523e-06),
            ('CHAN1', [.05, .02, .1, .14], 5.3925311e-07),
        ]
        for pid, (beam_type, dim, j_nx) in enumerate(nx_j, start=1):
            rtol = 2e-4 if beam_type in ('H', 'CHAN1') else 1e-6
            pbarl = model.add_pbarl(pid, 1, beam_type, dim)
            pbeaml = model.add_pbeaml(100 + pid, 1, beam_type, [0.], [dim])
            assert np.allclose(pbarl.J(), j_nx, rtol=rtol, atol=0.), (beam_type, pbarl.J(), j_nx)
            assert np.allclose(pbeaml.J(), j_nx, rtol=rtol, atol=0.), (beam_type, pbeaml.J(), j_nx)

        nx_tapered = [
            ('TUBE', [0.05, 0.04], [0.08, 0.07], 1.3704589e-05),
            ('BOX', [0.1, 0.2, 0.01, 0.01], [0.2, 0.3, 0.02, 0.015], 7.8817133e-05),
            ('BAR', [0.05, 0.1], [0.1, 0.15], 1.1674881e-05),
        ]
        x, w = np.polynomial.legendre.leggauss(3)
        x = (x + 1.) / 2.
        w = w / 2.
        for pid, (beam_type, dim_a, dim_b, j_nx) in enumerate(nx_tapered, start=200):
            pbeaml = model.add_pbeaml(pid, 1, beam_type, [0., 1.], [dim_a, dim_b], so=['YES', 'YES'])
            j_a = model.add_pbeaml(pid + 50, 1, beam_type, [0.], [dim_a]).J()
            j_b = model.add_pbeaml(pid + 60, 1, beam_type, [0.], [dim_b]).J()
            assert np.allclose(pbeaml.J(), (j_a + j_b) / 2.), beam_type
            j_stiffness = 1. / np.sum(w / (j_a + (j_b - j_a) * x))
            assert np.allclose(j_stiffness, j_nx, rtol=1e-6, atol=0.), (beam_type, j_stiffness, j_nx)

        pbarl = model.add_pbarl(300, 1, 'HEXA', [.02, .1, .06])
        with self.assertRaises(NotImplementedError):
            pbarl.J()

    def test_section_inertia_t_l(self):
        """
        PBARL/PBEAML T and L inertias vs the parallel axis theorem on the two
        rectangles of the section (y up, z right; I1=int(y^2 dA),
        I2=int(z^2 dA), I12=int(y z dA) about the centroid)
        """
        model = BDF(debug=None)
        model.add_mat1(1, 3.0e7, None, 0.3)
        t_l_sections = [
            ('T', [6., 5., 0.4, 0.3]),
            ('T', [4., 8., 0.5, 0.5]),
            ('L', [4., 5., 0.4, 0.3]),
            ('L', [5., 5., 0.5, 0.5]),
        ]
        for pid, (beam_type, dim) in enumerate(t_l_sections, start=1):
            b, h, t1, t2 = dim
            if beam_type == 'T':  # flange on top
                rects = [(h - t1, h, -b/2, b/2), (0., h - t1, -t2/2, t2/2)]
            else:  # horizontal leg on the bottom, vertical leg on the left
                rects = [(0., t1, 0., b), (t1, h, 0., t2)]
            y0, y1, z0, z1 = np.array(rects).T
            area = (y1 - y0) * (z1 - z0)
            y = (y0 + y1) / 2.
            z = (z0 + z1) / 2.
            y -= (area * y).sum() / area.sum()
            z -= (area * z).sum() / area.sum()
            expected = [
                (area * ((y1 - y0)**2 / 12. + y**2)).sum(),
                (area * ((z1 - z0)**2 / 12. + z**2)).sum(),
                (area * y * z).sum(),
            ]

            pbarl = model.add_pbarl(pid, 1, beam_type, dim)
            pbeaml = model.add_pbeaml(100 + pid, 1, beam_type, [0.], [dim])
            actual = [pbarl.I1(), pbarl.I2(), pbarl.I12()]
            assert np.allclose(actual, expected), (beam_type, dim, actual, expected)
            actual = [pbeaml.I11(), pbeaml.I22(), pbeaml.I12()]
            assert np.allclose(actual, expected), (beam_type, dim, actual, expected)

        # equivalent PBARs from NX (message 4379 in
        # aero/examples/nlfltr/case3/fict_mass.f06)
        nx_t_sections = [
            ([0.03, 0.03, 0.004, 0.004], [1.8554e-8, 9.1387e-9]),
            ([0.01, 0.01, 0.002, 0.002], [3.1422e-10, 1.7200e-10]),
        ]
        for pid, (dim, expected) in enumerate(nx_t_sections, start=301):
            pbarl = model.add_pbarl(pid, 1, 'T', dim)
            actual = [pbarl.I1(), pbarl.I2()]
            assert np.allclose(actual, expected, rtol=1e-4, atol=0.), (dim, actual, expected)

        # sections with a known answer
        bar = model.add_pbarl(201, 1, 'BAR', [1., 2.])
        for pid, beam_type in [(202, 'T'), (203, 'L')]:
            pbarl = model.add_pbarl(pid, 1, beam_type, [1., 2., 1., 1.])
            assert np.allclose([pbarl.I1(), pbarl.I2()], [bar.I1(), bar.I2()]), beam_type
        equal_legs = model.add_pbarl(204, 1, 'L', [5., 5., 0.5, 0.5])
        assert np.allclose(equal_legs.I1(), equal_legs.I2())

    def test_section_inertia_all_sections(self):
        """
        Verify PBARL/PBEAML (A, I1, I2, I12) for all 22 standard section types
        against exact centroidal integration (and cross-checks between equivalent
        parameterizations such as CHAN/CHAN1, T/T2, BOX/BOX1, I/I1, TUBE/TUBE2).
        """
        from pyNastran.bdf.cards.properties.bars import _section_rectangles_walls

        model = BDF(debug=None)
        model.add_mat1(1, 3.0e7, None, 0.3)

        # All 12 asymmetric sections tiled by _section_rectangles_walls
        rect_sections = [
            ('I', [0.2, 0.1, 0.12, 0.01, 0.015, 0.02]),
            ('I', [10.0, 2.0, 1.0, 0.5, 0.4, 0.8]),
            ('BOX1', [0.1, 0.2, 0.01, 0.012, 0.014, 0.016]),
            ('CHAN', [0.1, 0.2, 0.01, 0.015]),
            ('CHAN1', [0.09, 0.01, 0.17, 0.2]),
            ('CHAN2', [0.01, 0.012, 0.2, 0.1]),
            ('T', [0.1, 0.2, 0.015, 0.01]),
            ('T1', [0.2, 0.1, 0.01, 0.015]),
            ('T2', [0.1, 0.2, 0.015, 0.01]),
            ('L', [0.1, 0.2, 0.01, 0.012]),
            ('HAT', [0.1, 0.01, 0.1, 0.03]),
            ('HAT1', [0.2, 0.1, 0.1, 0.01, 0.012]),
            ('DBOX', [0.2, 0.1, 0.08, 0.01, 0.012, 0.014, 0.008, 0.009, 0.011, 0.013]),
            ('DBOX', [2.0, 1.0, 1.0, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1]),
        ]
        for pid, (beam_type, dim) in enumerate(rect_sections, start=1):
            rects, _walls = _section_rectangles_walls(beam_type, dim)
            y0, y1, z0, z1 = np.array(rects, dtype=float).T
            area = (y1 - y0) * (z1 - z0)
            y = 0.5 * (y0 + y1)
            z = 0.5 * (z0 + z1)
            y -= (area * y).sum() / area.sum()
            z -= (area * z).sum() / area.sum()
            expected = [
                area.sum(),
                (area * ((y1 - y0) ** 2 / 12. + y ** 2)).sum(),
                (area * ((z1 - z0) ** 2 / 12. + z ** 2)).sum(),
                (area * y * z).sum(),
            ]
            pbarl = model.add_pbarl(pid, 1, beam_type, dim)
            pbeaml = model.add_pbeaml(100 + pid, 1, beam_type, [0.], [dim])
            actual = [pbarl.Area(), pbarl.I1(), pbarl.I2(), pbarl.I12()]
            assert np.allclose(actual, expected, rtol=1e-12, atol=1e-15), (beam_type, dim, actual, expected)
            actual_beam = [pbeaml.Area(), pbeaml.I11(), pbeaml.I22(), pbeaml.I12()]
            assert np.allclose(actual_beam, expected, rtol=1e-12, atol=1e-15), (beam_type, dim, actual_beam, expected)

        # Degenerate I-section -> solid 2x10 BAR (catches h*tb**3 vs b*tb**3)
        bar = model.add_pbarl(201, 1, 'BAR', [2.0, 10.0])
        i_deg = model.add_pbarl(202, 1, 'I', [10.0, 2.0, 2.0, 2.0, 3.0, 4.0])
        assert np.allclose([i_deg.Area(), i_deg.I1(), i_deg.I2(), i_deg.I12()],
                           [bar.Area(), bar.I1(), bar.I2(), bar.I12()])

        # Equivalent parameterizations: CHAN==CHAN1, T==T2, BOX==BOX1, I==I1, H==rotated I1
        chan = model.add_pbarl(203, 1, 'CHAN', [0.1, 0.2, 0.01, 0.015])
        chan1 = model.add_pbarl(204, 1, 'CHAN1', [0.09, 0.01, 0.17, 0.2])
        assert np.allclose([chan.Area(), chan.I1(), chan.I2(), chan.I12()],
                           [chan1.Area(), chan1.I1(), chan1.I2(), chan1.I12()])
        t_sec = model.add_pbarl(205, 1, 'T', [0.1, 0.2, 0.015, 0.01])
        t2_sec = model.add_pbarl(206, 1, 'T2', [0.1, 0.2, 0.015, 0.01])
        assert np.allclose([t_sec.Area(), t_sec.I1(), t_sec.I2(), t_sec.I12()],
                           [t2_sec.Area(), t2_sec.I1(), t2_sec.I2(), t2_sec.I12()])
        box = model.add_pbarl(207, 1, 'BOX', [4.0, 6.0, 0.5, 0.4])
        box1 = model.add_pbarl(208, 1, 'BOX1', [4.0, 6.0, 0.5, 0.5, 0.4, 0.4])
        assert np.allclose([box.Area(), box.I1(), box.I2(), box.I12()],
                           [box1.Area(), box1.I1(), box1.I2(), box1.I12()])
        i_sym = model.add_pbarl(209, 1, 'I', [0.2, 0.055, 0.055, 0.01, 0.015, 0.015])
        i1_sym = model.add_pbarl(210, 1, 'I1', [0.045, 0.01, 0.17, 0.2])
        assert np.allclose([i_sym.Area(), i_sym.I1(), i_sym.I2(), i_sym.I12()],
                           [i1_sym.Area(), i1_sym.I1(), i1_sym.I2(), i1_sym.I12()])
        # H is I1 rotated 90 deg (I1 <-> I2)
        h_sec = model.add_pbarl(211, 1, 'H', [0.17, 0.03, 0.055, 0.01])
        assert np.allclose([h_sec.Area(), h_sec.I1(), h_sec.I2(), h_sec.I12()],
                           [i1_sym.Area(), i1_sym.I2(), i1_sym.I1(), 0.0])

        # CROSS: exact formula
        cross = model.add_pbarl(212, 1, 'CROSS', [0.1, 0.02, 0.2, 0.03])
        assert np.allclose(
            [cross.Area(), cross.I1(), cross.I2(), cross.I12()],
            [0.02 * 0.2 + 0.1 * 0.03,
             (0.02 * 0.2 ** 3 + 0.1 * 0.03 ** 3) / 12.0,
             (0.2 * 0.02 ** 3 + 0.03 * (0.12 ** 3 - 0.02 ** 3)) / 12.0,
             0.0],
        )

        # Z: I1 matches I1-section of same dims, I12 is negative
        z_sec = model.add_pbarl(213, 1, 'Z', [0.045, 0.01, 0.17, 0.2])
        z_beam = model.add_pbeaml(214, 1, 'Z', [0.], [[0.045, 0.01, 0.17, 0.2]])
        tf_z = 0.015
        i12_z = -2.0 * (0.045 * tf_z) * (0.1 - 0.5 * tf_z) * (0.005 + 0.0225)
        assert np.allclose([z_sec.Area(), z_sec.I1(), z_sec.I12()],
                           [i1_sym.Area(), i1_sym.I1(), i12_z])
        assert np.allclose([z_beam.Area(), z_beam.I11(), z_beam.I22(), z_beam.I12()],
                           [z_sec.Area(), z_sec.I1(), z_sec.I2(), z_sec.I12()])

        # HEXA: exact formula + degenerate limit wtri -> 0 matches BAR
        hexa = model.add_pbarl(215, 1, 'HEXA', [0.02, 0.1, 0.06])
        wbox, wtri, h = 0.06, 0.02, 0.06
        assert np.allclose(
            [hexa.Area(), hexa.I1(), hexa.I2(), hexa.I12()],
            [h * (wbox + wtri),
             (2.0 * wbox + wtri) * h ** 3 / 24.0,
             h * wbox ** 3 / 12.0 + 2.0 * (
                 h * wtri ** 3 / 36.0 + 0.5 * h * wtri * (0.5 * wbox + wtri / 3.0) ** 2
             ),
             0.0],
        )

        # Symmetric DBOX has I12 == 0
        dbox_sym = model.add_pbarl(216, 1, 'DBOX', [2.0, 1.0, 1.0, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1])
        assert np.isclose(dbox_sym.I12(), 0.0, atol=1e-15)

        # Analytic sections: ROD, TUBE, TUBE2, BAR, BOX
        rod = model.add_pbarl(301, 1, 'ROD', [2.0])
        assert np.allclose([rod.Area(), rod.I1(), rod.I2(), rod.I12()],
                           [4.0 * np.pi, 4.0 * np.pi, 4.0 * np.pi, 0.0])
        tube = model.add_pbarl(302, 1, 'TUBE', [2.0, 1.5])
        tube2 = model.add_pbarl(303, 1, 'TUBE2', [2.0, 0.5])
        assert np.allclose([tube.Area(), tube.I1(), tube.I2(), tube.I12()],
                           [tube2.Area(), tube2.I1(), tube2.I2(), tube2.I12()])
        assert np.allclose(
            [box.Area(), box.I1(), box.I2(), box.I12()],
            [4.0 * 6.0 - 3.2 * 5.0,
             (4.0 * 6.0 ** 3 - 3.2 * 5.0 ** 3) / 12.0,
             (6.0 * 4.0 ** 3 - 5.0 * 3.2 ** 3) / 12.0,
             0.0],
        )

    def test_section_shear_center_vs_nx(self):
        """
        PBARL/PBEAML shear_center() (shear center minus centroid, element y/z)
        vs NX 2412.  NX puts the CBEAM axis on the PBEAML shear center, so
        under unit tip moments My and Mz on a cantilever (L=1) the axial
        displacement of the axis is u = -e_y theta_z + e_z theta_y; two
        subcases give e = (e_y, e_z) with no dependence on I1/I2/I12.

        Tolerances (absolute, relative to the largest DIM)
        ----------
        - method='nx', every section but HAT1: 1e-7 (measured <= 2.5e-8;
          float32 OP2 displacements)
        - HAT1: 2e-3 (measured <= 1.4e-3; NX's printed formula is garbled)
        - method='thin_wall': same as 'nx' except BOX1 (closed-cell shear
          flow; NX ignores it) and T2 (NX is thick wall), which must differ
        - textbook thin-wall checks (CHAN, unequal-flange I, L corner):
          rel 1e-12
        - tapered PBEAML: one row per station
        """
        model = BDF(debug=None)
        model.add_mat1(1, 7e10, 2.7e10, None)
        nx_shear_center = [
            ('ROD', [0.05], [0., 0.]),
            ('TUBE', [0.05, 0.04], [0., 0.]),
            ('BAR', [0.05, 0.1], [0., 0.]),
            ('BOX', [0.1, 0.2, 0.01, 0.01], [0., 0.]),
            ('BOX1', [0.1, 0.2, 0.01, 0.012, 0.014, 0.016], [-6.4383895e-03, -6.8081348e-04]),
            ('BOX1', [0.15, 0.1, 0.02, 0.01, 0.008, 0.016], [4.5307442e-03, -1.5291262e-02]),
            ('I', [0.2, 0.1, 0.12, 0.01, 0.015, 0.02], [2.1588247e-02, 0.]),
            ('I1', [0.045, 0.01, 0.17, 0.2], [0., 0.]),
            ('CHAN', [0.1, 0.2, 0.01, 0.015], [0., -6.7773883e-02]),
            ('CHAN', [0.08, 0.15, 0.012, 0.006], [0., -3.4919687e-02]),
            ('CHAN1', [0.09, 0.01, 0.17, 0.2], [0., -6.7773883e-02]),
            ('CHAN1', [0.05, 0.004, 0.12, 0.14], [0., -3.9593407e-02]),
            ('CHAN2', [0.01, 0.012, 0.2, 0.1], [-1.6457060e-01, 0.]),
            ('CHAN2', [0.006, 0.01, 0.08, 0.15], [-3.8815497e-02, 0.]),
            ('T', [0.1, 0.2, 0.015, 0.01], [5.5223881e-02, 0.]),
            ('T1', [0.2, 0.1, 0.01, 0.015], [0., 2.3571427e-02]),
            ('T2', [0.1, 0.2, 0.015, 0.01], [-4.7086469e-02, 0.]),
            ('T2', [0.05, 0.03, 0.01, 0.008], [-1.8432602e-03, 0.]),
            ('L', [0.1, 0.2, 0.01, 0.012], [-6.9512199e-02, -1.3414634e-02]),
            ('L', [0.15, 0.08, 0.006, 0.01], [-1.8048780e-02, -3.8414634e-02]),
            ('CROSS', [0.1, 0.02, 0.2, 0.03], [0., 0.]),
            ('H', [0.1, 0.02, 0.2, 0.03], [0., 0.]),
            ('Z', [0.045, 0.01, 0.17, 0.2], [0., 0.]),
            ('HEXA', [0.02, 0.1, 0.06], [0., 0.]),
            ('HAT', [0.1, 0.01, 0.1, 0.03], [8.0021180e-02, 0.]),
            ('HAT', [0.06, 0.004, 0.08, 0.02], [4.9287328e-02, 0.]),
            ('HAT1', [0.2, 0.1, 0.1, 0.01, 0.012], [5.2084954e-04, 0.]),
            ('HAT1', [0.3, 0.08, 0.12, 0.004, 0.006], [2.8888145e-03, 0.]),
        ]
        for pid, (beam_type, dim, sc_nx) in enumerate(nx_shear_center, start=1):
            atol = (2e-3 if beam_type == 'HAT1' else 1e-7) * max(dim)
            pbarl = model.add_pbarl(pid, 1, beam_type, dim)
            pbeaml = model.add_pbeaml(100 + pid, 1, beam_type, [0.], [dim])
            sc = pbarl.shear_center()
            assert sc.shape == (2,), sc.shape
            assert np.allclose(sc, sc_nx, rtol=0., atol=atol), (beam_type, dim, sc, sc_nx)
            assert np.allclose(pbeaml.shear_center(), [sc_nx], rtol=0., atol=atol), beam_type

            sc_thin = pbarl.shear_center(method='thin_wall')
            is_close = np.allclose(sc_thin, sc_nx, rtol=0., atol=atol)
            assert is_close == (beam_type not in ('BOX1', 'T2')), (beam_type, sc_thin, sc_nx)

        # textbook thin-wall shear centers
        # CHAN: e = 3 b^2 tf / (6 b tf + h tw) from the web midline
        b1, h1, tw, tf = 0.08, 0.15, 0.012, 0.006
        b = b1 - tw / 2.
        h = h1 - tf
        area = 2. * (b1 - tw) * tf + h1 * tw
        zc = (b1 - tw) * tf * b1 / area  # from the web center
        e = 3. * b**2 * tf / (6. * b * tf + h * tw)
        assert np.allclose(section_shear_center('CHAN', [b1, h1, tw, tf]), [0., -e - zc],
                           rtol=1e-12, atol=0.)

        # I: tb b^3 hf / (tb b^3 + ta a^3) above the bottom flange midline
        h, a, b, tw, ta, tb = 0.2, 0.1, 0.12, 0.01, 0.015, 0.02
        hw = h - ta - tb
        hf = h - (ta + tb) / 2.
        area = ta * a + hw * tw + b * tb
        yc = (a * ta**2 / 2. + hw * tw * (ta + hw / 2.) + b * tb * (h - tb / 2.)) / area
        ys = tb * b**3 * hf / (tb * b**3 + ta * a**3)
        assert np.allclose(section_shear_center('I', [h, a, b, tw, ta, tb]),
                           [ys + ta / 2. - yc, 0.], rtol=1e-12, atol=0.)

        # L: corner of the leg midlines; centroid from the NX L formulas
        b1, h1, t1, t2 = 0.1, 0.2, 0.01, 0.012
        area = (b1 - t2) * t1 + h1 * t2
        yc = (b1 * t1**2 / 2. + (h1 - t1) * t2 * (h1 + t1) / 2.) / area
        zc = (h1 * t2**2 / 2. + (b1 - t2) * t1 * (b1 + t2) / 2.) / area
        assert np.allclose(section_shear_center('L', [b1, h1, t1, t2]),
                           [t1 / 2. - yc, t2 / 2. - zc], rtol=1e-12, atol=0.)

        # symmetric two-cell DBOX: shear center at the centroid
        dbox = [0.3, 0.1, 0.15, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01]
        assert np.array_equal(section_shear_center('DBOX', dbox), [0., 0.])
        # stiffer right cell pulls the shear center right (+z)
        dbox = [0.3, 0.1, 0.15, 0.01, 0.01, 0.03, 0.01, 0.01, 0.03, 0.03]
        assert section_shear_center('DBOX', dbox)[1] > 0.

        dim_a = [0.1, 0.2, 0.01, 0.015]
        dim_b = [0.08, 0.15, 0.012, 0.006]
        pbeaml = model.add_pbeaml(200, 1, 'CHAN', [0., 1.], [dim_a, dim_b], so=['YES', 'YES'])
        sc = pbeaml.shear_center()
        assert sc.shape == (2, 2), sc.shape
        assert np.allclose(sc[0], section_shear_center('CHAN', dim_a))
        assert np.allclose(sc[1], section_shear_center('CHAN', dim_b))

        with self.assertRaises(ValueError):
            section_shear_center('CHAN', dim_a, method='bad')

    def test_pbarl_nsm(self):
        model = BDF(debug=False)
        pid = 1
        mid = 1
        bar_type = 'BAR'
        dim = [1., 2.]  # area = 2.0
        pbarl = model.add_pbarl(pid, mid, bar_type, dim, group='MSCBML0', nsm=1.,
                                comment='')

        E = 1.0
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu)

        #----------------
        card_lines = [
            'PBARL   2       1               BAR',
            '        1.0     2.0      1.0',
        ]
        model.add_card(card_lines, 'PBARL', comment='', is_list=False,
                       has_none=True)
        pbarl2 = model.properties[2]
        #------------------
        model.cross_reference()

        assert pbarl.Nsm() == 1.0
        assert pbarl.Area() == 2.0

        # mass/L = area*rho + nsm
        assert pbarl.MassPerLength() == 1.0

        # area = 2.0
        mat1.rho = 10.0
        assert pbarl.MassPerLength() == 21.0, pbarl.MassPerLength()
        assert pbarl2.MassPerLength() == 21.0, pbarl2.MassPerLength()

        loadcase_id = 10
        eid = 11
        load_type = 'FZ'
        x1 = 0.
        x2 = None
        p1 = 10.
        scale = 'FR'
        model.add_pload1(loadcase_id, eid, load_type, scale, x1, p1,
                         x2=x2, p2=None, comment='pload1')

        scale = 'LE'
        model.add_pload1(loadcase_id, eid, load_type, scale, x1, p1,
                         x2=x2, p2=None, comment='')
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [0., 1., 0.])
        x = None
        g0 = 3
        model.add_cbar(eid, pid, [1, 2], x, g0)
        model.cross_reference()

        p0 = 1
        eids = None
        nids = None
        force1, moment1 = sum_forces_moments(model, p0, loadcase_id,
                                             include_grav=False, xyz_cid0=None)
        force2, moment2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids,
                                                      include_grav=False, xyz_cid0=None)
        #print(force1, force2)
        assert np.allclose(force1, force2), force1
        assert np.allclose(moment1, moment2), moment1
        save_load_deck(model, xref='standard', punch=True)

    def test_baror(self):
        """tests a BAROR"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log)
        n1 = 10
        n2 = 20
        model.add_grid(n1, [0., 0., 0.])
        model.add_grid(n2, [1., 0., 0.])

        pid = 2
        mid = 1
        bar_type = 'BAR'
        dim = [1., 2.]  # area = 2.0
        unused_pbarl = model.add_pbarl(pid, mid, bar_type, dim, group='MSCBML0', nsm=1.,
                                       comment='')

        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=1.)

        card_lines = ['BAROR', None, pid, None, None, 0.6, 2.9, -5.87, 'GOG']
        model.add_card(card_lines, 'BAROR', comment='BAROR', is_list=True,
                       has_none=True)

        eid = 1
        card_lines = ['CBAR', eid, pid, n1, n2]
        model.add_card(card_lines, 'CBAR', comment='', is_list=True, has_none=True)
        model.pop_parse_errors()
        save_load_deck(model)

    def test_baror_2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log)
        pid = 12
        is_g0 = True
        g0 = 42
        x = None
        baror = model.add_baror(pid, is_g0, g0, x, offt='GGG', comment='baror')
        baror.raw_fields()
        baror.write_card(size=8)
        baror.write_card(size=16)
        save_load_deck(model)

    def test_cbeam3(self):
        """tests a CBEAM3"""
        model = BDF(debug=False)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [0., 0., 0.])
        model.add_grid(3, [0., 0., 0.])
        model.add_grid(4, [0., 0., 0.])
        eid = 1
        pid = 2
        nids = [1, 2, 3]
        x = None
        g0 = 4
        cbeam3 = model.add_cbeam3(eid, pid, nids, x, g0, wa=None, wb=None, wc=None, tw=None, s=None, comment='cbeam3')
        cbeam3.raw_fields()

        A = 1.
        iz = 2.
        iy = 3.
        mid = 4
        pbeam3 = model.add_pbeam3(pid, mid, A, iz, iy, iyz=0., j=None,
                                  nsm=0., cy=0., cz=0., dy=0., dz=0., ey=0., ez=0., fy=0., fz=0., comment='')
        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=0.1)
        str(cbeam3)
        pbeam3s = str(pbeam3)
        #print(pbeam3s)
        str(pbeam3s)
        card_lines = pbeam3s.split('\n')

        cbeam3._verify(xref=False)
        model.cross_reference()
        model.uncross_reference()

        del model.properties[pid]
        model.cards_to_read.add('PBEAM3')
        model.add_card(card_lines, 'PBEAM3', comment='', ifile=None, is_list=False, has_none=True)
        model.pop_parse_errors()
        model.pop_xref_errors()
        assert pbeam3 == model.properties[pid]

    def test_bar_area(self):
        """tests the PBARL"""
        model = BDF(log=None, debug=False)
        mid = 40
        group = 'group'
        nsm = 0.0

        shape_dims_area = [
            # name, dims, area, i1
            ('ROD', [2.], 4. * np.pi, 0.),
            ('TUBE', [5., 1.], 24. * np.pi, 0.),
            ('BAR', [2., 3.], 6., 0.),
            ('BOX', [2., 3., 0.5, 0.5], 4., 0.),

            ('L', [2., 3., 1., 1.], 4., 0.),
            ('CHAN', [10., 10., 1., 1.], 28., None),
            ('CHAN1', [9., 0.1, 8., 10.], 19., None),
            ('CHAN2', [1, 1., 9., 10.], 26., None),

            # new
            ('I', [1., 1., 1., 0.1, 0.1, 0.1], 0.28, None),
            ('I1', [0.1, 1., 0.5, 1.], 1.05, None),
            ('H', [1.0, 0.1, 1.0, 0.1], 0.2, None),

            ('Z', [0.5, 0.5, 0.5, 1.], 0.75, None),
            ('Z', [0.8, 0.5, 0.5, 1.], 0.90, None),
            ('Z', [0.5, 0.8, 0.5, 1.], 1.05, None),
            ('Z', [0.5, 0.5, 0.8, 1.], 0.60, None),
            ('Z', [0.5, 0.5, 0.5, 2.], 1.75, None),

            ('CHAN', [1., 1., 0.1, 0.1], 0.28, None),
            ('CHAN1', [0.5, 0.5, 0.5, 1.], 0.75, None),
            ('CHAN2', [0.1, 0.1, 1., 1.], 0.28, None),
            ('CROSS', [0.1, 0.1, 1., 0.1], 0.11, None),
            ('HEXA', [0.1, 1., 1.], 0.90, None),
            ('HEXA', [0.2, 1., 1.], 0.80, None),
            ('HEXA', [0.1, 2., 1.], 1.90, None),
            ('HEXA', [0.1, 1., 2.], 1.80, None),

            ('HAT', [1., 0.1, 1., 0.1], 0.30, None),
            ('HAT', [2., 0.1, 1., 0.1], 0.50, None),
            ('HAT', [1., 0.2, 1., 0.1], 0.56, None),
            ('HAT', [1., 0.1, 2., 0.1], 0.40, None),
            ('HAT', [1., 0.1, 1., 0.2], 0.32, None),

            ('HAT1', [3., 1., 1., 0.1, 0.1], 0.76, None),
            ('HAT1', [3., 2., 1., 0.1, 0.1], 0.96, None),
            ('HAT1', [3., 1., 2., 0.1, 0.1], 0.76, None),
            ('HAT1', [3., 1., 1., 0.2, 0.1], 1.18, None),
            ('HAT1', [3., 1., 1., 0.1, 0.2], 1.04, None),

            ('T', [10., 10., 3., 0.5], 33.5, None),
            ('T2', [10., 5., 0.5, 2.0], 14., None), #  ball,hall,tflange,tweb

            ('T', [1., 1., 0.1, 0.1], 0.19, None),
            ('T1', [1., 1., 0.1, 0.1], 0.20, None),
            ('T2', [1., 1., 0.1, 0.1], 0.19, None),

            ('DBOX', [2., 1., 1., 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, ], 0.64, None),
            ('DBOX', [2., 2., 1., 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, ], 0.94, None),
            ('DBOX', [2., 1., 2., 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, ], 0.64, None),

            ('DBOX', [2., 1., 1., 0.2, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, ], 0.72, None),
            ('DBOX', [2., 1., 1., 0.1, 0.2, 0.1, 0.1, 0.1, 0.1, 0.1, ], 0.72, None),
            ('DBOX', [2., 1., 1., 0.1, 0.1, 0.2, 0.1, 0.1, 0.1, 0.1, ], 0.72, None),
            ('DBOX', [2., 1., 1., 0.1, 0.1, 0.1, 0.2, 0.1, 0.1, 0.1, ], 0.725, None),
            ('DBOX', [2., 1., 1., 0.1, 0.1, 0.1, 0.1, 0.2, 0.1, 0.1, ], 0.725, None),
            ('DBOX', [2., 1., 1., 0.1, 0.1, 0.1, 0.1, 0.1, 0.2, 0.1, ], 0.725, None),
            ('DBOX', [2., 1., 1., 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.2, ], 0.725, None),
        ]
        pid = 1
        for bar_type, dims, areai, i1 in shape_dims_area:
            pbarl = PBARL(pid, mid, bar_type, dims, group=group, nsm=nsm, comment='comment')
            pbarl.validate()
            area2 = pbarl.Area()
            if i1 is not None:
                pbarl.I1()
                pbarl.I2()
                pbarl.I12()
            assert np.allclose(areai, area2), 'bar_type=%r dims=%s area=%s area_expected=%s' % (bar_type, dims, area2, areai)
            pid += 1


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
