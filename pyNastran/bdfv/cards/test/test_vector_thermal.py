import unittest
from io import StringIO
import numpy as np

from pyNastran.bdfv.bdf import read_bdf, BDF, CaseControlDeck, Subcase # CHBDYG,
from pyNastran.bdfv.cards.test.utils import save_load_deck
#from pyNastran.bdfv.mesh_utils.mirror_mesh import write_bdf_symmetric
from cpylog import SimpleLogger


class TestVectorThermal(unittest.TestCase):
    def test_bdyor(self):
        log = SimpleLogger(level='warning')
        model = BDF(log=log, debug=False)
        surface_type = 'POINT'
        iview_front = None
        iview_back = None
        rad_mid_front = None
        rad_mid_back = None
        pid = 1
        g0 = None
        ce = 42
        card_lines = ['BDYOR', surface_type,
                      iview_front, iview_back,
                      rad_mid_front, rad_mid_back, None,
                      pid, g0,
                      ce]
        #model.add_card(card_lines, 'BDYOR')
        model.add_card_fields(card_lines, 'BDYOR', comment='', has_none=True)
        model.setup()

    def test_radcav(self):
        log = SimpleLogger(level='warning')
        model = BDF(log=log, debug=False)
        radcav = model.radcav
        card_fields = [
            'radcav', '1', None, 'NO', None, '0', None, None, '17', '3', '6', '5', '6', '5',
            '5', '6', '5', '6', '1', '6', '3', '1', '3', '3', '1', '1', '5', '3', '5', '1',
            '6', '3', '6', '3', '5', '3', '6']
        model.add_card(card_fields, 'RADCAV')
        model.setup()

    def test_radlst(self):
        log = SimpleLogger(level='warning')
        model = BDF(log=log, debug=False)
        radcav = model.radcav
        card_fields = ['radlst', '10', '1', '10', '20']
        model.add_card(card_fields, 'RADLST')
        model.setup()

    def test_thermal_1(self):
        """tests various thermal cards"""
        log = SimpleLogger(level='warning')
        model = BDF(log=log, debug=False)
        model.sol = 101

        radm = model.radm
        radbc = model.radbc
        qvol = model.qvol
        qvect = model.qvect
        qhbdy = model.qhbdy
        qbdy1 = model.qbdy1
        qbdy2 = model.qbdy2
        qbdy3 = model.qbdy3
        view = model.view

        lines = [
            'SUBCASE 1',
            '  DISP(PLOT) = ALL',
            '  ANALYSIS = HEAT',
            'BEGIN BULK',
        ]
        model.case_control_deck = CaseControlDeck(lines, log=None)

        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [1., 0., 0.])
        model.add_grid(13, [1., 1., 0.])
        model.add_grid(14, [0., 1., 0.])
        model.add_grid(15, [0., 2., 0.])
        model.add_grid(16, [0., 3., 0.])
        model.add_grid(33, [0., 4., 0.])
        model.add_grid(57, [0., 5., 0.])
        model.add_grid(1000, [0., 6., 0.])
        model.add_grid(1001, [0., 7., 0.])

        eid = 1
        pid = 1
        mid = 1
        nodes = [11, 12, 13, 14]
        model.add_cquad4(eid, pid, nodes, theta_mcid=0.0, zoffset=0.,
                         tflag=0, T1=1.0, T2=1.0, T3=1.0, T4=1.0, comment='')
        model.add_pshell(pid, mid1=1, t=0.1)
        k = 1000.
        model.add_mat4(mid, k, cp=0.0, rho=1.0, H=None, mu=None, hgen=1.0,
                       ref_enthalpy=None, tch=None, tdelta=None, qlat=None, comment='')

        eid = 10
        nids = [11, 12, 13, 15]
        pid = 2
        model.add_ctetra(eid, pid, nids)
        model.add_psolid(pid, mid)

        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)

        RUN_THERMAL = False
        if RUN_THERMAL:
            eid = 2
            Type = 'AREA3'
            chbdygi = CHBDYG(eid, Type, nodes,
                             iview_front=0, iview_back=0,
                             rad_mid_front=0, rad_mid_back=0,
                             comment='chbdyg')
            with self.assertRaises(ValueError):
                chbdygi.validate()

        iview = 10
        Type = 'AREA4'
        chbdyg = model.add_chbdyg(eid, Type, nodes,
                                  iview_front=iview, iview_back=0,
                                  rad_mid_front=0, rad_mid_back=0,
                                  comment='chbdyg')
        #chbdyg.raw_fields()

        eid = 3
        eid2 = 4
        side = 1
        chbdye = model.add_chbdye(eid, eid2, side,
                                  iview_front=0, iview_back=0,
                                  rad_mid_front=0, rad_mid_back=0,
                                  comment='chbdye')
        #chbdye.raw_fields()

        eid = 4
        g1 = 11
        g2 = 12
        pid = 10
        # fails on AREA4 because op2 doesn't support it
        Type = 'LINE'
        chbdyp = model.add_chbdyp(
            eid, pid, Type, g1, g2,
            g0=0, gmid=0, ce=0,
            iview_front=0, iview_back=0,
            rad_mid_front=0, rad_mid_back=0,
            e1=None, e2=None, e3=None,
            comment='chbdyp')
        #chbdyp.raw_fields()

        phbdy = model.add_phbdy(pid, area_factor=None, d1=None, d2=None,
                                comment='phbdy')
        #phbdy.raw_fields()

        #---------------------------
        ta = 2
        ta1 = 2
        pconid = 11
        conv = model.add_conv(eid, pconid, ta, film_node=0, control_node=0,
                              comment='conv')
        #conv.raw_fields()
        pconv = model.add_pconv(
            pconid, mid, form=0,
            exponent_free_convection=0.0,
            free_convection_type=0,
            table_id=0, chlen=None, gidin=None,
            ce=0, e=None,
            comment='pconv')
        #pconv.raw_fields()

        pconid = 12
        convm = model.add_convm(eid, pconid, ta1, film_node=0, cntmdot=0,
                                ta2=None, mdot=1.0, comment='convm')
        #convm.raw_fields()
        coef = 0.023
        pconvm = model.add_pconvm(pconid, mid, coef, form=0, flag=0, expr=0.0,
                                  exppi=0.0, exppo=0.0, comment='pconvm')
        #pconvm.raw_fields()

        radmid = 42
        absorb = 0.2
        emissivity = 0.8
        radmi = model.add_radm(radmid, absorb, emissivity, comment='radm')
        #radm.raw_fields()

        famb = 100.
        nodamb = 33
        eids = [1]
        control_node = 1000
        radbci = model.add_radbc(nodamb, famb, control_node, eids, comment='radbc')
        #radbc.raw_fields()

        sid = 43
        qvol_val = 17.
        control_point = 1001
        elements = [1, 2]
        qvoli = model.add_qvol(sid, qvol_val, control_point, elements, comment='qvol')
        #qvol.raw_fields()

        q0 = 18.
        t_source = 19.
        eids = [2]
        qvecti = model.add_qvect(sid, q0, eids, t_source, ce=0,
                                 vector_tableds=None, control_node=0,
                                 comment='qvect')
        #qvecti.raw_fields()

        q0 = 15.8
        flag = 'POINT'
        grids = [-1]
        qhbdyi = model.add_qhbdy(sid, flag, q0, grids, area_factor=None, comment='qhbdy')
        #qhbdy.raw_fields()

        qflux = 20.
        eids = [1]
        qbdy1i = model.add_qbdy1(sid, qflux, eids, comment='qbdy1')
        #qbdy1i.raw_fields()

        eid = 1
        qfluxs = 12.
        qbdy2i = model.add_qbdy2(sid, eid, qfluxs, comment='qbdhy2')
        #qbdy2i.raw_fields()

        q0 = 14.
        control_node = 57
        eids = [1, 2]
        qbdy3i = model.add_qbdy3(sid, q0, eids, control_node=control_node, comment='qbdy3')
        #qbdy3i.raw_fields()

        icavity = 12
        model.add_view(iview, icavity, shade='BOTH', nbeta=1, ngamma=1, dislin=0.0, comment='')

        temperature = 13.3
        model.add_tempd(sid, temperature, comment='tempd')

        fields = ['TEMPD', 101, 1., 102, 2., 103, 3., 104, 4.]
        model.add_card(fields, 'TEMPD')

        temperatures = {
            15: 37.,
            16: 38.,
        }
        model.add_temp(sid, temperatures)
        model.setup()

        radm.write()
        radbc.write()
        qvol.write()
        qvect.write()
        qhbdy.write()
        qbdy1.write()
        qbdy2.write()
        qbdy3.write()
        view.write()
        save_load_deck(model)
        #-------------------------
        bdf_filename = StringIO()
        bdf_filename2 = StringIO()
        bdf_filename3 = StringIO()
        bdf_filename4 = StringIO()

        model.validate()
        model._verify_bdf(xref=False)
        model.write_bdf(bdf_filename, encoding=None, size=8,
                        is_double=False,
                        interspersed=False,
                        enddata=None, close=False)

        model.cross_reference()
        #model.pop_xref_errors()

        model._verify_bdf(xref=True)
        model.write_bdf(bdf_filename2, encoding=None, size=16,
                        is_double=False,
                        interspersed=False,
                        enddata=None, close=False)
        model.write_bdf(bdf_filename3, encoding=None, size=16,
                        is_double=True,
                        interspersed=False,
                        enddata=None, close=False)
        if RUN_THERMAL:
            write_bdf_symmetric(model, bdf_filename4, encoding=None, size=8,
                                is_double=False,
                                enddata=None, close=False, plane='xz')
        #model.cross_reference()

        #print(bdf_filename.getvalue())

        bdf_filename2.seek(0)
        model2 = read_bdf(bdf_filename2, xref=False, log=log, debug=False)
        #model2.safe_cross_reference()
        model2.setup()
        save_load_deck(model, punch=False, run_renumber=False, run_test_bdf=False)

    def test_thermal_2(self):
        """tests TABLEHT, TABLEH1"""
        model = BDF(debug=False, log=None, mode='msc')
        model.sol = 159
        model.case_control_deck = CaseControlDeck([], log=model.log)
        subcase: Subcase = model.case_control_deck.create_new_subcase(100)
        subcase.add('DISP', 'ALL', ['PLOT'], 'STRESS-type')
        subcase.add('TSTEP', 10, [], 'STRESS-type')
        sid = 10
        N = 40
        DT = 0.1
        NO = 40
        model.add_tstep(sid, N, DT, NO)

        tid = 101
        x = [1., 2., 3.]
        y = [10., 20., 30.]
        model.add_tableh1(tid, x, y, comment='tableh1')

        tid = 101
        model.add_tableh1(tid, x, y, comment='tableh1')

        tid = 110
        tableh1 = model.add_tableh1(tid, x, y, comment='tableh1')
        tableh1.raw_fields()

        tid_tableht = 85
        x = [10., 25., 40.]
        y = [101, 102, 110]

        #This table is referenced only by PCONV entries that define
        #free convection boundary condition properties.
        tableht = model.add_tableht(tid_tableht, x, y, comment='tableht')
        tableht.raw_fields()

        pconv_id = 100
        mid = None
        pconv = model.add_pconv(pconv_id, mid, form=0, exponent_free_convection=0.0,
                                free_convection_type=0,
                                table_id=tid_tableht, chlen=None, gidin=None,
                                ce=0, e=None, comment='pconv')
        #pconv.raw_fields()

        # Every surface to which free convection is to be applied must
        # reference a PCONV entry. PCONV is referenced on the CONV Bulk Data entry.
        eid = 1
        ta = 1
        conv = model.add_conv(eid, pconv_id, ta, film_node=0, control_node=0, comment='conv')
        #conv.raw_fields()

        conv = model.add_conv(2, pconv_id, ta, film_node=0, control_node=0, comment='conv')
        conv = model.add_conv(3, pconv_id, ta, film_node=0, control_node=0, comment='conv')

        # CHBDYG, CHBDYE, or CHBDYP surface element identification number.
        eid_fem = 1
        eid_conv = 1
        side = 3 # TODO: 1-6
        chbdye = model.add_chbdye(eid_fem, eid_conv, side, iview_front=0, iview_back=0,
                                  rad_mid_front=0, rad_mid_back=0, comment='chbdye')

        eid_fem = 2
        nodes = [1, 2, 3]
        surface_type = 'AREA3'
        chbdyg = model.add_chbdyg(eid_fem, surface_type, nodes,
                                  iview_front=0, iview_back=0,
                                  rad_mid_front=0, rad_mid_back=0, comment='chbdyg')

        eid_fem = 3
        pid_phybdy = 10
        g1 = 1
        g2 = None
        surface_type = 'POINT'
        chbdyp = model.add_chbdyp(eid_fem, pid_phybdy, surface_type, g1, g2,
                                  g0=0, gmid=None, ce=0,
                                  iview_front=0, iview_back=0,
                                  rad_mid_front=0, rad_mid_back=0,
                                  e1=None, e2=None, e3=None, comment='chbdyp')
        phbdy = model.add_phbdy(pid_phybdy, area_factor=None, d1=None, d2=None, comment='phbdy')
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [0., 1., 0.])

        # if RUN_THERMAL:
        #     chbdye.raw_fields()
        #     chbdyg.raw_fields()
        #     chbdyp.raw_fields()

        model.validate()
        save_load_deck(model)

    def test_tempbc_tempb3(self):
        """
        TEMPBC and TEMPB3 read/write.

        Tests (exact match):
        - TEMPBC: STAT type, temperature/node pairs across a continuation
        - TEMPB3: T, TPY/TPZ, TC-TF at ends A/B/C; THRU element list;
          blank fields default to 0.0 and a card with no element list
        - 8/16/double write -> re-read via save_load_deck
        """
        model = BDF(debug=False)
        for nid in range(1, 5):
            model.add_grid(nid, [float(nid), 0., 0.])
        model.add_card(['TEMPBC', 20, 'STAT', 100., 1, 200., 2, 300., 3, 400., 4], 'TEMPBC')
        values = [float(i) for i in range(1, 22)]  # TPY/TPZ (6) + TC-TF (12) + T (3)
        model.add_card(['TEMPB3', 30, 5] + values + [None, 6, 'THRU', 9], 'TEMPB3')
        model.add_card(['TEMPB3', 31, 5, 10.], 'TEMPB3')
        model.setup()

        tempbc = model.tempbc
        assert tempbc.n == 1, tempbc.n
        assert list(tempbc.bc_type) == ['STAT']
        assert np.array_equal(tempbc.nodes, [1, 2, 3, 4])
        assert np.allclose(tempbc.temperature, [100., 200., 300., 400.])

        tempb3 = model.tempb3
        assert tempb3.n == 2, tempb3.n
        assert np.allclose(tempb3.temperature, [[1., 2., 3.], [10., 0., 0.]])
        assert np.allclose(tempb3.tpy[0], [4., 6., 8.])
        assert np.allclose(tempb3.tpz[0], [5., 7., 9.])
        assert np.allclose(tempb3.tc[0], [10., 14., 18.])
        assert np.allclose(tempb3.tf[0], [13., 17., 21.])
        assert np.array_equal(tempb3.nelement, [4, 0])
        assert np.array_equal(tempb3.elements, [6, 7, 8, 9])

        tempbc.write(size=8)
        tempb3.write(size=16)
        model2 = BDF(debug=False)
        model2.read_bdf(StringIO('BEGIN BULK\n' + tempbc.write(size=16) +
                                 tempb3.write(size=8) + 'ENDDATA\n'), punch=True)
        model2.setup()
        assert np.allclose(model2.tempb3.tf, tempb3.tf)
        assert np.array_equal(model2.tempb3.elements, tempb3.elements)
        assert np.allclose(model2.tempbc.temperature, tempbc.temperature)
        save_load_deck(model)

    def test_radcav_radlst_radmtx(self):
        """tests RADCAV, RADLST, and RADMTX add/parse/slice/write/round-trip"""
        log = SimpleLogger(level='warning')
        model = BDF(log=log, debug=False)
        model.add_radcav(1, [3, 5, 4, 5], ele_amb=0, shadow='NO', scale=1.0, rmax=0.99, ncomp=17)
        model.add_radlst(1, [10, 20, 30], matrix_type=1)
        model.add_card(['RADLST', 1, 2, 40, 50], 'RADLST')
        model.add_radmtx(1, 1, [0.0, 0.1, 0.2])
        model.add_card(['RADMTX', 1, 2, 0.3, 0.4, 0.5, 0.6], 'RADMTX')
        model.setup()

        assert model.radcav.n == 1
        assert model.radlst.n == 2
        assert np.array_equal(model.radlst.matrix_type, [1, 2])
        assert np.array_equal(model.radlst.element_ids, [10, 20, 30, 40, 50])
        assert np.array_equal(model.radlst.nelement, [3, 2])

        radmtx = model.radmtx
        assert radmtx.n == 2
        assert np.array_equal(radmtx.icavity, [1, 1])
        assert np.array_equal(radmtx.index, [1, 2])
        assert np.array_equal(radmtx.nexchange_factors, [3, 4])
        assert np.allclose(radmtx.exchange_factors, [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])

        # slicing
        radmtx_sub = radmtx.slice_card_by_index(np.array([1]))
        assert radmtx_sub.n == 1
        assert np.array_equal(radmtx_sub.index, [2])
        assert np.allclose(radmtx_sub.exchange_factors, [0.3, 0.4, 0.5, 0.6])

        radlst_sub = model.radlst.slice_card_by_index(np.array([1]))
        assert radlst_sub.n == 1
        assert np.array_equal(radlst_sub.element_ids, [40, 50])

        save_load_deck(model)

    def test_tempax_and_add_tempb3(self):
        """tests TEMPAX (1-entry, 2-entry, add_tempax) and add_tempb3"""
        log = SimpleLogger(level='warning')
        model = BDF(log=log, debug=False)
        model.add_tempax(4, 7, 30.0, 105.3)
        model.add_card(['TEMPAX', 5, 8, 45.0, 200.0, 5, 9, 90.0, 250.0], 'TEMPAX')
        model.add_tempb3(
            32, 5, [1.0, 2.0, 3.0],
            [0.0, 0.0, 0.0], [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0], [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0], [0.0, 0.0, 0.0],
            [6, 7],
        )
        model.setup()

        tempax = model.tempax
        assert tempax.n == 3
        assert np.array_equal(tempax.load_id, [4, 5, 5])
        assert np.array_equal(tempax.ring, [7, 8, 9])
        assert np.allclose(tempax.phi, [30.0, 45.0, 90.0])
        assert np.allclose(tempax.temperature, [105.3, 200.0, 250.0])

        sub = tempax.slice_card_by_index(np.array([0, 2]))
        assert sub.n == 2
        assert np.array_equal(sub.ring, [7, 9])

        assert model.tempb3.n == 1
        assert np.array_equal(model.tempb3.elements, [6, 7])

        save_load_deck(model)

    def test_nolin1_to_4(self):
        """tests vectorized NOLIN1, NOLIN2, NOLIN3, NOLIN4"""
        log = SimpleLogger(level='warning')
        model = BDF(log=log, debug=False)
        model.add_grid(2, [0., 0., 0.])
        model.add_grid(3, [1., 0., 0.])
        model.add_grid(4, [2., 0., 0.])
        model.add_spoint([101, 102])
        model.add_tabled1(6, [0.0, 1.0], [0.0, 10.0])

        model.add_nolin1(21, 3, 4, 2.1, 3, 10, 6)
        model.add_card(['NOLIN1', 22, 101, None, 1.5, 102, None, 6], 'NOLIN1')
        model.add_nolin2(14, 2, 1, 2.9, 2, 1, 2, 0)
        model.add_card(['NOLIN2', 15, 101, None, -0.5, 102, None, 102, None], 'NOLIN2')
        model.add_nolin3(4, 102, 0, -6.1, 2, 15, -3.5)
        model.add_nolin4(2, 4, 6, 2.0, 101, 0, 16.3)
        model.setup()

        assert model.nolin1.n == 2
        assert np.array_equal(model.nolin1.ci, [4, 0])
        assert np.array_equal(model.nolin1.cj, [10, 0])
        assert np.allclose(model.nolin1.s, [2.1, 1.5])
        assert np.array_equal(model.nolin1.tid, [6, 6])

        assert model.nolin2.n == 2
        assert np.array_equal(model.nolin2.gk, [2, 102])
        assert np.array_equal(model.nolin2.ck, [0, 0])

        assert model.nolin3.n == 1
        assert np.allclose(model.nolin3.a, [-3.5])

        assert model.nolin4.n == 1
        assert np.allclose(model.nolin4.a, [16.3])

        sub1 = model.nolin1.slice_card_by_index(np.array([1]))
        assert sub1.n == 1 and sub1.load_id[0] == 22

        save_load_deck(model)

    def test_pconv_blank_mid_and_thermal_geom_check(self):
        """tests PCONV with blank MID (TID/TABLEH1), thermal geom_check with SPOINT/CHBDY*,
        SPC/SPC1 thermal-only SPOINT check, 1D vs 2D thermal materials, and MATT4/MATT5 setup."""
        bdf_text = (
            'SOL 153\n'
            'APP HEAT\n'
            'CEND\n'
            'SPC = 1\n'
            'LOAD = 2\n'
            'BEGIN BULK\n'
            'GRID,1,,0.,0.,0.\n'
            'GRID,2,,1.,0.,0.\n'
            'GRID,3,,1.,1.,0.\n'
            'GRID,4,,0.,1.,0.\n'
            'GRID,5,,0.,0.,1.\n'
            'GRID,6,,1.,0.,1.\n'
            'GRID,7,,1.,1.,1.\n'
            'GRID,8,,0.,1.,1.\n'
            'SPOINT,99\n'
            'CHEXA,1,1,1,2,3,4,5,6\n'
            ',7,8\n'
            'PSOLID,1,10\n'
            'CQUAD4,2,2,1,2,3,4\n'
            'PSHELL,2,11,0.1\n'
            'CONROD,3,1,2,10,0.5\n'
            'CROD,4,4,2,3\n'
            'PROD,4,10,0.5\n'
            'MAT4,10,50.0,500.,7800.\n'
            'MAT5,11,50.0,0.,0.,25.0,0.,10.0,500.\n'
            ',7800.\n'
            'MATT4,10,301\n'
            'MATT5,11,301\n'
            'TABLEM1,301\n'
            ',0.,1.,100.,2.,ENDT\n'
            'TABLEH1,201\n'
            ',0.,10.,100.,20.,ENDT\n'
            'PCONV,1,,0,0.0,,201\n'
            'CHBDYE,101,1,1,,,50\n'
            'RADM,50,0.8,0.8\n'
            'CONV,101,1,,,99\n'
            'QBDY1,2,100.0,101\n'
            'QVOL,2,50.0,,1\n'
            'RADBC,99,1.0,,101\n'
            'SPC,1,99,1,20.0\n'
            'SPC1,1,1,1,99\n'
            'ENDDATA\n'
        )
        # MATT4/MATT5 parsed automatically even under xref=False
        model_noxref = read_bdf(StringIO(bdf_text), xref=False, debug=False)
        assert model_noxref.matt4.n == 1
        assert np.array_equal(model_noxref.matt4.material_id, [10])
        assert model_noxref.matt5.n == 1
        assert np.array_equal(model_noxref.matt5.material_id, [11])

        # Full xref + geom_check with zero missing references
        model = read_bdf(StringIO(bdf_text), xref=True, debug=False)
        assert model.is_thermal
        assert model.pconv.n == 1
        assert model.pconv.material_id[0] == 0
        assert model.pconv.table_id[0] == 201

        for card in [model.pconv, model.conv, model.chbdye,
                     model.qbdy1, model.qvol, model.radbc,
                     model.spc, model.spc1,
                     model.pshell, model.conrod, model.prod, model.psolid,
                     model.matt4, model.matt5]:
            missing = {}
            card.geom_check(missing)
            assert missing == {}, f'{card.type} had unexpected missing={missing}'

        # 1D rod elements allow both isotropic MAT4 and anisotropic MAT5
        assert [m.type for m in model.conrod.allowed_materials] == ['MAT4', 'MAT5']
        assert [m.type for m in model.prod.allowed_materials] == ['MAT4', 'MAT5']
        # 2D shell allows both MAT4 and MAT5
        assert [m.type for m in model.pshell.allowed_materials] == ['MAT4', 'MAT5']

        # Round-trip PCONV with blank MID stays blank (0)
        buf = StringIO()
        model.write_bdf(buf, close=False)
        buf.seek(0)
        model2 = read_bdf(buf, xref=True, debug=False)
        assert model2.pconv.material_id[0] == 0
        assert model2.pconv.table_id[0] == 201

        # Non-thermal SPC/SPC1 still flags SPOINT as missing node_id
        struct_bdf = (
            'SOL 101\n'
            'CEND\n'
            'SPC = 1\n'
            'BEGIN BULK\n'
            'GRID,1,,0.,0.,0.\n'
            'SPOINT,99\n'
            'SPC,1,99,1,0.0\n'
            'SPC1,1,1,99\n'
            'ENDDATA\n'
        )
        smodel = read_bdf(StringIO(struct_bdf), xref=False, debug=False)
        assert not smodel.is_thermal
        missing_spc = {}
        smodel.spc.geom_check(missing_spc)
        assert np.array_equal(missing_spc['node_id'], [99])
        missing_spc1 = {}
        smodel.spc1.geom_check(missing_spc1)
        assert np.array_equal(missing_spc1['node_id'], [99])

    def test_auto_discover_and_stacking(self):
        """tests _cards_to_setup auto-discovery (Option B) and stacking across parse_cards calls."""
        from pyNastran.bdfv.cards.base_card import VectorizedBaseCard
        model = BDF(debug=False)

        # Auto-discovery: a dynamically attached VectorizedBaseCard appears in _cards_to_setup
        class _DummyCard(VectorizedBaseCard):
            _id_name = 'id'
            def clear(self):
                self.n = 0
                self.id = np.array([], dtype='int32')
        dummy = _DummyCard(model)
        model._dummy_test_card = dummy
        assert dummy in model._cards_to_setup

        # Stacking across multiple parse_cards() calls (POINT, MATT4, MATT5, RROD)
        model.add_point(1, [0., 0., 0.])
        model.point.parse_cards()
        model.add_point(2, [1., 2., 3.])
        model.point.parse_cards()
        assert model.point.n == 2
        assert np.array_equal(model.point.point_id, [1, 2])
        assert np.allclose(model.point.xyz[1], [1., 2., 3.])

        model.add_matt4(10, k_table=101)
        model.matt4.parse_cards()
        model.add_matt4(20, k_table=102, cp_table=103)
        model.matt4.parse_cards()
        assert model.matt4.n == 2
        assert np.array_equal(model.matt4.material_id, [10, 20])
        assert np.array_equal(model.matt4.k_table, [101, 102])
        assert np.array_equal(model.matt4.cp_table, [0, 103])

        model.add_matt5(11, kxx_table=201)
        model.matt5.parse_cards()
        model.add_matt5(21, kyy_table=202)
        model.matt5.parse_cards()
        assert model.matt5.n == 2
        assert np.array_equal(model.matt5.material_id, [11, 21])
        assert np.array_equal(model.matt5.kxx_table, [201, 0])
        assert np.array_equal(model.matt5.kyy_table, [0, 202])

        model.add_rrod(1, [1, 2], cma='1')
        model.rrod.parse_cards()
        model.add_rrod(2, [2, 3], cma='2')
        model.rrod.parse_cards()
        assert model.rrod.n == 2
        assert np.array_equal(model.rrod.element_id, [1, 2])

    def test_1d_elements_mat4_mat5_thermal(self):
        """Tests 1D elements/properties with MAT4 and MAT5 in thermal models (SOL 159 / APP HEAT)."""
        bdf_sol159 = (
            'SOL 159\n'
            'CEND\n'
            'ANALYSIS = HEAT\n'
            'BEGIN BULK\n'
            'GRID,1,,0.,0.,0.\n'
            'GRID,2,,1.,0.,0.\n'
            'GRID,3,,2.,0.,0.\n'
            'MAT4,10,50.0,0.5,1.0\n'
            'MAT5,20,50.0,0.0,0.0,40.0,0.0,30.0\n'
            ',0.5,1.0\n'
            # CONROD with MAT4 and MAT5
            'CONROD,101,1,2,10,1.0\n'
            'CONROD,102,2,3,20,1.0\n'
            # CROD / PROD with MAT4 and MAT5
            'CROD,103,11,1,2\n'
            'CROD,104,12,2,3\n'
            'PROD,11,10,1.0\n'
            'PROD,12,20,1.0\n'
            # CTUBE / PTUBE with MAT4 and MAT5
            'CTUBE,105,21,1,2\n'
            'CTUBE,106,22,2,3\n'
            'PTUBE,21,10,1.0,0.1\n'
            'PTUBE,22,20,1.0,0.1\n'
            # CBAR / PBAR with MAT4 and MAT5
            'CBAR,107,31,1,2,0.,1.,0.\n'
            'CBAR,108,32,2,3,0.,1.,0.\n'
            'PBAR,31,10,1.0,1.0,1.0,1.0\n'
            'PBAR,32,20,1.0,1.0,1.0,1.0\n'
            # CBAR / PBARL with MAT4 and MAT5
            'CBAR,109,41,1,2,0.,1.,0.\n'
            'CBAR,110,42,2,3,0.,1.,0.\n'
            'PBARL,41,10,,ROD\n'
            ',0.5\n'
            'PBARL,42,20,,ROD\n'
            ',0.5\n'
            # CBEAM / PBEAM with MAT4 and MAT5
            'CBEAM,111,51,1,2,0.,1.,0.\n'
            'CBEAM,112,52,2,3,0.,1.,0.\n'
            'PBEAM,51,10,1.0,1.0,1.0,0.0,1.0\n'
            'PBEAM,52,20,1.0,1.0,1.0,0.0,1.0\n'
            # CBEAM / PBEAML with MAT4 and MAT5
            'CBEAM,113,61,1,2,0.,1.,0.\n'
            'CBEAM,114,62,2,3,0.,1.,0.\n'
            'PBEAML,61,10,,ROD\n'
            ',0.5\n'
            'PBEAML,62,20,,ROD\n'
            ',0.5\n'
            # CBEAM / PBCOMP with MAT4 and MAT5
            'CBEAM,115,71,1,2,0.,1.,0.\n'
            'CBEAM,116,72,2,3,0.,1.,0.\n'
            'PBCOMP,71,10,1.0,1.0,1.0,0.0,1.0\n'
            'PBCOMP,72,20,1.0,1.0,1.0,0.0,1.0\n'
            # CBEND / PBEND with MAT4 and MAT5
            'CBEND,117,81,1,2,0.,1.,0.,1\n'
            'CBEND,118,82,2,3,0.,1.,0.,1\n'
            'PBEND,81,10,1.0,1.0,1.0,1.0\n'
            'PBEND,82,20,1.0,1.0,1.0,1.0\n'
            # QVOL referencing valid elements with blank/0 CNTRLND
            'QVOL,1,100.0,,101,102\n'
            'QVOL,2,200.0,0,103,104\n'
            'ENDDATA\n'
        )
        model = read_bdf(StringIO(bdf_sol159), xref=True, debug=False)
        assert model.is_thermal
        mat_cards = [
            model.conrod, model.prod, model.ptube,
            model.pbar, model.pbarl,
            model.pbeam, model.pbeaml, model.pbcomp, model.pbend,
        ]
        for card in mat_cards:
            assert [m.type for m in card.allowed_materials] == ['MAT4', 'MAT5'], card.type
            missing = {}
            card.geom_check(missing)
            assert missing == {}, f'{card.type} had unexpected missing={missing}'

        missing_qvol = {}
        model.qvol.geom_check(missing_qvol)
        assert missing_qvol == {}, f'QVOL had unexpected missing={missing_qvol}'

        # Also verify APP HEAT with only MAT5 (no MAT4 present)
        bdf_app_heat_mat5_only = (
            'APP HEAT\n'
            'SOL 101\n'
            'CEND\n'
            'BEGIN BULK\n'
            'GRID,1,,0.,0.,0.\n'
            'GRID,2,,1.,0.,0.\n'
            'MAT5,20,50.0,0.0,0.0,40.0,0.0,30.0\n'
            'CONROD,101,1,2,20,1.0\n'
            'CROD,102,12,1,2\n'
            'PROD,12,20,1.0\n'
            'CTUBE,103,22,1,2\n'
            'PTUBE,22,20,1.0,0.1\n'
            'CBAR,104,32,1,2,0.,1.,0.\n'
            'PBAR,32,20,1.0,1.0,1.0,1.0\n'
            'CBAR,105,42,1,2,0.,1.,0.\n'
            'PBARL,42,20,,ROD\n'
            ',0.5\n'
            'CBEAM,106,52,1,2,0.,1.,0.\n'
            'PBEAM,52,20,1.0,1.0,1.0,0.0,1.0\n'
            'CBEAM,107,62,1,2,0.,1.,0.\n'
            'PBEAML,62,20,,ROD\n'
            ',0.5\n'
            'ENDDATA\n'
        )
        model2 = read_bdf(StringIO(bdf_app_heat_mat5_only), xref=True, debug=False)
        assert model2.is_thermal
        for card in [model2.conrod, model2.prod, model2.ptube,
                     model2.pbar, model2.pbarl, model2.pbeam, model2.pbeaml]:
            assert [m.type for m in card.allowed_materials] == ['MAT5'], card.type
            missing = {}
            card.geom_check(missing)
            assert missing == {}, f'{card.type} had unexpected missing={missing}'

    def test_matt5_field_parsing_and_roundtrip(self):
        """Tests MATT5 field indices (QRG fields 1..8, blank 9, 10) and BDF round-trip."""
        bdf_text = (
            'SOL 153\n'
            'CEND\n'
            'ANALYSIS = HEAT\n'
            'BEGIN BULK\n'
            'MAT5,10,100.0,1.0,2.0,200.0,3.0,300.0,0.5\n'
            ',1.0,1.0\n'
            'MATT5,10,101,102,103,104,105,106,107\n'
            ',,108\n'
            'TABLEM1,101\n'
            ',0.0,1.0,100.0,2.0,ENDT\n'
            'TABLEM1,102\n'
            ',0.0,1.0,100.0,2.0,ENDT\n'
            'TABLEM1,103\n'
            ',0.0,1.0,100.0,2.0,ENDT\n'
            'TABLEM1,104\n'
            ',0.0,1.0,100.0,2.0,ENDT\n'
            'TABLEM1,105\n'
            ',0.0,1.0,100.0,2.0,ENDT\n'
            'TABLEM1,106\n'
            ',0.0,1.0,100.0,2.0,ENDT\n'
            'TABLEM1,107\n'
            ',0.0,1.0,100.0,2.0,ENDT\n'
            'TABLEM1,108\n'
            ',0.0,1.0,100.0,2.0,ENDT\n'
            'ENDDATA\n'
        )
        model = read_bdf(StringIO(bdf_text), xref=True, debug=False)
        matt5 = model.matt5
        assert matt5.n == 1
        assert np.array_equal(matt5.material_id, [10])
        assert np.array_equal(matt5.kxx_table, [101])
        assert np.array_equal(matt5.kxy_table, [102])
        assert np.array_equal(matt5.kxz_table, [103])
        assert np.array_equal(matt5.kyy_table, [104])
        assert np.array_equal(matt5.kyz_table, [105])
        assert np.array_equal(matt5.kzz_table, [106])
        assert np.array_equal(matt5.cp_table, [107])
        assert np.array_equal(matt5.hgen_table, [108])

        missing = {}
        matt5.geom_check(missing)
        assert missing == {}, f'MATT5 had unexpected missing={missing}'

        # Round-trip through write_bdf -> read_bdf
        buf = StringIO()
        model.write_bdf(buf, close=False)
        buf.seek(0)
        model2 = read_bdf(buf, xref=True, debug=False)
        matt5_rt = model2.matt5
        assert matt5_rt.n == 1
        assert np.array_equal(matt5_rt.material_id, [10])
        assert np.array_equal(matt5_rt.kxx_table, [101])
        assert np.array_equal(matt5_rt.kxy_table, [102])
        assert np.array_equal(matt5_rt.kxz_table, [103])
        assert np.array_equal(matt5_rt.kyy_table, [104])
        assert np.array_equal(matt5_rt.kyz_table, [105])
        assert np.array_equal(matt5_rt.kzz_table, [106])
        assert np.array_equal(matt5_rt.cp_table, [107])
        assert np.array_equal(matt5_rt.hgen_table, [108])


if __name__ == '__main__':   # pragma: no cover
    np.seterr(all='raise')
    unittest.main()
