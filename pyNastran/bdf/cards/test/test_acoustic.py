# coding: utf-8
"""tests acoustic cards"""
import io
import os
from pathlib import Path
import unittest

import numpy as np

from cpylog import get_logger
import pyNastran
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
from pyNastran.bdf.cards.elements.acoustic import ACMODPE, MATF10C, PANEL
#from pyNastran.bdf.test.test_bdf import run_bdf
from pyNastran.bdf.cards.test.utils import save_load_deck

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'
assert os.path.exists(MODEL_PATH), MODEL_PATH


class TestAcoustic(unittest.TestCase):
    """
    The cards are:
     * PMIC
     * MATPOR
     * ACPLNW
     * AMLREG

    """
    def test_panel(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        names = ['CAT', 'FROG']
        set_ids = [37, 42]
        model.add_panel(names, set_ids, comment='panel')

    def test_pacabs(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log)
        pid = 10
        cutfr = 20.0
        m = 1.0
        b = 2.0
        k = 3.0
        model.add_pacabs(pid, cutfr,
                         b, k, m)
        save_load_deck(model)

    def test_acmodl_nx(self):
        log = get_logger(level=LOG_LEVEL)

        model = BDF(log=log, mode='nx')
        infor = 'CAT'
        fset = 11
        sset = 12
        acmodl = model.add_acmodl(infor, fset, sset,
                                  nastran_version='nx')
        acmodl.raw_fields()
        model.cross_reference()
        save_load_deck(model)

    def test_acmodl_msc(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(log=log, mode='msc')
        infor = 'CAT'
        fset = 11
        sset = 12
        acmodl = model.add_acmodl(infor, fset, sset,
                                  nastran_version='msc')
        acmodl.raw_fields()
        model.cross_reference()
        save_load_deck(model)

    def test_acmodl_layout_detection(self):
        """an ACMODL is parsed with its own layout in either read mode

        NX:  7 OVLPANG, 8 SRCHUNIT, 9 INTOL, 10 AREAOP, 13 CTYPE
        MSC: 1 INTER, 6 METHOD, 7 SK_NEPS, 8 DSKNEPS, 9 INTOL, 10 ALLSSET, 11 SRCHUNIT
        An NX card used to crash in the default msc mode (SRCHUNIT read as
        DSKNEPS). Tested: layout and field values per mode; an NX card with a
        blank INFOR writes it blank (not 'NONE', which NX rejects); exact
        re-read of the written card.
        """
        log = get_logger(level=LOG_LEVEL)
        nx_card = ('ACMODL                                        .5             60.     ABS\n'
                   '              .3       1                    WEAK\n')
        msc_card = ('ACMODL      DIFF    NONE                      1.      CP      .5     .75\n'
                    '              .2     YES     REL\n')
        for mode in ('msc', 'nx'):
            for card, layout in ((nx_card, 'nx'), (msc_card, 'msc')):
                model = BDF(log=log, mode=mode)
                model.read_bdf(io.StringIO(f'BEGIN BULK\n{card}ENDDATA\n'), punch=False)
                acmodl = model.acmodl
                assert acmodl.nastran_version == layout, (mode, layout)
                if layout == 'nx':
                    assert (acmodl.olvpang, acmodl.search_unit, acmodl.intol,
                            acmodl.area_op, acmodl.ctype) == (60.0, 'ABS', 0.3, 1, 'WEAK')
                    assert acmodl.raw_fields()[2] is None  # INFOR blank
                else:
                    assert (acmodl.method, acmodl.dsk_neps, acmodl.all_set,
                            acmodl.search_unit) == ('CP', 0.75, 'YES', 'REL')
                text = acmodl.write_card()
                model2 = BDF(log=log, mode='msc')
                model2.read_bdf(io.StringIO(f'BEGIN BULK\n{text}ENDDATA\n'), punch=False)
                assert model2.acmodl.write_card() == text, (mode, layout, text)

    def test_acoustic1(self):
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'test_vba' / 'ac108vatv5tc.bdf'
        model = read_bdf(bdf_filename, log=log)
        save_load_deck(model, run_renumber=False)

    def test_acoustic2(self):
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'test_vba' / 'acssn108presvar.bdf'
        model = read_bdf(bdf_filename, log=log, mode='nx')
        save_load_deck(model, run_convert=False, run_renumber=False)

    def test_acplnw(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        sid = 1
        form = 'REAL'
        scale = 2.0
        real = 3.0
        imag = 4.0
        cid1 = 5
        xyz = [6., 7., 8.]
        cid2 = 9
        nxyz = [10., 11., 12.]
        comment = 'acplnw'
        model.add_acplnw(sid, form, scale, real, imag, cid1, xyz, cid2, nxyz,
                         comment=comment)

    def test_amlreg(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        rid = 1
        sid = 2
        name = 'AMLREG test'
        infid = [3, 4, 5]
        model.add_amlreg(rid, sid, name, infid, nlayers=5, radsurf='AML', comment='amlreg')
        # fewer than 3 infinite planes: padded with 0 (write_card writes all three)
        amlreg = model.add_amlreg(rid + 1, sid, 'no planes', [], comment='amlreg')
        assert amlreg.infid == [0, 0, 0], amlreg.infid
        assert model.add_amlreg(rid + 2, sid, 'one plane', [7]).infid == [7, 0, 0]
        save_load_deck(model)

    def test_micpnt(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        eid = 1
        nid = 2
        name = 'micpnt test'
        model.add_micpnt(eid, nid, name, comment='micpnt')
        save_load_deck(model)

    def test_pmic(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        pid = 42
        model.add_pmic(pid, comment='pmic')
        save_load_deck(model, run_remove_unused=False)

    def test_matpor(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        mid = 1
        rho = 1.0
        c = 2.0
        resistivity = 3.0
        porosity = 4.0
        tortuosity = 5.0
        comment = 'matpor'
        model.add_matpor_craggs(mid, rho, c, resistivity,
                                porosity, tortuosity, comment=comment)
        mid += 1

        frame = 'FRAME?'
        mu = 0.1
        gamma = 1.4
        prandtl_number = 0.27
        L1 = 532.
        L2 = 234.
        model.add_matpor_delmiki(mid, rho, c, resistivity, porosity, frame, density=0.0, comment='matpor')
        mid += 1

        model.add_matpor_jca(mid, rho, c, resistivity, porosity, tortuosity,
                             frame, gamma, prandtl_number, mu, L1, L2, density=0.0, comment='')
        save_load_deck(model, run_remove_unused=False)

    def test_chacab(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        eid = 10
        pid = 11
        nodes = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
        for nid in nodes:
            model.add_grid(nid+1, [float(nid), 0., 0.])
        elem = model.add_chacab(eid, pid, nodes, comment='chacbr')
        str(elem)
        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()
        save_load_deck(model, run_remove_unused=False, run_test_bdf=False, run_save_load_hdf5=False)

    def test_chacbr(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        eid = 10
        pid = 11
        nodes = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
        for nid in nodes:
            model.add_grid(nid+1, [float(nid), 0., 0.])
        elem = model.add_chacbr(eid, pid, nodes, comment='chacbr')
        str(elem)
        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()
        save_load_deck(model, run_remove_unused=False, run_test_bdf=False, run_save_load_hdf5=False)

    def test_caabsf_paabsf(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        eid = 10
        pid = 11
        nodes = [1, 2, 3, 4]
        for nid in nodes:
            model.add_grid(nid+1, [float(nid), 0., 0.])
        elem = model.add_caabsf(eid, pid, nodes, comment='caabsf')
        prop = model.add_paabsf(pid, tzreid=None, tzimid=None,
                                s=1.0, a=1.0, b=0.0, k=0.0, rhoc=1.0, comment='paabsf')
        str(elem)
        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()
        save_load_deck(model, run_remove_unused=False, run_test_bdf=False, run_save_load_hdf5=False, run_convert=False)

    def test_pacbar(self):
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='msc')
        eid = 10
        pid = 11
        nodes = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
        for nid in nodes:
            model.add_grid(nid+1, [float(nid), 0., 0.])
        mback = 1.0
        mseptm = 2.0
        freson = 3.0
        kreson = 4.0
        prop = model.add_pacbar(pid, mback, mseptm, freson, kreson, comment='pacbar')
        str(prop)
        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()
        save_load_deck(model, run_remove_unused=False, run_test_bdf=False, run_save_load_hdf5=False, run_convert=False)

    def test_acoustic_nx_card_fields(self):
        """
        NX QRG field rules that used to be misread (exact checks, no tolerance):
         - AMLREG: continuation NL/RADSURF/INFID1-3 is read (was dropped)
         - ACPLNW: blank CID1/CID2/N fields are allowed (basic, 0.0)
         - MAT10: with BULK, RHO and C, BULK and RHO win; C is written blank;
           BULK blank + RHO + C still writes RHO and C
         - CAABSF: blank PID = EID
         - PSOLID FCTN=PFLUIDEX: blank MID
         - MATPOR: blank TORT = 1.0; JCA FRAME=ELASTIC E/NU/GE/FREQREF
        Each card is also written and re-read (round trip).
        """
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='nx')
        model.add_card(['AMLREG       182       1Automatically Matched Layer(1)                  +',
                        '+              7    PHYB      12      13      14'],
                       'AMLREG', is_list=False, has_none=False)  # has_none=False like read_bdf
        amlreg = model.amlreg[182]
        assert amlreg.nlayers == 7, amlreg.nlayers
        assert amlreg.radsurf == 'PHYB', amlreg.radsurf
        assert amlreg.infid == [12, 13, 14], amlreg.infid
        assert amlreg.name.strip() == 'Automatically Matched Layer(1)', repr(amlreg.name)

        model.add_card(['ACPLNW,10,REAL,1.0,2.0,,,,,', ',,,,,,,,1.0'], 'ACPLNW', is_list=False, has_none=False)
        acplnw = model.acplnw[10]
        assert acplnw.cid1 == 0 and acplnw.cid2 == 0, (acplnw.cid1, acplnw.cid2)
        assert acplnw.nxyz == [0.0, 0.0, 1.0], acplnw.nxyz

        model.add_card(['MAT10,1,142355.3,1.21,340.'], 'MAT10', is_list=False, has_none=False)
        mat10 = model.materials[1]
        assert mat10.bulk == 142355.3, mat10.bulk
        assert abs(mat10.c - (142355.3 / 1.21) ** 0.5) < 1e-9, mat10.c
        fields = mat10.repr_fields()
        assert fields[2:5] == [142355.3, 1.21, None], fields
        mat10b = model.add_mat10(2, None, 1.21, 343.)
        mat10b.bulk = None  # STB acoustic_deck.py blanks BULK to avoid NX UWM 6539
        assert mat10b.repr_fields()[2:5] == [None, 1.21, 343.], mat10b.repr_fields()

        model.add_card(['CAABSF,20,,1,2,3,4'], 'CAABSF', is_list=False, has_none=False)
        assert model.elements[20].pid == 20, model.elements[20].pid

        model.add_card(['PSOLID,30,,,,,,PFLUIDEX'], 'PSOLID', is_list=False, has_none=False)
        psolid = model.properties[30]
        assert psolid.mid is None and psolid.fctn == 'PFLUIDEX', (psolid.mid, psolid.fctn)

        model.add_card(['MATPOR,40,CRAGGS,1.2,340.', ',1.0e4,0.9'], 'MATPOR', is_list=False, has_none=False)
        assert model.materials[40].tortuosity == 1.0, model.materials[40].tortuosity
        model.add_card(['MATPOR,41,JCA,1.2,340.,ELASTIC,1.4,0.71,1.8e-5',
                        ',1.0e4,0.9,,30.,1e-4,2e-4,1.0e5,0.3', ',0.05,500.'],
                       'MATPOR', is_list=False, has_none=False)
        jca = model.materials[41]
        assert jca.tortuosity == 1.0, jca.tortuosity
        assert (jca.e, jca.nu, jca.ge, jca.freqref) == (1.0e5, 0.3, 0.05, 500.), (
            jca.e, jca.nu, jca.ge, jca.freqref)
        model.pop_parse_errors()

        bdf_file = io.StringIO()
        model.write_bdf(bdf_file, close=False)
        bdf_file.seek(0)
        model2 = read_bdf(bdf_file, punch=True, log=log, mode='nx', xref=False)
        assert model2.amlreg[182].infid == [12, 13, 14]
        assert model2.amlreg[182].radsurf == 'PHYB'
        assert model2.acplnw[10].nxyz == [0.0, 0.0, 1.0]
        assert model2.materials[1].bulk == 142355.3
        assert model2.materials[2].c == 343.
        assert model2.elements[20].pid == 20
        assert model2.properties[30].mid is None
        jca2 = model2.materials[41]
        assert (jca2.e, jca2.nu, jca2.ge, jca2.freqref) == (1.0e5, 0.3, 0.05, 500.)

    def test_acoustic_capsule_model(self):
        """
        models/nx/acoustic: air-filled aluminum capsule (cylinder + hemispherical
        cap), 88 CTETRA fluid (CD=-1, PSOLID PFLUID, MAT10) + 64 CTRIA3 wall
        coupled by ACMODL (INCLUDE capsule_mesh.blk); NX 2412 results
        (PARAM,POST,-1).

        Tested:
         - the reader loads both decks (37 CD=-1 fluid grids); round trip
           (the vectorized reader is tested in dev/bdf_vectorized3)
         - SOL 103 OP2: structural (LAMAS) and fluid (LAMAF) eigenvalues match
           the NX f06 to rtol=1e-5; fluid mode 1 is the 0 Hz constant-pressure
           mode (< 1e-3 Hz); OUGV1 structural eigenvectors (no fluid
           eigenvectors are written for a coupled SOL 103)
         - SOL 108 OP2 (outputs108 SUBCASE 1, force on the cap): complex
           PRESSURE (OUGF1) at all 37 fluid grids (gridtype 2) for 5
           frequencies; |p|max at 300 Hz to rtol=1e-3
        """
        from pyNastran.op2.op2 import read_op2
        log = get_logger(level=LOG_LEVEL)
        dirname = MODEL_PATH / 'nx' / 'acoustic'
        # outputs108 adds 32 PMIC CTRIA3 microphones to the 64 wall CTRIA3
        for name, ntria in [('acoustic_capsule_modes', 64), ('acoustic_capsule_outputs108', 96)]:
            bdf_filename = dirname / f'{name}.bdf'
            model = read_bdf(bdf_filename, log=log)
            assert model.card_count['CTETRA'] == 88, model.card_count
            assert model.card_count['CTRIA3'] == ntria, model.card_count
            assert model.acmodl is not None
            fluid_nids = [nid for nid, node in model.nodes.items() if node.cd == -1]
            assert len(fluid_nids) == 37, len(fluid_nids)
            save_load_deck(model, run_renumber=False, run_convert=False,
                           run_mirror=False, run_remove_unused=False)


        op2 = read_op2(dirname / 'acoustic_capsule_modes.op2', log=log)
        cycles = op2.eigenvalues[''].cycles
        cycles_fluid = op2.eigenvalues_fluid[''].cycles
        assert np.allclose(cycles[:3], [568.3551, 568.3551, 1160.532], rtol=1e-5), cycles
        assert cycles_fluid[0] < 1e-3, cycles_fluid
        assert np.allclose(cycles_fluid[1:3], [275.6583, 455.2529], rtol=1e-5), cycles_fluid
        assert op2.eigenvectors[1].data.shape == (8, 34, 6)

        op2 = read_op2(dirname / 'acoustic_capsule_outputs108.op2', log=log)
        pressure = [obj for key, obj in op2.op2_results.acoustic.displacements.items()
                    if key[0] == 1][0]
        assert pressure.data.shape == (5, 37, 6), pressure.data.shape
        assert set(pressure.node_gridtype[:, 1]) == {2}
        assert np.allclose(pressure._times, [100., 200., 300., 400., 500.])
        pmax = np.abs(pressure.data[2, :, 0]).max()
        assert np.isclose(pmax, 0.0177143, rtol=1e-3), pmax

    def test_acoustic_examples_bdf(self):
        """
        models/nx/acoustic duct/box decks (NX 2412
        runs; the OP2s are tested in op2/tables/acoustic/test_oac.py).

        Tested (exact):
         - duct: MAT10C + MATF10C, PAABSF1, CAABSF quads + a triangle
           (blank G4), CHEXA + CPENTA fluid, CQUAD4/CTRIA3 plate + PMIC,
           PANEL, ALOAD -> ACPRESS/ACPNVEL/ACPOLE1/ACPOLE2;
           'ACPRESS ... 7 THRU 115 BY 7' -> 7, 14, ..., 112 (NX)
         - box: CHEXA + CPYRAM fluid, AMLREG -> IPLANE, MICPNT
         - write/read round trip keeps the card counts
        """
        log = get_logger(level=LOG_LEVEL)
        dirname = MODEL_PATH / 'nx' / 'acoustic'
        expected_counts = {
            'acoustic_duct_loads108': {
                'CHEXA': 45, 'CPENTA': 18, 'CQUAD4': 16, 'CTRIA3': 22, 'CAABSF': 10,
                'MAT10C': 1, 'MATF10C': 1, 'PAABSF1': 1, 'PANEL': 1, 'ALOAD': 3,
                'ACPRESS': 1, 'ACPNVEL': 1, 'ACPOLE1': 1, 'ACPOLE2': 1, 'PMIC': 1},
            'acoustic_box_aml_iplane108': {
                'CHEXA': 30, 'CPYRAM': 12, 'AMLREG': 1, 'IPLANE': 1, 'MICPNT': 4,
                'ACPOLE1': 1, 'ACPOLE2': 1, 'ALOAD': 2},
            'acoustic_box_aml_femao108': {'CHEXA': 30, 'CPYRAM': 12, 'IPLANE': 1},
        }
        for name, counts in expected_counts.items():
            model = read_bdf(dirname / f'{name}.bdf', log=log, mode='nx')
            for card_name, count in counts.items():
                assert model.card_count[card_name] == count, (name, card_name, model.card_count)
            bdf_file = io.StringIO()
            model.write_bdf(bdf_file, close=False)
            bdf_file.seek(0)
            model2 = read_bdf(bdf_file, punch=False, log=log, mode='nx', xref=False)
            assert model2.card_count == model.card_count, (name, model2.card_count)
            if name == 'acoustic_duct_loads108':
                assert model.acoustic_loads[21][0].nodes == list(range(7, 113, 7))
                triangle = model.elements[20010]
                assert triangle.type == 'CAABSF' and triangle.node_ids[3] is None, triangle
                assert model.matf10c[10].tid_c_real == 61
                assert model.panels['LEFT'].names == ['LEFT', 'RIGHT']
            elif name == 'acoustic_box_aml_iplane108':
                assert model.amlreg[1].infid == [11, 0, 0], model.amlreg[1]
                assert model.iplanes[11].sid == 2

    def test_nx_acoustic_cards_2412(self):
        """
        NX 2412 acoustic cards MAT10C, MATF10C, PAABSF1, PANEL, ALOAD, ACPRESS,
        ACPNVEL, ACPOLE1, ACPOLE2, IPLANE, ACMODPE (exact checks, no tolerance).

        Field layouts and interpretations were verified against NX 2412 SOL 108
        runs (duct / box models, claude_code/acoustic_card_checks):
         - MATF10C: field 3 is blank; TIDRHOR-TIDCI are fields 4-7 (the QRG
           shows 3-6; NX rejects field 3 with UFM 316)
         - ACPRESS: '3 THRU 10 BY 4' -> 3, 7 (10 is not included unless the
           step lands on it); 'THRU' alone is inclusive
         - ACPOLE2: CID2 A1 TR1 TI1 A2 TR2 TI2 on line 2, A3 TR3 TI3 in fields
           3-5 of line 3
         - PANEL: NAME/SID pairs continue on the next line
         - MAT10C/PAABSF1/ACP*: an int TR/TI/ZR/ZI is a TABLEDi id, a float is
           a constant
         - ACMODPE: QRG layout (input checks only); CTYPE must be STRONG and
           PESET needs INFOR; SRCHUNIT=ABS with a blank NORMAL/INTOL -> REL
        Each card is written and re-read (round trip).
        """
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='nx')
        add = lambda lines, name: model.add_card(lines, name, is_list=False, has_none=False)

        add(['MAT10C  100             3       -0.01   20.0    5'], 'MAT10C')
        mat10c = model.materials[100]
        assert (mat10c.form, mat10c.rho_real, mat10c.rho_imag, mat10c.c_real, mat10c.c_imag) == (
            'REAL', 3.0, -0.01, 20.0, 5.0)

        add(['MATF10C 100             501     502     601     602'], 'MATF10C')
        assert model.matf10c[100].table_ids == [501, 502, 601, 602], model.matf10c[100].table_ids
        add(['MATF10C 101                             601'], 'MATF10C')
        assert model.matf10c[101].table_ids == [0, 0, 601, 0], model.matf10c[101].table_ids
        with self.assertRaises(AssertionError):  # QRG layout (field 3) is illegal in NX
            MATF10C.add_card(BDFCard(['MATF10C', '102', '501']))

        add(['PAABSF1      300     ADM    REAL1.0000+61.0000+6'], 'PAABSF1')
        add(['PAABSF1      301     IMP   PHASE      71    45.0'], 'PAABSF1')
        p300 = model.properties[300]
        p301 = model.properties[301]
        assert (p300.ptype, p300.form, p300.zr, p300.zi) == ('ADM', 'REAL', 1.0e6, 1.0e6)
        assert (p301.ptype, p301.form, p301.zr, p301.zi) == ('IMP', 'PHASE', 71, 45.0)
        assert isinstance(p301.zr, int)

        add(['PANEL   ROW0    500     ROW1    501     ROW2    502     ROW3    503',
             '        ROW4    504     ROW5    505'], 'PANEL')
        panel = model.panels['ROW0']
        assert panel.names == ['ROW0', 'ROW1', 'ROW2', 'ROW3', 'ROW4', 'ROW5'], panel.names
        assert panel.set_ids == [500, 501, 502, 503, 504, 505], panel.set_ids

        add(['ALOAD   200                     8       9       10', '        11'], 'ALOAD')
        assert model.aloads[200].load_ids == [8, 9, 10, 11], model.aloads[200].load_ids

        add(['ACPRESS 8       REAL            1.0     -3.0                    1',
             '        3       THRU    10      BY      4       12      THRU    14'], 'ACPRESS')
        acpress = model.acoustic_loads[8][0]
        assert acpress.nodes == [1, 3, 7, 12, 13, 14], acpress.nodes
        assert (acpress.scale, acpress.real, acpress.imag) == (1.0, 1.0, -3.0)

        add(['ACPNVEL 9       PHASE   2.0     55      30.0                    300'], 'ACPNVEL')
        acpnvel = model.acoustic_loads[9][0]
        assert (acpnvel.form, acpnvel.scale, acpnvel.real, acpnvel.imag, acpnvel.bsurfs_id) == (
            'PHASE', 2.0, 55, 30.0, 300)

        add(['ACPOLE1 10      POWER   PHASE   2.0     300     60.0',
             '        3       1.0     2.0     3.0'], 'ACPOLE1')
        acpole1 = model.acoustic_loads[10][0]
        assert (acpole1.source_type, acpole1.form, acpole1.real, acpole1.cid, acpole1.xyz) == (
            'POWER', 'PHASE', 300, 3, [1.0, 2.0, 3.0])

        add(['ACPOLE2 11      REAL    2       1.0     1.0     1.0',
             '        5               0.1     0.2             0.3     0.4',
             '                2.0     7.0     8.0'], 'ACPOLE2')
        acpole2 = model.acoustic_loads[11][0]
        assert (acpole2.cid1, acpole2.xyz, acpole2.cid2) == (2, [1.0, 1.0, 1.0], 5)
        assert acpole2.scale == [1.0, 1.0, 2.0], acpole2.scale
        assert acpole2.real == [0.1, 0.3, 7.0], acpole2.real
        assert acpole2.imag == [0.2, 0.4, 8.0], acpole2.imag

        add(['IPLANE  100             20'], 'IPLANE')
        add(['IPLANE  200     1       0       10      1'], 'IPLANE')
        ip100 = model.iplanes[100]
        ip200 = model.iplanes[200]
        assert (ip100.plane_type, ip100.sid, ip100.cid, ip100.csp) == (0, 20, 0, None)
        assert (ip200.plane_type, ip200.sid, ip200.cid, ip200.csp) == (1, 0, 10, 1)

        # pyNastran-written card that NX 2412 accepts
        add(['ACMODPE         ELEMENTS                             .25             15.',
             '             ABS      .1       1                  STRONG'], 'ACMODPE')
        acm = model.acmodpe
        assert (acm.infor, acm.fset, acm.sset, acm.peset, acm.normal, acm.olvpang) == (
            'ELEMENTS', None, None, None, 0.25, 15.0)
        assert (acm.search_unit, acm.intol, acm.area_op, acm.ctype) == ('ABS', 0.1, 1, 'STRONG')
        # QRG remark 4: ABS with a blank INTOL -> REL and default INTOL
        acm2 = ACMODPE.add_card(BDFCard(['ACMODPE', None, None, None, None, None, '.25', None, None,
                                         'ABS']))
        assert (acm2.search_unit, acm2.normal, acm2.intol) == ('REL', 0.25, 0.2)
        with self.assertRaises(AssertionError):  # NX 2412: only STRONG (QRG example WEAK is fatal)
            ACMODPE(ctype='WEAK').validate()
        with self.assertRaises(AssertionError):  # NX 2412: PESET needs INFOR
            ACMODPE(peset=5).validate()
        model.pop_parse_errors()
        model.validate()

        bdf_file = io.StringIO()
        model.write_bdf(bdf_file, close=False)
        bdf_file.seek(0)
        model2 = read_bdf(bdf_file, punch=True, log=log, mode='nx', xref=False)
        assert model2.matf10c[101].table_ids == [0, 0, 601, 0]
        assert model2.properties[301].zr == 71
        assert model2.panels['ROW0'].set_ids == [500, 501, 502, 503, 504, 505]
        assert model2.aloads[200].load_ids == [8, 9, 10, 11]
        assert model2.acoustic_loads[8][0].nodes == [1, 3, 7, 12, 13, 14]
        assert model2.acoustic_loads[11][0].real == [0.1, 0.3, 7.0]
        assert model2.acoustic_loads[11][0].scale == [1.0, 1.0, 2.0]
        assert model2.iplanes[100].csp is None
        assert model2.acmodpe.raw_fields() == model.acmodpe.raw_fields()
        assert set(model2.card_count) >= {
            'MAT10C', 'MATF10C', 'PAABSF1', 'PANEL', 'ALOAD', 'ACPRESS', 'ACPNVEL',
            'ACPOLE1', 'ACPOLE2', 'IPLANE', 'ACMODPE'}, model2.card_count

    def test_nx_acoustic_cards_add(self):
        """
        add_* methods for the NX 2412 acoustic cards + save_load_deck
        (write/read, hdf5, deepcopy, ...).  What is checked: no crash and
        the cards survive the round trip; no numeric tolerance.
        """
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='nx')
        model.add_mat10c(10, rho_real=1.21, c_real=343., c_imag=3.0, comment='mat10c')
        model.add_matf10c(10, tid_c_real=61, comment='matf10c')
        model.add_tabled1(61, [0., 1000.], [340., 350.])
        model.add_paabsf1(30, 'IMP', zr=415., comment='paabsf1')
        model.add_set1(500, [1, 2, 3, 4])
        panel = model.add_panel(['P1', 'P2'], [500, 500], comment='panel')
        assert isinstance(panel, PANEL)
        model.add_acpress(7, [1, 2, 3], real=1.0, comment='acpress')
        model.add_acpnvel(8, 300, real=0.01, imag=-0.004, comment='acpnvel')
        model.add_acpole1(9, 'VACC', real=2.0, xyz=[0.1, 0.2, 0.3], comment='acpole1')
        model.add_acpole2(10, xyz=[0.1, 0.2, 0.3], real=[0.02, 0., 0.], comment='acpole2')
        model.add_aload(100, [7, 8, 9, 10], comment='aload')
        model.add_iplane(11, plane_type=0, cid=0, csp=3, comment='iplane')
        model.add_acmodpe(infor='SET3', fset=500, peset=500, normal=0.25, comment='acmodpe')
        model.validate()
        model2 = save_load_deck(model, run_remove_unused=False, run_convert=False,
                                run_renumber=False, run_mirror=False, run_mass_properties=False,
                                run_loads=False, run_op2_writer=False, run_op2_reader=False)
        assert model2.acoustic_loads[7][0].nodes == [1, 2, 3]
        assert model2.matf10c[10].tid_c_real == 61
        assert (model2.acmodpe.infor, model2.acmodpe.peset) == ('SET3', 500)

    def test_mat10c_complex_and_large_field(self):
        """MAT10C complex rho/c properties (REAL & PHASE) and size=16/is_double write."""
        import cmath
        import math
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='nx')
        m_real = model.add_mat10c(
            10, form='REAL', rho_real=1.225, rho_imag=-0.05, c_real=343.0, c_imag=4.5)
        self.assertAlmostEqual(m_real.rho.real, 1.225)
        self.assertAlmostEqual(m_real.rho.imag, -0.05)
        self.assertAlmostEqual(m_real.c.real, 343.0)
        self.assertAlmostEqual(m_real.c.imag, 4.5)

        rho_mag, rho_deg = abs(m_real.rho), math.degrees(cmath.phase(m_real.rho))
        c_mag, c_deg = abs(m_real.c), math.degrees(cmath.phase(m_real.c))
        m_phase = model.add_mat10c(
            11, form='PHASE', rho_real=rho_mag, rho_imag=rho_deg, c_real=c_mag, c_imag=c_deg)
        self.assertAlmostEqual(m_phase.rho.real, m_real.rho.real, places=12)
        self.assertAlmostEqual(m_phase.rho.imag, m_real.rho.imag, places=12)
        self.assertAlmostEqual(m_phase.c.real, m_real.c.real, places=12)
        self.assertAlmostEqual(m_phase.c.imag, m_real.c.imag, places=12)

        card8 = m_real.write_card(size=8)
        card16 = m_real.write_card(size=16)
        card_dbl = m_real.write_card(size=16, is_double=True)
        self.assertIn('MAT10C  ', card8)
        self.assertIn('MAT10C* ', card16)
        self.assertIn('MAT10C* ', card_dbl)
        self.assertIn('D', card_dbl)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
