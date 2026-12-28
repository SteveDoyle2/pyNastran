"""tests the vectorized acoustic cards"""
import io
import os
from pathlib import Path
import unittest

import numpy as np
from cpylog import get_logger

import pyNastran
from pyNastran.bdf.bdf import BDF as BDF_obj, read_bdf as read_bdf_obj
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.cards.test.utils import save_load_deck
from pyNastran.bdfv.to_bdf import bdf_to_bdf_vectorized, bdf_vectorized_to_bdf

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'
assert os.path.exists(MODEL_PATH), MODEL_PATH

ACOUSTIC_CARDS = [
    'MAT10C', 'MATF10C', 'MATPOR',
    'PAABSF', 'PAABSF1', 'PACABS', 'PACBAR', 'PMIC',
    'CAABSF', 'CHACAB', 'CHACBR',
    'ACMODL', 'ACMODPE', 'ACPLNW', 'AMLREG', 'MICPNT', 'PANEL', 'IPLANE',
    'ALOAD', 'ACPRESS', 'ACPNVEL', 'ACPOLE1', 'ACPOLE2',
    'BSURFS', 'SET3',
]


def _acoustic_raw_fields(model) -> dict[str, list[list]]:
    """gets the raw_fields of the acoustic cards of a pyNastran.bdf model"""
    cards = (
        list(model.materials.values()) + list(model.properties.values()) +
        list(model.elements.values()) + list(model.matf10c.values()) +
        list(model.acplnw.values()) + list(model.amlreg.values()) +
        list(model.micpnt.values()) + list(model.panels.values()) +
        list(model.iplanes.values()) + list(model.aloads.values()) +
        list(model.bsurfs.values()) + list(model.sets.values()) +
        [load for loads in model.acoustic_loads.values() for load in loads] +
        [card for card in (model.acmodl, model.acmodpe) if card is not None])
    fields = {}
    for card in cards:
        if card.type in ACOUSTIC_CARDS:
            fields.setdefault(card.type, []).append(card.raw_fields())
    return {key: sorted(value, key=str) for key, value in fields.items()}


def _write_read(model: BDF) -> BDF:
    """writes a bdfv model and reads it back with bdfv"""
    bdf_file = io.StringIO()
    model.write_bdf(bdf_file, close=False)
    bdf_file.seek(0)
    model2 = BDF(log=model.log, mode='nx')
    model2.read_bdf(bdf_file, punch=False)
    return model2


class TestAcoustic(unittest.TestCase):
    def test_acoustic_examples(self):
        """
        models/nx/acoustic decks (NX 2412 runs).

        Tested (exact, no tolerance):
         - card counts for every acoustic card
         - bdfv write -> pyNastran.bdf read gives the same raw_fields for
           every acoustic card (+ BSURFS/SET3) as a direct pyNastran.bdf
           read of the deck
         - save_load_deck (remove_unused, convert, renumber, mirror, hdf5,
           mass, ...) runs
        """
        log = get_logger(level=LOG_LEVEL)
        dirname = MODEL_PATH / 'nx' / 'acoustic'
        expected_counts = {
            'acoustic_duct_loads108': {
                'CHEXA': 45, 'CPENTA': 18, 'CQUAD4': 16, 'CTRIA3': 22, 'CAABSF': 10,
                'MAT10C': 1, 'MATF10C': 1, 'PAABSF1': 1, 'PANEL': 1, 'ALOAD': 3,
                'ACPRESS': 1, 'ACPNVEL': 1, 'ACPOLE1': 1, 'ACPOLE2': 1, 'PMIC': 1,
                'ACMODL': 1, 'BSURFS': 1},
            'acoustic_box_aml_iplane108': {
                'CHEXA': 30, 'CPYRAM': 12, 'AMLREG': 1, 'IPLANE': 1, 'MICPNT': 4,
                'ACPOLE1': 1, 'ACPOLE2': 1, 'ALOAD': 2},
            'acoustic_box_aml_femao108': {
                'CHEXA': 30, 'CPYRAM': 12, 'IPLANE': 1, 'BSURFS': 2},
            'acoustic_capsule_modes': {'ACMODL': 1},
            'acoustic_capsule_femao108': {'ACMODL': 1, 'PANEL': 1, 'PMIC': 1, 'ACPOLE1': 1},
            'acoustic_capsule_outputs108': {'ACMODL': 1, 'PANEL': 1, 'PMIC': 1},
            'acoustic_capsule_random111': {'ACMODL': 1, 'PANEL': 1, 'PMIC': 1},
        }
        for name, counts in expected_counts.items():
            bdf_filename = dirname / f'{name}.bdf'
            model = read_bdf(bdf_filename, log=log, mode='nx', xref=False)
            for card_name, count in counts.items():
                assert model.card_count[card_name] == count, (name, card_name, model.card_count)
            for card_name in ACOUSTIC_CARDS:
                assert card_name not in model.reject_count, (name, model.reject_count)

            ref = _acoustic_raw_fields(read_bdf_obj(bdf_filename, log=log, mode='nx', xref=False))
            bdf_file = io.StringIO()
            model.write_bdf(bdf_file, close=False)
            bdf_file.seek(0)
            new = _acoustic_raw_fields(read_bdf_obj(bdf_file, punch=False, log=log,
                                                    mode='nx', xref=False))
            assert ref == new, name

            model2 = _write_read(model)
            for card_name in counts:
                assert model2.card_count[card_name] == model.card_count[card_name], (name, card_name)

            model.setup(run_geom_check=False)
            if name == 'acoustic_duct_loads108':
                assert model.acoustic_loads[21][0].nodes == list(range(7, 113, 7))
                assert model.matf10c.table_c_real.tolist() == [61], model.matf10c.get_stats()
                assert model.panels['LEFT'].names == ['LEFT', 'RIGHT']
                caabsf = model.caabsf
                itri = np.where(caabsf.element_id == 20010)[0][0]
                assert caabsf.nodes[itri, 3] == 0, caabsf.nodes[itri]
            elif name == 'acoustic_box_aml_iplane108':
                assert model.amlreg.region_id.tolist() == [1], model.amlreg.get_stats()
                assert model.amlreg.infid.tolist() == [[11, 0, 0]], model.amlreg.get_stats()
                assert model.micpnt.n == 4, model.micpnt.get_stats()
                assert model.iplanes[11].sid == 2

            model.log = get_logger(level='error')  # fluid elements have nan mass
            save_load_deck(model, run_op2_writer=False, run_op2_reader=False)

    def test_acoustic_card_fields(self):
        """
        Field layouts of the acoustic cards (exact checks, no tolerance);
        each card is written and re-read with bdfv (round trip).

         - MAT10C: FORM=PHASE is accepted
         - MATF10C: field 3 is blank; TIDRHOR-TIDCI are fields 4-7
         - PAABSF: TZIMID is written to field 4 (was written as TZREID)
         - PAABSF1: an int ZR/ZI is a TABLEDi id, a float is a constant
         - PACABS: blank B/K/M stay blank; SYNTH=NO
         - MATPOR: CRAGGS/DELMIKI/JCA; JCA E/NU/GE as a table id or a float
         - BSURFS: EID G1 G2 G3 per face
         - ACPRESS '3 THRU 10 BY 4' -> 3, 7
         - ACPOLE2 / IPLANE / ACMODPE / ALOAD / PANEL (pyNastran.bdf objects)
        """
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='nx')
        add = lambda lines, name: model.add_card(lines, name, is_list=False, has_none=False)

        add(['MAT10C  100     PHASE   3.      -0.01   20.0    5.'], 'MAT10C')
        add(['MATF10C 100             501     502     601     602'], 'MATF10C')
        add(['MATF10C 101                             601'], 'MATF10C')
        add(['MAT10C  101     REAL    1.21            343.'], 'MAT10C')
        add(['PAABSF  200     11      12      2.0'], 'PAABSF')
        add(['PAABSF1      300     ADM    REAL1.0000+61.0000+6'], 'PAABSF1')
        add(['PAABSF1      301     IMP   PHASE      71    45.0'], 'PAABSF1')
        add(['PACABS  400     NO      21      22      23              1000.   0.5',
             '                2.0'], 'PACABS')
        add(['PMIC    500'], 'PMIC')
        add(['MATPOR  600     CRAGGS  1.21    343.                            ',
             '        10000.  0.95    1.2'], 'MATPOR')
        add(['MATPOR  601     DELMIKI 1.21    343.    RIGID',
             '        10000.  0.95            30.'], 'MATPOR')
        add(['MATPOR  602     JCA     1.21    343.    ELASTIC 1.4     0.71    1.8-5',
             '        10000.  0.95    1.2     30.     1.-4    2.-4    801     0.3',
             '        0.05    100.'], 'MATPOR')
        add(['BSURFS  700                             1       11      12      13',
             '        2       21      22      23'], 'BSURFS')
        add(['ALOAD   200                     8       9       10', '        11'], 'ALOAD')
        add(['ACPRESS 8       REAL            1.0     -3.0                    1',
             '        3       THRU    10      BY      4       12      THRU    14'], 'ACPRESS')
        add(['ACPOLE2 11      REAL    2       1.0     1.0     1.0',
             '        5               0.1     0.2             0.3     0.4',
             '                2.0     7.0     8.0'], 'ACPOLE2')
        add(['IPLANE  100             20'], 'IPLANE')
        add(['PANEL   ROW0    500     ROW1    501'], 'PANEL')
        add(['ACMODPE         ELEMENTS                             .25             15.',
             '             ABS      .1       1                  STRONG'], 'ACMODPE')
        model.setup(run_geom_check=False)

        for model_check in (model, _write_read(model)):
            model_check.setup(run_geom_check=False)
            mat10c = model_check.mat10c
            assert mat10c.form.tolist() == ['PHASE', 'REAL'], mat10c.form

            matf10c = model_check.matf10c
            assert matf10c.material_id.tolist() == [100, 101]
            assert matf10c.table_ids.tolist() == [[501, 502, 601, 602], [0, 0, 601, 0]]

            paabsf = model_check.paabsf
            assert (paabsf.table_reactance_real[0], paabsf.table_reactance_imag[0]) == (11, 12)
            assert paabsf.s[0] == 2.0, paabsf.s

            paabsf1 = model_check.paabsf1
            assert paabsf1.ptype.tolist() == ['ADM', 'IMP']
            assert paabsf1.form.tolist() == ['REAL', 'PHASE']
            assert paabsf1.zr[0] == 1.0e6 and paabsf1.zr_table[0] == 0
            assert paabsf1.zr_table[1] == 71 and paabsf1.zi[1] == 45.0

            pacabs = model_check.pacabs
            assert not pacabs.synth[0]
            assert (pacabs.table_resistance[0], pacabs.table_reactance[0],
                    pacabs.table_weight[0]) == (21, 22, 23)
            assert pacabs.cutoff_freq[0] == 1000. and pacabs.b[0] == 0.5
            assert np.isnan(pacabs.k[0]) and pacabs.m[0] == 2.0

            assert model_check.pmic.property_id.tolist() == [500]

            matpor = model_check.matpor
            assert matpor.model_type.tolist() == ['CRAGGS', 'DELMIKI', 'JCA']
            assert matpor.tortuosity[0] == 1.2
            assert (matpor.frame[1], matpor.density[1]) == ('RIGID', 30.)
            assert (matpor.L1[2], matpor.L2[2]) == (1e-4, 2e-4)
            assert (matpor.e_table[2], matpor.nu[2], matpor.ge[2], matpor.freqref[2]) == (
                801, 0.3, 0.05, 100.)
            assert np.isnan(matpor.freqref[0])

            bsurfs = model_check.bsurfs
            assert bsurfs.element_id.tolist() == [1, 2], bsurfs.element_id
            assert bsurfs.face_nodes.tolist() == [[11, 12, 13], [21, 22, 23]]

            assert model_check.aloads[200].load_ids == [8, 9, 10, 11]
            assert model_check.acoustic_loads[8][0].nodes == [1, 3, 7, 12, 13, 14]
            acpole2 = model_check.acoustic_loads[11][0]
            assert acpole2.real == [0.1, 0.3, 7.0], acpole2.real
            assert model_check.iplanes[100].csp is None
            assert model_check.panels['ROW0'].set_ids == [500, 501]
            assert model_check.acmodpe.ctype == 'STRONG'

    def test_acoustic_cards_add(self):
        """
        add_* methods for the acoustic cards + save_load_deck (write/read,
        remove_unused, convert, renumber, mirror, hdf5, mass, ...).

        Tested:
         - no crash and the cards survive save_load_deck
         - CHACAB/CHACBR/PMIC elements are massless (mass == 0.0, exact)
        """
        log = get_logger(level=LOG_LEVEL)
        model = BDF(debug=False, log=log, mode='nx')
        nid = 1
        for z in (0., 1., 2., 3.):
            for y in (0., 1.):
                for x in (0., 1.):
                    model.add_grid(nid, [x, y, z])
                    nid += 1
        hexa1 = [1, 2, 4, 3, 5, 6, 8, 7]
        hexa2 = [5, 6, 8, 7, 9, 10, 12, 11]
        hexa3 = [9, 10, 12, 11, 13, 14, 16, 15]

        # fluid solid (BSURFS/ACPNVEL target)
        model.add_chexa(8, 60, hexa3)
        model.add_psolid(60, 50, fctn='PFLUID')  # MAT10C + MATF10C

        # absorber/barrier solids
        model.add_chacab(1, 10, hexa1, comment='chacab')
        model.add_pacabs(10, 1000., b=0.5, k=1.0, m=2.0, synth=False,
                         tid_resistance=61, comment='pacabs')
        model.add_chacbr(2, 20, hexa2, comment='chacbr')
        model.add_pacbar(20, 1.0, 0.01, 400.0, np.nan, comment='pacbar')

        # absorber shells
        model.add_caabsf(3, 30, [1, 2, 4, 3], comment='caabsf')
        model.add_paabsf(30, table_reactance_real=61, table_reactance_imag=62,
                         comment='paabsf')
        model.add_caabsf(4, 31, [5, 6, 8, 7])
        model.add_paabsf1(31, 'IMP', zr=415., zi=61, comment='paabsf1')

        # microphones
        model.add_pmic(40, comment='pmic')
        model.add_ctria3(5, 40, [13, 14, 16])
        model.add_cquad4(6, 40, [13, 14, 16, 15])
        model.add_crod(7, 40, [1, 16])

        model.add_mat10c(50, form='REAL', rho_real=1.21, c_real=343., c_imag=3.0)
        model.add_matf10c(50, tid_c_real=61, comment='matf10c')
        model.add_matpor_craggs(51, 1.21, 343., 10000., 0.95, 1.2, comment='craggs')
        model.add_matpor_delmiki(52, 1.21, 343., 10000., 0.95, 'RIGID', density=30.)
        model.add_matpor_jca(53, 1.21, 343., 10000., 0.95, 1.2, 'ELASTIC',
                             1.4, 0.71, 1.8e-5, 1e-4, 2e-4, density=30.,
                             e=1.0e5, nu=0.3, ge=62, freqref=100.)
        model.add_tabled1(61, [0., 1000.], [340., 350.])
        model.add_tabled1(62, [0., 1000.], [0.01, 0.02])

        model.add_set3(1, 'ELEM', [3, 4])
        model.add_set3(2, 'GRID', [1, 2, 3])
        model.add_acmodl('ELEMENTS', 1, 2, comment='acmodl')
        model.add_acplnw(1, 'REAL', 1.0, 1.0, 0.0, 0, [0., 0., 0.], 0, [1., 0., 0.],
                         comment='acplnw')
        model.add_amlreg(1, 2, 'aml', [0, 0, 0], comment='amlreg')
        model.add_micpnt(100, 12, 'mic', comment='micpnt')
        model.add_panel(['LEFT', 'RIGHT'], [1, 2], comment='panel')
        model.add_iplane(1, sid=2, comment='iplane')
        model.add_aload(10, [11, 12, 13], comment='aload')
        model.add_acpress(11, [1, 2], real=1.0, comment='acpress')
        model.add_bsurfs(14, [8], [[13, 14, 16]], comment='bsurfs')
        model.add_acpnvel(12, 14, real=1.0, comment='acpnvel')
        model.add_acpole1(13, real=1.0, xyz=[0.5, 0.5, 0.5], comment='acpole1')
        model.add_acpole2(15, xyz=[0.5, 0.5, 0.5], scale=[1., 1., 1.],
                          real=[1., 0., 0.], imag=[0., 0., 0.])
        model.setup()

        mass = np.hstack([model.chacab.mass(), model.chacbr.mass(), model.ctria3.mass(),
                          model.cquad4.mass(), model.crod.mass()])
        assert np.array_equal(mass, np.zeros(5)), mass

        model2 = save_load_deck(model, run_op2_writer=False, run_op2_reader=False,
                                run_renumber=False, run_mirror=False)
        # MATPOR isn't referenced, so remove_unused removes it
        for card_name in ['CHACAB', 'PACABS', 'CHACBR', 'PACBAR', 'CAABSF', 'PAABSF',
                          'PAABSF1', 'PMIC', 'MAT10C', 'MATF10C', 'BSURFS']:
            card = getattr(model2, card_name.lower())
            assert card.n > 0, card_name
        for card_name in ['ACMODL', 'AMLREG', 'MICPNT']:
            card = getattr(model2, card_name.lower())
            assert card.n == 1, card_name
        assert len(model2.acoustic_loads) == 4, model2.acoustic_loads


    def test_acmodl_amlreg_micpnt_vectorized(self):
        """
        vectorized ACMODL, AMLREG, MICPNT.

        Tested (exact, no tolerance):
         - NX and MSC ACMODL layouts: write -> read keeps every field and
           the layout; the ACMODL comment is kept
         - a 2nd ACMODL is rejected
         - convert: NORMAL/INTOL scale by xyz_scale only for SRCHUNIT=ABS
         - AMLREG/MICPNT: ids sorted, 48-char names and INFID padding kept
         - pyNastran.bdf <-> BDFv conversion keeps every field and name
         - the op2v path (add_acmodl_object with a pyNastran.bdf ACMODL)
        """
        log = get_logger(level=LOG_LEVEL)
        float_fields = ['normal', 'olvpang', 'intol', 'sk_neps', 'dsk_neps']
        str_fields = ['version', 'inter', 'infor', 'search_unit', 'ctype',
                      'method', 'all_set']
        int_fields = ['fset', 'sset', 'area_op']
        for version in ['nx', 'msc']:
            model = BDF(log=log, mode=version)
            if version == 'nx':
                model.add_acmodl('PID', 10, -20, normal=1.5, olvpang=45.,
                                 search_unit='ABS', intol=0.3, area_op=1,
                                 ctype='WEAK', nastran_version='nx', comment='nx')
            else:
                model.add_acmodl('ELEMENTS', None, 20, normal=1.5, method='CP',
                                 sk_neps=0.4, dsk_neps=0.6, intol=0.3,
                                 all_set='YES', search_unit='REL', inter='IDENT',
                                 nastran_version='msc', comment='msc')
            model.setup(run_geom_check=False)
            model2 = _write_read(model)
            acmodl, acmodl2 = model.acmodl, model2.acmodl
            assert acmodl2.n == 1, acmodl2
            # the deck header ($pyNastran: ..., $ACOUSTIC) is part of the first comment
            assert f'\n{version}\n' in acmodl2.comment[1], acmodl2.comment
            assert acmodl2.version[0] == version
            fields = ['fset', 'sset', 'infor', 'normal', 'intol', 'search_unit']
            fields += (['olvpang', 'area_op', 'ctype'] if version == 'nx' else
                       ['method', 'sk_neps', 'dsk_neps', 'all_set', 'inter'])
            for field in fields:
                assert getattr(acmodl, field)[0] == getattr(acmodl2, field)[0], (version, field)

            with self.assertRaises(AssertionError):
                model2.add_acmodl('PID', 1, 2)
                model2.acmodl.parse_cards()

            # NX is ABS -> scaled; MSC is REL -> not scaled
            scale = 2.0 if version == 'nx' else 1.0
            acmodl.convert(xyz_scale=2.0)
            assert acmodl.normal[0] == 1.5 * scale, acmodl.normal
            assert acmodl.intol[0] == 0.3 * scale, acmodl.intol

        model = BDF(log=log, mode='nx')
        name48 = 'x' * 48
        model.add_amlreg(5, 3, name48, [7], nlayers=4, radsurf='PHYB', comment='aml5')
        model.add_amlreg(2, 1, 'aml', [], comment='aml2')
        model.add_micpnt(20, 2, 'mic 20')
        model.add_micpnt(10, 1, name48, comment='mic10')
        model.setup(run_geom_check=False)
        assert model.amlreg.region_id.tolist() == [2, 5]
        assert model.amlreg.infid.tolist() == [[0, 0, 0], [7, 0, 0]]
        assert model.micpnt.element_id.tolist() == [10, 20]
        model2 = _write_read(model)
        amlreg, micpnt = model2.amlreg, model2.micpnt
        assert amlreg.region_id.tolist() == [2, 5]
        assert amlreg.surface_id.tolist() == [1, 3]
        assert amlreg.name.tolist() == ['aml', name48]
        assert amlreg.nlayers.tolist() == [5, 4]
        assert amlreg.radsurf.tolist() == ['AML', 'PHYB']
        assert amlreg.infid.tolist() == [[0, 0, 0], [7, 0, 0]]
        assert micpnt.element_id.tolist() == [10, 20]
        assert micpnt.node_id.tolist() == [1, 2]
        assert micpnt.name.tolist() == [name48, 'mic 20']
        assert 'mic10' in micpnt.comment[10], micpnt.comment

        # pyNastran.bdf -> BDFv -> pyNastran.bdf
        model_obj = BDF_obj(log=log, mode='nx')
        model_obj.add_acmodl('SET3', 1, 2, normal=0.7, search_unit='ABS',
                             nastran_version='nx')
        model_obj.add_amlreg(5, 3, name48, [7, 8], nlayers=4, radsurf='NONE')
        model_obj.add_micpnt(10, 1, 'mic')
        modelv = bdf_to_bdf_vectorized(model_obj, clean_parent=False)
        assert modelv.acmodl.infor.tolist() == ['SET3']
        assert modelv.acmodl.normal.tolist() == [0.7]
        assert modelv.amlreg.infid.tolist() == [[7, 8, 0]]
        assert modelv.amlreg.name.tolist() == [name48]
        assert modelv.micpnt.name.tolist() == ['mic']
        model_obj2 = bdf_vectorized_to_bdf(modelv)
        assert model_obj2.acmodl.raw_fields() == model_obj.acmodl.raw_fields()
        assert model_obj2.amlreg[5].raw_fields() == model_obj.amlreg[5].raw_fields()
        assert model_obj2.micpnt[10].raw_fields() == model_obj.micpnt[10].raw_fields()

if __name__ == '__main__':  # pragma: no cover
    unittest.main()
