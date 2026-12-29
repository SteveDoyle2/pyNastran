import copy
import unittest

from cpylog import SimpleLogger
from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.errors import CrossReferenceError
from pyNastran.bdf.cards.contact.nx_contact import BCPROP
from pyNastran.bdf.mesh_utils.remove_unused import remove_unused
from pyNastran.bdf.cards.test.utils import save_load_deck
from pyNastran import IS_CI

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if IS_CI else 'warning'

#from pyNastran.bdf.field_writer_8 import print_card

class TestContact(unittest.TestCase):

    def test_bctadd_bgadd_id(self):
        """the set id of BCTADD and BGADD is not one of the contact sets"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_card(['BCTADD', 10, 1, 2], 'BCTADD')
        model.add_card(['BGADD', 20, 3, 4], 'BGADD')
        self.assertEqual(model.bctadds[10].contact_sets, [1, 2])
        self.assertEqual(model.bgadds[20].contact_sets, [3, 4])
        self.assertEqual(model.bctadds[10].raw_fields(), ['BCTADD', 10, 1, 2])
        self.assertEqual(model.bgadds[20].raw_fields(), ['BGADD', 20, 3, 4])

    def test_bctparm(self):
        """tests a BCPARM"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        params = {
            'PENN': 10.0,
            'PENT': 0.5,
            'CTOL': 0.001,
            'SHLTHK': 1,
            'A': 2,
            'B': 3,
            'C': 4,
            'D': 5,
        }
        bcparm = model.add_bctparm(1, params)
        str(bcparm)
        bcparm.raw_fields()
        save_load_deck(model)

    def test_bgset_bgadd(self):
        """checks the BGADD, BGSET cards"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        glue_id = 10
        sids = [11, 12]
        tids = [13, 14]
        sdists = [1.0, 2.0]
        exts = [3.0, 4.0]
        bgset = model.add_bgset(
            glue_id, sids, tids,
            sdists, exts, comment='bgset', sol=101)

        add_id = 42
        glue_ids = [glue_id]
        bgadd = model.add_bgadd(add_id, glue_ids, comment='bgadd')
        bgset.raw_fields()
        bgadd.raw_fields()
        save_load_deck(model)

    def test_contact_01(self):
        """checks the BSURF cards"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)

        lines = [
            'BSURF          3       1       2       3       4       5       6       7',
            '               8       9      10      11      12      13      14      15',
            '              16      17      18      19      20      21      22      23',
        ]
        unused_card = model.add_card(copy.deepcopy(lines), 'BSURF', is_list=False)
        out = model.bsurf[3].write_card(size=8, is_double=False)
        lines2 = out.split('\n')
        for line, line2 in zip(lines, lines2):
            self.assertEqual(line, line2)

    def test_bcprop(self):
        """
        checks BCPROP (shell contact region by property id)

        Tests
        -----
        - QRG-style card read, THRU expansion, add_bcprop
        - write_card size 8/16 (exact text)
        - validate failure (no pids)
        - xref (Pids from pids_ref), missing pid raises KeyError, uncross
        - BCTSET referencing BCPROP regions xrefs without errors
        - remove_unused keeps the PSHELLs referenced only by BCPROP
        - save_load_deck round trip
        No numerical tolerances (exact integer ids / text).
        """
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(5, [0., 0., 1.])
        model.add_grid(6, [1., 0., 1.])
        model.add_grid(7, [1., 1., 1.])
        model.add_grid(8, [0., 1., 1.])
        model.add_mat1(1, 1.0e7, None, 0.3)
        model.add_pshell(2, mid1=1, t=0.1, mid2=1)
        model.add_pshell(3, mid1=1, t=0.1, mid2=1)
        model.add_cquad4(1, 2, [1, 2, 3, 4])
        model.add_cquad4(2, 3, [5, 6, 7, 8])
        model.add_pshell(4, mid1=1, t=0.1, mid2=1)  # only used by BCPROP=12
        model.add_bcprop(12, [4])

        model.add_card(['BCPROP', 10, 2, 'THRU', 3], 'BCPROP')
        self.assertEqual(model.bcprop[10].pids, [2, 3])
        bcprop = model.add_bcprop(11, [3], comment='upper')
        self.assertEqual(bcprop.write_card(size=8),
                         '$upper\nBCPROP        11       3\n')
        self.assertEqual(bcprop.write_card(size=16),
                         '$upper\nBCPROP*               11               3\n*\n')

        with self.assertRaises(AssertionError):
            BCPROP(99, []).validate()
        model.validate()

        model.add_bcrpara(10, surf='TOP')
        model.add_bcrpara(11, surf='BOT')
        model.add_bctset(100, [11], [10], [0.0], [0.0], [1.0])

        model.cross_reference()
        self.assertEqual(model.bcprop[11].Pids, [3])
        self.assertIsNotNone(model.bcprop[11].pids_ref)
        model.uncross_reference()
        self.assertIsNone(model.bcprop[11].pids_ref)

        bad_model = BDF(log=log)
        bad_model.add_bcprop(1, [42])
        with self.assertRaises(CrossReferenceError) as context:
            bad_model.cross_reference()
        self.assertIn('pid=42 not found', str(context.exception))

        model2 = copy.deepcopy(model)
        remove_unused(model2)
        self.assertIn(4, model2.properties)

        save_load_deck(model, run_mirror=False, run_convert=False,
                       run_mass_properties=False, run_loads=False)

    def test_contact_2(self):
        eids = [1, 2, 3]
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        sid = 42
        bsurf = model.add_bsurf(sid, eids, comment='bsurf')
        bsurf.raw_fields()

        mid = 100
        pid_pshell = 101
        model.add_mat1(mid, 3.0e7, None, 0.3)
        model.add_pshell(pid_pshell, mid, 0.1)
        for nid in [10, 11, 12, 20, 21, 22, 30, 31, 32]:
            model.add_grid(nid, [0., 0., 0.5])
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        for eid in eids:
            model.add_cquad4(eid, pid_pshell, [1, 2, 3, 4])

        sid = 43
        g1s = [10, 11, 12]
        g2s = [20, 21, 22]
        g3s = [30, 31, 32]
        bsurfs = model.add_bsurfs(sid, eids, g1s, g2s, g3s, comment='bsurfs')
        bsurfs.raw_fields()

        contact_set_id = 44
        source_ids = [37, 38]
        target_ids = [47, 48]
        frictions = [0.11, 0.22]
        min_distances = [0.001, 0.001]
        max_distances = [0.1, 0.2]
        bctset = model.add_bctset(contact_set_id, source_ids, target_ids, frictions,
                                  min_distances, max_distances,
                                  comment='bctset')
        bctset.raw_fields()

        contract_region = 100
        surface = 'BOT'
        contact_type = 'RIGID'
        offset = .1012
        master_grid_point = 101
        bcrpara = model.add_bcrpara(contract_region, surface, offset, contact_type,
                                    master_grid_point, comment='bcrpara')
        bcrpara.raw_fields()
        model.validate()

        contact_region = 102
        params = {'tied' : 1}
        bctpara = model.add_bctpara(contact_region, params, comment='bctpara')
        bctpara.raw_fields()
        str(bctpara)

        contact_region = 300
        contact_sets = [301, 302]
        bctadd = model.add_bctadd(contact_region, contact_sets, comment='bctadd')
        bctadd.raw_fields()
        save_load_deck(model)

    def test_contact_3(self):
        """
        tests:
         - BLSEG
         - BCONP -> BFRIC
        """
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log, mode='msc')
        nodes = [2, 3]
        contact_id = 4
        master = 5
        slave = 6
        sfac = 1.2
        friction_id = 7
        ptype = 8
        cid = 9

        line_id = master
        model.add_blseg(line_id, nodes, comment='blseg_master')

        line_id = slave
        blseg = model.add_blseg(line_id, nodes, comment='blseg_slave')
        bconp = model.add_bconp(
            contact_id, slave, master, sfac, friction_id, ptype, cid,
            comment='bconp')
        mu1 = 0.2
        bfric = model.add_bfric(friction_id, mu1, fstiff=None, comment='bfric')
        model.add_grid(2, [0., 0., 0.])
        model.add_grid(3, [0., 0., 0.])
        origin = [0., 0., 0.]
        zaxis = [0., 0., 1]
        xzplane = [1., 0., 0.]
        model.add_cord2r(9, origin, zaxis, xzplane, rid=0, setup=True, comment='')
        blseg.raw_fields()
        bconp.raw_fields()
        save_load_deck(model)

    def test_contact_bgset(self):
        """
        |   1   |  2   |  3   |   4  |    5    | 6  |  7   |   8  |  9 |
        | BGSET | GSID | SID1 | TID1 | SDIST1  |    | EXT1 |      |    |
        |       |      | SID2 | TID2 | SDIST2  |    | EXT2 |      |    |
        """
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log, mode='msc')
        gsid = 1
        sids = [1, 2, 3]
        tids = [10, 20, 30]
        sdists = [100., 200., 300.]
        exts = [0.01, 0.02, 0.03]
        card = [
            'BGSET',
            gsid, sids[0], tids[0], sdists[0], None, exts[0], None, None,
            None, sids[1], tids[1], sdists[1], None, exts[1], None, None,
            None, sids[2], tids[2], sdists[2], None, exts[2], None, None,
        ]
        card = model.add_card(card, 'BGSET', comment='comment', ifile=None, is_list=True, has_none=True)
        save_load_deck(model)
        #bgset = model.add_bgset

        # a blank EXTi (default 0.0) must stay blank: NX rejects EXTi outside SOLs 401/402/601
        model2 = BDF(log=log, mode='nx')
        model2.add_card(['BGSET', 2, 16, 1, 0.07], 'BGSET', is_list=True, has_none=True)
        bgset = model2.bgsets[2]
        self.assertEqual(bgset.exts, [0.0])
        self.assertEqual(bgset.repr_fields()[6], None)
        self.assertNotIn('0.', bgset.write_card().split('\n')[0][40:48])

    def test_contact_bcbody(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log, mode='msc')
        contact_id = 42
        bsid = 3
        bcbody = model.add_bcbody(
            contact_id, bsid, {},
            dim='3D', behav='DEFORM',
            istype=0, fric=0,
            idispl=0, comment='bcbody')
        bcbody.cross_reference(model)
        bcbody.raw_fields()
        bcbody.write_card(size=8)
        bcbody.write_card(size=16)
        contact_id += 1
        grow = [0.1, 0.2, 0.3, 1, 2, 3]
        bcbody_grow = model.add_bcbody(
            contact_id, bsid, {'GROW': grow},
            dim='3D', behav='DEFORM',
            istype=0, fric=0,
             idispl=0, comment='bcbody')
        contact_id += 1

        bcbody_rigid = model.add_bcbody(
            contact_id, bsid, {},
            dim='3D', behav='RIGID',
            istype=0, fric=0,
             idispl=0, comment='bcbody')

        heat = [0.1] * 17
        bcbody_heat = model.add_bcbody(
            contact_id, bsid, {'HEAT': heat},
            dim='3D', behav='SYMM',
            istype=0, fric=0,
            idispl=0, comment='bcbody')

        csid = 10
        params = {
            'BIAS': 20.0,
            'DDULMT': 1.0,
            'ERRBAS': 1,
            'ERROR': 3.0,
            'FKIND': 1,
            'FNTOL': 4.0,
            'FTYPE': 1,
            'IBSEP': 1,
            'ISPLIT': 1,
            'ICSEP': 1,
            'LINQUAD': 1,
            'LINCNT': -1,
            'METHOD': 'NODESURF',
            'MAXENT': 3,
            'MAXNOD': 42,
            'NLGLUE': 0,
            'NBODIES': 2,
            'SLDLMT': 1.0,
            'SEGSYM': 0,
            'THKOFF': 1,
        }
        bcpara = model.add_bcpara(csid, params, comment='bcpara')
        bcpara.raw_fields()
        bcpara.write_card(size=8)
        bcpara.write_card(size=16)

        bct_params1 = {
            'TYPE': 1,
            'NSIDE': 2,
            'TBIRTH': 3.0,
            'TDEATH': 4.0,
            'INIPENE': 2,
            'PDEPTH': 6.0,
        }
        bct_params2 = {
            'SEGNORM': -1,
            'OFFTYPE': 1,
            'OFFSET': 9.0,
            'TZPENE': 10.0,
            'CSTIFF': 1,
        }
        bct_params3 = {
            'TIED': 1,
            'TIEDTOL': 13.0,
            'EXTFAC': 0.09,
        }
        bctpara1 = model.add_bctpara(csid, bct_params1, comment='bctpara')
        bctpara2 = model.add_bctpara(csid+1, bct_params2, comment='bctpara')
        bctpara3 = model.add_bctpara(csid+2, bct_params3, comment='bctpara')
        bctpara1.raw_fields()
        bctpara1.write_card(size=8)
        bctpara1.write_card(size=16)
        model_out = save_load_deck(model)
        # from io import StringIO
        # stringio = StringIO()
        # model_out.write_bdf(stringio, close=False)
        # stringio.seek(0)
        # msg = stringio.read()
        # print(msg)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
