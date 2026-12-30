from __future__ import annotations
import unittest
import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdfv.bdf import BDF


def _new_model() -> BDF:
    return BDF(log=SimpleLogger(level='error'))


class TestVectorGeomCheck(unittest.TestCase):
    def test_rigid_elements(self):
        model = _new_model()
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_rbar(10, [1, 99], '123456', '', '', '123456')
        model.add_rrod(11, [1, 98], '', '1')
        model.add_rbar1(12, [1, 97], '123456')
        model.add_rbe1(13, [1], ['123456'], [96], ['123'])
        model.setup(run_geom_check=False)

        for card, expected in [
            (model.rbar, [99]),
            (model.rrod, [98]),
            (model.rbar1, [97]),
            (model.rbe1, [96]),
        ]:
            missing = {}
            card.geom_check(missing)
            self.assertEqual(missing['node_id'].tolist(), expected, card.type)

        # Valid model has no missing nodes
        model2 = _new_model()
        model2.add_grid(1, [0., 0., 0.])
        model2.add_grid(2, [1., 0., 0.])
        model2.add_rbar(10, [1, 2], '123456', '', '', '123456')
        model2.add_rrod(11, [1, 2], '', '1')
        model2.add_rbar1(12, [1, 2], '123456')
        model2.add_rbe1(13, [1], ['123456'], [2], ['123'])
        model2.setup(run_geom_check=False)
        for card in (model2.rbar, model2.rrod, model2.rbar1, model2.rbe1):
            missing = {}
            card.geom_check(missing)
            self.assertEqual(missing, {}, card.type)

    def test_constraints_spcadd_mpcadd(self):
        model = _new_model()
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_spc1(10, '123', [1])
        model.add_spcadd(100, [10, 99])
        model.add_mpc(20, [1, 2], [1, 1], [1.0, -1.0])
        model.add_mpcadd(200, [20, 88])
        model.setup(run_geom_check=False)

        missing_spc = {}
        model.spcadd.geom_check(missing_spc)
        self.assertEqual(missing_spc['spc_id'].tolist(), [99])

        missing_mpc = {}
        model.mpcadd.geom_check(missing_mpc)
        self.assertEqual(missing_mpc['mpc_id'].tolist(), [88])

    def test_sets_radset_set3_set4(self):
        model = _new_model()
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.add_pshell(10, mid1=1, t=0.1)
        model.add_cquad4(100, 10, [1, 2, 3, 4])
        model.add_radcav(1, sets=[1])
        model.add_radset([1, 99])
        model.add_set3(1, 'GRID', [1, 55])
        model.add_set3(2, 'ELEM', [100, 66])
        model.add_set3(3, 'PROP', [10, 77])
        model.set4.add(4, 'PSHELL', [10, 88])
        model.setup(run_geom_check=False)

        missing_radset = {}
        model.radset.geom_check(missing_radset)
        self.assertEqual(missing_radset['icavity'].tolist(), [99])

        missing_set3 = {}
        model.set3.geom_check(missing_set3)
        self.assertEqual(missing_set3['node_id'].tolist(), [55])
        self.assertEqual(missing_set3['element_id'].tolist(), [66])
        self.assertEqual(missing_set3['property_id'].tolist(), [77])

        missing_set4 = {}
        model.set4.geom_check(missing_set4)
        self.assertEqual(missing_set4['property_id'].tolist(), [88])

    def test_contact_cards(self):
        model = _new_model()
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.add_pshell(10, mid1=1, t=0.1)
        model.add_cquad4(100, 10, [1, 2, 3, 4])
        model.add_bsurf(1, [100])
        model.add_card(['BGSET', 10, 1, 99], 'BGSET')
        model.add_card(['BCTSET', 20, 1, 98], 'BCTSET')
        model.add_card(['BGADD', 30, 10, 97], 'BGADD')
        model.add_card(['BCTADD', 40, 20, 96], 'BCTADD')
        model.imperf.add(50, [1, 94], [[0.1, 0., 0.], [0., 0.1, 0.]], coord_id=95)
        model.impradd.add(60, 1.0, [1.0, 1.0], [50, 93])
        model.nlrgap.add(70, 1, 92, 'XY', tabk=91, tabg=0, tabu=0, radius=1.0)
        model.outmgt.add(80, 'GRID', 1, 'DISP', coord_id=90)
        model.setup(run_geom_check=False)

        m = {}
        model.bgset.geom_check(m)
        self.assertEqual(m['contact_region_id'].tolist(), [99])

        m = {}
        model.bctset.geom_check(m)
        self.assertEqual(m['contact_region_id'].tolist(), [98])

        m = {}
        model.bgadd.geom_check(m)
        self.assertEqual(m['glue_id'].tolist(), [97])

        m = {}
        model.bctadd.geom_check(m)
        self.assertEqual(m['contact_id'].tolist(), [96])

        m = {}
        model.imperf.geom_check(m)
        self.assertEqual(m['coord_id'].tolist(), [95])
        self.assertEqual(m['node_id'].tolist(), [94])

        m = {}
        model.impradd.geom_check(m)
        self.assertEqual(m['imperf_id'].tolist(), [93])

        m = {}
        model.nlrgap.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [92])
        self.assertEqual(m['tabled_id'].tolist(), [91])

        m = {}
        model.outmgt.geom_check(m)
        self.assertEqual(m['coord_id'].tolist(), [90])

    def test_loads_static_dynamic_thermal(self):
        model = _new_model()
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_spoint([10])
        model.add_epoint([20])
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.add_prod(1, 1, 1.0)
        model.add_crod(100, 1, [1, 2])

        model.add_force(1, 1, 10.0, [1., 0., 0.])
        model.add_load(2, 1.0, [1.0, 1.0], [1, 99])
        model.add_darea(3, 10, 0, 1.0)  # SPOINT -> valid
        model.add_darea(3, 20, 0, 1.0)  # EPOINT -> valid
        model.add_darea(3, 98, 1, 1.0)  # missing
        model.add_tload1(4, 3, 5)
        model.add_dload(5, 1.0, [1.0, 1.0], [4, 97])
        model.add_card(['LSEQ', 6, 3, 96, 95], 'LSEQ')
        model.add_randps(7, 1, 1, 1.0, 0.0, tid=94)
        model.add_tabled1(5, [0., 1.], [0., 1.])
        model.nolin1.add(8, 1, 1, 1.0, 93, 1, 92)
        model.nolin2.add(9, 1, 1, 1.0, 10, 0, 91, 1)
        model.nolin3.add(10, 1, 1, 1.0, 90, 1, 2.0)
        model.add_card(['TEMPP1', 11, 89, 100.0, 0.0], 'TEMPP1')
        model.add_card(['TEMPRB', 12, 88, 100.0, 100.0], 'TEMPRB')
        model.add_card(['TEMPB3', 13, 87, 100.0, 100.0, 100.0], 'TEMPB3')
        model.setup(run_geom_check=False)

        m = {}
        model.load_card.geom_check(m)
        self.assertEqual(m['load_id'].tolist(), [99])

        m = {}
        model.darea.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [98])

        m = {}
        model.dload.geom_check(m)
        self.assertEqual(m['load_id'].tolist(), [97])

        m = {}
        model.lseq.geom_check(m)
        self.assertEqual(m['load_id'].tolist(), [95, 96])

        m = {}
        model.randps.geom_check(m)
        self.assertEqual(m['tabrnd_id'].tolist(), [94])

        m = {}
        model.nolin1.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [93])
        self.assertEqual(m['tabled_id'].tolist(), [92])

        m = {}
        model.nolin2.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [91])

        m = {}
        model.nolin3.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [90])

        for card, expected in [
            (model.tempp1, [89]),
            (model.temprb, [88]),
            (model.tempb3, [87]),
        ]:
            m = {}
            card.geom_check(m)
            self.assertEqual(m['element_id'].tolist(), expected, card.type)

    def test_aero_cards(self):
        model = _new_model()
        model.add_paero1(1, caero_body_ids=[99])
        model.add_paero2(2, 'Z', 1.0, 1.0, [0, 0, 0], [0, 0, 0], lrsb=97, lrib=0, lth=[98, 0])
        model.add_aesurfs(1, 'ELEV', 96, 95)
        model.add_gust(1, 94, 1.0, 0.0)
        model.add_flfact(1, [1.0])
        model.add_flutter(1, 'PK', 1, 93, 92)
        model.add_csschd(1, 91, lalpha=90, lmach=0, lschd=89)
        model.setup(run_geom_check=False)

        m = {}
        model.paero1.geom_check(m)
        self.assertEqual(m['caero_id'].tolist(), [99])

        m = {}
        model.paero2.geom_check(m)
        self.assertEqual(m['aefact_id'].tolist(), [97, 98])

        m = {}
        model.aesurfs.geom_check(m)
        self.assertEqual(m['set1'].tolist(), [95, 96])

        m = {}
        model.gust.geom_check(m)
        self.assertEqual(m['dload_id'].tolist(), [94])

        m = {}
        model.flutter.geom_check(m)
        self.assertEqual(m['flfact_id'].tolist(), [92, 93])

        m = {}
        model.csschd.geom_check(m)
        self.assertEqual(m['aesurf_id'].tolist(), [91])
        self.assertEqual(m['aefact_id'].tolist(), [89, 90])

    def test_bolt_nsm_radiation_bush_damper_acoustic(self):
        model = _new_model()
        model.add_grid(1, [0., 0., 0.])
        model.add_card(['BOLTFOR', 10, 100.0, 99], 'BOLTFOR')
        model.add_card(['BOLTFRC', 11, 'LOAD', 100.0, None, None, None, None, None, 98], 'BOLTFRC')
        model.add_card(['BOLTLD', 12, 1.0, 1.0, 97], 'BOLTLD')
        model.add_card(['BOLTSEQ', 13, None, None, None, None, None, None, None, 1, 96, 1], 'BOLTSEQ')
        model.add_nsm(1, 'PSHELL', 1, 0.1)
        model.add_nsmadd(2, [1, 95])
        model.add_card(['VIEW3D', 94], 'VIEW3D')
        model.pbusht.add(1, k_tables=[93, 0, 0, 0, 0, 0], kn_tables=[79, 0, 0, 0, 0, 0])
        model.pdampt.add(1, 92)
        model.add_card(['PAABSF', 1, 91, 90], 'PAABSF')
        model.add_card(['PACABS', 2, None, 89, 88, 87, None, 100.0], 'PACABS')
        model.acrads.add(1, 'DIRECT', 50, coord_id=86)
        model.acspo2.add(2, 85, 84, 1, 1, 1)
        model.acupole.add(3, 83, 'AMP')
        model.acvstt.add(4, 82, 81, 'LRF')
        model.setup(run_geom_check=False)

        for card, key, expected in [
            (model.boltfor, 'bolt_id', [99]),
            (model.boltfrc, 'bolt_id', [98]),
            (model.boltld, 'bolt_id', [97]),
            (model.boltseq, 'bolt_id', [96]),
            (model.nsmadd, 'nsm_id', [95]),
            (model.view3d, 'icavity', [94]),
            (model.pbusht, 'tabled_id', [93]),
            (model.pbusht, 'tables_id', [79]),
            (model.pdampt, 'tabled_id', [92]),
            (model.paabsf, 'tabled_id', [90, 91]),
            (model.pacabs, 'tabled_id', [87, 88, 89]),
            (model.acrads, 'coord_id', [86]),
            (model.acupole, 'node_id', [83]),
        ]:
            m = {}
            card.geom_check(m)
            self.assertEqual(m[key].tolist(), expected, card.type)

        m = {}
        model.acspo2.geom_check(m)
        self.assertEqual(m['property_id'].tolist(), [85])
        self.assertEqual(m['set1'].tolist(), [84])

        m = {}
        model.acvstt.geom_check(m)
        self.assertEqual(m['material_id'].tolist(), [82])
        self.assertEqual(m['set1'].tolist(), [81])

    def test_optimization_monitor_rotor_superelements(self):
        model = _new_model()
        model.add_grid(1, [0., 0., 0.])
        model.add_desvar(1, 'DV1', 1.0)
        model.add_dlink(1, 99, [1, 98], [1.0, 2.0])
        model.add_monpnt2('MP2', 'LABEL', 'STRESS', 'CBAR', '1', 97)
        model.add_card([
            'ROTORD', 1, 100.0, 10.0, 5, 'FIX', None, 'RPM', 'HZ',
            'NO', None, None, None, None, None, None, None,
            1, 10, 96, 95,
        ], 'ROTORD')
        model.seelt.add(1, [94])
        model.extrn.add([1, 93], [123456, 123456])
        model.sesup.add(1, [1, 92], [123456, 123456])
        model.rotse.add(1, 'M', 10, [1, 91])
        model.setup(run_geom_check=False)

        m = {}
        model.dlink.geom_check(m)
        self.assertEqual(m['desvar_id'].tolist(), [98, 99])

        m = {}
        model.monpnt2.geom_check(m)
        self.assertEqual(m['element_id'].tolist(), [97])

        m = {}
        model.rotord.geom_check(m)
        self.assertEqual(m['tabled_id'].tolist(), [96])
        self.assertEqual(m['coord_id'].tolist(), [95])

        m = {}
        model.seelt.geom_check(m)
        self.assertEqual(m['element_id'].tolist(), [94])

        m = {}
        model.extrn.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [93])

        m = {}
        model.sesup.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [92])

        m = {}
        model.rotse.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [91])

    def test_table_family_separation(self):
        """TABLED, TABLEM, TABLES, TABLEH, and TABRND IDs must not cross-satisfy."""
        model = _new_model()
        # Add TABLEH1 id=10, TABLED1 id=20, TABLES1 id=30, TABLEM1 id=40
        model.add_tableh1(10, [0., 1.], [0., 1.])
        model.add_tabled1(20, [0., 1.], [0., 1.])
        model.add_card(['TABLES1', 30, None, None, None, None, None, None, None, 0.0, 0.0, 1.0, 1.0, 'ENDT'], 'TABLES1')
        model.add_tablem1(40, [0., 1.], [0., 1.])

        # PDAMPT expects TABLED; giving it TABLEH1(10) and TABLES1(30) must fail
        model.pdampt.add(1, 10)
        model.pdampt.add(2, 20)  # valid TABLED1
        model.pdampt.add(3, 30)
        # PBUSHT: k_tables expects TABLED, kn_tables expects TABLES (not TABLEH1 or TABLED1)
        model.pbusht.add(1, k_tables=[10, 20, 0, 0, 0, 0], kn_tables=[10, 20, 30, 0, 0, 0])
        # RANDPS expects TABRND; TABLED1(20) must not satisfy it
        model.add_randps(1, 1, 1, 1.0, 0.0, tid=20)
        model.setup(run_geom_check=False)

        m = {}
        model.pdampt.geom_check(m)
        self.assertEqual(m['tabled_id'].tolist(), [10, 30])

        m = {}
        model.pbusht.geom_check(m)
        self.assertEqual(m['tabled_id'].tolist(), [10])
        self.assertEqual(m['tables_id'].tolist(), [10, 20])

        m = {}
        model.randps.geom_check(m)
        self.assertEqual(m['tabrnd_id'].tolist(), [20])

    def test_optimization_cards_full(self):
        model = _new_model()
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.add_pshell(10, mid1=1, t=0.1)
        model.add_prod(20, 1, 1.0)
        model.add_crod(100, 20, [1, 2])
        model.add_ddval(1, [0.1, 0.2])
        model.add_desvar(1, 'DV1', 1.0, ddval=99)
        model.add_dtable({'C1': 1.0})
        model.add_deqatn(1, 'f(x) = x')

        model.add_dvgrid(98, 97, [1., 0., 0.], cid=96)
        model.add_dresp1(1, 'R1', 'DISP', '', 1, None, [1, 95])
        model.add_dresp1(2, 'R2', 'STRESS', 'ELEM', 1, None, [100, 94])
        model.add_dresp1(3, 'R3', 'STRESS', 'PSHELL', 1, None, [10, 93])
        model.add_dresp2(4, 'R4', 92, {
            (0, 'DESVAR'): [1, 91],
            (1, 'DRESP1'): [1, 90],
            (2, 'DNODE'): [[1, 1], [89, 1]],
            (3, 'DTABLE'): ['C1', 'BADLBL'],
        })
        model.add_card(['DCONSTR', 1, 88, 87, 86], 'DCONSTR')

        model.add_dvprel1(1, 'PSHELL', 85, 'T', [1, 84], [1.0, 1.0])
        model.add_dvprel2(2, 'PSHELL', 83, 'T', 82, [1, 81], ['C1', 'BADP'])
        model.add_dvmrel1(3, 'MAT1', 80, 'E', [1, 79], [1.0, 1.0])
        model.add_dvmrel2(4, 'MAT1', 78, 'E', 77, [1, 76], ['C1', 'BADM'])
        model.add_dvcrel1(5, 'CROD', 75, 'A', [1, 74], [1.0, 1.0])
        model.add_dvcrel2(6, 'CROD', 73, 'A', 72, [1, 71], ['C1', 'BADC'])
        model.setup(run_geom_check=False)

        m = {}
        model.desvar.geom_check(m)
        self.assertEqual(m['ddval_id'].tolist(), [99])

        m = {}
        model.dvgrid.geom_check(m)
        self.assertEqual(m['desvar_id'].tolist(), [98])
        self.assertEqual(m['node_id'].tolist(), [97])
        self.assertEqual(m['coord_id'].tolist(), [96])

        m = {}
        model.dresp1.geom_check(m)
        self.assertEqual(m['node_id'].tolist(), [95])
        self.assertEqual(m['element_id'].tolist(), [94])
        self.assertEqual(m['property_id'].tolist(), [93])

        m = {}
        model.dresp2.geom_check(m)
        self.assertEqual(m['deqatn_id'].tolist(), [92])
        self.assertEqual(m['desvar_id'].tolist(), [91])
        self.assertEqual(m['dresp_id'].tolist(), [90])
        self.assertEqual(m['node_id'].tolist(), [89])
        self.assertEqual(m['dtable_label'].tolist(), ['BADLBL'])

        m = {}
        model.dconstr.geom_check(m)
        self.assertEqual(m['dresp_id'].tolist(), [88])
        self.assertEqual(m['tabled_id'].tolist(), [86, 87])

        m = {}
        model.dvprel1.geom_check(m)
        self.assertEqual(m['property_id'].tolist(), [85])
        self.assertEqual(m['desvar_id'].tolist(), [84])

        m = {}
        model.dvprel2.geom_check(m)
        self.assertEqual(m['property_id'].tolist(), [83])
        self.assertEqual(m['deqatn_id'].tolist(), [82])
        self.assertEqual(m['desvar_id'].tolist(), [81])
        self.assertEqual(m['dtable_label'].tolist(), ['BADP'])

        m = {}
        model.dvmrel1.geom_check(m)
        self.assertEqual(m['material_id'].tolist(), [80])
        self.assertEqual(m['desvar_id'].tolist(), [79])

        m = {}
        model.dvmrel2.geom_check(m)
        self.assertEqual(m['material_id'].tolist(), [78])
        self.assertEqual(m['deqatn_id'].tolist(), [77])
        self.assertEqual(m['desvar_id'].tolist(), [76])
        self.assertEqual(m['dtable_label'].tolist(), ['BADM'])

        m = {}
        model.dvcrel1.geom_check(m)
        self.assertEqual(m['element_id'].tolist(), [75])
        self.assertEqual(m['desvar_id'].tolist(), [74])

        m = {}
        model.dvcrel2.geom_check(m)
        self.assertEqual(m['element_id'].tolist(), [73])
        self.assertEqual(m['deqatn_id'].tolist(), [72])
        self.assertEqual(m['desvar_id'].tolist(), [71])
        self.assertEqual(m['dtable_label'].tolist(), ['BADC'])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
