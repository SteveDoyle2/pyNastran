import os
import unittest
import numpy as np
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.cards.test.utils import save_load_deck
#from pyNastran.bdf.cards.test.utils import save_load_deck, _run_mass_properties, _run_loads, _run_hdf5


class TestVectorSuperelements(unittest.TestCase):
    def _test_superelements_1(self):
        """SEMPLN/SELOC/SEBULK test"""
        model = BDF(debug=False)
        model.add_grid(2, [0., 0., 0.])
        model.add_grid(3, [0., 0., 1.])
        model.add_grid(4, [1., 0., 0.])

        # we're going to mirror superelement 1 into superelement 2
        seid = 2
        p1 = 2
        p2 = 3
        p3 = 4
        nodes0 = [2, 3, 4]

        #  these come from seid=1 after the mirror and shift?
        nodes_seid = [10, 20, 30]
        model.add_sempln(seid, p1, p2, p3, comment='sempln')
        model.add_seloc(seid, nodes_seid, nodes0, comment='seloc')

        seid = 2
        superelement_type = 'MIRROR'
        rseid = 1
        model.add_sebulk(seid, superelement_type, rseid, comment='sebulk')

        #----------------------------------------------
        super1 = create_superelement(debug=False)
        model.superelement_models[1] = super1

        #----------------------------------------------

        model.validate()
        #model.cross_reference(
            #xref=True, xref_nodes=True, xref_elements=True, xref_nodes_with_elements=False,
            #xref_properties=True, xref_masses=True, xref_materials=True,
            #xref_loads=True, xref_constraints=True, xref_aero=True,
            #xref_sets=True, xref_optimization=True, word='')
        #model.uncross_reference()

        model.safe_cross_reference(
            xref=True, xref_nodes=True, xref_elements=True, xref_nodes_with_elements=False,
            xref_properties=True, xref_masses=True, xref_materials=True,
            xref_loads=True, xref_constraints=True, xref_aero=True,
            xref_sets=True, xref_optimization=True,
            create_superelement_geometry=True, debug=True, word='')
        os.remove('super_2.bdf')
        #save_load_deck(model, punch=True)

    def _test_superelement_2(self):
        """
        tests the following cards:
         - SEBNDRY
         - SELOAD
         - SEEXCLD
        """
        model = BDF(debug=False)
        seid_a = 101
        seid_b = 102
        ids = [10, 20]
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [0., 0., 1.])
        sebndry = model.add_sebndry(seid_a, seid_b, ids, comment='sebndry')

        lid_s0 = 1
        seid = 1
        lid_se = 1
        seload = model.add_seload(lid_s0, seid, lid_se, comment='seload')

        nodes = ids
        seexcld = model.add_seexcld(seid_a, seid_b, nodes, comment='seexcld')

        set_id = 42
        n = 43
        senqset = model.add_senqset(set_id, n, comment='senqset')
        sebndry.raw_fields()
        seload.raw_fields()
        seexcld.raw_fields()
        senqset.raw_fields()

        model.validate()

        save_load_deck(model, run_save_load_hdf5=False)

    def _test_seexclude(self):
        model = BDF(debug=False)
        seid_a = 1
        seid_b = 2
        nodes = [10, 11, 12]

        super1 = create_superelement(debug=False)
        super2 = create_superelement(debug=False)
        model.superelement_models[('SUPER', seid_a, '')] = super1
        model.superelement_models[('SUPER', seid_b, '')] = super2

        card_fields = ['SEEXCLUD', seid_a, seid_b, 11, 30]
        seexcld = model.add_card_fields(card_fields, 'SEEXCLUD', comment='',
                                        has_none=True)

        seexcld = model.add_seexcld(seid_a, seid_b, nodes, comment='seexclud')
        seexcld.raw_fields()
        model.validate()

        nelements = len(model.elements) + len(model.masses)
        nnodes = len(model.nodes) + len(model.spoints) + len(model.epoints)
        _run_mass_properties(model, nnodes, nelements, run_mass_properties=True)
        _run_loads(model, nelements, run_loads=True)
        #_run_hdf5(model, model.log, run_save_load_hdf5=True)

        model.cross_reference()
        model.uncross_reference()
        model.safe_cross_reference()

        #save_load_deck(model, run_save_load_hdf5=False)

    def _test_superelement_setree(self):
        """tests the SETREE"""
        model = BDF(debug=False)
        super1 = create_superelement(debug=True)
        super2 = create_superelement(debug=True)
        model.superelement_models[101] = super1
        model.superelement_models[102] = super2

        seid = 100
        seids = [101, 102]
        setree = model.add_setree(seid, seids, comment='setree')
        setree.raw_fields()
        model.validate()
        #TODO: enable this...fix error
        #save_load_deck(model, run_test_bdf=False, run_save_load_hdf5=False)

    def test_super_sets(self):
        model = BDF(debug=False, log=None, mode='msc')
        model.add_aset([1, 2, 3], '456', comment='aset')
        model.add_aset1([1, 2, 3], '123', comment='aset1')

        model.add_bset([3, 4], '456', comment='bset')
        model.add_bset1([3, 4], '123', comment='bset1')

        model.add_cset([5, 6], '456', comment='cset')
        model.add_cset1([5, 6], '123', comment='cset1')

        model.add_omit([7, 8], '456', comment='omit')
        model.add_omit1([7, 8], '123', comment='omit1')

        model.add_sebset(103, [5, 6], '456', comment='sebset')
        model.add_sebset1(103, [5, 6], '123', comment='sebset1')
        model.add_secset(103, [5, 6], '456', comment='secset')
        model.add_secset1(103, [5, 6], '123', comment='secset1')

        model.add_seqset(103, [5, 6], '456', comment='seqset')
        model.add_seqset1(103, [5, 6], '123', comment='seqset1')

        model.add_release(103, '123', [5, 6], comment='release')

        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [0., 0., 0.])
        model.add_grid(3, [0., 0., 0.])
        model.add_grid(4, [0., 0., 0.])
        model.add_grid(5, [0., 0., 0.])
        model.add_grid(6, [0., 0., 0.])
        model.add_grid(7, [0., 0., 0.])
        model.add_grid(8, [0., 0., 0.])
        save_load_deck(model)

    def test_all_superelement_cards(self):
        """Tests all 13 vectorized superelement cards in bdfv/cards/superelements.py."""
        model = BDF(debug=False)
        for nid in [1, 2, 3, 4, 5, 6, 10, 20, 30]:
            model.add_grid(nid, [float(nid), 0., 0.])

        # 1. SETREE: add (int & list+THRU) + add_card (THRU)
        model.setree.add(100, 101)
        model.setree.add(200, [201, 'THRU', 203])
        model.add_card(['SETREE', '300', '301', 'THRU', '302'], 'SETREE')

        # 2. SENQSET: add + add_card (default & explicit n)
        model.senqset.add(10, 5)
        model.add_card(['SENQSET', '20', '12'], 'SENQSET')
        model.add_card(['SENQSET', '30'], 'SENQSET')

        # 3. SEBULK: add + add_card (with and without unitno)
        model.sebulk.add(10, 'PRIMARY', rseid=0, method='AUTO', tol=1e-4, loc='YES', unitno=0)
        model.add_card(['SEBULK', '20', 'MIRROR', '10', 'MANUAL', '1e-3', 'NO', '50'], 'SEBULK')

        # 4. SEBNDRY: add (int & list) + add_card (numeric seid_b & 'ALL' & blank)
        model.sebndry.add(10, 20, 1)
        model.sebndry.add(11, -1, [2, 3])
        model.add_card(['SEBNDRY', '12', 'ALL', '1', 'THRU', '3'], 'SEBNDRY')
        model.add_card(['SEBNDRY', '13', '20', '4', '5'], 'SEBNDRY')

        # 5. SECONCT: add (default None & explicit nodes) + add_card (with pairs on continuation)
        model.seconct.add(10, 20)
        model.seconct.add(11, 21, tol=1e-4, loc='NO', nodes_a=[1, 2], nodes_b=[3, 4])
        model.add_card(['SECONCT', '12', '22', '1e-3', 'YES', '', '', '', '', '1', '4', '2', '5'], 'SECONCT')

        # 6. SEELT: add (int & list) + add_card (THRU)
        model.seelt.add(10, 100)
        model.seelt.add(20, [101, 102])
        model.add_card(['SEELT', '30', '200', 'THRU', '202'], 'SEELT')

        # 7. SELOC: add + add_card
        model.seloc.add(10, [10, 20, 30], [1, 2, 3])
        model.add_card(['SELOC', '20', '10', '20', '30', '4', '5', '6'], 'SELOC')

        # 8. SEMPLN: add + add_card
        model.sempln.add(10, [1, 2, 3])
        model.add_card(['SEMPLN', '20', 'PLANE', '4', '5', '6'], 'SEMPLN')

        # 9. SELABEL: add + add_card (with blank field between label parts)
        model.selabel.add(10, 'WING_LEFT')
        model.add_card(['SELABEL', '20', 'FUSELAGE', None, 'AFT'], 'SELABEL')

        # 10. SEEXCLD: add (int & list) + add_card ('ALL' & numeric)
        model.seexcld.add(10, 20, 1)
        model.seexcld.add(11, -1, [2, 3])
        model.add_card(['SEEXCLD', '12', 'ALL', '1', 'THRU', '2'], 'SEEXCLD')
        model.add_card(['SEEXCLD', '13', '20', '3', '4'], 'SEEXCLD')

        # 11. CSUPER: add (int & list) + add_card (THRU)
        model.csuper.add(10, 0, 1)
        model.csuper.add(20, 1, [2, 3])
        model.add_card(['CSUPER', '30', '2', '4', 'THRU', '6'], 'CSUPER')

        # 12. CSUPEXT: add (int & list) + add_card (THRU)
        model.csupext.add(10, 1)
        model.csupext.add(20, [2, 3])
        model.add_card(['CSUPEXT', '30', '4', 'THRU', '6'], 'CSUPEXT')

        # 13. SELOAD: add + add_card
        model.seload.add(1, 10, 101)
        model.add_card(['SELOAD', '2', '20', '202'], 'SELOAD')

        model.setup()

        cards = [
            model.setree, model.senqset, model.sebulk, model.sebndry,
            model.seconct, model.seelt, model.seloc, model.sempln,
            model.selabel, model.seexcld, model.csuper, model.csupext,
            model.seload,
        ]
        for card in cards:
            with self.subTest(card=card.type):
                self.assertGreaterEqual(card.n, 2)
                self.assertGreater(card.max_id, 0)

                # Slicing
                sliced = card.slice_card_by_index(np.array([0, 1]))
                self.assertEqual(sliced.n, 2)

                # set_used and geom_check
                used_dict = {'node_id': [], 'element_id': []}
                card.set_used(used_dict)
                missing = {}
                card.geom_check(missing)

                # write (size=8 and size=16)
                out8 = card.write(size=8)
                self.assertIn(card.type, out8)
                out16 = card.write(size=16)
                self.assertIn(card.type, out16)

        # Exercise _save append path on every card by adding one more record and re-parsing
        model.setree.add(400, [401])
        model.senqset.add(40, 2)
        model.sebulk.add(40, 'PRIMARY')
        model.sebndry.add(40, 50, [1])
        model.seconct.add(40, 50, nodes_a=[1], nodes_b=[2])
        model.seelt.add(40, [300])
        model.seloc.add(40, [10, 20, 30], [1, 2, 3])
        model.sempln.add(40, [1, 2, 3])
        model.selabel.add(40, 'TAIL')
        model.seexcld.add(40, 50, [1])
        model.csuper.add(40, 0, [1])
        model.csupext.add(40, [1])
        model.seload.add(4, 40, 404)
        for card in cards:
            n_before = card.n
            card.parse_cards()
            self.assertEqual(card.n, n_before)  # n was incremented in add()
            self.assertEqual(len(card.cards), 0)

        # Round-trip save and reload through BDF text
        save_load_deck(model, run_save_load_hdf5=False, run_renumber=False, run_mass_properties=False, run_loads=False)

def create_superelement(debug=False) -> BDF:
    """creates a simple bar model"""
    super_element = BDF(debug=debug)
    super_element.add_grid(10, [0., 0., 0.])
    super_element.add_grid(20, [0., 0., 1.])
    super_element.add_grid(30, [1., 0., 0.])

    super_element.add_grid(11, [1., 1., 0.])
    super_element.add_grid(12, [2., 2., 0.])

    x = [0., 0., 1.]
    g0 = None
    super_element.add_cbar(100, 1000, [11, 12], x, g0)
    super_element.add_pbarl(1000, 2000, 'ROD', [1.,])
    super_element.add_mat1(2000, 3.0e7, None, 0.3)
    return super_element


if __name__ == '__main__':   # pragma: no cover
    np.seterr(all=True)
    unittest.main()
