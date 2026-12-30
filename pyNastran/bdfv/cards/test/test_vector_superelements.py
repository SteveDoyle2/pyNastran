import io
import os
import unittest
import numpy as np
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.to_bdf import bdf_to_bdfv, bdfv_to_bdf
from pyNastran.bdfv.mesh_utils.bdf_renumber import superelement_renumber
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

    def test_superelement_add_methods(self):
        """Tests all model.add_* superelement methods and SEEXCLUD alias in bdfv."""
        model = BDF(debug=False)
        for nid in [1, 2, 3, 4, 5, 6, 10, 20, 30]:
            model.add_grid(nid, [float(nid), 0., 0.])
        model.add_conrod(100, 1, [1, 2], A=1.0)
        model.add_mat1(1, 3.0e7, None, 0.3, rho=0.1)

        model.add_setree(0, [10, 20], comment='setree')
        model.add_senqset(10, 5, comment='senqset')
        model.add_sebulk(10, 'PRIMARY', 0, comment='sebulk')
        model.add_sebulk(20, 'MIRROR', 10, method='AUTO', tol=1e-4, loc='YES', unitno=None)
        model.add_sebndry(10, 20, [1, 2], comment='sebndry')
        model.add_seconct(10, 20, tol=1e-4, loc='YES', nodes_a=[1, 2], nodes_b=[3, 4], comment='seconct')
        model.add_seelt(10, [100], comment='seelt')
        model.add_seloc(20, [10, 20, 30], [1, 2, 3], comment='seloc')
        model.add_sempln(20, 1, 2, 3, comment='sempln')
        model.add_selabel(10, 'WING', comment='selabel')
        model.add_seexcld(10, 20, [5, 6], comment='seexcld')
        model.add_card(['SEEXCLUD', '10', '20', '3', '4'], 'SEEXCLUD')
        model.add_csuper(10, 0, [1, 2], comment='csuper')
        model.add_csupext(10, [3, 4], comment='csupext')
        model.add_seload(100, 10, 10, comment='seload')

        model.setup()
        self.assertEqual(model.setree.n, 1)
        self.assertEqual(model.senqset.n, 1)
        self.assertEqual(model.sebulk.n, 2)
        self.assertEqual(model.sebndry.n, 1)
        self.assertEqual(model.seconct.n, 1)
        self.assertEqual(model.seelt.n, 1)
        self.assertEqual(model.seloc.n, 1)
        self.assertEqual(model.sempln.n, 1)
        self.assertEqual(model.selabel.n, 1)
        self.assertEqual(model.seexcld.n, 2)
        self.assertEqual(model.csuper.n, 1)
        self.assertEqual(model.csupext.n, 1)
        self.assertEqual(model.seload.n, 1)
        save_load_deck(model, run_save_load_hdf5=False, run_renumber=False,
                       run_mass_properties=False, run_loads=False)

    def test_superelement_parent_defined_entities(self):
        """Superelement in bdfv referencing GRID, CORD2R, PSHELL, and MAT1 defined in parent."""
        cord_str = print_card_8(['CORD2R', 10, 0, 0., 0., 0., 0., 0., 1., 1., 0., 0.])
        deck = f'''SOL 101
CEND
SUPER = ALL
BEGIN BULK
GRID, 1, 0, 0., 0., 0.
GRID, 2, 0, 1., 0., 0.
{cord_str}PSHELL, 1, 1, 0.1
MAT1, 1, 3.e7, , 0.3, 0.2
BEGIN SUPER=10
GRID, 3, 10, 1., 1., 0.
GRID, 4, 10, 0., 1., 0.
CQUAD4, 100, 1, 1, 2, 3, 4
ENDDATA
'''
        model = BDF(debug=False)
        model.read_bdf(io.StringIO(deck), xref=True)
        se = model.superelement_models[('SUPER', 10, '')]
        # setup() must have parsed the superelement sub-model automatically
        np.testing.assert_array_equal(se.grid.node_id, [3, 4])
        np.testing.assert_array_equal(se.cquad4.element_id, [100])

        # geom_check on CQUAD4 must find parent GRIDs 1, 2 and parent PSHELL 1
        missing = {}
        se.cquad4.geom_check(missing)
        self.assertEqual(missing, {})

        # Round-trip preserves parent vs child separation
        buf = io.StringIO()
        model.write_bdf(buf, close=False)
        buf.seek(0)
        model2 = BDF(debug=False)
        model2.read_bdf(buf, xref=True)
        se2 = model2.superelement_models[('SUPER', 10, '')]
        np.testing.assert_array_equal(se2.grid.node_id, [3, 4])
        self.assertEqual(se2.pshell.n, 0)

    def test_superelement_part_plate_assembly_and_conversion(self):
        """Code-generated multi-PART 2D plate assembly, write sizes, renumber, and bdf<->bdfv conversion."""
        model = BDF(debug=False)
        model.sol = 101
        model.punch = False

        # Residual (SE 0): 2x1 plate at x in [0, 2], y in [0, 1]
        _populate_plate_mesh_vec(model, nx=2, ny=1, x0=0.0, y0=0.0,
                                 nid_offset=0, eid_offset=0, pid=1, mid=1,
                                 thickness=0.1, rho=0.1)

        # PART SE 10 (labeled): 2x1 plate at x in [2, 4], y in [0, 1] with overlapping local IDs
        se10 = BDF(debug=False)
        _populate_plate_mesh_vec(se10, nx=2, ny=1, x0=2.0, y0=0.0,
                                 nid_offset=0, eid_offset=0, pid=10, mid=10,
                                 thickness=0.2, rho=0.1)
        model.superelement_models[('SUPER', 10, 'WING_IN')] = se10

        # PART SE 20 (labeled): 2x2 plate at x in [4, 6], y in [0, 2]
        se20 = BDF(debug=False)
        _populate_plate_mesh_vec(se20, nx=2, ny=2, x0=4.0, y0=0.0,
                                 nid_offset=100, eid_offset=100, pid=20, mid=20,
                                 thickness=0.1, rho=0.1)
        model.superelement_models[('SUPER', 20, 'WING_OUT')] = se20

        model.add_seconct(0, 10, tol=1e-4, loc='YES', nodes_a=[3, 6], nodes_b=[1, 4])
        model.add_seconct(10, 20, tol=1e-4, loc='YES', nodes_a=[3, 6], nodes_b=[101, 104])
        model.add_sebndry(10, 20, [3, 6])
        model.add_seexcld(10, 20, [1, 4])
        model.add_setree(0, [10])
        model.add_setree(10, [20])
        model.add_sebulk(10, 'PRIMARY', 0)
        model.add_sebulk(20, 'PRIMARY', 0)
        model.add_sebulk(30, 'EXTOP2', 0, unitno=21)
        model.add_sebulk(40, 'EXTOP4', 0, unitno=31)
        model.add_sebulk(50, 'EXTPCH', 0, unitno=41)
        model.add_sebulk(60, 'EXTDMIG', 0)
        model.add_selabel(10, 'WING_IN')
        model.add_selabel(20, 'WING_OUT')
        model.add_seload(100, 10, 10)
        model.add_seelt(20, [101, 102, 103, 104])

        model.setup()

        # Verify zero missing nodes/elements in superelement geom_check
        for card in (model.seconct, model.sebndry, model.seexcld, model.seelt):
            missing = {}
            card.geom_check(missing)
            self.assertEqual(missing, {}, f'{card.type} reported missing={missing}')

        # Verify analytical mass on residual and each self-contained PART
        self.assertAlmostEqual(float(model.mass_sum()), 2.0 * 0.1 * 0.1, places=6)
        self.assertAlmostEqual(float(se10.mass_sum()), 2.0 * 0.2 * 0.1, places=6)
        self.assertAlmostEqual(float(se20.mass_sum()), 4.0 * 0.1 * 0.1, places=6)

        # Round-trip across size=8, size=16, and is_double=True
        for size, is_double in [(8, False), (16, False), (16, True)]:
            buf = io.StringIO()
            model.write_bdf(buf, size=size, is_double=is_double, close=False)
            buf.seek(0)
            model2 = BDF(debug=False)
            model2.read_bdf(buf, xref=True)
            self.assertEqual(len(model2.superelement_models), 2)
            self.assertIn(('SUPER', 10, 'WING_IN'), model2.superelement_models)
            self.assertIn(('SUPER', 20, 'WING_OUT'), model2.superelement_models)
            self.assertEqual(len(model2.superelement_models[('SUPER', 10, 'WING_IN')].grid.node_id), 6)
            self.assertEqual(len(model2.superelement_models[('SUPER', 20, 'WING_OUT')].grid.node_id), 9)

        # bdfv -> bdf -> bdfv conversion round-trip with superelement_models
        bdf_old = bdfv_to_bdf(model)
        self.assertIn(('SUPER', 10, 'WING_IN'), bdf_old.superelement_models)
        self.assertIn(('SUPER', 20, 'WING_OUT'), bdf_old.superelement_models)
        bdf_back = bdf_to_bdfv(bdf_old)
        self.assertIn(('SUPER', 10, 'WING_IN'), bdf_back.superelement_models)
        self.assertIn(('SUPER', 20, 'WING_OUT'), bdf_back.superelement_models)
        self.assertEqual(len(bdf_back.superelement_models[('SUPER', 10, 'WING_IN')].grid.node_id), 6)

        # superelement_renumber on the assembled model
        superelement_renumber(model, None)
        self.assertEqual(len(model.superelement_models), 2)

    def test_superelement_main_bulk_seset_and_cms(self):
        """Code-generated cantilever mesh with SESET, SETREE, SEUSET1, SEQSET1, SPOINT, and EXTSEOUT."""
        lines = [
            'SOL 103\n',
            'CEND\n',
            'EXTSEOUT(STIFF,MASS,ASMBULK,EXTID=10,DMIGOP2=21)\n',
            'SUBCASE 1\n',
            '  SUPER = 10, 1\n',
            '  METHOD = 100\n',
            'SUBCASE 2\n',
            '  SUPER = 0\n',
            '  METHOD = 200\n',
            'BEGIN BULK\n',
        ]
        for i in range(1, 6):
            lines.append(print_card_8(['GRID', i, 0, float(i - 1), 0.0, 0.0]))
        for i in range(1, 5):
            lines.append(print_card_8(['CBAR', i, 1, i, i + 1, 0.0, 0.0, 1.0]))
        lines.append(print_card_8(['PBARL', 1, 1, None, 'ROD', None, None, None, None, 0.5]))
        lines.append(print_card_8(['MAT1', 1, 3.0e7, None, 0.3, 0.1]))
        lines.append('SPOINT, 1001, THRU, 1005\n')
        lines.append('SESET, 10, 1, 2\n')
        lines.append('SESET, 20, 3\n')
        lines.append('SETREE, 0, 10\n')
        lines.append('SETREE, 10, 20\n')
        lines.append('SENQSET, 10, 5\n')
        lines.append('SEQSET1, 10, 0, 1001, THRU, 1005\n')
        lines.append('SEBSET1, 10, 123456, 3\n')
        lines.append('SECSET1, 10, 123, 4\n')
        lines.append('SEUSET1, 10, U1, 123, 4, 5\n')
        lines.append('RELEASE, 10, 456, 3\n')
        lines.append('EIGRL, 100, , , 5\n')
        lines.append('EIGRL, 200, , , 5\n')
        lines.append('ENDDATA\n')

        model = BDF(debug=False)
        model.read_bdf(io.StringIO(''.join(lines)), xref=True)
        self.assertEqual(model.seset.n, 2)
        self.assertEqual(model.seuset.n, 2)
        self.assertEqual(len(model.seqset.node_id), 5)

        # SEQSET1 referencing SPOINTs must have zero missing nodes
        missing = {}
        model.seqset.geom_check(missing)
        self.assertEqual(missing, {})

        buf = io.StringIO()
        model.write_bdf(buf, close=False)
        buf.seek(0)
        model2 = BDF(debug=False)
        model2.read_bdf(buf, xref=True)
        self.assertEqual(model2.seset.n, 2)
        self.assertEqual(model2.seuset.n, 2)


def _populate_plate_mesh_vec(model: BDF, nx: int, ny: int,
                             x0: float=0.0, y0: float=0.0,
                             nid_offset: int=0, eid_offset: int=0,
                             pid: int=1, mid: int=1,
                             thickness: float=0.1, rho: float=0.1) -> None:
    """Code-generates an nx-by-ny unit-spacing CQUAD4 plate mesh on a bdfv model."""
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            nid = nid_offset + iy * (nx + 1) + ix + 1
            model.add_grid(nid, [x0 + float(ix), y0 + float(iy), 0.0])
    eid = eid_offset
    for iy in range(ny):
        for ix in range(nx):
            eid += 1
            n1 = nid_offset + iy * (nx + 1) + ix + 1
            n2 = n1 + 1
            n3 = n2 + (nx + 1)
            n4 = n1 + (nx + 1)
            model.add_cquad4(eid, pid, [n1, n2, n3, n4])
    model.add_pshell(pid, mid1=mid, t=thickness)
    model.add_mat1(mid, 3.0e7, None, 0.3, rho=rho)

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
