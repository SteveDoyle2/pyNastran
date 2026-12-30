import io
import os
from pathlib import Path
import unittest
import numpy as np
import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.mesh_utils.mass_properties import mass_properties
from pyNastran.bdf.cards.test.utils import save_load_deck, _run_mass_properties, _run_loads, _run_hdf5

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'


class TestSuperelements(unittest.TestCase):

    def test_seconct(self):
        model = BDF(debug=None)
        model.sol = 103

        super_a = BDF(debug=None)
        super_a.add_grid(11, [1., 0., 0.])
        super_a.add_grid(12, [2., 0., 0.])
        super_a.add_grid(13, [3., 0., 0.])

        super_a.add_grid(101, [1., 0., 0.])
        super_a.add_grid(102, [2., 0., 0.])
        super_a.add_grid(103, [3., 0., 0.])
        seid_a = 10
        seid_b = 10
        model.superelement_models[('SUPER', 10, '')] = super_a

        tol = 0.1
        loc = 'NO'
        nodes_a = [11, 12, 13]
        nodes_b = [101, 102, 103]

        seconct = model.add_seconct(
            seid_a, seid_b,
            nodes_a, nodes_b,
            tol=tol, loc=loc, comment='seconct')
        seconct.raw_fields()
        model.cross_reference()
        save_load_deck(model, punch=False)

    def test_seelt(self):
        model = BDF(debug=None)
        model.sol = 101

        super_a = BDF(debug=None)
        model.superelement_models[('SUPER', 10, '')] = super_a

        seid = 10
        eids = [4, 5]
        seelt = super_a.add_seelt(seid, eids, comment='seelt')
        super_a.add_grid(11, [1., 0., 0.])
        super_a.add_grid(12, [2., 0., 0.])
        super_a.add_grid(13, [3., 0., 0.])
        super_a.add_conrod(4, 100, [11, 12], A=1.0)
        super_a.add_conrod(5, 100, [12, 13], A=1.0)
        super_a.add_mat1(100, 3.0e7, None, 0.3)
        seelt.raw_fields()
        model.cross_reference()
        save_load_deck(model, punch=False)

    def test_setree(self):
        model = BDF(debug=None)
        model.sol = 101

        seid_a = 10
        seid_b = seid_a + 1
        super_a = BDF(debug=None)
        super_b = BDF(debug=None)
        super_a.add_grid(11, [1., 0., 0.])
        super_b.add_grid(21, [1., 0., 0.])
        model.superelement_models[('SUPER', seid_a, '')] = super_a
        model.superelement_models[('SUPER', seid_b, '')] = super_b

        seid_c = 50
        seids = [seid_a, seid_b]
        setree = model.add_setree(seid_c, seids, comment='')
        setree.raw_fields()
        model.cross_reference()
        save_load_deck(model, punch=False)

    def test_release(self):
        model = BDF(debug=None)
        comp = '3'
        psid = 42
        nodes = [11, 12, 13]

        label = 'CAT'
        comment = 'release'
        for seid in [10, 11]:
            release = model.add_release(seid, comp, nodes, comment=comment)
            csuper = model.add_csuper(
                seid, psid, nodes,
                comment=comment)
            csupext = model.add_csupext(seid, nodes, comment=comment)
            selabel = model.add_selabel(seid, label, comment=comment)
            comment = ''

        comps = ['1', '3', '6']
        sesup = model.add_sesup(nodes, comps, comment='sesup')

        model.add_grid(11, [1., 0., 0.])
        model.add_grid(12, [2., 0., 0.])
        model.add_grid(13, [3., 0., 0.])
        release.raw_fields()
        csuper.raw_fields()
        csupext.raw_fields()
        selabel.raw_fields()
        sesup.raw_fields()
        model.cross_reference()
        save_load_deck(model)

    def _test_superelements_pch(self):
        model = BDF(mode='nx')
        model.is_superelements = True
        bdf_filename = MODEL_PATH / 'bugs' / 'outboard_op4asmblk.pch'
        model.read_bdf(bdf_filename, punch=True)
        model.sol = 103
        save_load_deck(model)

    def test_superelements_1(self):
        """SEMPLN/SELOC/SEBULK test"""
        model = BDF(debug=False)
        model.sol = 103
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
        # external superelement from an EXTSEOUT(MATOP4=31) OP4 (NX)
        model.add_sebulk(3, 'EXTOP4', 0, unitno=31, comment='sebulk extop4')

        #----------------------------------------------
        super1, super1_key = create_superelement(1, debug=False)
        model.superelement_models[super1_key] = super1

        #----------------------------------------------

        model.validate()
        #model.cross_reference(
            #xref=True, xref_nodes=True, xref_elements=True, xref_nodes_with_elements=False,
            #xref_properties=True, xref_masses=True, xref_materials=True,
            #xref_loads=True, xref_constraints=True, xref_aero=True,
            #xref_sets=True, xref_optimization=True, word='')
        #model.uncross_reference()

        assert len(model.superelement_models) == 1, model.superelement_models
        model.safe_cross_reference(
            xref=True, xref_nodes=True, xref_elements=True, xref_nodes_with_elements=False,
            xref_properties=True, xref_masses=True, xref_materials=True,
            xref_loads=True, xref_constraints=True, xref_aero=True,
            xref_sets=True, xref_optimization=True,
            create_superelement_geometry=True, debug=True, word='')
        model.uncross_reference()
        model.cross_reference()
        os.remove('super_2.bdf')
        save_load_deck(model, punch=False)

    def test_superelement_2(self):
        """
        tests the following cards:
         - SEBNDRY
         - SELOAD
         - SEEXCLD
        """
        model = BDF(debug=None)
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

    def test_seexclude(self):
        model = BDF(debug=None)
        model.sol = 103
        seid_a = 1
        seid_b = 2
        nodes = [10, 11, 12]

        super1, super1_key = create_superelement(seid_a, debug=False)
        super2, super2_key = create_superelement(seid_b, debug=False)
        model.superelement_models[super1_key] = super1
        model.superelement_models[super2_key] = super2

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
        save_load_deck(model, run_save_load_hdf5=False, punch=False)

    def test_superelement_setree(self):
        """tests the SETREE"""
        model = BDF(debug=False)
        model.sol = 101
        super1, super1_key = create_superelement(101, debug=True)
        super2, super2_key = create_superelement(102, debug=True)
        model.superelement_models[super1_key] = super1
        model.superelement_models[super2_key] = super2

        seid = 100
        seids = [101, 102]
        setree = model.add_setree(seid, seids, comment='setree')
        setree.raw_fields()
        model.validate()
        save_load_deck(model, punch=False)

    def test_super_sets(self):
        model = BDF(debug=False, log=None, mode='msc')
        model.add_aset([1, 2, 3], '456', comment='aset')
        model.add_aset1([1, 2, 3], '123', comment='aset1')

        model.add_bset([3, 4], '456', comment='bset')
        model.add_bset1([3, 4], '123', comment='bset1')

        model.add_cset([5, 6], '456', comment='cset')
        model.add_cset1([5, 6], '123', comment='cset1')

        #model.add_omit([7, 8], '456', comment='aset')
        model.add_omit1([7, 8], '123', comment='omit1')

        model.add_sebset(103, [5, 6], '456', comment='sebset')
        model.add_sebset1(103, [5, 6], '123', comment='sebset1')
        model.add_secset(103, [5, 6], '456', comment='secset')
        model.add_secset1(103, [5, 6], '123', comment='secset1')

        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [0., 0., 0.])
        model.add_grid(3, [0., 0., 0.])
        model.add_grid(4, [0., 0., 0.])
        model.add_grid(5, [0., 0., 0.])
        model.add_grid(6, [0., 0., 0.])
        model.add_grid(7, [0., 0., 0.])
        model.add_grid(8, [0., 0., 0.])
        save_load_deck(model)

    def test_superelement_parent_defined_entities(self):
        """Superelement referencing GRID, CORD2R, PSHELL, and MAT1 defined in parent."""
        cord_str = print_card_8(['CORD2R', 10, 0, 0., 0., 0., 0., 0., 1., 1., 0., 0.])
        deck = f'''SOL 101
CEND
SUPER = ALL
LOAD = 1
SPC = 1
BEGIN BULK
GRID, 1, 0, 0., 0., 0.
GRID, 2, 0, 1., 0., 0.
GRID, 5, 0, 99., 99., 99.
{cord_str}PSHELL, 1, 1, 0.1
MAT1, 1, 3.e7, , 0.3, 0.2
SPC1, 1, 123456, 1, 2
FORCE, 1, 2, 0, 100., 0., 1., 0.
BEGIN SUPER=10
$ Node 5 is redefined locally and must take precedence over parent GRID 5
GRID, 3, 10, 1., 1., 0.
GRID, 4, 10, 0., 1., 0.
GRID, 5, 10, 0., 2., 0.
GRID, 6, 10, 1., 2., 0.
$ CQUAD4 100 uses parent GRIDs 1, 2 and parent PSHELL 1 / MAT1 1
CQUAD4, 100, 1, 1, 2, 3, 4
$ CQUAD4 101 uses local GRID 5 (not parent GRID 5 at 99,99,99)
CQUAD4, 101, 1, 4, 3, 6, 5
ENDDATA
'''
        model = BDF(debug=False)
        model.read_bdf(io.StringIO(deck), xref=True)
        se = model.superelement_models[('SUPER', 10, '')]
        # Local GRID 5 must shadow parent GRID 5
        np.testing.assert_allclose(se.nodes[5].get_position(), [0., 2., 0.])
        # Two unit-area quads (area=1 each, t=0.1, rho=0.2 -> mass=0.04)
        mass, cg, _inertia = mass_properties(se)
        self.assertAlmostEqual(mass, 0.04, places=6)
        np.testing.assert_allclose(cg, [0.5, 1.0, 0.0], atol=1e-6)

        # Round-trip write must NOT duplicate parent GRIDs into BEGIN SUPER=10
        buf = io.StringIO()
        model.write_bdf(buf, close=False)
        buf.seek(0)
        model2 = BDF(debug=False)
        model2.read_bdf(buf, xref=True)
        se2 = model2.superelement_models[('SUPER', 10, '')]
        self.assertEqual(sorted(se2.nodes.keys()), [3, 4, 5, 6])
        self.assertEqual(len(se2.properties), 0)
        self.assertEqual(len(se2.materials), 0)
        mass2, _cg2, _i2 = mass_properties(se2)
        self.assertAlmostEqual(mass2, 0.04, places=6)

        # safe_cross_reference must also resolve parent entities cleanly
        model3 = BDF(debug=False)
        model3.read_bdf(io.StringIO(deck), xref=False)
        model3.safe_cross_reference()
        se3 = model3.superelement_models[('SUPER', 10, '')]
        mass3, _cg3, _i3 = mass_properties(se3)
        self.assertAlmostEqual(mass3, 0.04, places=6)

    def test_superelement_part_plate_assembly(self):
        """Code-generated multi-PART 2D plate assembly with multilevel SETREE and connections."""
        model = BDF(debug=False)
        model.sol = 101

        # Residual (SE 0): 2x1 plate at x in [0, 2], y in [0, 1]
        _populate_plate_mesh(model, nx=2, ny=1, x0=0.0, y0=0.0,
                             nid_offset=0, eid_offset=0, pid=1, mid=1,
                             thickness=0.1, rho=0.1)

        # PART SE 10 (labeled): 2x1 plate at x in [2, 4], y in [0, 1]
        # Uses overlapping local IDs (1..6) to test independent PART namespaces
        se10 = BDF(debug=False)
        _populate_plate_mesh(se10, nx=2, ny=1, x0=2.0, y0=0.0,
                             nid_offset=0, eid_offset=0, pid=10, mid=10,
                             thickness=0.2, rho=0.1)
        model.superelement_models[('SUPER', 10, 'WING_IN')] = se10

        # PART SE 20 (labeled): 3x3 plate at x in [4, 7], y in [0, 3] (>7 elements for multi-line SEELT)
        se20 = BDF(debug=False)
        _populate_plate_mesh(se20, nx=3, ny=3, x0=4.0, y0=0.0,
                             nid_offset=100, eid_offset=100, pid=20, mid=20,
                             thickness=0.1, rho=0.1)
        model.superelement_models[('SUPER', 20, 'WING_OUT')] = se20

        # Connections: SE 0 -> SE 10, SE 10 -> SE 20
        model.add_seconct(0, 10, [3, 6], [1, 4], tol=1e-4, loc='YES')
        model.add_seconct(10, 20, [3, 6], [101, 105], tol=1e-4, loc='YES')
        model.add_sebndry(10, 20, [3, 6])
        model.add_sebndry(20, 'ALL', [101, 105])
        model.add_seexcld(10, 20, [1, 4])
        model.add_card_fields(['SEEXCLUD', 20, 'ALL', 112, 116], 'SEEXCLUD', has_none=True)
        model.add_setree(0, [10])
        model.add_setree(10, [20])
        model.add_selabel(10, 'WING_IN')
        model.add_selabel(20, 'WING_OUT')
        seload = model.add_seload(100, 10, 10)
        self.assertEqual(seload.type, 'SELOAD')

        # Multi-line SEELT (>7 element IDs) inside SE 20
        se20.add_card(['SEELT', '20', '101', '102', '103', '104', '105', '106', '107', '108', '109'], 'SEELT')
        # RELEASE with blank field on continuation
        model.add_card(['RELEASE', '10', '456', '3', None, '6'], 'RELEASE')

        model.validate()
        model.cross_reference()
        self.assertAlmostEqual(mass_properties(model)[0], 2.0 * 0.1 * 0.1, places=6)
        self.assertAlmostEqual(mass_properties(se10)[0], 2.0 * 0.2 * 0.1, places=6)
        self.assertAlmostEqual(mass_properties(se20)[0], 9.0 * 0.1 * 0.1, places=6)

        model.uncross_reference()
        model.safe_cross_reference()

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

    def test_superelement_repeat_mirror_and_external(self):
        """Code-generated PART repeated (REPEAT+SELOC), mirrored (MIRROR+SEMPLN), and external SEBULK types."""
        model = BDF(debug=False)
        model.sol = 103
        # Reference points in residual for SELOC and SEMPLN
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [0., 0., 1.])
        model.add_grid(3, [1., 0., 0.])
        model.add_grid(11, [5., 0., 0.])
        model.add_grid(12, [5., 0., 1.])
        model.add_grid(13, [6., 0., 0.])

        se10 = BDF(debug=False)
        _populate_plate_mesh(se10, nx=2, ny=1, x0=0.0, y0=0.0,
                             nid_offset=100, eid_offset=100, pid=10, mid=10,
                             thickness=0.1, rho=0.1)
        se10.add_grid(199, [0., 0., 1.])
        model.superelement_models[('SUPER', 10, '')] = se10

        # REPEAT SE 10 -> SE 20
        model.add_sebulk(20, 'REPEAT', 10, method='AUTO', tol=1e-4, loc='YES')
        model.add_seloc(20, [101, 199, 102], [11, 12, 13])

        # MIRROR SE 10 -> SE 30
        model.add_sebulk(30, 'MIRROR', 10, method='AUTO', tol=1e-4, loc='YES')
        model.add_sempln(30, 1, 2, 3)
        model.add_seloc(30, [101, 199, 102], [1, 2, 3])

        # External and primary SEBULK variants
        model.add_sebulk(10, 'PRIMARY', 0)
        model.add_sebulk(40, 'EXTOP2', 0, unitno=21)
        model.add_sebulk(50, 'EXTOP4', 0, unitno=31)
        model.add_sebulk(60, 'EXTPCH', 0, unitno=41)
        model.add_sebulk(70, 'EXTDMIG', 0)

        model.validate()
        # Standard cross_reference resolves REPEAT/MIRROR SELOC via rseid
        model.cross_reference()
        model.uncross_reference()

        # safe_cross_reference with geometry creation builds SE 20 and SE 30
        try:
            model.safe_cross_reference(create_superelement_geometry=True)
            self.assertIn(('SUPER', 20, ''), model.superelement_models)
            self.assertIn(('SUPER', 30, ''), model.superelement_models)
        finally:
            for fname in ('super_20.bdf', 'super_30.bdf'):
                if os.path.exists(fname):
                    os.remove(fname)

    def test_superelement_main_bulk_seset_and_cms(self):
        """Code-generated cantilever mesh partitioned via SESET with CMS cards and Case Control."""
        deck = '''SOL 103
CEND
EXTSEOUT(STIFF,MASS,ASMBULK,EXTID=10,DMIGOP2=21)
SUBCASE 1
  SUPER = 10, 1
  METHOD = 100
SUBCASE 2
  SUPER = 0
  METHOD = 200
BEGIN BULK
'''
        lines = [deck]
        # 4-element cantilever bar mesh along X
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
        lines.append('SESUP, 5, 123456\n')
        lines.append('RELEASE, 10, 456, 3\n')
        lines.append('EIGRL, 100, , , 5\n')
        lines.append('EIGRL, 200, , , 5\n')
        lines.append('ENDDATA\n')

        model = BDF(debug=False)
        model.read_bdf(io.StringIO(''.join(lines)), xref=True)
        model.validate()
        self.assertIn(10, model.se_sets)
        self.assertIn(20, model.se_sets)
        save_load_deck(model, punch=False, run_save_load_hdf5=False)

    def test_superelement_begin_syntax_variants(self):
        """Tests BEGIN BULK SUPER=i, BEGIN SUPER = i, and BEGIN SUPER=i LABEL=... parsing."""
        deck = '''SOL 101
CEND
BEGIN BULK
GRID, 1, 0, 0., 0., 0.
BEGIN BULK SUPER=10
GRID, 101, 0, 1., 0., 0.
BEGIN SUPER = 20
GRID, 201, 0, 2., 0., 0.
BEGIN SUPER=30 LABEL=TAIL
GRID, 301, 0, 3., 0., 0.
ENDDATA
'''
        model = BDF(debug=False)
        model.read_bdf(io.StringIO(deck), xref=True)
        self.assertIn(('SUPER', 10, ''), model.superelement_models)
        self.assertIn(('SUPER', 20, ''), model.superelement_models)
        self.assertIn(('SUPER', 30, 'TAIL'), model.superelement_models)
        save_load_deck(model, punch=False, run_save_load_hdf5=False)


def _populate_plate_mesh(model: BDF, nx: int, ny: int,
                         x0: float=0.0, y0: float=0.0,
                         nid_offset: int=0, eid_offset: int=0,
                         pid: int=1, mid: int=1,
                         thickness: float=0.1, rho: float=0.1) -> None:
    """Code-generates an nx-by-ny unit-spacing CQUAD4 plate mesh on model."""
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

def create_superelement(super_id: int,
                        debug=False) -> tuple[BDF, tuple[str, int, str]]:
    """creates a simple bar model"""
    super_model = BDF(debug=debug)
    super_model.add_grid(10, [0., 0., 0.])
    super_model.add_grid(20, [0., 0., 1.])
    super_model.add_grid(30, [1., 0., 0.])

    super_model.add_grid(11, [1., 1., 0.])
    super_model.add_grid(12, [2., 2., 0.])

    x = [0., 0., 1.]
    g0 = None
    super_model.add_cbar(100, 1000, [11, 12], x, g0)
    super_model.add_pbarl(1000, 2000, 'ROD', [1.,])
    super_model.add_mat1(2000, 3.0e7, None, 0.3)
    super_key = ('SUPER', super_id, '')
    return super_model, super_key


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
