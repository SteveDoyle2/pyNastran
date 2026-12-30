"""various solid element tests"""
import copy
import unittest

import numpy as np

from pyNastran.bdf.bdf import BDF, BDFCard
from pyNastran.bdf.cards.elements.solid import (
    #CTETRA4, CHEXA8, CPENTA6,
    #CTETRA10, CHEXA20,
    CPENTA15,
    hexa_centroid,
)
from pyNastran.bdf.cards.test.utils import save_load_deck
from pyNastran.bdf.mesh_utils.mass_properties import (
    mass_properties, mass_properties_nsm, mass_properties_breakdown)
from pyNastran.bdf.mesh_utils.loads import sum_forces_moments, sum_forces_moments_elements


class TestSolids(unittest.TestCase):
    """various solid element tests"""
    def test_cpenta_01(self):
        """tests a cpenta15"""
        lines = [
            'CPENTA,85,22,201,202,203,205,206,207,+PN2',
            '+PN2,209,210,217,  ,  ,  ,213,214,',
            ',218'
        ]
        bdf = BDF(debug=False)
        card = bdf._process_card(lines)
        card = BDFCard(card)

        solid = CPENTA15.add_card(card, comment='cpenta15')
        solid.write_card(size=8, is_double=False)
        solid.write_card(size=16, is_double=False)
        solid.raw_fields()

        node_ids = solid.node_ids
        assert node_ids == [201, 202, 203, 205, 206, 207,
                            209, 210, 217, None, None, None, 213, 214, 218], node_ids
        nids = [201, 202, 203, 205, 206, 207,
                209, 210, 217, None, None, None, 213, 214, 218]
        CPENTA15.add_card(card, comment='spike')
        eid = 85
        pid = 22
        bdf.add_cpenta(eid, pid, nids, comment='spike')

    #def test_cpenta_01b(self):
        #pass
          # ..todo:: this is wrong...
        #lines = [  # this will fail!
        #    'CPENTA,85,22,201,202,203,205,206,207,+PN2',
        #    '+PN2,209,210,217,  ,  ,  ,213,214,218'
        #]

    #def test_solid_02(self):
        #"""checks nonlinear static solid material"""
        #pass

    def test_solid_pcompls(self):
        model = BDF(debug=False)
        pid = 2
        E = 3.0e7
        G = None
        nu = 0.3
        global_ply_ids = [10, 20, 30]
        mids = [4, 5, 6]
        thicknesses = [1., 2., 3.]
        thetas = [0., 45., 90.]
        model.add_pcompls(
            pid, global_ply_ids, mids,
            thicknesses, thetas, comment='pcompls')
        for mid in mids:
            model.add_mat1(mid, E, G, nu, rho=0.1)

        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [1., 0., 0.])
        model.add_grid(13, [1., 1., 0.])
        model.add_grid(15, [0., 0., 2.])
        nids = [11, 12, 13, 15]
        model.add_ctetra(100, pid, nids, comment='ctetra')
        model.cross_reference()
        save_load_deck(model, run_mass_properties=False)

    def test_psolids_op2(self):
        model = BDF(debug=False)
        mid = 10
        E = 3.0e7
        G = None
        nu = 0.3
        model.add_psolid(
            1, mid, cordm=0, integ=None,
            stress=None, isop=None, #fctn=None,
        )
        model.add_psolid(
            2, mid, cordm=0, integ='BUBBLE',
            stress=None, isop='REDUCED', fctn='SMECH',
        )
        model.add_psolid(
            3, mid, cordm=0, integ='TWO',
            stress='GRID', isop='FULL', fctn='PFLUID',
        )
        model.add_psolid(
            4, mid, cordm=0, integ='THREE',
            stress='GAUSS', isop=2, fctn='FFLUID',
        )
        model.add_mat1(mid, E, G, nu, rho=0.1)

        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [1., 0., 0.])
        model.add_grid(13, [1., 1., 0.])
        model.add_grid(15, [0., 0., 2.])
        nids = [11, 12, 13, 15]
        for pid in [1, 2, 3, 4]:
            model.add_ctetra(100+pid, pid, nids, comment='ctetra')
        model.cross_reference()
        save_load_deck(model, run_mass_properties=False)

    def test_solid_01(self):
        """checks linear static solid material"""
        mid = 2
        pid = 4
        rho = 0.1
        cards = [
            #$ Solid Nodes
            ['GRID', 11, 0, 0., 0., 0., 0],
            ['GRID', 12, 0, 1., 0., 0., 0],
            ['GRID', 13, 0, 1., 1., 0., 0],
            ['GRID', 14, 0, 0., 1., 0., 0],

            ['GRID', 15, 0, 0., 0., 2., 0],
            ['GRID', 16, 0, 1., 0., 2., 0],
            ['GRID', 17, 0, 1., 1., 2., 0],
            ['GRID', 18, 0, 0., 1., 2., 0],

            # Solids
            ['CHEXA', 7, pid, 11, 12, 13, 14, 15, 16, 17, 18],
            ['CTETRA', 8, pid, 11, 12, 13, 15],

            # Solid Nodes
            ['GRID', 21, 0, 0., 0., 0., 0,],
            ['GRID', 22, 0, 1., 0., 0., 0,],
            ['GRID', 23, 0, 1., 1., 0., 0,],
            ['GRID', 24, 0, 0., 0., 2., 0,],
            ['GRID', 25, 0, 1., 0., 2., 0,],
            ['GRID', 26, 0, 1., 1., 2., 0,],
            ['CPENTA', 9, pid, 21, 22, 23, 24, 25, 26],
            #['CPENTA',19, pid+1, 21, 22, 23, 24, 25, 26],

            # static
            ['PSOLID', pid, mid, 0],
            ['MAT1', mid, 1.0, 2.0, 3.0, rho]
        ]
        model = BDF(debug=False)
        for fields in cards:
            model.add_card(fields, fields[0], is_list=True)
        model.cross_reference()

        # CTETRA
        eid = 8
        mid = 2
        pid = 4
        nsm = 0.
        volume = 1. / 3.
        rho = 0.1
        self.check_solid(model, eid, 'CTETRA', pid, 'PSOLID', mid, 'MAT1', nsm, rho, volume)

        eid = 9
        volume = 1.0
        self.check_solid(model, eid, 'CPENTA', pid, 'PSOLID', mid, 'MAT1', nsm, rho, volume)

        eid = 7
        volume = 2.0
        self.check_solid(model, eid, 'CHEXA', pid, 'PSOLID', mid, 'MAT1', nsm, rho, volume)

    def test_solid_02(self):
        """tests CHEXA, CTETRA, CPENTA, PLSOLID, MATHP"""
        mid = 2
        pid = 4
        rho = 0.1
        cards = [
            #$ Solid Nodes
            ['GRID', 11, 0, 0., 0., 0., 0],
            ['GRID', 12, 0, 1., 0., 0., 0],
            ['GRID', 13, 0, 1., 1., 0., 0],
            ['GRID', 14, 0, 0., 1., 0., 0],

            ['GRID', 15, 0, 0., 0., 2., 0],
            ['GRID', 16, 0, 1., 0., 2., 0],
            ['GRID', 17, 0, 1., 1., 2., 0],
            ['GRID', 18, 0, 0., 1., 2., 0],

            # Solids
            ['CHEXA', 7, pid, 11, 12, 13, 14, 15, 16, 17, 18],
            ['CTETRA', 8, pid, 11, 12, 13, 15],

            # Solid Nodes
            ['GRID', 21, 0, 0., 0., 0., 0,],
            ['GRID', 22, 0, 1., 0., 0., 0,],
            ['GRID', 23, 0, 1., 1., 0., 0,],
            ['GRID', 24, 0, 0., 0., 2., 0,],
            ['GRID', 25, 0, 1., 0., 2., 0,],
            ['GRID', 26, 0, 1., 1., 2., 0,],
            ['CPENTA', 9, pid, 21, 22, 23, 24, 25, 26],

            # hyperelastic
            ['PLSOLID', pid, mid, 'GRID'],
            ['MATHP', mid, None, None, None, rho],
        ]
        model = BDF(debug=False)
        for fields in cards:
            model.add_card(fields, fields[0], is_list=True)
        model.cross_reference()

        # CTETRA
        eid = 8
        nsm = 0.
        volume = 1. / 3.
        self.check_solid(model, eid, 'CTETRA', pid, 'PLSOLID', mid, 'MATHP', nsm, rho, volume)

        eid = 9
        volume = 1.0
        self.check_solid(model, eid, 'CPENTA', pid, 'PLSOLID', mid, 'MATHP', nsm, rho, volume)

        eid = 7
        volume = 2.0
        self.check_solid(model, eid, 'CHEXA', pid, 'PLSOLID', mid, 'MATHP', nsm, rho, volume)

    def test_solid_03(self):
        """checks linear static solid material"""
        mid = 2
        pid = 4
        rho = 0.1
        cards = [
            #$ Solid Nodes
            ['GRID', 11, 0, 0., 0., 0., 0],
            ['GRID', 12, 0, 1., 0., 0., 0],
            ['GRID', 13, 0, 1., 1., 0., 0],
            ['GRID', 14, 0, 0., 1., 0., 0],

            ['GRID', 15, 0, 0., 0., 2., 0],
            ['GRID', 16, 0, 1., 0., 2., 0],
            ['GRID', 17, 0, 1., 1., 2., 0],
            ['GRID', 18, 0, 0., 1., 2., 0],

            # Solids
            ['CHEXA', 7, pid, 11, 12, 13, 14, 15, 16, 17, 18],
            ['CTETRA', 8, pid, 11, 12, 13, 15],

            # Solid Nodes
            ['GRID', 21, 0, 0., 0., 0., 0,],
            ['GRID', 22, 0, 1., 0., 0., 0,],
            ['GRID', 23, 0, 1., 1., 0., 0,],
            ['GRID', 24, 0, 0., 0., 2., 0,],
            ['GRID', 25, 0, 1., 0., 2., 0,],
            ['GRID', 26, 0, 1., 1., 2., 0,],
            ['CPENTA', 9, pid, 21, 22, 23, 24, 25, 26],

            # static
            ['PSOLID', pid, mid, 0],
            ['MAT1', mid, 1.0, 2.0, 3.0, rho],
            ['MATS1', mid, None, 'PLASTIC', 0.0, 1, 1, 100000., ],
        ]
        model = BDF(debug=False)
        for fields in cards:
            model.add_card(fields, fields[0], is_list=True)
        model.cross_reference()
        save_load_deck(model)

    def test_solid_04(self):
        """checks linear static solid material"""
        mid = 2
        pid = 4
        rho = 0.1
        table_id = 42
        cards = [
            #$ Solid Nodes
            ['GRID', 11, 0, 0., 0., 0., 0],
            ['GRID', 12, 0, 1., 0., 0., 0],
            ['GRID', 13, 0, 1., 1., 0., 0],
            ['GRID', 14, 0, 0., 1., 0., 0],

            ['GRID', 15, 0, 0., 0., 2., 0],
            ['GRID', 16, 0, 1., 0., 2., 0],
            ['GRID', 17, 0, 1., 1., 2., 0],
            ['GRID', 18, 0, 0., 1., 2., 0],

            # Solids
            ['CHEXA', 7, pid, 11, 12, 13, 14, 15, 16, 17, 18],
            ['CTETRA', 8, pid, 11, 12, 13, 15],

            # Solid Nodes
            ['GRID', 21, 0, 0., 0., 0., 0,],
            ['GRID', 22, 0, 1., 0., 0., 0,],
            ['GRID', 23, 0, 1., 1., 0., 0,],
            ['GRID', 24, 0, 0., 0., 2., 0,],
            ['GRID', 25, 0, 1., 0., 2., 0,],
            ['GRID', 26, 0, 1., 1., 2., 0,],
            ['CPENTA', 9, pid, 21, 22, 23, 24, 25, 26],

            # static
            ['PSOLID', pid, mid, 0],
            ['MAT1', mid, 1.0, 2.0, 3.0, rho],
            ['MATS1', mid, table_id, 'PLASTIC', 0.0, 1, 1, 100000., ],
            #['TABLEST'],
            ['TABLES1', table_id, 1, None, None, None, None, None, None,
             1.0, 10.0, 2.0, 10.0, 'ENDT'],
        ]
        model = BDF(debug=False)
        for fields in cards:
            model.add_card(fields, fields[0], is_list=True)
        model.cross_reference()

        mat = model.Material(mid)
        mat.E()

        model.get_mass_breakdown(property_ids=None, stop_if_no_mass=True)
        model.get_mass_breakdown_detailed(property_ids=None, stop_if_no_mass=True)
        model.get_volume_breakdown(property_ids=None, stop_if_no_volume=True)

        save_load_deck(model)

    def test_solids_ctetra4(self):
        """tests a CTETRA4"""
        eid = 10
        pid = 20
        mid = 30
        E = 3.e7
        G = None
        nu = 0.3
        model = BDF(debug=False)
        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [1., 0., 0.])
        model.add_grid(13, [1., 1., 0.])
        model.add_grid(15, [0., 0., 2.])
        model.add_psolid(pid, mid)
        model.add_mat1(mid, E, G, nu, rho=0.1)
        nids = [11, 12, 13, 15]
        model.add_ctetra(eid, pid, nids, comment='ctetra')

        eid2 = eid + 1
        pid2 = pid + 1
        model.add_ctetra(eid2, pid2, nids, comment='ctetra')

        global_ply_ids = [1, 2, 3]
        nlayers = len(global_ply_ids)
        thicknesses = [0.1] * nlayers
        mids = [mid] * nlayers
        thetas = [0.] * nlayers
        pcomps = model.add_pcomps(pid2, global_ply_ids, mids, thicknesses, thetas,
                                  cordm=0, psdir=13, sb=None, nb=None, tref=0.0, ge=0.0,
                                  failure_theories=None, interlaminar_failure_theories=None,
                                  souts=None, comment='pcomps')
        pcomps.raw_fields()
        end_checks(model)

        model.cross_reference()
        model.get_mass_breakdown(property_ids=None, stop_if_no_mass=True)
        model.get_mass_breakdown_detailed(property_ids=None, stop_if_no_mass=True)
        model.get_volume_breakdown(property_ids=None, stop_if_no_volume=True)

        save_load_deck(model, run_mass_properties=False)  # no PCOMPS support

    def test_solids_ctetra4_mat9(self):
        """tests a CTETRA4"""
        eid = 10
        pid = 20
        mid = 30
        #E = 3.e7
        #G = None
        #nu = 0.3
        model = BDF(debug=False)
        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [1., 0., 0.])
        model.add_grid(13, [1., 1., 0.])
        model.add_grid(15, [0., 0., 2.])
        model.add_psolid(pid, mid)
        mat9 = model.add_mat9(mid, G11=1000., rho=0.2)
        mat9.raw_fields()

        nids = [11, 12, 13, 15]
        model.add_ctetra(eid, pid, nids, comment='ctetra')

        end_checks(model)

        model.cross_reference()
        model.get_mass_breakdown(property_ids=None, stop_if_no_mass=True)
        model.get_mass_breakdown_detailed(property_ids=None, stop_if_no_mass=True)
        model.get_volume_breakdown(property_ids=None, stop_if_no_volume=True)

    def test_solids_ctetra10(self):
        """tests a CTETRA10"""
        eid = 10
        pid = 20
        mid = 30
        E = 3.e7
        G = None
        nu = 0.3
        model = BDF(debug=False)
        g110 = model.add_grid(110, [0., 0., 0.])
        g120 = model.add_grid(120, [1., 0., 0.])
        g130 = model.add_grid(130, [1., 1., 0.])
        g140 = model.add_grid(140, [0., 0., 2.])

        model.add_grid(111, g110.xyz+g120.xyz)
        model.add_grid(112, g120.xyz+g130.xyz)
        model.add_grid(113, g130.xyz+g110.xyz)

        model.add_grid(121, g110.xyz+g140.xyz)
        model.add_grid(122, g120.xyz+g140.xyz)
        model.add_grid(123, g130.xyz+g140.xyz)

        model.add_psolid(pid, mid)
        model.add_mat1(mid, E, G, nu, rho=1.0)
        nids = [
            110, 120, 130, 140,
            111, 112, 113,
            121, 122, 123
        ]
        model.add_ctetra(eid, pid, nids, comment='ctetra10')
        end_checks(model)

        with self.assertRaises(RuntimeError):
            model.get_length_breakdown(property_ids=None, stop_if_no_length=True)
        with self.assertRaises(RuntimeError):
            model.get_area_breakdown(property_ids=None, stop_if_no_area=True)

        model.get_mass_breakdown(property_ids=None, stop_if_no_mass=True)
        model.get_mass_breakdown_detailed(property_ids=None, stop_if_no_mass=True)
        model.get_volume_breakdown(property_ids=None, stop_if_no_volume=True)

        save_load_deck(model)

    def test_solids_cpyram5(self):
        """tests a CPYRAM5"""
        model = BDF(debug=False)
        eid = 10
        pid = 20
        mid = 30
        E = 3.e7
        G = None
        nu = 0.3
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [1., 0., 0.])
        model.add_grid(30, [1., 1., 0.])
        model.add_grid(40, [0., 1., 0.])
        model.add_grid(50, [0., 0., 1.])
        model.add_psolid(pid, mid)
        model.add_mat1(mid, E, G, nu, rho=1.0)
        nids = [10, 20, 30, 40, 50]
        model.add_cpyram(eid, pid, nids, comment='cpyram')

        nids2 = copy.deepcopy(nids)
        nids2.append(None)
        eid += 1
        elem2 = model.add_cpyram(eid, pid, nids2, comment='cpyram13')
        elem2.write_card(size=8)
        elem2.write_card(size=16)
        elem2.write_card_16(is_double=False)

        # quad face; g1/g3 are opposite
        # tri face: g1/g3 are adjacent
        #model.add_pload4(sid, eids, pressures, g1=None, g34=None, cid=0, nvector=None,
                         #surf_or_line='SURF', line_load_dir='NORM', comment='')

        # --------------------------------------------------------------------------------------------
        eid = 10
        pressures = 10.
        # -------------------
        # quad faces
        sid = 10
        g1 = 10
        g3 = 30
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        sid = 11
        g1 = 30
        g3 = 10
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        # -------------------
        # tri faces
        sid = 21
        g1 = 10
        g3 = 20
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        sid = 22
        g1 = 20
        g3 = 30
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        sid = 23
        g1 = 30
        g3 = 40
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        sid = 24
        g1 = 40
        g3 = 10
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        # -------------------
        # tri faces top
        g3 = 50

        sid = 31
        g1 = 10
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        sid = 32
        g1 = 20
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        sid = 33
        g1 = 30
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        sid = 34
        g1 = 40
        model.add_pload4(sid, eid, pressures, g1=g1, g34=g3, cid=0, nvector=None,
                         surf_or_line='SURF', line_load_dir='NORM', comment='')

        # --------------------------------------------------------------------------------------------
        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()

        eids = None
        nids = None
        p0 = [0., 0., 0.]
        # --------------------------------------------------------------------------------------------
        def sum_loads(loadcase_id, force):
            force1, moment1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False, xyz_cid0=None)
            force2, moment2 =  sum_forces_moments_elements(model, p0, loadcase_id, eids, nids,
                                                           include_grav=False, xyz_cid0=None)
            assert np.allclose(force1, force), 'sid=%s force1=%s force2=%s' % (loadcase_id, force1, force2)
            assert np.allclose(force2, force), 'sid=%s force1=%s force2=%s' % (loadcase_id, force1, force2)

        sum_loads(10, [0., 0., 10.])
        sum_loads(11, [0., 0., 10.])

        sum_loads(21, [0., 5., 0.])
        sum_loads(22, [-5., 0., -5.])
        sum_loads(23, [0., -5., -5.])
        sum_loads(24, [5., 0., 0.])  # face 40-10-50 is on x=0; outward -x, so pressure pushes +x

        with self.assertRaises(RuntimeError):
            sum_loads(31, [0., 5., 0.])
        with self.assertRaises(RuntimeError):
            sum_loads(32, [-5., 0., -5.])
        with self.assertRaises(RuntimeError):
            sum_loads(33, [0., -5., -5.])
        with self.assertRaises(RuntimeError):
            sum_loads(34, [-5., 0., 0.])

        # -------------------


        end_checks(model)
        save_load_deck(model)

    def test_solids_cpenta(self):
        """tests a CPENTA6"""
        model = BDF(debug=None)
        eid = 10
        pid = 20
        mid = 30
        E = 3.e7
        G = None
        nu = 0.3
        model.add_grid(21, [0., 0., 0.])
        model.add_grid(22, [1., 0., 0.])
        model.add_grid(23, [1., 1., 0.])
        model.add_grid(24, [0., 0., 2.])
        model.add_grid(25, [1., 0., 2.])
        model.add_grid(26, [1., 1., 2.])
        model.add_psolid(pid, mid)
        model.add_mat1(mid, E, G, nu, rho=1.0)
        nids = [21, 22, 23, 24, 25, 26]
        model.add_cpenta(eid, pid, nids, comment='cpenta')

        nids2 = copy.deepcopy(nids)
        nids2.append(None)
        eid += 1
        elem2 = model.add_cpenta(eid, pid, nids2, comment='cpenta15')
        elem2.write_card(size=8)
        elem2.write_card(size=16)
        elem2.write_card_16(is_double=False)
        end_checks(model)
        save_load_deck(model)

    def test_solids_chexa(self):
        """tests a CHEXA8"""
        model = BDF(debug=False)
        eid = 10
        pid = 20
        mid = 30
        E = 3.e7
        G = None
        nu = 0.3
        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [1., 0., 0.])
        model.add_grid(13, [1., 1., 0.])
        model.add_grid(14, [0., 1., 0.])

        model.add_grid(15, [0., 0., 2.])
        model.add_grid(16, [1., 0., 2.])
        model.add_grid(17, [1., 1., 2.])
        model.add_grid(18, [0., 1., 2.])
        model.add_psolid(pid, mid)
        model.add_mat1(mid, E, G, nu, rho=1.0)
        nids = [11, 12, 13, 14, 15, 16, 17, 18]
        elem = model.add_chexa(eid, pid, nids, comment='chexa')
        elem.write_card(size=8)
        elem.write_card(size=16)
        elem.write_card_16(is_double=False)

        nids2 = copy.deepcopy(nids)
        nids2.append(None)
        eid += 1
        elem2 = model.add_chexa(eid, pid, nids2, comment='chexa16')
        elem2.write_card(size=8)
        elem2.write_card(size=16)
        elem2.write_card_16(is_double=False)
        model.pop_parse_errors()

        eid10 = 20
        pid10 = 10
        mid10 = 10
        bulk = 1.
        c = 1.
        rho = None
        model.add_mat10(mid10, bulk, rho, c, ge=0.0, gamma=None,
                        table_bulk=None, table_rho=None, table_ge=None, table_gamma=None,
                        comment='')
        model.add_psolid(pid10, mid10, fctn='PFLUID')
        model.pop_parse_errors()
        elem3 = model.add_chexa(eid10, pid10, nids, comment='chexa')
        model.pop_parse_errors()

        elem3.write_card(size=8)
        elem3.write_card(size=16)
        elem3.write_card_16(is_double=False)
        model.cross_reference()
        assert elem3.Mass() >= 0., elem3.Mass()

        end_checks(model)
        elem = model.elements[eid]
        assert elem.Mass() > 0, elem.Mass()
        save_load_deck(model)

    def test_solid_volume_skewed(self):
        """
        The volume of a skewed solid is the area of the base times the height,
        not times the slanted distance between the centroids of the faces.
        """
        base = [[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [0., 2., 0.]]
        top = [[x + 4., y + 1., 5.] for x, y, unused_z in base]
        volume = 3. * 2. * 5.

        # the frustum has a 1.5 x 1. top
        frustum = [[x / 2. + 4., y / 2. + 1., 5.] for x, y, unused_z in base]
        volume_frustum = 5. / 3. * (6. + 1.5 + (6. * 1.5) ** 0.5)
        volume_wedge_frustum = volume_frustum / 2.

        elements = [
            ('CHEXA', base + top, 20, volume),
            ('CPENTA', base[:3] + top[:3], 15, volume / 2.),
            ('CPYRAM', base + top[:1], 13, volume / 3.),
            ('CHEXA', base + frustum, 20, volume_frustum),
            ('CPENTA', base[:3] + frustum[:3], 15, volume_wedge_frustum),
        ]
        rho = 0.1
        for etype, xyz, nnodes_quadratic, volume_expected in elements:
            for is_quadratic in (False, True):
                model = BDF(debug=None)
                model.add_mat1(1, 3.0e7, None, 0.3, rho=rho)
                model.add_psolid(1, 1)
                for nid, xyzi in enumerate(xyz, start=1):
                    model.add_grid(nid, xyzi)
                nids = list(range(1, len(xyz) + 1))
                if is_quadratic:
                    nids += [None] * (nnodes_quadratic - len(nids))
                add_element = getattr(model, 'add_' + etype.lower())
                elem = add_element(1, 1, nids)
                model.cross_reference()

                msg = f'{etype} is_quadratic={is_quadratic}'
                mass_expected = rho * volume_expected
                assert np.allclose(elem.Volume(), volume_expected), msg
                assert np.allclose(elem.centroid_mass()[1], mass_expected), msg
                for func in (mass_properties, mass_properties_nsm, mass_properties_breakdown):
                    mass = func(model)[0]
                    assert np.allclose(mass, mass_expected), f'{msg} {func.__name__}'

    def test_solid_volume_warped(self):
        """compares the volume of solids with warped faces to 2x2x2 Gauss integration"""
        xyz = np.array([
            [0., 0., 0.], [2., 0.1, 0.3], [2.2, 1.7, -0.2], [-0.3, 1.5, 0.1],
            [0.2, -0.2, 1.1], [1.9, 0.2, 0.8], [2.4, 1.8, 1.3], [0.1, 1.4, 0.9],
        ])
        signs = np.array([
            [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
            [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
        ])
        # the CPENTA and CPYRAM are collapsed hexas
        for etype, inodes, ihexa in [
                ('CHEXA', [0, 1, 2, 3, 4, 5, 6, 7], [0, 1, 2, 3, 4, 5, 6, 7]),
                ('CPENTA', [0, 1, 2, 4, 5, 6], [0, 1, 2, 2, 4, 5, 6, 6]),
                ('CPYRAM', [0, 1, 2, 3, 4], [0, 1, 2, 3, 4, 4, 4, 4])]:
            volume_expected = 0.
            for point in signs / 3. ** 0.5:
                terms = 1. + signs * point
                dshape = signs / 8. * np.column_stack([
                    terms[:, 1] * terms[:, 2],
                    terms[:, 0] * terms[:, 2],
                    terms[:, 0] * terms[:, 1]])
                volume_expected += np.linalg.det(dshape.T @ xyz[ihexa])

            model = BDF(debug=None)
            model.add_mat1(1, 3.0e7, None, 0.3)
            model.add_psolid(1, 1)
            for inode in inodes:
                model.add_grid(inode + 1, xyz[inode])
            elem = getattr(model, 'add_' + etype.lower())(1, 1, [i + 1 for i in inodes])
            model.cross_reference()
            assert np.allclose(elem.Volume(), volume_expected), etype

    def test_solid_center_of_gravity_tapered(self):
        """
        The center of gravity of a pyramid is a quarter of the way up and that
        of a frustum is closer to the larger face.
        """
        base = np.array([[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [0., 2., 0.]])
        tip = np.array([4., 1., 5.])
        # the faces of the frustum have areas of 6 and 1.5
        top = base / 2. + tip
        fraction = (6. + 2. * 3. + 3. * 1.5) / (6. + 3. + 1.5) / 4.
        c1_quad, c2_quad = base.mean(axis=0), top.mean(axis=0)
        c1_tri, c2_tri = base[:3].mean(axis=0), top[:3].mean(axis=0)

        elements = [
            ('CPYRAM', [*base, tip], 13, c1_quad + (tip - c1_quad) / 4.),
            ('CHEXA', [*base, *top], 20, c1_quad + (c2_quad - c1_quad) * fraction),
            ('CPENTA', [*base[:3], *top[:3]], 15, c1_tri + (c2_tri - c1_tri) * fraction),
        ]
        for etype, xyz, nnodes_quadratic, cg_expected in elements:
            for nnodes in (len(xyz), nnodes_quadratic):
                model = BDF(debug=None)
                model.add_mat1(1, 3.0e7, None, 0.3, rho=0.1)
                model.add_psolid(1, 1)
                for nid, xyzi in enumerate(xyz, start=1):
                    model.add_grid(nid, xyzi)
                nids = list(range(1, len(xyz) + 1)) + [None] * (nnodes - len(xyz))
                elem = getattr(model, 'add_' + etype.lower())(1, 1, nids)
                model.cross_reference()

                msg = f'{etype} nnodes={nnodes}'
                assert np.allclose(elem.Centroid(), cg_expected), msg
                assert np.allclose(elem.centroid_mass()[0], cg_expected), msg
                for func in (mass_properties, mass_properties_nsm, mass_properties_breakdown):
                    cg = func(model)[1]
                    assert np.allclose(cg, cg_expected), f'{msg} {func.__name__}'

    def test_solid_center_of_gravity_warped(self):
        """
        compares the center of gravity of solids with warped faces to values
        from symbolic integration of the shape functions
        """
        xyz = np.array([
            [0., 0., 0.], [2., 0.1, 0.3], [2.2, 1.7, -0.2], [-0.3, 1.5, 0.1],
            [0.2, -0.2, 1.1], [1.9, 0.2, 0.8], [2.4, 1.8, 1.3], [0.1, 1.4, 0.9],
        ])
        n1, n2, n3, n4, n5, n6, n7, n8 = xyz
        for etype, nodes, cg_expected in [
                ('CHEXA', (n1, n2, n3, n4, n5, n6, n7, n8),
                 [1.0830448496, 0.8946303562, 0.5252993820]),
                ('CPENTA', (n1, n2, n3, n3, n5, n6, n7, n7),
                 [1.4517212285, 0.6586314546, 0.5334627067]),
                ('CPYRAM', (n1, n2, n3, n4, n5, n5, n5, n5),
                 [0.7292798020, 0.5644774503, 0.3145741471])]:
            assert np.allclose(hexa_centroid(*nodes), cg_expected), etype

            # vectorized
            nodes2 = [np.array([node, node + 1.]) for node in nodes]
            cg_expected2 = np.array([cg_expected, np.array(cg_expected) + 1.])
            assert np.allclose(hexa_centroid(*nodes2), cg_expected2), etype

    def test_solid_center_of_gravity_flat(self):
        """a cohesive element (CHEXCZ, CPENTCZ) may have no thickness"""
        # a right trapezoid and the triangle above its diagonal
        n1, n2, n3, n4 = np.array([[0., 0., 5.], [3., 0., 5.], [2., 2., 5.], [0., 2., 5.]])
        for dz in (0.1, 1.e-6, 1.e-13, 0.):
            dxyz = np.array([0., 0., dz])
            quad = [n1, n2, n3, n4, n1 + dxyz, n2 + dxyz, n3 + dxyz, n4 + dxyz]
            tri = [n1, n3, n4, n4, n1 + dxyz, n3 + dxyz, n4 + dxyz, n4 + dxyz]
            cg_quad = np.array([19. / 15., 14. / 15., 5.]) + dxyz / 2.
            cg_tri = (n1 + n3 + n4) / 3. + dxyz / 2.
            assert np.allclose(hexa_centroid(*quad), cg_quad), dz
            assert np.allclose(hexa_centroid(*tri), cg_tri), dz

        # a line and a point
        assert np.allclose(hexa_centroid(n1, n2, n2, n1, n1, n2, n2, n1), (n1 + n2) / 2.)
        assert np.allclose(hexa_centroid(n2, n2, n2, n2, n2, n2, n2, n2), n2)

    def check_solid(self, model, eid, etype, pid, ptype, mid, mtype, nsm, rho, volume):
        """checks that various solid methods work"""
        mass = rho * volume
        element = model.elements[eid]
        assert max(element.node_ids) > 0
        assert pid in model.properties, 'pid is missing for\n%s' % str(element)
        self.assertEqual(element.type, etype)
        self.assertEqual(element.eid, eid)
        self.assertEqual(element.pid_ref.type, ptype)
        self.assertEqual(element.Pid(), pid)
        self.assertEqual(element.pid_ref.mid_ref.type, mtype)
        self.assertEqual(element.Mid(), mid)
        self.assertEqual(element.Volume(), volume)
        self.assertEqual(element.Mass(), mass)
        mass_mp = mass_properties(model, element_ids=eid)[0]
        mass_mp_nsm = mass_properties_nsm(model, element_ids=eid)[0]
        unused_centroid, unused_xe, unused_ye, unused_ze = element.material_coordinate_system()
        assert np.allclose(mass, mass_mp)
        assert np.allclose(mass, mass_mp_nsm)


def end_checks(model):
    """various checks"""
    model.validate()
    model._verify_bdf(xref=False)
    model.cross_reference()
    model._verify_bdf(xref=True)
    model.uncross_reference()
    model.cross_reference()
    model.pop_xref_errors()
    mass, cg, inertia = mass_properties(model)
    assert mass > 0, 'mass=%s, cg=%s, inertia=%s' % (mass, cg, inertia)

    #bdf_filename = 'solid_test.bdf'
    #model.write_bdf(bdf_filename)
    #read_bdf(bdf_filename, debug=False)
    #os.remove(bdf_filename)

if __name__ == '__main__':  # pragma: no cover
    unittest.main()
