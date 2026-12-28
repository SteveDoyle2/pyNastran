# coding: utf-8
from copy import deepcopy
import unittest
import numpy as np

from cpylog import get_logger
from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.cards.test.utils import save_load_deck
from pyNastran.bdf.mesh_utils.mass_properties import (
    mass_properties, transform_inertia)
from pyNastran import IS_CI

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if IS_CI else 'warning'
#from pyNastran.op2.op2 import OP2, read_op2


class TestMassElements(unittest.TestCase):
    """
    The cards tested are:
     * PMASS, CMASS1, CMASS3, CMASS4
     * CONM1, CONM2

    """
    def test_conm1(self):
        """tests a CONM1"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(debug=False, log=log)
        mass_matrix = np.zeros((6, 6), dtype='float32')

        nid = 10
        eid = 10
        mass = 42.
        mass_matrix[0, 0] = mass_matrix[1, 1] = mass_matrix[2, 2] = mass

        conm1 = model.add_conm1(eid, nid, mass_matrix, cid=0, comment='conm1')
        conm1.write_card(size=8)
        conm1.write_card(size=16)
        conm1.write_card(size=16, is_double=True)
        conm1.raw_fields()
        conm1.MassMatrix()

        conm1b = deepcopy(conm1)
        conm1b.eid = 11
        conm1b.update_field(4, 1.0)
        conm1b.update_field(5, 1.0)
        conm1b.update_field(6, 1.0)
        conm1b.update_field(7, 1.0)
        conm1b.update_field(8, 1.0)
        conm1b.update_field(9, 1.0)
        conm1b.update_field(10, 1.0)
        conm1b.update_field(11, 1.0)
        conm1b.update_field(12, 1.0)
        conm1b.update_field(13, 1.0)
        conm1b.update_field(14, 1.0)
        conm1b.update_field(15, 1.0)
        conm1b.update_field(16, 1.0)
        conm1b.update_field(17, 1.0)
        conm1b.update_field(18, 1.0)
        conm1b.update_field(19, 1.0)
        conm1b.update_field(20, 1.0)
        conm1b.update_field(21, 1.0)
        conm1b.update_field(22, 1.0)
        conm1b.update_field(23, 1.0)
        conm1b.update_field(24, 1.0)

        model.add_grid(nid, [0., 0., 0.])
        model.validate()
        save_load_deck(model)

    def test_mass_transform1(self):
        mass = 0.2
        dx1 = 3.
        dx2 = 1.
        xyz_ref1 = np.array([0., 0., 0.])
        xyz_cg = np.array([dx1, 0., 0.])
        xyz_ref2 = np.array([dx1+dx2, 0., 0.])
        Ixy = 0.0
        Ixz = 0.0
        Iyz = 0.0
        Ixx = 10.0
        Iyy = 20.0
        Izz = 30.0
        Ixx_expected = 10.0
        Iyy_expected = Iyy + mass * (dx2 ** 2 - dx1**2) #  18.4
        Izz_expected = Izz + mass * (dx2 ** 2 - dx1**2)
        inertia = np.array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz])

        inertia2 = transform_inertia(
            mass, xyz_cg,
            xyz_ref1, xyz_ref2, inertia)
        Ixx2, Iyy2, Izz2, Ixy2, Ixz2, Iyz2 = inertia2
        assert np.allclose(Ixy2, 0.0), Ixy2
        assert np.allclose(Ixz2, 0.0), Ixz2
        assert np.allclose(Iyz2, 0.0), Iyz2

        assert np.allclose(Ixx2, Ixx_expected), (Ixx2, Ixx_expected)
        assert np.allclose(Iyy2, Iyy_expected), (Iyy2, Iyy_expected)
        assert np.allclose(Izz2, Izz_expected), (Izz2, Izz_expected)

    def test_mass_transform2(self):
        mass = 1.0
        xyz_cg = np.array([0., 0., 0.])
        xyz_ref1 = np.array([0., 0., 0.])
        xyz_ref2 = np.array([0., 0., 0.])

        origin = np.array([0., 0., 0.])
        # we're flipping the x/z axes
        zaxis = np.array([1., 0., 0.])
        xzplane = np.array([0., 0., 1.])
        Ixy = 0.0
        Ixz = 0.0
        Iyz = 0.0

        Izz_expected = Ixx = 1.0
        Iyy_expected = Iyy = 2.0
        Ixx_expected = Izz = 3.0
        inertia = np.array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz])

        model = BDF(debug=False)
        coord = model.add_cord2r(1, origin, zaxis, xzplane)
        inertia2 = transform_inertia(
            mass, xyz_cg,
            xyz_ref1, xyz_ref2,
            inertia,
            coord1=None, coord2=coord,
            debug=True)
        Ixx2, Iyy2, Izz2, Ixy2, Ixz2, Iyz2 = inertia2
        assert np.allclose(Ixy2, 0.0), Ixy2
        assert np.allclose(Ixz2, 0.0), Ixz2
        assert np.allclose(Iyz2, 0.0), Iyz2

        assert np.allclose(Ixx2, Ixx_expected), (Ixx2, Ixx_expected)
        assert np.allclose(Iyy2, Iyy_expected), (Iyy2, Iyy_expected)
        assert np.allclose(Izz2, Izz_expected), (Izz2, Izz_expected)

        #---------------------------
        # flip2: change xz plane to y
        zaxis = np.array([1., 0., 0.])
        xzplane = np.array([0., 1., 0.])
        Izz_expected = Ixx = 1.0
        Ixx_expected = Iyy = 2.0
        Iyy_expected = Izz = 3.0
        coord = model.add_cord2r(2, origin, zaxis, xzplane)
        inertia2 = transform_inertia(
            mass, xyz_cg,
            xyz_ref1, xyz_ref2,
            inertia,
            coord1=None, coord2=coord,
            debug=False)
        Ixx2, Iyy2, Izz2, Ixy2, Ixz2, Iyz2 = inertia2
        assert np.allclose(Ixx2, Ixx_expected), (Ixx2, Ixx_expected)
        assert np.allclose(Iyy2, Iyy_expected), (Iyy2, Iyy_expected)
        assert np.allclose(Izz2, Izz_expected), (Izz2, Izz_expected)

    def test_conm2(self):
        """tests a conm2"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(debug=False, log=log)
        nid = 10
        eid = 20
        massi = 42.
        conm2 = model.add_conm2(eid, nid, massi, cid=0, X=None, I=None, comment='conm2')
        with self.assertRaises(AttributeError):
            conm2.center_of_mass()
        conm2neg = model.add_conm2(eid+1, nid, massi, cid=-1, X=None, I=None, comment='conm2')
        conm2neg.center_of_mass()
        conm2pos = model.add_conm2(eid+2, nid, massi, cid=200, X=None, I=None, comment='conm2')
        with self.assertRaises(RuntimeError):
            conm2pos.center_of_mass()

        model.add_grid(nid, [0., 0., 0.])
        origin = [1., 1., 1.]
        zaxis = [0., 1., 0.]
        xzplane = [1, 0., 0.]
        model.add_cord2r(200, origin, zaxis, xzplane, rid=0)

        model.validate()
        model.cross_reference()
        model.pop_parse_errors()
        model.pop_xref_errors()
        conm2.center_of_mass()
        conm2neg.center_of_mass()
        conm2pos.center_of_mass()

        conm2.Centroid_no_xref(model)
        conm2neg.Centroid_no_xref(model)
        conm2pos.Centroid_no_xref(model)
        xyz_nid = conm2.nid_ref.get_position()
        conm2.offset(xyz_nid)
        conm2neg.offset(xyz_nid)
        conm2pos.offset(xyz_nid)
        assert np.allclose(conm2.Mass(), 42.0), conm2.Mass()
        assert np.allclose(conm2neg.Mass(), 42.0), conm2neg.Mass()
        assert np.allclose(conm2pos.Mass(), 42.0), conm2pos.Mass()

        model = save_load_deck(model, run_convert=False)
        pids_to_mass, mass_type_to_mass = model.get_mass_breakdown(property_ids=None)
        assert len(pids_to_mass) == 0, pids_to_mass
        assert np.allclose(mass_type_to_mass['CONM2'], 3*42.), mass_type_to_mass

        pids_to_mass, pids_to_mass_nonstructural, mass_type_to_mass = model.get_mass_breakdown_detailed(
            property_ids=None)
        assert len(pids_to_mass) == 0, pids_to_mass
        assert mass_type_to_mass['CONM2'] == 126., mass_type_to_mass
        assert len(pids_to_mass_nonstructural) == 0, pids_to_mass_nonstructural

        mass, cg, I = mass_properties(
            model, element_ids=None, mass_ids=None, reference_point=None,
            sym_axis=None, scale=None)
        assert np.allclose(mass, 3*massi), 'massi=%s mass=%s' % (massi, mass)
        assert np.array_equal(cg, np.zeros(3))
        assert np.array_equal(I, np.zeros(6))

        mass, cg, I = mass_properties(
            model, element_ids=None, mass_ids=[20], reference_point=None,
            sym_axis=None, scale=None)
        assert np.allclose(mass, massi), 'massi=%s mass=%s' % (massi, mass)
        assert np.array_equal(cg, np.zeros(3))
        assert np.array_equal(I, np.zeros(6))

        mass, cg, I = mass_properties(
            model, element_ids=None, mass_ids=[42], reference_point=None,
            sym_axis=None, scale=None)
        ## TODO: is this reasonable behavior
        assert np.allclose(mass, 0.), 'massi=%s mass=%s' % (massi, mass)

    def test_cmass1(self):
        """tests a CMASS1, PMASS, CMASS2, DDVAL"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(debug=False, log=log)
        eid = 1
        pid = 2
        g1 = 1
        c1 = 3

        g2 = 2
        c2 = 4
        cmass1 = model.add_cmass1(eid, pid, [g1, g2], c1, c2, comment='cmass1')
        cmass1.grid_component()
        cmass1.write_card(size=8)
        cmass1.write_card(size=16)
        cmass1.write_card(size=16, is_double=True)
        cmass1.raw_fields()

        mass = 142.
        pmass = model.add_pmass(pid, mass, comment='pmass')
        pmass.write_card(size=8)
        pmass.write_card(size=16)
        pmass.write_card(size=16, is_double=True)
        pmass.raw_fields()

        eid = 10
        cmass2 = model.add_cmass2(eid, mass, [g1, g2], c1, c2, comment='cmass2')
        cmass2.grid_component()
        cmass2.write_card(size=8)
        cmass2.write_card(size=16)
        cmass2.write_card(size=16, is_double=True)
        cmass2.raw_fields()

        model.add_grid(g1, [0., 0., 0.])
        model.add_grid(g2, [0., 0., 0.])

        oid = 3
        ddvals = 1.  # promoted to a list
        ddval = model.add_ddval(oid, ddvals, comment='ddval')
        ddval.write_card(size=8)
        ddval.write_card(size=16)
        ddval.write_card(size=16, is_double=True)
        ddval.raw_fields()
        model.validate()
        model.cross_reference()

        cmass1.write_card(size=8)
        cmass2.write_card(size=8)
        pmass.write_card(size=8)
        ddval.write_card(size=8)
        save_load_deck(model)

    def test_mass_3_4(self):
        """tests a CMASS3, PMASS, CMASS4"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(debug=False, log=log)
        eid = 1
        pid = 2
        s1 = 1
        s2 = 2
        cmass3 = model.add_cmass3(eid, pid, [s1, s2], comment='cmass3')
        cmass3.grid_component()
        cmass3.write_card(size=8)
        cmass3.write_card(size=16)
        cmass3.write_card(size=16, is_double=True)
        cmass3.raw_fields()

        mass = 142.
        pmass = model.add_pmass(pid, mass, comment='pmass')
        pmass.write_card(size=8)
        pmass.write_card(size=16)
        pmass.write_card(size=16, is_double=True)
        pmass.raw_fields()

        eid = 10
        cmass4 = model.add_cmass4(eid, mass, [s1, s2], comment='cmass4')
        cmass4.grid_component()
        cmass4.write_card(size=8)
        cmass4.write_card(size=16)
        cmass4.write_card(size=16, is_double=True)
        cmass4.raw_fields()

        model.add_spoint([1, 2])

        model.validate()
        model.pop_parse_errors()

        cmass3.write_card(size=8)
        cmass4.write_card(size=8)
        pmass.write_card(size=8)
        model.cross_reference()
        model.uncross_reference()
        save_load_deck(model)

    def test_cmass4(self):
        """CMASS4"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(debug=False, log=log)
        eid1 = 101
        eid2 = 102
        eid3 = 103
        mass1 = 1.0
        mass2 = 2.0
        mass3 = 3.0
        nodes1 = [11, 12]
        nodes2 = [21, 22]
        nodes3 = [31, 32]
        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [0., 0., 0.])
        model.add_grid(21, [0., 0., 0.])
        model.add_spoint(22)
        model.add_spoint([31, 32])
        model.add_spoint((33, 34))
        card_lines = ['CMASS4', eid1, mass1] + nodes1 + [eid2, mass2] + nodes2
        model.add_card(card_lines, 'CMASS4', comment='', is_list=True, has_none=True)

        card_lines = ['CMASS4', eid3, mass3] + nodes3
        model.add_card(card_lines, 'CMASS4', comment='', is_list=True, has_none=True)
        save_load_deck(model)

    def test_pmass(self):
        """CMASS1/PMASS"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(debug=False, log=log)
        eid1 = 101
        mass1 = 1.0
        mass2 = 2.0
        mass3 = 3.0
        nodes1 = [11, 12]
        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [0., 0., 0.])
        pid1 = 1000
        pid2 = 2000
        pid3 = 3000
        # CMASS1 EID PID G1 C1 G2 C2 (C1/C2 are components 0-6)
        card_lines = ['CMASS1', eid1, pid1, nodes1[0], 1, nodes1[1], 1]
        model.add_card(card_lines, 'CMASS1', comment='', is_list=True, has_none=True)

        card_lines = ['PMASS', pid1, mass1, pid2, mass2, pid3, mass3]
        model.add_card(card_lines, 'PMASS', comment='', is_list=True, has_none=True)
        model.validate()
        model._verify_bdf()

        model.cross_reference()
        model._verify_bdf()
        save_load_deck(model)

    def test_nsm(self):
        """tests the NSM card"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(debug=False, log=log)
        sid = 1
        nsmi = 0.1
        pid = 10
        mid = 100
        model.add_nsm(sid, 'PSHELL', pid, nsmi, comment='nsm')
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_ctria3(1, pid, [1, 2, 3]) # A=0.5
        model.add_cquad4(2, pid, [1, 2, 3, 4]) # A=1.0
        model.add_pshell(pid, mid, t=0.1)
        model.add_mat1(mid, 3.0e7, None, 0.3)
        save_load_deck(model)

    def test_nsm1(self):
        """tests the NSM1 card"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(debug=False, log=log)
        sid = 1
        #Type = 'PSHELL'
        nsmi = 0.1
        pid = 10
        mid = 100
        model.add_nsm1(sid, 'PSHELL', nsmi, [pid])
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_ctria3(1, pid, [1, 2, 3]) # A=0.5
        model.add_cquad4(2, pid, [1, 2, 3, 4]) # A=1.0
        model.add_pshell(pid, mid, t=0.1)
        model.add_mat1(mid, 3.0e7, None, 0.3)
        save_load_deck(model)

    def test_conm2_qrg_remarks_5_6(self):
        """
        CONM2 products of inertia and cylindrical/spherical CIDs per the QRG.

        Tests (atol=1e-12):
        - remark 5: a CONM2 with I21 = int(rho x1 x2 dV) gives the same packed
          Ixy as the equivalent pair of point masses, and the two add when
          both are in one model (Ixy = 2 + 2 = 4, not 0)
        - remark 6: a CORD2C/CORD2S CID is used as the local Cartesian system
          of its axes for both the offset and the inertia, so the results
          match a CORD2R with the same axes
        """
        log = get_logger(level=LOG_LEVEL)

        # remark 5: point masses at (1,1,0) and (-1,-1,0); sum(m*x*y) = 2
        points = BDF(log=log)
        points.add_grid(1, [1., 1., 0.])
        points.add_grid(2, [-1., -1., 0.])
        points.add_conm2(1, 1, 1.0)
        points.add_conm2(2, 2, 1.0)
        points.cross_reference()

        # same body as a single CONM2 at the origin
        conm2 = BDF(log=log)
        conm2.add_grid(3, [0., 0., 0.])
        conm2.add_conm2(3, 3, 2.0, I=[2., 2., 2., 0., 0., 4.])
        conm2.cross_reference()

        both = BDF(log=log)
        both.add_grid(1, [1., 1., 0.])
        both.add_grid(2, [-1., -1., 0.])
        both.add_grid(3, [0., 0., 0.])
        both.add_conm2(1, 1, 1.0)
        both.add_conm2(2, 2, 1.0)
        both.add_conm2(3, 3, 2.0, I=[2., 2., 2., 0., 0., 4.])
        both.cross_reference()

        expected = np.array([2., 2., 4., 2., 0., 0.])
        inertia_points = mass_properties(points)[2]
        inertia_conm2 = mass_properties(conm2)[2]
        inertia_both = mass_properties(both)[2]
        assert np.allclose(inertia_points, expected, atol=1e-12), inertia_points
        assert np.allclose(inertia_conm2, expected, atol=1e-12), inertia_conm2
        assert np.allclose(inertia_both, 2 * expected, atol=1e-12), inertia_both

        # remark 6: cylindrical/spherical CID == Cartesian CID with the same axes
        origin = [1., 2., 3.]
        zaxis = [1., 2., 4.]
        xzplane = [2., 3., 3.]
        X = [0.4, -0.7, 1.1]
        inertia_card = [3.0, 0.4, 2.0, -0.3, 0.2, 1.5]
        results = {}
        for coord_type in ('R', 'C', 'S'):
            model = BDF(log=log)
            getattr(model, f'add_cord2{coord_type.lower()}')(
                10, origin, zaxis, xzplane)
            model.add_grid(1, [5., -2., 7.])
            model.add_conm2(1, 1, 2.5, cid=10, X=X, I=inertia_card)
            model.cross_reference()
            elem = model.masses[1]
            results[coord_type] = (elem.Centroid(), elem.Centroid_no_xref(model),
                                   elem.offset(model.nodes[1].get_position()),
                                   elem.Inertia(), mass_properties(model)[2])

        centroid_r, centroid_no_xref_r, offset_r, tensor_r, inertia_r = results['R']
        assert np.abs(tensor_r).max() > 0.
        assert np.allclose(centroid_r, offset_r, atol=1e-12)
        assert np.allclose(centroid_r, centroid_no_xref_r, atol=1e-12)
        for coord_type in ('C', 'S'):
            centroid, centroid_no_xref, offset, tensor, inertia = results[coord_type]
            assert np.allclose(centroid, centroid_r, atol=1e-12), (coord_type, centroid, centroid_r)
            assert np.allclose(centroid_no_xref, centroid_r, atol=1e-12), coord_type
            assert np.allclose(offset, offset_r, atol=1e-12), coord_type
            assert np.allclose(tensor, tensor_r, atol=1e-12), coord_type
            assert np.allclose(inertia, inertia_r, atol=1e-12), coord_type


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
