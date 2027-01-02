"""defines various shell element tests"""
import os
from io import StringIO
import unittest
import numpy as np

from cpylog import SimpleLogger
from pyNastran.bdf.bdf import MAT1, BDF, CTRIA3, CQUAD4
from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
from pyNastran.bdf.cards.properties.shell import PCOMP, get_Qbar_matrix
from pyNastran.bdf.cards.materials import get_mat_props_S
from pyNastran.bdf.cards.test.utils import save_load_deck
from pyNastran.op2.data_in_material_coord import get_eid_to_theta_rad
from pyNastran.bdf.mesh_utils.mass_properties import (
    mass_properties, mass_properties_no_xref, mass_properties_nsm,
    mass_properties_breakdown, _breakdown_ipids)


try:
    import matplotlib
    IS_MATPLOTLIB = True
    from pyNastran.bdf.cards.elements.shell_laminate_plot import plot_equivalent_lamina_vs_theta
except ModuleNotFoundError:
    IS_MATPLOTLIB = False
from pyNastran import IS_CI

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if IS_CI else 'warning'


class TestShells(unittest.TestCase):
    def test_pshell(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        pid = 10
        pshell = model.add_pshell(pid, mid1=1, mid2=2, mid3=3, mid4=4, tst=3.14)
        assert ' 3.14' in pshell.rstrip(), pshell.rstrip()

    def _make_cquad4(self, model: BDF,
                     rho: float, nu: float, G: float, E: float,
                     t: float, nsm: float):
        eid = 10
        pid = 20
        mid = 30
        n1 = 1
        n2 = 2
        n3 = 3
        n4 = 4
        A = 2.
        z0_elem = 0.1
        mid2 = mid3 = mid4 = theta_mcid = twelveIt3 = tst = z1 = z2 = None
        #z0_prop =  None

        mass = A * (t * rho + nsm)
        cards = [
            ['grid', n1, 0, 0., 0., 0.],
            ['grid', n2, 0, 2., 0., 0.],
            ['grid', n3, 0, 2., 1., 0.],
            ['grid', n4, 0, 0., 1., 0.],
            ['cquad4', eid, pid, n1, n2, n3, n4, theta_mcid, z0_elem],
            ['pshell', pid, mid, t, mid2, twelveIt3, mid3, tst, nsm, z1, z2],
            ['mat1', mid, E, G, nu, rho],
        ]
        for fields in cards:
            model.add_card(fields, fields[0], is_list=True)
        model.validate()
        model._verify_bdf(xref=False)
        mass_properties_no_xref(model)

        model.cross_reference()
        mass_properties(model)
        model._verify_bdf(xref=True)
        cquad4 = model.Element(eid)
        cquad4.get_edge_axes()
        cquad4.center_of_mass()
        pshell = model.Property(pid)
        node_ids = cquad4.node_ids
        assert node_ids == [n1, n2, n3, n4], node_ids

        # cquad4 / pshell
        self.assertEqual(cquad4.eid, eid)
        self.assertEqual(cquad4.Pid(), pid)
        self.assertEqual(cquad4.Mid(), mid)
        self.assertEqual(cquad4.Nsm(), nsm)
        self.assertEqual(cquad4.Mass(), mass)
        self.assertAlmostEqual(cquad4.MassPerArea(), mass / A)
        self.assertEqual(cquad4.Area(), A)
        self.assertEqual(cquad4.Thickness(), t)
        self.assertEqual(cquad4.zoffset, z0_elem)
        self.assertEqual(pshell.z1, -t/2.)
        #self.assertEqual(cquad4.Rho(), rho)  # removed because of PCOMP

    def _make_ctria3(self, model, rho, nu, G, E, t, nsm):
        eid = 10
        pid = 20
        mid = 30
        n1 = 1
        n2 = 2
        n3 = 3
        mid2 = mid3 = mid4 = theta_mcid = twelveIt3 = tst = z1 = z2 = None
        z0_elem = 0.1

        z0_prop = sb = ft = tref = ge = lam = None
        sout = None
        theta0 = 0.
        theta1 = 30.
        theta2 = 60.
        theta3 = 90.
        A = 2.
        cards = [
            ['grid', n1, 0, 0., 0., 0.],
            ['grid', n2, 0, 4., 0., 0.],
            ['grid', n3, 0, 4., 1., 0.],
            ['ctria3', eid, pid, n1, n2, n3, theta_mcid, z0_elem],   # A = 1/2 * 4 * 1 = 2.
            ['pshell', pid, mid, t, mid2, twelveIt3, mid3, tst, nsm, z1, z2, mid4],

            ['ctria3', eid + 1, pid + 1, n1, n2, n3, theta_mcid, z0_elem],   # A = 1/2 * 4 * 1 = 2.
            [
                'pcomp', pid + 1, z0_prop, nsm, sb, ft, tref, ge, lam,
                mid, t, theta0, sout,
                mid, 2 * t, theta1, sout,
                mid, 3 * t, theta2, sout,
                mid, 4 * t, theta3, sout,
            ],
            ['mat1', mid, E, G, nu, rho],
        ]
        for fields in cards:
            model.add_card(fields, fields[0], is_list=True)
        model.validate()
        model._verify_bdf(xref=False)
        model.cross_reference()
        model._verify_bdf(xref=True)

        # ctria3 / pshell
        ctria3 = model.Element(eid)
        ctria3.get_edge_axes()
        ctria3.center_of_mass()
        node_ids = ctria3.node_ids
        assert node_ids == [n1, n2, n3], node_ids
        mass = A * (t * rho + nsm)
        self.assertEqual(ctria3.eid, eid)
        self.assertEqual(ctria3.Pid(), pid)
        self.assertEqual(ctria3.Mid(), mid)
        self.assertEqual(ctria3.Nsm(), nsm)
        self.assertEqual(ctria3.Mass(), mass)
        self.assertAlmostEqual(ctria3.MassPerArea(), mass / A)
        self.assertEqual(ctria3.Area(), A)
        self.assertAlmostEqual(ctria3.Thickness(), t)
        self.assertEqual(ctria3.MassPerArea(), mass / A)
        self.assertEqual(ctria3.zoffset, z0_elem)
        ctria3.raw_fields()

        # removed because of PCOMP
        # also no E, G, J, Nu, for the same reason
        # what about Mid
        #self.assertEqual(ctria3.Rho(), rho)


        # pshell
        pshell = model.Property(pid)
        self.assertEqual(pshell.Pid(), pid)
        self.assertEqual(pshell.Mid(), mid)
        self.assertEqual(pshell.Nsm(), nsm)
        self.assertEqual(pshell.Thickness(), t)
        self.assertEqual(pshell.Rho(), rho)
        self.assertEqual(pshell.z1, -t / 2.)
        self.assertEqual(pshell.z2, t / 2.)

        # ctria3 / pcomp
        ctria3 = model.Element(eid + 1)
        mass = A * (10 * t * rho + nsm)
        self.assertEqual(ctria3.eid, eid + 1)
        self.assertEqual(ctria3.Pid(), pid + 1)
        #self.assertEqual(ctria3.Mid(), mid)
        self.assertEqual(ctria3.Nsm(), nsm)
        self.assertAlmostEqual(ctria3.Mass(), mass)
        self.assertAlmostEqual(ctria3.MassPerArea(), mass / A)
        self.assertEqual(ctria3.Area(), A)
        self.assertEqual(ctria3.Thickness(), 10 * t)
        #self.assertEqual(ctria3.Rho(), rho)

        # pcomp
        pcomp = model.Property(pid + 1)
        self.assertEqual(pcomp.Pid(), pid + 1)
        self.assertEqual(pcomp.nplies, 4)

        self.assertEqual(pcomp.Mid(0), mid)
        self.assertEqual(pcomp.Nsm(), nsm)

        with self.assertRaises(IndexError):
            self.assertEqual(pcomp.Mid(-1), mid)
        self.assertEqual(pcomp.Mids(), [mid] * 4)
        self.assertEqual(pcomp.Mid(0), mid)
        self.assertEqual(pcomp.Mid(1), mid)
        self.assertEqual(pcomp.Mid(2), mid)
        self.assertEqual(pcomp.Mid(3), mid)
        with self.assertRaises(IndexError):
            self.assertEqual(pcomp.Mid(4), mid)

        with self.assertRaises(IndexError):
            self.assertEqual(pcomp.Thickness(-1), t)
        self.assertEqual(pcomp.Thickness(), 10 * t)
        self.assertEqual(pcomp.Thickness(0), t)
        self.assertEqual(pcomp.Thickness(1), 2 * t)
        self.assertAlmostEqual(pcomp.Thickness(2), 3 * t, places=8) # 0.3
        self.assertEqual(pcomp.Thickness(3), 4 * t)
        with self.assertRaises(IndexError):
            self.assertEqual(pcomp.Thickness(4), 5*t)

        with self.assertRaises(IndexError):
            self.assertEqual(pcomp.Rho(-1), rho)
        self.assertEqual(pcomp.Rho(0), rho)
        self.assertEqual(pcomp.Rho(1), rho)
        self.assertEqual(pcomp.Rho(2), rho)
        self.assertEqual(pcomp.Rho(3), rho)
        with self.assertRaises(IndexError):
            self.assertEqual(pcomp.Rho(4), rho)

        with self.assertRaises(IndexError):
            self.assertEqual(pcomp.Theta(-1), 0.)
        self.assertEqual(pcomp.Theta(0), 0.)
        self.assertEqual(pcomp.Theta(1), 30.)
        self.assertEqual(pcomp.Theta(2), 60.)
        self.assertEqual(pcomp.Theta(3), 90.)
        with self.assertRaises(IndexError):
            self.assertEqual(pcomp.Theta(4), rho)
        self.assertEqual(pcomp.z0, -10*t/2.)

    def test_pshell_01(self):
        """tests a CQUAD4 and a PSHELL"""

        rho = 0.1
        nu = 0.3
        G = None
        E = 1e7
        t = 0.3
        nsm = 0.0

        model = BDF(debug=False)
        self._make_cquad4(model, rho, nu, G, E, t, nsm)

        model = BDF(debug=False)
        self._make_ctria3(model, rho, nu, G, E, t, nsm)

        nsm = 1.0
        model = BDF(debug=False)
        self._make_cquad4(model, rho, nu, G, E, t, nsm)

        model = BDF(debug=False)
        self._make_ctria3(model, rho, nu, G, E, t, nsm)

    def test_cquad4_01(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        eid = 10
        pid = 20
        mid = 30
        n1 = 1
        n2 = 2
        n3 = 3
        n4 = 4
        n5 = 5
        n6 = 6
        #A = 2.
        t = rho = nsm = E = G = nu = 0.1
        mid2 = mid3 = mid4 = twelveIt3 = tst = z1 = z2 = None

        #mass = A * (t * rho + nsm)
        cards = [
            ['grid', n1, 0, 0., 0., 0.],
            ['grid', n2, 0, 2., 0., 0.],
            ['grid', n3, 0, 2., 1., 0.],
            ['grid', n4, 0, 0., 1., 0.],
            ['grid', n5, 0, 0., 0., 0.],
            ['grid', n6, 0, 2., 0., 0.],

            ['cquad4', eid, pid, n1, n2, n3, n4],
            ['cquad4', eid+1, pid, n5, n6, n3, n4],
            ['pshell', pid, mid, t, mid2, twelveIt3, mid3, tst, nsm, z1, z2],
            ['mat1', mid, E, G, nu, rho],
        ]
        for fields in cards:
            model.add_card(fields, fields[0], is_list=True)

        nid = 1
        normal = [0., 0., 1.]
        model.add_snorm(nid, normal, comment='snorm')

        # get node IDs without cross referencing
        eids = [10]
        nids = model.get_node_ids_with_elements(eids)
        assert nids == {1, 2, 3, 4}, nids

        eids = [11]
        nids = model.get_node_ids_with_elements(eids)
        assert nids == {3, 4, 5, 6}, nids

        eids = [10, 11]
        nids = model.get_node_ids_with_elements(eids)
        assert nids == {1, 2, 3, 4, 5, 6}, nids

        params = [
            ('T', 1.0),
            (6, 2.0), # 12I/T3
            (8, 3.0), # 'TST'
        ]
        make_dvprel_optimization(model, params, 'PSHELL', pid)

        # get node IDs with cross referencing
        model.cross_reference()
        model.update_model_by_desvars(xref=True)

        eids = [10]
        nids = model.get_node_ids_with_elements(eids)
        assert nids == {1, 2, 3, 4}, nids

        eids = [11]
        nids = model.get_node_ids_with_elements(eids)
        assert nids == {3, 4, 5, 6}, nids

        eids = [10, 11]
        nids = model.get_node_ids_with_elements(eids)
        assert nids == {1, 2, 3, 4, 5, 6}, nids

        save_load_deck(model)


    def test_pcomp_01(self):
        """asymmetrical, nsm=0.0 and nsm=1.0"""
        #self.pid = data[0]
        #self.z0 = data[1]
        #self.nsm = data[2]
        #self.sb = data[3]
        #self.ft = data[4]
        #self.tref = data[5]
        #self.ge = data[6]
        #self.lam = data[7]
        #Mid = data[8]
        #T = data[9]
        #Theta = data[10]
        #Sout = data[11]

        pid = 1
        z0 = 0.
        nsm = 0.
        sb = 0.
        ft = 0.
        tref = 0.
        ge = 0.
        lam = 'NO' # is_symmetrical YES/NO
        Mid = [1, 2, 3]
        theta = [0., 10., 20.]
        T = [.1, .2, .3]
        sout = [1, 1, 0]  # 0-NO, 1-YES
        data = [pid, z0, nsm, sb, ft, tref, ge, lam, Mid, T, theta, sout]

        p = PCOMP.add_op2_data(data)
        self.assertFalse(p.is_symmetrical)
        self.assertEqual(p.nplies, 3)

        self.assertAlmostEqual(p.Thickness(), 0.6)
        self.assertAlmostEqual(p.Thickness(0), 0.1)
        self.assertAlmostEqual(p.Thickness(1), 0.2)
        self.assertAlmostEqual(p.Thickness(2), 0.3)
        with self.assertRaises(IndexError):
            p.Thickness(3)

        self.assertAlmostEqual(p.Theta(0), 0.)
        self.assertAlmostEqual(p.Theta(1), 10.)
        self.assertAlmostEqual(p.Theta(2), 20.)
        with self.assertRaises(IndexError):
            p.Theta(3)

        self.assertEqual(p.Mid(0), 1)
        self.assertEqual(p.Mid(1), 2)
        self.assertEqual(p.Mid(2), 3)
        with self.assertRaises(IndexError):
            p.Mid(3)

        self.assertEqual(p.Mids(), [1, 2, 3])

        self.assertEqual(p.sout(0), 'YES')
        self.assertEqual(p.sout(1), 'YES')
        self.assertEqual(p.sout(2), 'NO')
        with self.assertRaises(IndexError):
            p.sout(3)

        # material...
        #self.mid = data[0]
        #self.e = data[1]
        #self.g = data[2]
        #self.nu = data[3]
        #self.rho = data[4]
        #self.a = data[5]
        #self.tref = data[6]
        #self.ge = data[7]
        #self.St = data[8]
        #self.Sc = data[9]
        #self.Ss = data[10]
        #self.mcsid = data[11]
        mid = 1
        E = None
        G = None
        nu = None
        rho = 1.0
        a = None
        St = None
        Sc = None
        Ss = None
        mcsid = None
        mat1 = [mid, E, G, nu, rho, a, tref, ge, St, Sc, Ss, mcsid]
        with self.assertRaises(ValueError):
            m = MAT1.add_op2_data(mat1)

        G = 42.
        mat1 = [mid, E, G, nu, rho, a, tref, ge, St, Sc, Ss, mcsid]
        m = MAT1.add_op2_data(mat1)
        nplies = p.nplies
        p.mids_ref = [None] * nplies
        for iply in range(nplies):
            p.mids_ref[iply] = m # MAT1
        p.mids = [mid_ref.mid for mid_ref in p.mids_ref]

        #Rho
        self.assertAlmostEqual(p.Rho(0), 1.0)
        self.assertAlmostEqual(p.Rho(1), 1.0)
        self.assertAlmostEqual(p.Rho(2), 1.0)
        with self.assertRaises(IndexError):
            p.Rho(3)

        # MassPerArea
        self.assertAlmostEqual(p.MassPerArea(), 0.6)
        self.assertAlmostEqual(p.MassPerArea(0), 0.1)
        self.assertAlmostEqual(p.MassPerArea(1), 0.2)
        self.assertAlmostEqual(p.MassPerArea(2), 0.3)
        with self.assertRaises(IndexError):
            p.MassPerArea(3)

        #----------------------
        # change the nsm to 1.0
        p.nsm = 1.0

        self.assertEqual(p.Nsm(), 1.0)
        # MassPerArea
        self.assertAlmostEqual(p.MassPerArea(), 1.6)
        self.assertAlmostEqual(p.MassPerArea(0, method='nplies'), 0.1+1/3.)
        self.assertAlmostEqual(p.MassPerArea(1, method='nplies'), 0.2+1/3.)
        self.assertAlmostEqual(p.MassPerArea(2, method='nplies'), 0.3+1/3.)

        self.assertAlmostEqual(p.MassPerArea(0, method='rho*t'), 0.1+1/6.)
        self.assertAlmostEqual(p.MassPerArea(1, method='rho*t'), 0.2+2/6.)
        self.assertAlmostEqual(p.MassPerArea(2, method='rho*t'), 0.3+3/6.)

        self.assertAlmostEqual(p.MassPerArea(0, method='t'), 0.1+1/6.)
        self.assertAlmostEqual(p.MassPerArea(1, method='t'), 0.2+2/6.)
        self.assertAlmostEqual(p.MassPerArea(2, method='t'), 0.3+3/6.)
        with self.assertRaises(IndexError):
            p.MassPerArea(3, method='nplies')

        z = p.get_z_locations()
        z_expected = np.array([0., T[0], T[0]+T[1], T[0]+T[1]+T[2]])
        for za, ze in zip(z, z_expected):
            self.assertAlmostEqual(za, ze)

        #z0  =
        p.z0 = 1.0
        z_expected = 1.0 + z_expected
        z = p.get_z_locations()
        for za, ze in zip(z, z_expected):
            self.assertAlmostEqual(za, ze)

    def test_pcomp_02(self):
        """symmetrical, nsm=0.0 and nsm=1.0"""
        pid = 1
        z0 = 0.
        nsm = 0.
        sb = 0.
        ft = 0.
        tref = 0.
        ge = 0.
        lam = 'SYM'  # is_symmetrical SYM
        Mid = [1, 2, 3]
        theta = [0., 10., 20.]
        T = [.1, .2, .3]
        sout = [1, 1, 0]  # 0-NO, 1-YES
        data = [pid, z0, nsm, sb, ft, tref, ge, lam, Mid, T, theta, sout]
        p = PCOMP.add_op2_data(data)
        self.assertTrue(p.is_symmetrical)
        self.assertEqual(p.nplies, 6)

        self.assertAlmostEqual(p.Thickness(), 1.2)
        self.assertAlmostEqual(p.Thickness(0), 0.1)
        self.assertAlmostEqual(p.Thickness(1), 0.2)
        self.assertAlmostEqual(p.Thickness(2), 0.3)
        self.assertAlmostEqual(p.Thickness(3), 0.3)
        self.assertAlmostEqual(p.Thickness(4), 0.2)
        self.assertAlmostEqual(p.Thickness(5), 0.1)
        with self.assertRaises(IndexError):
            p.Thickness(6)

        self.assertAlmostEqual(p.Theta(0), 0.)
        self.assertAlmostEqual(p.Theta(1), 10.)
        self.assertAlmostEqual(p.Theta(2), 20.)
        self.assertAlmostEqual(p.Theta(3), 20.)
        self.assertAlmostEqual(p.Theta(4), 10.)
        self.assertAlmostEqual(p.Theta(5), 0.)
        with self.assertRaises(IndexError):
            p.Theta(6)

        self.assertEqual(p.Mid(0), 1)
        self.assertEqual(p.Mid(1), 2)
        self.assertEqual(p.Mid(2), 3)
        self.assertEqual(p.Mid(3), 3)
        self.assertEqual(p.Mid(4), 2)
        self.assertEqual(p.Mid(5), 1)
        with self.assertRaises(IndexError):
            p.Mid(6)

        self.assertEqual(p.Mids(), [1, 2, 3, 3, 2, 1])

        self.assertEqual(p.sout(0), 'YES')
        self.assertEqual(p.sout(1), 'YES')
        self.assertEqual(p.sout(2), 'NO')
        self.assertEqual(p.sout(3), 'NO')
        self.assertEqual(p.sout(4), 'YES')
        self.assertEqual(p.sout(5), 'YES')
        with self.assertRaises(IndexError):
            p.sout(6)


        mid = 1
        E = None
        G = None
        nu = None
        rho = 1.0
        a = None
        St = None
        Sc = None
        Ss = None
        mcsid = None
        mat1 = [mid, E, G, nu, rho, a, tref, ge, St, Sc, Ss, mcsid]
        with self.assertRaises(ValueError):
            m = MAT1.add_op2_data(mat1)

        G = 42.
        mat1 = [mid, E, G, nu, rho, a, tref, ge, St, Sc, Ss, mcsid]
        m = MAT1.add_op2_data(mat1)

        nplies = p.nplies
        assert nplies == 6
        assert len(p.mids) == 3

        # todo: old-style -> update
        npliesi = nplies//2
        p.mids_ref = [None] * npliesi
        for iply in range(npliesi):
            p.mids_ref[iply] = m # MAT1
        p.mids = [mid_ref.mid for mid_ref in p.mids_ref]

        #Rho
        self.assertAlmostEqual(p.Rho(0), 1.0)
        self.assertAlmostEqual(p.Rho(1), 1.0)
        self.assertAlmostEqual(p.Rho(2), 1.0)
        self.assertAlmostEqual(p.Rho(3), 1.0)
        self.assertAlmostEqual(p.Rho(4), 1.0)
        self.assertAlmostEqual(p.Rho(5), 1.0)
        with self.assertRaises(IndexError):
            p.Rho(6)

        # MassPerArea
        self.assertAlmostEqual(p.MassPerArea(), 1.2)
        self.assertAlmostEqual(p.MassPerArea(0), 0.1)
        self.assertAlmostEqual(p.MassPerArea(1), 0.2)
        self.assertAlmostEqual(p.MassPerArea(2), 0.3)
        self.assertAlmostEqual(p.MassPerArea(3), 0.3)
        self.assertAlmostEqual(p.MassPerArea(4), 0.2)
        self.assertAlmostEqual(p.MassPerArea(5), 0.1)
        with self.assertRaises(IndexError):
            p.MassPerArea(6)

        self.assertEqual(p.Nsm(), 0.0)
        #----------------------
        # change the nsm to 1.0
        p.nsm = 1.0

        self.assertEqual(p.Nsm(), 1.0)
        # MassPerArea
        self.assertAlmostEqual(p.MassPerArea(), 2.2)
        self.assertAlmostEqual(p.MassPerArea(0, method='nplies'), 0.1+1/6.)
        self.assertAlmostEqual(p.MassPerArea(1, method='nplies'), 0.2+1/6.)
        self.assertAlmostEqual(p.MassPerArea(2, method='nplies'), 0.3+1/6.)
        self.assertAlmostEqual(p.MassPerArea(3, method='nplies'), 0.3+1/6.)
        self.assertAlmostEqual(p.MassPerArea(4, method='nplies'), 0.2+1/6.)
        self.assertAlmostEqual(p.MassPerArea(5, method='nplies'), 0.1+1/6.)
        with self.assertRaises(IndexError):
            p.MassPerArea(6)

    def test_cshear(self):
        """tests a PSHEAR/CSHEAR"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])

        eid = 10
        pid = 20
        mid = 30
        t = 0.1
        nids = [1, 2, 3, 4]

        cshear = model.add_cshear(eid, pid, nids, comment='cshear')
        pshear = model.add_pshear(pid, mid, t, nsm=0., f1=0., f2=0., comment='')

        dvids = [1]
        coeffs = 1.0
        model.add_dvprel1(1, 'PSHEAR', pid, 'T', dvids, coeffs,
                          p_min=None, p_max=1e20,
                          c0=0.0, validate=True,
                          comment='')
        model.add_desvar(1, 'T', 10.0)

        E = 30.e7
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu, rho=0.1, comment='mat1')
        model.pop_parse_errors()
        model.validate()

        cshear.raw_fields()
        cshear.write_card(size=8)

        pshear.raw_fields()
        pshear.write_card(size=8)
        pshear.write_card(size=16)
        pshear.write_card(size=16, is_double=True)

        model.validate()
        model._verify_bdf(xref=False)
        model.cross_reference()
        model._verify_bdf(xref=True)
        mass_properties(model)

        cshear.write_card(size=8)
        pshear.write_card(size=8)
        model.update_model_by_desvars()
        save_load_deck(model)

    def test_shells(self):
        """tests a CTRIA3/CQUAD4/PSHELL and CTRIA6/CQUAD8/CQUAD/PCOMP"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])

        model.add_grid(5, [.5, 0., 0.])
        model.add_grid(6, [1., 0.5, 0.])
        model.add_grid(7, [.5, 1., 0.])
        model.add_grid(8, [0., .5, 0.])

        model.add_grid(9, [.5, .5, 0.])

        E = 30.e7
        G = None
        nu = 0.3
        model.add_mat1(1, E, G, nu, rho=0.1)
        model.add_mat1(2, E, G, nu, rho=0.1)
        model.add_mat1(3, E, G, nu, rho=0.1)

        pid = 1
        nids = [1, 2, 3]
        model.add_ctria3(1, pid, nids)
        nids = [1, 2, 3, 4]
        model.add_cquad4(2, pid, nids)
        model.add_pshell(pid, mid1=2, t=0.1)

        pid = 2
        nids = [1, 2, 3, 5, 6, 9]
        ctria6 = model.add_ctria6(3, pid, nids, comment='ctria6')

        nids = [1, 2, 3, 4, 5, 6, 7, 8]
        cquad8 = model.add_cquad8(4, pid, nids, comment='cquad8')

        nids = [1, 2, 3, 4, 5, 6, 7, 8, 9]
        cquad = model.add_cquad(5, pid, nids, comment='cquad')

        mids = [1, 2, 3]
        thicknesses = [0.1, 0.2, 0.3]
        pcomp = model.add_pcomp(pid, mids, thicknesses)

        assert pcomp.Thickness() == sum(thicknesses), thicknesses
        assert np.allclose(pcomp.get_thicknesses(), [0.1, 0.2, 0.3]), pcomp.get_thicknesses()
        assert np.allclose(pcomp.get_thetas(), [0., 0., 0.]), pcomp.get_thetas()

        pcomp.lam = 'SYM'
        assert pcomp.Thickness() == sum(thicknesses)*2, thicknesses

        assert np.allclose(pcomp.get_thicknesses(), [0.1, 0.2, 0.3, 0.3, 0.2, 0.1]), pcomp.get_thicknesses()
        assert np.allclose(pcomp.get_thetas(), [0., 0., 0., 0., 0., 0.]), pcomp.get_thetas()
        #---------------------------------------------------
        model.validate()

        ctria6.raw_fields()
        ctria6.write_card(size=8)

        cquad8.raw_fields()
        cquad8.write_card(size=8)

        cquad.raw_fields()
        cquad.write_card(size=8)

        pcomp.raw_fields()
        pcomp.write_card(size=8)
        pcomp.write_card(size=16)
        pcomp.write_card(size=16, is_double=True)


        model._verify_bdf(xref=False)

        params = [('T1', 1.0), ('THETA1', 2.0), ('Z0', 3.0), ('SB', 4.0),
                  ('TREF', 0.0), ('GE', 0.1)]
        make_dvprel_optimization(model, params, 'PCOMP', pid)
        #--------------------------------
        model.cross_reference()
        model._verify_bdf(xref=True)

        model.get_area_breakdown(property_ids=None, stop_if_no_area=True)
        model.get_mass_breakdown(property_ids=None, stop_if_no_mass=True)
        model.get_mass_breakdown_detailed(property_ids=None, stop_if_no_mass=True)
        model.get_volume_breakdown(property_ids=None, stop_if_no_volume=True)
        model.update_model_by_desvars(xref=True)

        ctria6.raw_fields()
        ctria6.write_card(size=8)

        cquad8.raw_fields()
        cquad8.write_card(size=8)

        cquad.raw_fields()
        cquad.write_card(size=8)

        pcomp.raw_fields()
        pcomp.write_card(size=8)
        pcomp.write_card(size=16)
        pcomp.write_card(size=16, is_double=True)
        model._verify_bdf(xref=False)

    def test_trax(self):
        """tests a CTRAX3/CTRAX6/???, which are axisymmetric elements"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])

        model.add_grid(5, [.5, 0., 0.])
        model.add_grid(6, [1., 0.5, 0.])
        model.add_grid(7, [.5, 1., 0.])
        model.add_grid(8, [0., .5, 0.])

        model.add_grid(9, [.5, .5, 0.])

        mid1 = 1
        E = 30.e7
        G = None
        nu = 0.3
        model.add_mat1(mid1, E, G, nu, rho=0.1)
        #model.add_mat1(2, E, G, nu, rho=0.1)
        #model.add_mat1(3, E, G, nu, rho=0.1)

        pid = 1
        nids = [1, 2, 3]
        ctrax3 = model.add_ctrax3(1, pid, nids, theta=0., comment='ctrax3')
        ctrax3.Mass()
        #model.add_pshell(pid, mid1=2, t=0.1)

        psolid = model.add_psolid(pid, mid1, cordm=0, integ=None, stress=None,
                                  isop=None, fctn='SMECH', comment='psolid')

        pid = 2
        nids = [1, 2, 3, 5, 6, 9]
        ctrax6 = model.add_ctrax6(2, pid, nids, theta=0., comment='ctrax6')

        plsolid = model.add_plsolid(pid, mid1, stress_strain='GRID', ge=0.,
                                    comment='plsolid')
        mathp = model.add_mathp(mid1)
        #assert pcomp.Thickness() == sum(thicknesses), thicknesses

        #pcomp.lam = 'SYM'
        #assert pcomp.Thickness() == sum(thicknesses)*2, thicknesses

        model.validate()

        ctrax6.raw_fields()
        ctrax6.write_card(size=8)
        # ctrax6.Mass()

        psolid.raw_fields()
        psolid.write_card(size=8)
        #psolid.write_card(size=16)
        #psolid.write_card(size=16, is_double=True)

        plsolid.raw_fields()
        plsolid.write_card(size=8)
        # plsolid.write_card(size=16)
        # plsolid.write_card(size=16, is_double=True)

        model._verify_bdf(xref=False)

        #--------------------------------
        model.cross_reference()
        model._verify_bdf(xref=True)

        ctrax3.raw_fields()
        ctrax3.write_card(size=8)

        ctrax6.raw_fields()
        ctrax6.write_card(size=8)

        #pcomp.raw_fields()
        #pcomp.write_card(size=8)
        #pcomp.write_card(size=16)
        #pcomp.write_card(size=16, is_double=True)
        save_load_deck(model, run_convert=False)

    def test_plsolid(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        mid = 1
        E = 30.e7
        G = None
        nu = 0.3
        # model.add_mat1(mid, E, G, nu, rho=0.1)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 0., 1.])
        eid = 1
        pid = 1
        mid = 1
        nodes = [1, 2, 3, 4]
        model.add_ctetra(eid, pid, nodes)
        plsolid = model.add_plsolid(pid, mid, stress_strain='GRID', ge=0.,
                                    comment='plsolid')
        mathp = model.add_mathp(mid)
        save_load_deck(model, run_mass_properties=False)

    def test_ctriar_cquadr(self):
        """tests a CTRIAR/PSHELL/MAT8"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        eid = 6
        pid = 13
        nids = [1, 2, 3]
        ctriar = model.add_ctriar(eid, pid, nids, comment='ctriar')
        ctriar.raw_fields()
        ctriar.write_card(size=8, is_double=False)
        ctriar.write_card(size=16, is_double=False)
        ctriar.flip_normal()

        eid = 8
        nids = [1, 2, 3, 4]
        cquadr = model.add_cquadr(eid, pid, nids, comment='cquadr')
        cquadr.raw_fields()
        cquadr.write_card(size=8, is_double=False)
        cquadr.write_card(size=16, is_double=False)
        cquadr.flip_normal()

        mid = 42
        model.add_pshell(pid, mid1=mid, t=0.2)
        e11 = 1e7
        e22 = 1e6
        nu12 = 0.3
        model.add_mat8(mid, e11, e22, nu12)
        model.validate()
        model._verify_bdf(xref=False)
        model.cross_reference()
        model._verify_bdf(xref=True)
        model.uncross_reference()
        model.safe_cross_reference()

        model.get_area_breakdown(property_ids=None, stop_if_no_area=True)
        model.get_mass_breakdown(property_ids=None, stop_if_no_mass=True)
        model.get_mass_breakdown_detailed(property_ids=None, stop_if_no_mass=True)
        model.get_volume_breakdown(property_ids=None, stop_if_no_volume=True)

        save_load_deck(model)

    def test_pgplsn(self):
        """tests a PGPLSN property card"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)

        # create control grid point, mat1 material and pgplsn property
        # test both integer and float-valued knr properties
        for knr in (1, 0.):
            model = BDF(log=log)

            cgrid = model.add_grid(1, [0., 0., 0.])
            mat1 = model.add_mat1(mid=1, E=1e7, G=None, nu=0.3)
            pgplsn = model.add_pgplsn(pid=1, mid=mat1.mid, cgid=cgrid.nid,
                                      t=1.0, kn=knr, kr1=knr, kr2=knr,)

            model.validate()
            model._verify_bdf(xref=False)
            pgplsn.write_card(size=8)
            model.cross_reference()
            model.pop_xref_errors()

            model.uncross_reference()
            model.safe_cross_reference()
            save_load_deck(model)

    def test_cplsts3(self):
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        # cplsts3 = model.cplsts3
        # cplsts4 = model.cplsts4
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        expected_tri_area = 0.5
        expected_quad_area = 1.0

        eid = 10
        pid = 11
        mid = 12
        nids = [1, 2, 3]
        cplsts3 = model.add_cplsts3(eid, pid, nids, theta=0.0, comment='')

        eid += 1
        nids = [1, 2, 3, 4]
        cplsts4 = model.add_cplsts4(eid, pid, nids, theta=0.0, comment='')

        t = 0.31
        rho = 0.13
        model.add_pplane(pid, mid, t=t, nsm=0.0, formulation_option=0, comment='')
        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=rho)
        # model.setup()
        # assert len(cplsts3) == 1, cplsts3
        # assert len(cplsts4) == 1, cplsts4

        expected_tri_mass = t * expected_tri_area * rho
        expected_quad_mass = t * expected_quad_area * rho

        model.cross_reference()
        areai = cplsts3.Area()
        massi = cplsts3.Mass()
        assert np.allclose(areai, expected_tri_area), (areai, expected_tri_area)
        #assert np.allclose(massi, expected_tri_mass), (massi, expected_tri_mass)

        areai = cplsts4.Area()
        massi = cplsts4.Mass()
        assert np.allclose(areai, expected_quad_area), (areai, expected_quad_area)
        #assert np.allclose(massi, expected_quad_mass), (massi, expected_quad_mass)

        save_load_deck(
            model, run_remove_unused=False, run_mass_properties=False,
            run_save_load_hdf5=False,
        )

    def test_cplsts34(self):
        """tests a CPLSTS3, CPLSTS4/PSHELL/MAT8"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        pid = 4
        eid = 3
        nids = [1, 2, 3, 4]
        cplsts4 = model.add_cplsts4(eid, pid, nids, comment='cplsts4')
        cplsts4.flip_normal()

        eid = 5
        nids = [1, 2, 3]
        mid = 10
        cplsts3 = model.add_cplsts3(eid, pid, nids, comment='cplsts3')
        cplsts3.flip_normal()

        pplane = model.add_pplane(pid, mid, t=0.1, nsm=0.,
                                  formulation_option=0, comment='pplane')
        E = 1e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)

        cplsts3.repr_fields()
        cplsts4.repr_fields()

        cplsts3.raw_fields()
        cplsts4.raw_fields()
        pplane.raw_fields()

        model.validate()
        model._verify_bdf(xref=False)
        cplsts3.write_card(size=8)
        cplsts4.write_card(size=8)
        pplane.write_card(size=8)
        model.cross_reference()
        model.pop_xref_errors()
        #cplstn3.write_card(size=8)
        #cplstn4.write_card(size=8)

        model.uncross_reference()
        model.safe_cross_reference()
        save_load_deck(model, run_save_load_hdf5=False)

    def test_cplstn34(self):
        """tests a CPLSTN3, CPLSTN4/PSHELL/MAT8"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        pid = 4
        eid = 3
        nids = [1, 2, 3, 4]
        cplstn4 = model.add_cplstn4(eid, pid, nids, comment='cplstn4')
        cplstn4.flip_normal()

        eid = 5
        nids = [1, 2, 3]
        mid = 10
        cplstn3 = model.add_cplstn3(eid, pid, nids, comment='cplstn3')
        cplstn3.flip_normal()

        pplane = model.add_pplane(pid, mid, t=0.1, nsm=0.,
                                  formulation_option=0, comment='pplane')
        E = 1e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)

        cplstn3.repr_fields()
        cplstn4.repr_fields()

        cplstn3.raw_fields()
        cplstn4.raw_fields()
        pplane.raw_fields()

        model.validate()
        model._verify_bdf(xref=False)
        cplstn3.write_card(size=8)
        cplstn4.write_card(size=8)
        pplane.write_card(size=8)
        model.cross_reference()
        model.pop_xref_errors()
        #cplstn3.write_card(size=8)
        #cplstn4.write_card(size=8)

        model.uncross_reference()
        model.safe_cross_reference()
        save_load_deck(model)

    def test_cplsts68(self):
        """tests a CPLSTS6, CPLSTS8/PSHELL/MAT8"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(5, [.5, 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(6, [1., .5, 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(7, [.5, 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(8, [0., .5, 0.])
        pid = 4
        eid = 3
        nids = [1, 2, 3, 4, 5, 6, 7, 8]
        cplsts8 = model.add_cplsts8(eid, pid, nids, comment='cplstn8')

        eid = 5
        nids = [1, 2, 3, 4, 5, 6]
        mid = 10
        cplsts6 = model.add_cplsts6(eid, pid, nids, comment='cplstn6')
        pplane = model.add_pplane(pid, mid, t=0.1, nsm=0.,
                                  formulation_option=0, comment='pplane')
        E = 1e7
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu)

        cplsts6.raw_fields()
        cplsts8.raw_fields()
        pplane.raw_fields()

        model.validate()
        model._verify_bdf(xref=False)
        cplsts6.write_card(size=8)
        cplsts8.write_card(size=8)
        pplane.write_card(size=8)
        model.cross_reference()
        model.pop_xref_errors()
        #cplstn3.write_card(size=8)
        #cplstn4.write_card(size=8)

        model.uncross_reference()
        model.safe_cross_reference()
        save_load_deck(model)

    def test_cplstn68(self):
        """tests a CPLSTN6, CPLSTN8/PSHELL/MAT8"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(5, [.5, 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(6, [1., .5, 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(7, [.5, 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(8, [0., .5, 0.])
        pid = 4
        eid = 3
        nids = [1, 2, 3, 4, 5, 6, 7, 8]
        cplstn8 = model.add_cplstn8(eid, pid, nids, comment='cplstn8')

        eid = 5
        nids = [1, 2, 3, 4, 5, 6]
        mid = 10
        cplstn6 = model.add_cplstn6(eid, pid, nids, comment='cplstn6')
        pplane = model.add_pplane(pid, mid, t=0.1, nsm=0.,
                                  formulation_option=0, comment='pplane')
        E = 1e7
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu)

        cplstn6.raw_fields()
        cplstn8.raw_fields()
        pplane.raw_fields()

        model.validate()
        model._verify_bdf(xref=False)
        cplstn6.write_card(size=8)
        cplstn8.write_card(size=8)
        pplane.write_card(size=8)
        model.cross_reference()
        model.pop_xref_errors()
        #cplstn3.write_card(size=8)
        #cplstn4.write_card(size=8)

        model.uncross_reference()
        model.safe_cross_reference()
        save_load_deck(model)

    def test_ctrishell68(self):
        """tests a CPLSTN6, CPLSTN8/PSHELL/MAT8"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(5, [.5, 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(6, [1., .5, 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(7, [.5, 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(8, [0., .5, 0.])
        pid = 4
        eid = 3
        nids = [1, 2, 3, 4, 5, 6, 7, 8]
        cquad8 = model.add_cquad8(eid, pid, nids, comment='cquad8')

        eid = 5
        nids = [1, 2, 3, 4, 5, 6]
        mid = 10
        ctria6 = model.add_ctria6(eid, pid, nids, comment='ctria6')
        pplane = model.add_pplane(pid, mid, t=0.1, nsm=0.,
                                  formulation_option=0, comment='pplane')
        E = 1e7
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu)

        ctria6.raw_fields()
        cquad8.raw_fields()
        pplane.raw_fields()

        model.validate()
        model._verify_bdf(xref=False)
        ctria6.write_card(size=8)
        cquad8.write_card(size=8)
        pplane.write_card(size=8)
        model.cross_reference()
        model.pop_xref_errors()

        model.uncross_reference()
        model.safe_cross_reference()
        save_load_deck(model, run_test_bdf=False)
        #mass_properties(model)

    def test_shear(self):
        """tests a CSHEAR, PSHEAR"""
        pid = 10
        pid_pshell = 11

        mid = 100
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        nsm = 10.0
        t = 1.0
        rho = 1.0
        cshear = model.add_cshear(10, pid, [1, 2, 3, 4],
                                  comment='cshear')

        cquad4 = model.add_cquad4(14, pid_pshell, [1, 2, 3, 4],
                                  comment='cquad4')
        model.add_pshear(pid, mid, t=t,
                         nsm=nsm, f1=0., f2=0., comment='pshear')
        model.add_pshell(pid_pshell, mid1=mid, t=t, mid2=None, twelveIt3=1.0,
                         mid3=None, tst=0.833333,
                         nsm=nsm, z1=None, z2=None,
                         mid4=None, comment='')

        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=rho)
        model.validate()

        model.cross_reference()
        model.pop_xref_errors()

        area = 1.0
        mass_expected = area * (rho * t + nsm)
        mass = mass_properties(model, )[0]
        assert np.allclose(mass, mass_expected*2), 'mass_properties all: mass=%s mass_expected=%s' % (mass, mass_expected*2)

        mass = mass_properties(model, element_ids=10)[0]
        assert np.allclose(mass, mass_expected), 'mass_properties reduced: mass=%s mass_expected=%s' % (mass, mass_expected)

        mass = mass_properties_nsm(model)[0]
        assert np.allclose(mass, mass_expected*2), 'mass_properties_nsm all: mass=%s mass_expected=%s' % (mass, mass_expected*2)

        mass = mass_properties_nsm(model, element_ids=10)[0]
        assert np.allclose(mass, mass_expected), 'mass_properties_nsm reduced: mass=%s mass_expected=%s' % (mass, mass_expected)

        bdf_file = StringIO()
        model.write_bdf(bdf_file)
        model.uncross_reference()
        model.cross_reference()
        model.pop_xref_errors()

        model.get_area_breakdown(property_ids=None, stop_if_no_area=True)
        model.get_mass_breakdown(property_ids=None, stop_if_no_mass=True)
        model.get_mass_breakdown_detailed(property_ids=None, stop_if_no_mass=True)
        model.get_volume_breakdown(property_ids=None, stop_if_no_volume=True)

        assert np.allclose(cshear.Mass(), mass_expected), cshear.Mass()

        model.uncross_reference()
        model.safe_cross_reference()
        model.uncross_reference()

        #bdf_file = model.write_bdf(bdf_file)

        save_load_deck(model)

    def test_cquadx4(self):
        """tests a CQUADX4"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        eid = 1
        pid = 2
        mid = 3
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        cquadx4 = model.add_cquadx4(eid, pid, [1, 2, 3, 4], theta=0., comment='cquadx4')
        psolid = model.add_psolid(pid, mid, cordm=0, integ=None, stress=None,
                                 isop=None, fctn='SMECH', comment='psolid')
        E = 3.0e7
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu)

        model.cross_reference()
        model.pop_xref_errors()

        mass = mass_properties(model)[0]
        assert np.allclose(mass, 0.0), mass  # TODO: not sure

        model.uncross_reference()
        model.safe_cross_reference()
        model.uncross_reference()
        #bdf_file = model.write_bdf(bdf_file)

        save_load_deck(model)

    def test_ctria6_cquad8_cquad9(self):
        """tests a CQUAD8 and CQUAD9"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        eid = 1
        pid = 10
        mid = 100
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(5, [.5, 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(6, [1., .5, 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(7, [.5, 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(8, [0., .5, 0.])
        model.add_grid(9, [.5, .5, 0.])

        nids = [1, 2, 3, 4, 5, 6, 7, 8]
        cquad8 = model.add_cquad8(eid, pid, nids, theta_mcid=0., comment='cquad8')
        cquad8.flip_normal()

        eid = 2
        nids = [1, 2, 3, 4, 5, 6, 7, 8, 9]
        cquad = model.add_cquad(eid, pid, nids, theta_mcid=0., comment='cquad')
        model.add_pshell(pid, mid1=mid, t=1.0)

        eid = 3
        nids = [1, 2, 3, 5, 6, 9]
        ctria6 = model.add_ctria6(eid, pid, nids, theta_mcid=0., comment='ctria6')
        ctria6.flip_normal()

        eid = 4
        cquad4 = model.add_cquad4(eid, pid, [1, 2, 3, 4])
        cquad4.flip_normal()
        str(cquad4)

        eid = 5
        cquad4 = model.add_cquad4(eid, pid, [1, 2, 3, 4],
                                  tflag=1, T1=2., T2=2., T3=2., T4=2.)
        str(cquad4)

        eid = 6
        ctria3 = model.add_ctria3(eid, pid, [1, 2, 3])
        ctria3.flip_normal()
        str(ctria3)

        eid = 7
        ctria3 = model.add_ctria3(eid, pid, [1, 2, 3],
                                  tflag=1, T1=2., T2=2., T3=2.)
        str(ctria3)
        str(ctria3)

        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=0.1)

        model.cross_reference()
        model.pop_xref_errors()

        ctria3.flip_normal()
        cquad4.flip_normal()
        ctria6.flip_normal()
        cquad8.flip_normal()

        assert len(ctria6.Centroid()) == 3, ctria6.Centroid()
        assert len(ctria6.center_of_mass()) == 3, ctria6.center_of_mass()

        assert np.allclose(cquad8.Mass(), 0.1), cquad8.Mass()
        assert np.allclose(cquad.Mass(), 0.1), cquad.Mass()
        assert np.allclose(ctria6.Mass(), 0.05), ctria6.Mass()

        model.get_area_breakdown(property_ids=None, stop_if_no_area=True)
        model.get_mass_breakdown(property_ids=None, stop_if_no_mass=True)
        model.get_mass_breakdown_detailed(property_ids=None, stop_if_no_mass=True)
        model.get_volume_breakdown(property_ids=None, stop_if_no_volume=True)

        save_load_deck(model)

    def test_cquadx8(self):
        """tests a CQUADX, CTRIAX, CTRIAX6"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        eid = 1
        pid = 10
        mid = 100
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(5, [.5, 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(6, [1., .5, 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(7, [.5, 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(8, [0., .5, 0.])
        model.add_grid(9, [.5, .5, 0.])
        nids = [1, 2, 3, 4, 5, 6, 7, 8]
        model.add_cquadx8(eid, pid, nids, theta=0., comment='cquadx8')

        eid = 2
        # 4---7---3
        # |     / |
        # 8   9   6
        # |/      |
        # 1---5---2
        nids = [1, 2, 3, 5, 6, 9]
        model.add_ctriax(eid, pid, nids, theta_mcid=0., comment='ctriax')

        eid = 3
        nids = [1, 5, 2, 6, 3, 9]
        model.add_ctriax6(eid, mid, nids, theta=0., comment='ctriax6')

        model.add_psolid(pid, mid)

        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)

        model.cross_reference()
        model.pop_xref_errors()
        save_load_deck(model, run_test_bdf=False)

    def test_shell_mcid(self):
        """tests that mcids=0 are correctly identified as not 0.0 and thus not dropped"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])

        eid = 10
        pid = 100
        mid = 1000
        model.add_ctria3(eid, pid, [1, 2, 3], zoffset=0., theta_mcid=0, tflag=0,
                         T1=None, T2=None, T3=None,
                         comment='')

        eid = 11
        model.add_cquad4(eid, pid, [1, 2,3, 4], theta_mcid=0, zoffset=0., tflag=0,
                         T1=None, T2=None, T3=None, T4=None, comment='')

        pshell = model.add_pshell(pid, mid1=mid, t=0.1, mid2=mid, twelveIt3=1.0,
                                  mid3=None, tst=0.833333,
                                  nsm=0.0, z1=None, z2=None,
                                  mid4=None, comment='')
        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)
        #print(model.elements[11])
        assert model.elements[10].rstrip() == 'CTRIA3        10     100       1       2       3       0'
        assert model.elements[11].rstrip() == 'CQUAD4        11     100       1       2       3       4       0'
        assert model.elements[10].write_card().rstrip() == 'CTRIA3        10     100       1       2       3       0'

        model.cross_reference()
        unused_ABD = pshell.get_ABD_matrices(theta_offset=0.)
        assert model.elements[10].rstrip() == 'CTRIA3        10     100       1       2       3       0'
        assert model.elements[11].rstrip() == 'CQUAD4        11     100       1       2       3       4       0'

        model.uncross_reference()
        assert model.elements[10].rstrip() == 'CTRIA3        10     100       1       2       3       0'
        assert model.elements[11].rstrip() == 'CQUAD4        11     100       1       2       3       4       0'
        model.safe_cross_reference()
        model.uncross_reference()
        assert model.elements[10].rstrip() == 'CTRIA3        10     100       1       2       3       0'
        assert model.elements[11].rstrip() == 'CQUAD4        11     100       1       2       3       4       0'

        model2 = save_load_deck(model)
        model2.elements[10].comment = ''
        assert model2.elements[10].rstrip() == 'CTRIA3        10     100       1       2       3       0'
        assert model2.elements[11].rstrip() == 'CQUAD4        11     100       1       2       3       4       0'

    def test_pshell_abd_fiber_distances(self):
        """the bending stiffness of a PSHELL doesn't depend on Z1/Z2"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        E = 1.0e7
        nu = 0.3
        t = 0.1
        twelveIt3 = 2.5
        model.add_mat1(1, E, None, nu)
        pshell = model.add_pshell(10, mid1=1, t=t, mid2=1, twelveIt3=twelveIt3,
                                  mid3=1, z1=-0.1, z2=0.1)
        model.cross_reference()
        A, B, D = pshell.get_individual_ABD_matrices()
        Q11 = E / (1. - nu ** 2)
        assert np.allclose(A[0, 0], Q11 * t)
        assert np.allclose(D[0, 0], Q11 * twelveIt3 * t ** 3 / 12.)

    def test_pshell_abd_membrane_bending_coupling(self):
        """the membrane-bending coupling of a PSHELL is T^2 * G4"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        nu = 0.3
        t = 0.1
        model.add_mat1(1, 1.0e7, None, nu)
        model.add_mat1(2, 2.0e5, None, nu)
        pshell = model.add_pshell(10, mid1=1, t=t, mid2=1, mid3=1, mid4=2)
        model.cross_reference()
        A, B, D = pshell.get_individual_ABD_matrices()
        Q11 = 2.0e5 / (1. - nu ** 2)
        assert np.allclose(B[0, 0], Q11 * t ** 2)

    def test_abd_1(self):
        """tests some ABD matrix functionality for a PCOMP"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])

        nids = [1, 2, 3, 4]
        eid = 1
        pid = 10
        mid = 20
        model.add_cquad4(eid, pid, nids, theta_mcid=0.0, zoffset=0.,
                         tflag=0, T1=None, T2=None, T3=None, T4=None, comment='')

        thetas = [0., 45., 90.]
        thicknesses = [0.1] * 3
        mids = len(thicknesses) * [mid]
        pcomp = model.add_pcomp(pid, mids, thicknesses, thetas=None,
                                souts=None, nsm=0., sb=0., ft=None, tref=0., ge=0.,
                                lam=None, z0=0., comment='')
        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)

        #--------------------------
        #e1_e2 = 40.
        #g12_e2 = 0.5
        #nu12 = 0.25
        #e22 = 30e6

        e1_e2 = 3.
        g12_e2 = 0.5
        nu12 = 0.25
        e22 = 1.

        e11 = e1_e2 * e22
        g12 = g12_e2 * e22

        mid8 = 8
        mat8 = model.add_mat8(
            mid8, e11, e22, nu12, g12=g12, g1z=1e8, g2z=1e8, rho=0.,
            a1=0., a2=0., tref=0.,
            Xt=0., Xc=None, Yt=0., Yc=None, S=0., ge=0.,
            F12=0., strn=0., comment='')
        S = get_mat_props_S(mat8)

        pid8 = 8
        pcomp8 = model.add_pcomp(pid8, [mid8], [1.], thetas=[0.],
                                 souts=None, nsm=0., sb=0., ft=None, tref=0., ge=0.,
                                 lam=None, z0=0., comment='')

        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()
        ABD = pcomp.get_ABD_matrices()

        thetad = np.linspace(0., 90., num=91)
        if IS_MATPLOTLIB:
            plot_equivalent_lamina_vs_theta(
                pcomp8, mat8, thetad, plot=True, show=False, close=True,
                png_filename_base='lamina')
            os.remove('lamina_stiffness.png')
            os.remove('lamina_nu.png')

    def test_abd_2(self):
        """tests some ABD matrix functionality for a PCOMP"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)

        #--------------------------
        #PCOMP*              1601                                                *
        #*                                                                    SYM
        #*                      2           0.185            45.0             YES
        #*                      2           0.185            90.0             YES
        #*                      2           0.185           -45.0             YES
        #*                      2           0.185             0.0             YES
        #*                      2           0.185           -45.0             YES
        #*                      2           0.185            90.0             YES
        #*                      2           0.185            45.0             YES
        #*                      2           0.185             0.0             YES
        thetas = [45., 90., -45., 0., -45., 90., 45.0, 0.]
        thicknesses = [0.185] * len(thetas)
        mids = [2] * len(thetas)
        pid = 2
        pcomp_sym = model.add_pcomp(
            pid, mids, thicknesses, thetas=thetas,
            souts=None, nsm=0., sb=0., ft=None, tref=0., ge=0.,
            lam='SYM', z0=None, comment='')

        thetas = [45., 90., -45., 0., -45., 90., 45.0, 0.]
        thetas += thetas[::-1]
        #print(f'*****thetas = {thetas}')
        thicknesses = [0.185] * len(thetas)
        mids = [2] * len(thetas)
        pid = 3
        pcomp_asym = model.add_pcomp(
            pid, mids, thicknesses, thetas=thetas,
            souts=None, nsm=0., sb=0., ft=None, tref=0., ge=0.,
            lam=None, z0=None, comment='')
        mid = 2
        #MAT8*                  2        179000.0          8110.0           0.317*
        #*                 4140.0
        e11 = 179000.
        e22 = 8110.
        nu12 = 0.317
        g12 = 4140.
        model.add_mat8(mid, e11, e22, nu12, g12=g12, g1z=1e8, g2z=1e8,
                       rho=0., a1=0., a2=0., tref=0., Xt=0., Xc=None, Yt=0., Yc=None,
                       S=0., ge=0., F12=0., strn=0., comment='')

        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()
        #ABD = pcomp.get_ABD_matrices()

        #print(f'pcomp_sym:\n{pcomp_sym}')
        ABD2 = pcomp_sym.get_ABD_matrices()
        is_balanced, is_symmetric = pcomp_sym.is_balanced_symmetric(debug=False)
        assert is_symmetric
        A = ABD2[:3, :3]
        B = ABD2[-3:, :3]
        D = ABD2[-3:, -3:]
        #print(ABD2)
        #print(f'A:\n{A}\n')
        #print(f'B:\n{B}\n')
        #print(f'D:\n{D}\n')

        #print('-------------')
        #print(f'pcomp_asym:\n{pcomp_asym}')
        ABD3 = pcomp_asym.get_ABD_matrices()
        is_balanced, is_symmetric = pcomp_asym.is_balanced_symmetric(debug=False)
        assert is_symmetric
        A = ABD3[:3, :3]
        B = ABD3[-3:, :3]
        D = ABD3[-3:, -3:]
        #print(ABD3)
        #print(f'A:\n{A}\n')
        #print(f'B:\n{B}\n')
        #print(f'D:\n{D}\n')
        B = ABD2[:3, -3:]
        assert np.allclose(0., B.sum()), B
        assert np.allclose(ABD2, ABD3), ABD2

    def test_abd3(self):
        """per https://rafaelpsilva07.github.io/composipydocs/notebooks/laminate.html"""
        mid = 1
        e11 = 54870.
        e22 = 18320.
        g12 = 8900.
        nu12 = 0.25

        model = BDF(debug=False, log=None, mode='msc')
        model.add_mat8(
            mid, e11, e22, nu12, g12=g12, g1z=1e8, g2z=1e8, rho=0.,
            a1=0., a2=0., tref=0., Xt=0., Xc=None, Yt=0., Yc=None,
            S=0., ge=0., F12=0., strn=0., comment='')
        pid = 2
        mids = [1, 1, 1]
        thicknesses = [3., 6., 3.]
        thetas = [45., 0., 45.]
        pcomp = model.add_pcomp(pid, mids, thicknesses, thetas, souts=None,
                                nsm=0., sb=0., ft=None, tref=0., ge=0., lam=None, z0=None, comment='')
        model.cross_reference()
        A, B, D = pcomp.get_individual_ABD_matrices()
        #print(A)
        #print(B)
        #print(D)
        #pcomp.get_Ainv_equivalent_pshell(imat_rotation_angle, thickness, degrees=True)

    def test_qbar(self):
        mid = 1
        e11 = 39000.
        e22 = 8300.
        g12 = 4000.
        nu12 = 0.26
        t = 1.0

        model = BDF(debug=False, log=None, mode='msc')
        mat = model.add_mat8(
            mid, e11, e22, nu12, g12=g12, g1z=1e8, g2z=1e8, rho=0.,
            a1=0., a2=0., tref=0., Xt=0., Xc=None, Yt=0., Yc=None,
            S=0., ge=0., F12=0., strn=0., comment='')
        pid = 2
        mids = [1]
        thicknesses = [100.]
        thetas = [0.]
        pcomp = model.add_pcomp(pid, mids, thicknesses, thetas, souts=None,
                                nsm=0., sb=0., ft=None, tref=0., ge=0., lam=None, z0=None, comment='')
        model.cross_reference()
        Q = get_Qbar_matrix(mat, theta=0.)
        #print(Q)

    def test_lax(self):
        """tests adding cards in a lax way"""
        card = ['CTRIA3', '301471', '301003', '301466', '301468', '30071', '0', '0']
        bdf_card = BDFCard(card)
        str(bdf_card)
        card = CTRIA3.add_card_lax(bdf_card)
        str(card)

    def test_tri_theta(self):
        model = BDF(debug=False, log=None, mode='msc')
        rho = 0.
        G = None
        E = 3.0e7
        t = 0.1
        nu = 0.3
        nsm = 0.
        self._make_ctria3(model, rho, nu, G, E, t, nsm)

        eid = 10
        elem = model.elements[eid]

        #['grid', n1, 0, 0., 0., 0.],
        #['grid', n2, 0, 4., 0., 0.],
        #['grid', n3, 0, 4., 1., 0.],

        # element coordinate system and material coordinate system are coincident
        dxyz, centroid, imat, jmat, normal = elem.material_coordinate_system()
        centroid_expected = [2.66666667, 0.33333333, 0.]
        imat_expected = [1., 0., 0.]
        jmat_expected = [0., 1., 0.]
        normal_expected = [0., 0., 1.]

        dxyz, centroid, imat, jmat, normal = elem.element_coordinate_system()
        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

        # ----------------------------------------------------------------
        elem.theta_mcid = 45.
        # theta doesn't change the element coordinate system
        dxyz, centroid, imat, jmat, normal = elem.element_coordinate_system()
        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

        dxyz, centroid, imat, jmat, normal = elem.material_coordinate_system()

        sqrt2_2 = 2 ** 0.5 / 2
        imat_expected = [sqrt2_2, sqrt2_2, 0.]
        jmat_expected = [-sqrt2_2, sqrt2_2, 0.]
        normal_expected = [0., 0., 1.]
        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

        # ----------------------------------------------------------------
        elem.theta_mcid = 90.
        dxyz, centroid, imat, jmat, normal = elem.material_coordinate_system()

        imat_expected = [0., 1., 0.]
        jmat_expected = [-1., 0., 0.]
        normal_expected = [0., 0., 1.]
        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

    def test_quad_theta(self):
        model = BDF(debug=False, log=None, mode='msc')
        rho = 0.
        G = None
        E = 3.0e7
        t = 0.1
        nu = 0.3
        nsm = 0.
        self._make_cquad4(model, rho, nu, G, E, t, nsm)

        eid = 10
        elem: CQUAD4 = model.elements[eid]

        #['grid', n1, 0, 0., 0., 0.],
        #['grid', n2, 0, 2., 0., 0.],
        #['grid', n3, 0, 2., 1., 0.],
        #['grid', n4, 0, 0., 1., 0.],

        # element coordinate system and material coordinate system are coincident
        dxyz, centroid, imat, jmat, normal = elem.material_coordinate_system()
        centroid_expected = [1., 0.5, 0.]
        imat_expected = [1., 0., 0.]
        jmat_expected = [0., 1., 0.]
        normal_expected = [0., 0., 1.]

        dxyz, centroid, imat, jmat, normal = elem.element_coordinate_system()
        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

        # ----------------------------------------------------------------
        elem.theta_mcid = 45.
        # theta doesn't change the element coordinate system
        dxyz, centroid, imat, jmat, normal = elem.element_coordinate_system()
        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

        dxyz, centroid, imat, jmat, normal = elem.material_coordinate_system()

        sqrt2_2 = 2 ** 0.5 / 2
        centroid_expected = [1., 0.5, 0.]
        imat_expected = [sqrt2_2, sqrt2_2, 0.]
        jmat_expected = [-sqrt2_2, sqrt2_2, 0.]
        normal_expected = [0., 0., 1.]
        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal
        # ----------------------------------------------------------------
        elem.theta_mcid = 90.
        dxyz, centroid, imat, jmat, normal = elem.material_coordinate_system()

        imat_expected = [0., 1., 0.]
        jmat_expected = [-1., 0., 0.]
        normal_expected = [0., 0., 1.]
        assert np.allclose(centroid, centroid_expected), centroid
        assert np.allclose(imat, imat_expected), imat
        assert np.allclose(jmat, jmat_expected), jmat
        assert np.allclose(normal, normal_expected), normal

    def test_shell_mcid_cylindrical_spherical(self):
        """tests CORD1C/CORD2C and CORD1S/CORD2S material_coordinate_system projection"""
        model = BDF(debug=False, log=None, mode='nx')
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.add_pshell(1, mid1=1, t=0.1)

        # Standard CORD2C and CORD2S at origin, z=(0,0,1), xz=(1,0,0)
        model.add_cord2c(10, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.add_cord2s(20, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])

        # Quad in z=0 plane centered at (0, 1.5, 0): local e_r = (0, 1, 0), NOT i = (1, 0, 0)
        model.add_grid(1, [-0.5, 1.0, 0.0])
        model.add_grid(2, [0.5, 1.0, 0.0])
        model.add_grid(3, [0.5, 2.0, 0.0])
        model.add_grid(4, [-0.5, 2.0, 0.0])
        model.add_cquad4(1, 1, [1, 2, 3, 4], theta_mcid=10)
        model.add_ctria3(2, 1, [1, 2, 3], theta_mcid=10)

        # Quad in x=1 plane centered at (1, 0.5, 0.5): normal=(1,0,0) == cord2s.i,
        # but local e_R = (1, 0.5, 0.5)/norm projects cleanly onto (0, 1, 1)/sqrt(2)
        model.add_grid(5, [1.0, 0.0, 0.0])
        model.add_grid(6, [1.0, 1.0, 0.0])
        model.add_grid(7, [1.0, 1.0, 1.0])
        model.add_grid(8, [1.0, 0.0, 1.0])
        model.add_cquad4(3, 1, [5, 6, 7, 8], theta_mcid=20)

        # CORD1C / CORD1S via auxiliary grids
        model.add_grid(101, [0.0, 0.0, 0.0])
        model.add_grid(102, [0.0, 0.0, 1.0])
        model.add_grid(103, [1.0, 0.0, 0.0])
        model.add_cord1c(30, 101, 102, 103)
        model.add_cord1s(40, 101, 102, 103)
        model.add_cquad4(4, 1, [1, 2, 3, 4], theta_mcid=30)
        model.add_cquad4(5, 1, [5, 6, 7, 8], theta_mcid=40)

        # Degenerate cylinder wall at y=1: normal=(0,1,0) == local e_r -> ValueError
        model.add_grid(9, [-0.5, 1.0, 1.0])
        model.add_grid(10, [0.5, 1.0, 1.0])
        model.add_cquad4(6, 1, [1, 2, 10, 9], theta_mcid=10)

        # Degenerate centroid on cylindrical z-axis / spherical origin -> ValueError
        model.add_grid(11, [-0.5, -0.5, 0.0])
        model.add_grid(12, [0.5, -0.5, 0.0])
        model.add_grid(13, [0.5, 0.5, 0.0])
        model.add_grid(14, [-0.5, 0.5, 0.0])
        model.add_cquad4(7, 1, [11, 12, 13, 14], theta_mcid=10)
        model.add_cquad4(8, 1, [11, 12, 13, 14], theta_mcid=20)

        model.cross_reference()

        _, _, imat1, jmat1, _ = model.elements[1].material_coordinate_system()
        assert np.allclose(imat1, [0., 1., 0.]), imat1
        assert np.allclose(jmat1, [-1., 0., 0.]), jmat1

        # CTRIA3 centroid = (1/6, 4/3, 0) -> e_r = (1, 8, 0) / sqrt(65)
        _, _, imat2, _, _ = model.elements[2].material_coordinate_system()
        e_r_tri = np.array([1., 8., 0.]) / np.hypot(1., 8.)
        assert np.allclose(imat2, e_r_tri), imat2

        sqrt2_2 = 2 ** 0.5 / 2
        _, _, imat3, jmat3, _ = model.elements[3].material_coordinate_system()
        assert np.allclose(imat3, [0., sqrt2_2, sqrt2_2]), imat3
        assert np.allclose(jmat3, [0., -sqrt2_2, sqrt2_2]), jmat3

        _, _, imat4, _, _ = model.elements[4].material_coordinate_system()
        assert np.allclose(imat4, [0., 1., 0.]), imat4
        _, _, imat5, _, _ = model.elements[5].material_coordinate_system()
        assert np.allclose(imat5, [0., sqrt2_2, sqrt2_2]), imat5

        with self.assertRaises(ValueError):
            model.elements[6].material_coordinate_system()
        with self.assertRaises(ValueError):
            model.elements[7].material_coordinate_system()
        with self.assertRaises(ValueError):
            model.elements[8].material_coordinate_system()

    def test_quad_element_coord_skewed(self):
        """
        Quad element x-axis bisects the diagonals; THETA=0 material x is G1->G2

        Tests (QRG CQUAD4, Figure 12-81), for CQUAD4/CQUADR/CQUAD8/CQUAD on a
        flat parallelogram and a flat trapezoid, both in the xy plane and in
        a rotated plane:
         - element i = unit(unit(G3-G1) - unit(G4-G2)), j = n x i
         - i is at alpha = (beta + gamma) / 2 from the diagonals
         - THETA=0 material i = unit(G2-G1) (differs from element i)
         - THETA=30 rotates the material i by 30 deg from G1->G2
         - the signed element->material angle matches
           ``get_eid_to_theta_rad`` (alpha - beta correction) for
           CQUAD4/CQUADR/CQUAD8

        Tolerances: np.allclose defaults (atol=1e-8)
        """
        shapes = {
            'parallelogram': np.array([[0., 0., 0.], [2., 0., 0.], [3., 1., 0.], [1., 1., 0.]]),
            'trapezoid': np.array([[0., 0., 0.], [4., 0., 0.], [3., 2., 0.], [0., 2., 0.]]),
        }
        # rotate the plane so the frame is not just the xy plane
        ang = np.radians(35.)
        rx = np.array([[1., 0., 0.], [0., np.cos(ang), -np.sin(ang)], [0., np.sin(ang), np.cos(ang)]])
        rz = np.array([[np.cos(ang), -np.sin(ang), 0.], [np.sin(ang), np.cos(ang), 0.], [0., 0., 1.]])
        rotation = rz @ rx

        def unit(vec: np.ndarray) -> np.ndarray:
            return vec / np.linalg.norm(vec)

        for shape_name, xyz_flat in shapes.items():
            for is_rotated in [False, True]:
                xyz_corner = xyz_flat @ rotation.T if is_rotated else xyz_flat
                model = BDF(debug=False, log=None, mode='msc')
                mid = 30
                model.add_mat1(mid, 3.0e7, None, 0.3)
                pid = 20
                model.add_pshell(pid, mid1=mid, t=0.1, mid2=mid)
                for inid, xyz in enumerate(xyz_corner):
                    model.add_grid(inid + 1, xyz)
                # mid-side (5-8) and center (9) nodes for CQUAD8/CQUAD
                for inid in range(4):
                    xyz = (xyz_corner[inid] + xyz_corner[(inid + 1) % 4]) / 2.
                    model.add_grid(inid + 5, xyz)
                model.add_grid(9, xyz_corner.mean(axis=0))
                model.add_cquad4(10, pid, [1, 2, 3, 4], theta_mcid=0.)
                model.add_cquadr(11, pid, [1, 2, 3, 4], theta_mcid=0.)
                model.add_cquad8(12, pid, [1, 2, 3, 4, 5, 6, 7, 8], theta_mcid=0.)
                model.add_cquad(13, pid, [1, 2, 3, 4, 5, 6, 7, 8, 9], theta_mcid=0.)
                model.cross_reference()

                g1, g2, g3, g4 = xyz_corner
                d1 = unit(g3 - g1)
                d2 = unit(g4 - g2)
                i_expected = unit(d1 - d2)
                j_expected = unit(d1 + d2)
                n_expected = unit(np.cross(d1, d2))
                g12 = unit(g2 - g1)
                assert not np.allclose(i_expected, g12), (shape_name, i_expected, g12)

                # alpha = (beta + gamma) / 2, measured from the diagonals
                beta = np.arccos(d1 @ g12)
                gamma = np.arccos(d2 @ unit(g1 - g2))
                alpha = (beta + gamma) / 2.
                assert np.isclose(np.arccos(i_expected @ d1), alpha), (shape_name, alpha)

                for eid, elem in sorted(model.elements.items()):
                    msg = f'{shape_name} rotated={is_rotated} {elem.type}'
                    elem.theta_mcid = 0.
                    dxyz, centroid, imat, jmat, normal = elem.element_coordinate_system()
                    assert np.allclose(normal, n_expected), (msg, normal)
                    assert np.allclose(imat, i_expected), (msg, imat)
                    assert np.allclose(jmat, j_expected), (msg, jmat)
                    assert np.allclose(np.cross(imat, jmat), normal), msg

                    dxyz, centroid, imat0, jmat0, normal = elem.material_coordinate_system()
                    assert np.allclose(imat0, g12), (msg, imat0)
                    assert np.allclose(jmat0, np.cross(n_expected, g12)), (msg, jmat0)

                    # THETA rotates from G1->G2, not from the element x-axis
                    elem.theta_mcid = 30.
                    dxyz, centroid, imat30, jmat30, normal = elem.material_coordinate_system()
                    theta = np.radians(30.)
                    imat30_expected = np.cos(theta) * g12 + np.sin(theta) * jmat0
                    assert np.allclose(imat30, imat30_expected), (msg, imat30)
                    # the element frame does not depend on THETA
                    dxyz, centroid, imat, jmat, normal = elem.element_coordinate_system()
                    assert np.allclose(imat, i_expected), (msg, imat)

                # cross-check get_eid_to_theta_rad: theta from the element
                # x-axis to the material x-axis (THETA + alpha - beta)
                eid_to_theta_rad = get_eid_to_theta_rad(model, debug=False)
                for eid in [10, 11, 12]:
                    elem = model.elements[eid]
                    msg = f'{shape_name} rotated={is_rotated} {elem.type}'
                    dxyz, centroid, ielem, jelem, normal = elem.element_coordinate_system()
                    dxyz, centroid, imat, jmat, normal = elem.material_coordinate_system()
                    theta_signed = np.arctan2(np.cross(ielem, imat) @ normal, ielem @ imat)
                    assert np.isclose(eid_to_theta_rad[eid], theta_signed), (
                        msg, eid_to_theta_rad[eid], theta_signed)

    def test_mass_breakdown_pcompg(self):
        """PCOMPG used to be skipped by mass_properties_breakdown"""
        for pid_pcompg in [5, 20]:  # sorts before/after the PSHELL
            with self.subTest(pid_pcompg=pid_pcompg):
                model = _mass_breakdown_model(pid_pcompg)
                total_mass, cg, unused_inertia, mass, cgs, unused_inertias = mass_properties_breakdown(model)

                # [mass + nsm, mass, nsm] per element: PSHELL, PCOMPG, PCOMP
                expected = [0.4, 1.6, 1.6]
                assert np.allclose(mass[:, 0], expected), mass
                assert np.allclose(mass[:, 1], expected), mass
                assert np.allclose(mass[:, 2], 0.), mass
                assert np.allclose(cgs[:, 0], [1., 3., 5.]), cgs

                elem_mass = [model.elements[eid].Mass() for eid in [1, 2, 3]]
                assert np.allclose(elem_mass, expected), elem_mass
                mass_expected, cg_expected, unused_inertia = mass_properties(model)
                assert np.allclose(total_mass, mass_expected), (total_mass, mass_expected)
                assert np.allclose(cg, cg_expected), (cg, cg_expected)

    def test_mass_breakdown_nsm_id(self):
        """nsm_id used to be ignored by mass_properties_breakdown"""
        for pid_pcompg in [5, 20]:
            with self.subTest(pid_pcompg=pid_pcompg):
                model = _mass_breakdown_model(pid_pcompg)
                pid_pcomp = 30
                # 3.0 split by area over the PCOMPG and PCOMP elements
                model.add_nsml1(100, 'PCOMPG', 3.0, [pid_pcompg, pid_pcomp])
                # 0.05/area on PSHELL/PCOMP/PCOMPG elements
                model.add_nsm1(101, 'PSHELL', 0.05, 'ALL')
                # 0.25/area on element 1
                model.add_nsm(102, 'ELEMENT', 1, 0.25)
                model.add_nsmadd(200, [100, 101, 102])
                model.cross_reference()

                # nsm_id: expected nsm per element
                cases = [
                    (100, [0.0, 1.5, 1.5]),
                    (101, [0.2, 0.2, 0.2]),
                    (102, [1.0, 0.0, 0.0]),
                    (200, [1.2, 1.7, 1.7]),
                ]
                structure = np.array([0.4, 1.6, 1.6])
                for nsm_id, nsm_expected in cases:
                    total_mass, cg, unused_inertia, mass, unused_cgs, unused_inertias = mass_properties_breakdown(
                        model, nsm_id=nsm_id)
                    assert np.allclose(mass[:, 1], structure), (nsm_id, mass)
                    assert np.allclose(mass[:, 2], nsm_expected), (nsm_id, mass)
                    assert np.allclose(mass[:, 0], structure + nsm_expected), (nsm_id, mass)

                    mass_expected, cg_expected, unused_inertia = mass_properties_nsm(
                        model, nsm_id=nsm_id, scale=1.0)
                    assert np.allclose(total_mass, mass_expected), (nsm_id, total_mass, mass_expected)
                    assert np.allclose(cg, cg_expected), (nsm_id, cg, cg_expected)

    def test_mass_breakdown_nsml1_pcompg_only(self):
        """a PCOMPG-only model used to crash mass_properties_breakdown"""
        model = BDF(log=SimpleLogger(level=LOG_LEVEL))
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [2., 0., 0.])
        model.add_grid(3, [2., 2., 0.])
        model.add_grid(4, [0., 2., 0.])
        model.add_grid(5, [1., 3., 0.])
        model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
        model.add_pcompg(5, [1, 2], [1, 1], [1., 3.], thetas=[0., 90.])
        model.add_cquad4(1, 5, [1, 2, 3, 4])  # area=4
        model.add_ctria3(2, 5, [4, 3, 5])     # area=1
        model.add_nsml1(10, 'PCOMPG', 2.5, 'ALL')
        model.cross_reference()

        total_mass, unused_cg, unused_inertia, mass, unused_cgs, unused_inertias = mass_properties_breakdown(
            model, nsm_id=10)
        assert np.allclose(mass[:, 1], [1.6, 0.4]), mass
        assert np.allclose(mass[:, 2], [2.0, 0.5]), mass
        mass_expected = mass_properties_nsm(model, nsm_id=10, scale=1.0)[0]
        assert np.allclose(total_mass, 4.5), total_mass
        assert np.allclose(total_mass, mass_expected), (total_mass, mass_expected)

    def test_mass_breakdown_pmic(self):
        """PMIC is massless and allowed on CROD, CTRIA3, CQUAD4, CHEXA, CPENTA, CTETRA, CPYRAM"""
        model = BDF(log=SimpleLogger(level=LOG_LEVEL))
        xyz = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.],
               [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.], [0.5, 0.5, 2.]]
        for nid, xyzi in enumerate(xyz, start=1):
            model.add_grid(nid, xyzi)
        model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
        model.add_pshell(1, mid1=1, t=1.0)
        model.add_pmic(2)
        model.add_cquad4(10, 1, [1, 2, 3, 4])  # mass=0.1
        model.add_cquad4(11, 2, [1, 2, 3, 4])
        model.add_ctria3(12, 2, [1, 2, 3])
        model.add_crod(13, 2, [1, 2])
        model.add_ctetra(14, 2, [1, 2, 3, 5])
        model.add_cpenta(15, 2, [1, 2, 3, 5, 6, 7])
        model.add_chexa(16, 2, [1, 2, 3, 4, 5, 6, 7, 8])
        model.add_cpyram(17, 2, [5, 6, 7, 8, 9])
        model.cross_reference()

        total_mass, unused_cg, unused_inertia, mass, unused_cgs, unused_inertias = mass_properties_breakdown(model)
        assert mass.shape == (8, 3), mass.shape
        assert np.allclose(mass[:, 0], [0.1, 0., 0., 0., 0., 0., 0., 0.]), mass
        assert np.allclose(total_mass, 0.1), total_mass

        elem_mass = [elem.Mass() for eid, elem in sorted(model.elements.items())]
        assert np.allclose(elem_mass, mass[:, 0]), elem_mass
        mass_expected = mass_properties(model)[0]
        assert np.allclose(mass_expected, 0.1), mass_expected

    def test_mass_breakdown_unsupported_pid_message(self):
        """unsupported properties on line/shell/solid elements fail loudly and say why"""
        log = SimpleLogger(level=LOG_LEVEL)
        xyz = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 0., 1.]]
        # (element adder, nodes, property adder); the good property is pid=10,
        # the unsupported one is pid=5 (sorts first) or pid=20 (sorts last)
        cases = [
            ('CROD', lambda m, eid, pid: m.add_crod(eid, pid, [1, 2]),
             lambda m, pid: m.add_prod(pid, 1, A=1.0)),
            ('CTUBE', lambda m, eid, pid: m.add_ctube(eid, pid, [1, 2]),
             lambda m, pid: m.add_ptube(pid, 1, OD1=1.0, t=0.1)),
            ('CBAR', lambda m, eid, pid: m.add_cbar(eid, pid, [1, 2], [0., 0., 1.], None),
             lambda m, pid: m.add_pbar(pid, 1, A=1.0)),
            ('CBEAM', lambda m, eid, pid: m.add_cbeam(eid, pid, [1, 2], [0., 0., 1.], None),
             lambda m, pid: m.add_pbeam(pid, 1, [0.], ['C'], [1.0], [1.], [1.], [0.], [1.])),
            ('CQUAD4', lambda m, eid, pid: m.add_cquad4(eid, pid, [1, 2, 3, 4]),
             lambda m, pid: m.add_pshell(pid, mid1=1, t=1.0)),
            ('CSHEAR', lambda m, eid, pid: m.add_cshear(eid, pid, [1, 2, 3, 4]),
             lambda m, pid: m.add_pshear(pid, 1, 1.0)),
            ('CTETRA', lambda m, eid, pid: m.add_ctetra(eid, pid, [1, 2, 3, 4]),
             lambda m, pid: m.add_psolid(pid, 1)),
        ]
        for etype, add_element, add_property in cases:
            for bad_pid in [5, 20]:
                with self.subTest(etype=etype, bad_pid=bad_pid):
                    model = BDF(log=log)
                    for nid, xyzi in enumerate(xyz, start=1):
                        model.add_grid(nid, xyzi)
                    model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
                    add_property(model, 10)
                    # a massless-by-design property the breakdown doesn't list
                    model.add_pvisc(bad_pid, 1.0, 0.0)
                    add_element(model, 1, 10)
                    add_element(model, 2, bad_pid)
                    model.cross_reference()
                    with self.assertRaises(RuntimeError) as context:
                        mass_properties_breakdown(model)
                    msg = str(context.exception)
                    assert f'PVISC pid={bad_pid} is used by 1 {etype}(s): eids=[2]' in msg, msg

    def test_mass_breakdown_missing_pid(self):
        """an unsupported property must not silently use a neighbor's mass/area"""
        all_pids = np.array([10, 30])
        ipids = _breakdown_ipids(all_pids, np.array([30, 10, 30]), 'CQUAD4')
        assert np.array_equal(ipids, [1, 0, 1]), ipids
        for pids in ([5], [20], [40]):  # before, between, after
            with self.assertRaises(RuntimeError):
                _breakdown_ipids(all_pids, np.array(pids), 'CQUAD4')


def _mass_breakdown_model(pid_pcompg: int) -> BDF:
    """
    Three 2x2 quads in a row (area=4 each), rho=0.1:
      - eid=1: PSHELL pid=10, t=1           -> mass/area=0.1
      - eid=2: PCOMPG pid=pid_pcompg, t=1+3 -> mass/area=0.4
      - eid=3: PCOMP  pid=30, t=2, SYM      -> mass/area=0.4
    """
    model = BDF(log=SimpleLogger(level=LOG_LEVEL))
    for i, x in enumerate([0., 2., 4., 6.]):
        model.add_grid(2 * i + 1, [x, 0., 0.])
        model.add_grid(2 * i + 2, [x, 2., 0.])
    model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
    model.add_pshell(10, mid1=1, t=1.0)
    model.add_pcompg(pid_pcompg, [1, 2], [1, 1], [1., 3.], thetas=[0., 90.])
    model.add_pcomp(30, [1], [2.0], thetas=[45.], lam='SYM')
    model.add_cquad4(1, 10, [1, 3, 4, 2])
    model.add_cquad4(2, pid_pcompg, [3, 5, 6, 4])
    model.add_cquad4(3, 30, [5, 7, 8, 6])
    model.cross_reference()
    return model


def make_dvcrel_optimization(model, params, element_type, eid, i=1):
    """makes a series of DVCREL1 and a DESVAR"""
    j = i
    for ii, (name, desvar_value) in enumerate(params):
        j = i + ii
        dvids = [j]
        coeffs = [1.0]
        model.add_dvcrel1(j, element_type, eid, name, dvids, coeffs,
                          cp_min=None, cp_max=1e20,
                          c0=0.0, validate=True,
                          comment='')
        model.add_desvar(j, 'v%s' % name, desvar_value)
    return j + 1

def make_dvprel_optimization(model, params, prop_type, pid, i=1):
    """makes a series of DVPREL1 and a DESVAR"""
    j = i
    for ii, (name, desvar_value) in enumerate(params):
        j = i + ii
        dvids = [j]
        coeffs = [1.0]
        model.add_dvprel1(j, prop_type, pid, name, dvids, coeffs,
                          p_min=None, p_max=1e20,
                          c0=0.0, validate=True,
                          comment='')
        model.add_desvar(j, 'v%s' % name, desvar_value)
    return j + 1

def make_dvmrel_optimization(model, params, material_type, mid, i=1):
    """makes a series of DVMREL1 and a DESVAR"""
    j = i
    for ii, (name, desvar_value) in enumerate(params):
        j = i + ii
        dvids = [j]
        coeffs = [1.0]
        model.add_dvmrel1(j, material_type, mid, name, dvids, coeffs,
                          mp_min=None, mp_max=1e20,
                          c0=0.0, validate=True,
                          comment='')
        model.add_desvar(j, 'v%s' % name, desvar_value)
    return j + 1


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
