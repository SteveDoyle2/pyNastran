import unittest

import os
import numpy as np
import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.mesh_utils.mass_properties import (
    mass_properties, mass_properties_nsm, mass_properties_breakdown)

PKG_PATH = pyNastran.__path__[0]
mesh_utils_path = os.path.join(PKG_PATH, 'bdf', 'mesh_utils', 'test')


class TestMass(unittest.TestCase):

    def verify_pcomp_element(self, element, mass, area, centroid, normal):
        #print(object_methods(element, 'all'))
        self.assertAlmostEqual(element.Mass(), mass, msg='mass=%s expected=%s' % (element.Mass(), mass))
        self.assertAlmostEqual(element.Area(), area, msg='area=%s expected=%s' % (element.Area(), area))
        self.assertTrue(all(element.Centroid() == centroid), msg='centroid=%s expected=%s' % (element.Centroid(), centroid))
        self.assertTrue(all(element.Normal() == normal), msg='normal=%s expected=%s' % (element.Normal(), normal))
        with self.assertRaises(AttributeError):
            element.Volume()
        with self.assertRaises(AttributeError):
            element.Length()

    def verify_pshell_element(self, element, mass, area, centroid, normal, nsm):
        #print(object_methods(element, 'all'))
        self.assertAlmostEqual(element.Mass(), mass, msg='mass=%s expected=%s' % (element.Mass(), mass))
        self.assertAlmostEqual(element.Area(), area, msg='area=%s expected=%s' % (element.Area(), area))
        self.assertAlmostEqual(element.Nsm(), nsm, msg='nsm=%s expected=%s' % (element.Nsm(), nsm))
        self.assertTrue(all(element.Centroid() == centroid), msg='centroid=%s expected=%s' % (element.Centroid(), centroid))
        self.assertTrue(all(element.Normal() == normal), msg='normal=%s expected=%s' % (element.Normal(), normal))
        with self.assertRaises(AttributeError):
            element.Volume()
        with self.assertRaises(AttributeError):
            element.Length()

    def verify_psolid_element(self, element, mass, volume, centroid, rho, E=None, G=None, nu=None):
        #print(object_methods(element, 'all'))
        self.assertAlmostEqual(element.Volume(), volume, msg='volume=%s expected=%s' % (element.Volume(), volume))
        self.assertTrue(np.allclose(element.Centroid(), centroid), msg='centroid=%s expected=%s' % (element.Centroid(), centroid))
        if rho:
            self.assertAlmostEqual(element.Rho(), rho, msg='rho=%s expected=%s' % (element.Rho(), rho))
            self.assertAlmostEqual(element.pid_ref.Rho(), rho, msg='rho=%s expected=%s' % (element.pid_ref.Rho(), rho))
            self.assertEqual(element.pid_ref.mid_ref.type, 'MAT1', msg='mass=%s expected=%s' % (element.pid_ref.mid_ref.type, 'MAT1'))
            self.assertAlmostEqual(element.pid_ref.mid_ref.Rho(), rho, msg='rho=%s expected=%s' % (element.pid_ref.mid_ref.Rho(), rho))

        self.assertAlmostEqual(element.Mass(), mass, msg='mass=%s expected=%s' % (element.Mass(), mass))

        if E:
            self.assertAlmostEqual(element.E(), E, msg='E=%s expected=%s' % (element.E(), E))
            self.assertAlmostEqual(element.pid_ref.E(), E, msg='E=%s expected=%s' % (element.pid_ref.E(), E))
            self.assertAlmostEqual(element.pid_ref.mid_ref.E(), E, msg='E=%s expected=%s' % (element.pid_ref.mid_ref.E(), E))
        if G:
            self.assertAlmostEqual(element.G(), G, msg='G=%s expected=%s' % (element.G(), G))
            self.assertAlmostEqual(element.pid_ref.G(), G, msg='G=%s expected=%s' % (element.pid_ref.G(), G))
            self.assertAlmostEqual(element.pid_ref.mid_ref.G(), G, msg='G=%s expected=%s' % (element.pid_ref.mid_ref.G(), G))
        if nu:
            self.assertAlmostEqual(element.Nu(), nu, msg='nu=%s expected=%s' % (element.Nu(), nu))
            self.assertAlmostEqual(element.pid_ref.Nu(), nu, msg='nu=%s expected=%s' % (element.pid_ref.Nu(), nu))
            self.assertAlmostEqual(element.pid_ref.mid_ref.Nu(), nu, msg='nu=%s expected=%s' % (element.pid_ref.mid_ref.Nu(), nu))

        with self.assertRaises(AttributeError):
            element.Area()
        with self.assertRaises(AttributeError):
            element.Length()

    def test_mass_shell_1(self):  # passes
        model = BDF(debug=False, log=None)
        bdfname = os.path.join(mesh_utils_path, 'test_mass.dat')
        model.read_bdf(bdfname, xref=True)

        # quad - pcomp
        quad = model.elements[1]
        mass = 0.12
        area = 1.0
        centroid = np.array([.5, .5, 0.])
        normal = np.array([.0, .0, 1.])
        self.verify_pcomp_element(quad, mass, area, centroid, normal)

        # quad - pshell, nsm=0
        quad = model.elements[3]
        mass = 0.0125
        nsm = 0.
        self.verify_pshell_element(quad, mass, area, centroid, normal, nsm)

        # quad - pshell, nsm=1
        quad = model.elements[5]
        mass = 1.0125 # mass w/o nsm + 1.0 b/c area=1
        nsm = 1.
        self.verify_pshell_element(quad, mass, area, centroid, normal, nsm)

        # tri - pcomp
        tri = model.elements[2]
        mass = 0.06
        area = 0.5
        centroid = np.array([2/3., 1/3., 0.])
        normal = np.array([.0, .0, 1.])
        self.verify_pcomp_element(tri, mass, area, centroid, normal)

        # tri - pshell, nsm=0
        tri = model.elements[4]
        mass = 0.00625
        nsm = 0.
        self.verify_pshell_element(tri, mass, area, centroid, normal, nsm)

        # tri - pshell, nsm=1
        tri = model.elements[6]
        mass = 0.50625 # mass w/o nsm + 0.5 b/c area=0.5
        nsm = 1.
        self.verify_pshell_element(tri, mass, area, centroid, normal, nsm)

    def test_mass_solid_1(self):  # passes
        model = BDF(debug=False, log=None)
        bdfname = os.path.join(mesh_utils_path, 'test_mass.dat')
        model.read_bdf(bdfname, xref=True)

        # hexa - psolid - nsm = 0
        hexa = model.elements[7]
        mass = 0.2
        volume = 2. # l * w * h = 1 * 1 * 2
        rho = 0.1
        E = 1.0
        G = 2.0
        nu = 3.0
        centroid = np.array([0.5, 0.5, 1.0])
        self.verify_psolid_element(hexa, mass, volume, centroid, rho, E, G, nu)

        # tetra - psolid
        tetra = model.elements[8]
        mass = 1/30.
        volume = 1/3. # 1/3 * b * h = 1/3 * 0.5 * 2.0
        rho = 0.1
        E = 1.0
        G = 2.0
        nu = 3.0
        centroid = np.array([0.5, 0.25, 0.5])
        self.verify_psolid_element(tetra, mass, volume, centroid, rho, E, G, nu)

        # penta - psolid
        penta = model.elements[9]
        mass = 0.1
        volume = 1.0 # b * h = 0.5 * 2
        rho = 0.1
        E = 1.0
        G = 2.0
        nu = 3.0
        centroid = np.array([2/3., 1/3., 1.])
        self.verify_psolid_element(penta, mass, volume, centroid, rho, E, G, nu)

        #wtmass = 0.00259
        mass, cg, I = mass_properties(
            model, element_ids=None, mass_ids=None,
            reference_point=None,
            sym_axis=None, scale=None)

        model.params['WTMASS'].values[0] = 1.0
        mass2, cg, I = mass_properties(
            model, element_ids=None, mass_ids=None,
            reference_point=None,
            sym_axis=None, scale=None)
        assert np.allclose(mass, 0.005311658333), 'mass=%s' % mass
        assert np.allclose(mass2, 2.050833333), 'mass2=%s' % mass2

    def test_mass_solid_cpyram(self):
        """
        The contact model is a solid 500 x 100 x 100 block with a mesh of
        CTETRAs, CPYRAMs and CHEXAs, so the cg is in the middle.
        """
        bdf_filename = os.path.join(
            PKG_PATH, '..', 'models', 'contact', 'model1_sim1-solution_1.bdf')
        model = BDF(debug=False, log=None)
        model.read_bdf(bdf_filename)
        for func in (mass_properties, mass_properties_nsm):
            mass, cg = func(model)[:2]
            assert np.allclose(mass, 7.829e-6 * 500. * 100. * 100.), f'mass={mass}'
            assert np.allclose(cg, [250., 50., 50.]), f'cg={cg}'

    def test_mass_properties_element_ids_mass_ids(self):
        """Tests None='all' vs []='none' semantics for element_ids/mass_ids.

        Uses test_mass.dat which has 9 elements (eids 1-9) and no mass
        elements. WTMASS=0.00259.

        Tolerances: mass to 6 decimal places (model masses are O(0.01-1.0)).
        Tests: element filtering, mass_ids=[] with no model masses,
               element_ids=[] returns zero mass, None=all behavior.
        """
        model = BDF(debug=False, log=None)
        bdfname = os.path.join(mesh_utils_path, 'test_mass.dat')
        model.read_bdf(bdfname, xref=True)
        model.params['WTMASS'].values[0] = 1.0

        mass_all, cg_all, I_all = mass_properties(
            model, element_ids=None, mass_ids=None, scale=1.0)

        # element_ids=None, mass_ids=None → all elements, all masses
        # Same as the explicit all-eids list
        all_eids = list(model.elements.keys())
        mass_explicit, cg_explicit, I_explicit = mass_properties(
            model, element_ids=all_eids, mass_ids=None, scale=1.0)
        self.assertAlmostEqual(mass_all, mass_explicit, places=6)
        np.testing.assert_allclose(cg_all, cg_explicit, atol=1e-10)
        np.testing.assert_allclose(I_all, I_explicit, atol=1e-10)

        # mass_ids=[] → no mass elements (model has none, should not crash)
        mass_eids_empty, cg2, I2 = mass_properties(
            model, element_ids=all_eids, mass_ids=[], scale=1.0)
        self.assertAlmostEqual(mass_all, mass_eids_empty, places=6)

        # element_ids=[] → no elements, mass_ids=None → all masses (none here)
        mass_zero, cg_zero, I_zero = mass_properties(
            model, element_ids=[], mass_ids=None, scale=1.0)
        self.assertAlmostEqual(mass_zero, 0.0, places=6)

        # element_ids=[], mass_ids=[] → nothing
        mass_empty, cg_empty, I_empty = mass_properties(
            model, element_ids=[], mass_ids=[], scale=1.0)
        self.assertAlmostEqual(mass_empty, 0.0, places=6)

        # Subset of elements: just the CHEXA (eid=7), mass=0.2
        mass_hexa, cg_hexa, I_hexa = mass_properties(
            model, element_ids=[7], mass_ids=[], scale=1.0)
        self.assertAlmostEqual(mass_hexa, 0.2, places=6)

        # element_ids=None with mass_ids=[] → all elements, no masses
        mass_all_elems, cg3, I3 = mass_properties(
            model, element_ids=None, mass_ids=[], scale=1.0)
        self.assertAlmostEqual(mass_all, mass_all_elems, places=6)

    def test_mass_properties_with_conm2(self):
        """Tests mass_ids filtering on a model with CONM2 mass elements.

        Builds a minimal model: one CQUAD4 (PID=1) + one CONM2 (mass=5.0).
        Tolerances: mass to 6 decimal places.
        Tests: mass_ids=[]/None/[eid] select correct mass contributions.
        """
        model = BDF(debug=False, log=None)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_mat1(1, 1.0e7, None, 0.3, rho=0.1)
        model.add_pshell(1, mid1=1, t=0.1)
        model.add_cquad4(1, 1, [1, 2, 3, 4])
        model.add_conm2(100, 1, mass=5.0)
        model.cross_reference()

        # element mass: rho * t * area = 0.1 * 0.1 * 1.0 = 0.01
        elem_mass = 0.01
        conm2_mass = 5.0

        # All
        mass_all, _, _ = mass_properties(
            model, element_ids=None, mass_ids=None, scale=1.0)
        self.assertAlmostEqual(mass_all, elem_mass + conm2_mass, places=6)

        # Elements only (mass_ids=[])
        mass_elems, _, _ = mass_properties(
            model, element_ids=None, mass_ids=[], scale=1.0)
        self.assertAlmostEqual(mass_elems, elem_mass, places=6)

        # Masses only (element_ids=[])
        mass_masses, _, _ = mass_properties(
            model, element_ids=[], mass_ids=None, scale=1.0)
        self.assertAlmostEqual(mass_masses, conm2_mass, places=6)

        # Specific mass_ids
        mass_specific, _, _ = mass_properties(
            model, element_ids=[], mass_ids=[100], scale=1.0)
        self.assertAlmostEqual(mass_specific, conm2_mass, places=6)

        # Neither
        mass_empty, _, _ = mass_properties(
            model, element_ids=[], mass_ids=[], scale=1.0)
        self.assertAlmostEqual(mass_empty, 0.0, places=6)


    def test_mass_bar_beam_offsets(self):
        """CBAR / CBEAM mass, length and cg between the offset ends (GA + WA, GB + WB).

        A ring of n bars on grids at R = 10 (z = 0) with WA = WB radially inward by
        0.5, so the offset ends are on R = 9.5 (NX 2412 GRDPNT uses this length).
        Tolerances 1e-12 (relative):

        * OFFT GGG, CD = 0: Length = chord at 9.5, Mass = (rho A + nsm) L, total
          mass, cg = 0, Izz = sum m r_mid^2 (r_mid = 9.5 cos(pi / n)) from
          mass_properties and mass_properties_nsm.
        * OFFT GGG on grids with a rotated CORD2R CD (WA/WB given in that frame):
          the same numbers.
        * OFFT GOO, WA = WB = (0, 0.5, 0) in the element frame (y radially inward
          via the v vector): both ends move by the same vector, so the length is the
          grid chord and center_of_mass is the chord midpoint - 0.5 r_hat.
        * CBEAM (PBEAM) with the GGG offsets: the same mass and Izz.
        * get_axes: y = -r_hat at the element midpoint, also with X given in the
          rotated CD frame (1e-12).
        """
        n, radius, depth = 16, 10.0, 0.5
        rho, area, nsm = 0.1, 0.2, 0.03
        theta = 2 * np.pi * np.arange(n) / n
        mpl = rho * area + nsm
        r_in = radius - depth
        chord_in = 2 * r_in * np.sin(np.pi / n)
        mass_ref = n * mpl * chord_in
        izz_ref = mass_ref * (r_in * np.cos(np.pi / n)) ** 2   # ring in the x-y plane

        def ring(offt: str, kind: str = 'CBAR', cd: int = 0) -> BDF:
            model = BDF(debug=None)
            model.add_mat1(1, 1.0e7, None, 0.3, rho=rho)
            if kind == 'CBAR':
                model.add_pbar(1, 1, A=area, i1=1.0, i2=1.0, j=1.0, nsm=nsm)
            else:
                model.add_pbeam(1, 1, [0.0], ['NO'], [area], [1.0], [1.0], [0.0], [1.0],
                                nsm=[nsm])
            # rotated rectangular CD: x' = -y, y' = x (90 deg about z)
            model.add_cord2r(5, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0])
            for i, th in enumerate(theta):
                xyz = [radius * np.cos(th), radius * np.sin(th), 0.0]
                model.add_grid(i + 1, xyz, cd=cd)
            for i in range(n):
                j = (i + 1) % n
                mid = (theta[i] + theta[j]) / 2
                v = [-np.cos(mid), -np.sin(mid), 0.0]     # y radially inward
                if offt == 'GOO':
                    wa = wb = [0.0, depth, 0.0]
                else:
                    wa = [-depth * np.cos(theta[i]), -depth * np.sin(theta[i]), 0.0]
                    wb = [-depth * np.cos(theta[j]), -depth * np.sin(theta[j]), 0.0]
                    if cd == 5:      # the same vectors in the CD frame
                        wa = [wa[1], -wa[0], 0.0]
                        wb = [wb[1], -wb[0], 0.0]
                        v = [v[1], -v[0], 0.0]
                if kind == 'CBAR':
                    model.add_cbar(i + 1, 1, [i + 1, j + 1], v, None, offt=offt, wa=wa, wb=wb)
                else:
                    model.add_cbeam(i + 1, 1, [i + 1, j + 1], v, None, offt=offt, wa=wa,
                                    wb=wb)
            model.cross_reference()
            return model

        for offt, kind, cd in (('GGG', 'CBAR', 0), ('GGG', 'CBAR', 5), ('GGG', 'CBEAM', 0)):
            msg = f'{kind} offt={offt} cd={cd}'
            model = ring(offt, kind, cd)
            elem = model.elements[1]
            self.assertAlmostEqual(elem.Length() / chord_in, 1.0, delta=1e-12, msg=msg)
            self.assertAlmostEqual(elem.Mass() / (mpl * chord_in), 1.0, delta=1e-12, msg=msg)
            # X in the CD frame is rotated once (it was rotated twice): y radially inward
            is_failed, (_v, _ihat, yhat, _zhat, _wa, _wb) = elem.get_axes(model)
            np.testing.assert_allclose(yhat, [-np.cos(np.pi / n), -np.sin(np.pi / n), 0.0],
                                       atol=1e-12, err_msg=msg)
            for func in (mass_properties, mass_properties_nsm):
                mass, cg, inertia = func(model)
                self.assertAlmostEqual(mass / mass_ref, 1.0, delta=1e-12, msg=msg)
                self.assertLess(np.abs(cg).max(), 1e-12, msg=msg)
                self.assertAlmostEqual(inertia[2] / izz_ref, 1.0, delta=1e-12, msg=msg)

        model = ring('GOO')
        elem = model.elements[1]
        chord = 2 * radius * np.sin(np.pi / n)
        self.assertAlmostEqual(elem.Length() / chord, 1.0, delta=1e-12)
        mid = np.pi / n
        expected = (radius * np.cos(mid) - depth) * np.array([np.cos(mid), np.sin(mid), 0.0])
        np.testing.assert_allclose(elem.center_of_mass(), expected, atol=1e-12)
        mass = mass_properties(model)[0]
        self.assertAlmostEqual(mass / (n * mpl * chord), 1.0, delta=1e-12)

    def test_mass_symmetry_inertia_cg(self):
        """
        Inertia about the cg of a mirrored half model (sym_axis 'xz', 'xy',
        'yz', and 'xz'+'xy') equals the inertia of the explicitly mirrored
        point masses about their cg.  The half model sits off every plane, so
        the parallel-axis shift to the plane is tested (it used to be missing:
        Ixx/Izz lost 2 m_half y_cg^2 for 'xz').

        Tested for mass_properties and mass_properties_nsm.
        Tolerances: rtol=1e-12 on mass/cg/inertia (same arithmetic, different
        order); atol=1e-9 for terms that are exactly 0.
        """
        xyzs = np.array([
            [1.0, 2.0, 3.0],
            [4.0, 5.0, 0.5],
            [2.0, 8.0, 1.5],
        ])
        masses = np.array([1.0, 2.5, 0.7])
        model = BDF(debug=None)
        for i, (xyz, mass) in enumerate(zip(xyzs, masses)):
            model.add_grid(i + 1, xyz)
            model.add_conm2(i + 1, i + 1, mass)
        model.cross_reference()

        mirrors = {'xz': [1., -1., 1.], 'xy': [1., 1., -1.], 'yz': [-1., 1., 1.]}
        for sym_axis in ['xz', 'xy', 'yz', ['xz', 'xy']]:
            planes = [sym_axis] if isinstance(sym_axis, str) else sym_axis
            mass_all = masses.copy()
            xyz_all = xyzs.copy()
            for plane in planes:
                mass_all = np.hstack([mass_all, mass_all])
                xyz_all = np.vstack([xyz_all, xyz_all * mirrors[plane]])
            cg_expected = (mass_all[:, np.newaxis] * xyz_all).sum(axis=0) / mass_all.sum()
            d = xyz_all - cg_expected
            inertia_expected = np.array([
                (mass_all * (d[:, 1]**2 + d[:, 2]**2)).sum(),
                (mass_all * (d[:, 0]**2 + d[:, 2]**2)).sum(),
                (mass_all * (d[:, 0]**2 + d[:, 1]**2)).sum(),
                (mass_all * d[:, 0] * d[:, 1]).sum(),
                (mass_all * d[:, 0] * d[:, 2]).sum(),
                (mass_all * d[:, 1] * d[:, 2]).sum(),
            ])
            for func in [mass_properties, mass_properties_nsm]:
                mass, cg, inertia = func(model, sym_axis=sym_axis)
                msg = f'{func.__name__} sym_axis={sym_axis}'
                np.testing.assert_allclose(mass, mass_all.sum(), rtol=1e-12, err_msg=msg)
                np.testing.assert_allclose(cg, cg_expected, rtol=1e-12, atol=1e-9, err_msg=msg)
                np.testing.assert_allclose(inertia, inertia_expected,
                                           rtol=1e-12, atol=1e-9, err_msg=msg)

    def test_mass_breakdown_mixed_order_solids(self):
        """
        mass_properties_breakdown supports solids of the same type with and
        without midside nodes.  The model is a 500 x 100 x 100 block with
        4/10 node CTETRAs, 5/13 node CPYRAMs, and 8/20 node CHEXAs.
        """
        bdf_filename = os.path.join(
            PKG_PATH, '..', 'models', 'contact', 'model1_sim1-solution_1.bdf')
        model = BDF(debug=False)
        model.read_bdf(bdf_filename)
        mass = mass_properties_breakdown(model)[0]
        assert np.allclose(mass, 7.829e-6 * 500. * 100. * 100.), f'mass={mass}'


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
