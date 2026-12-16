import os
import unittest
from io import StringIO
import numpy as np

import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.bdf import GRID
from pyNastran.bdf.mesh_utils.loads import (
    sum_forces_moments, sum_forces_moments_elements, get_pload1_nodal_loads)
from pyNastran.bdf.mesh_utils.forces_moments import get_forces_moments_array, get_pressure_faces
from pyNastran.op2.op2 import read_op2
model_path = os.path.join(pyNastran.__path__[0], '..', 'models')


class TestLoadSum(unittest.TestCase):
    def test_loads_sum_01(self):
        """tests FORCE"""
        model = BDF(log=None, debug=None)
        bdf_filename = os.path.join(model_path, 'solid_bending', 'solid_bending.bdf')
        model.read_bdf(bdf_filename)
        loadcase_id = 1

        p0 = np.array([0., 0., 0.])
        F_expected = np.array([23000., 0., 0.])
        M_expected = np.array([0., 33209.869, -22803.951])
        eids = None
        nids = None
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)

        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

    def test_loads_sum_02(self):
        """tests FORCE"""
        model = BDF(log=None, debug=None)
        bdf_filename = os.path.join(model_path, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        model.read_bdf(bdf_filename)
        loadcase_id = 10000

        p0 = np.array([0., 0., 0.])
        F_expected = np.array([0., 0., 10000.])
        M_expected = np.array([5000., -5000., 0.])
        eids = None
        nids = None
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)

        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

        loadcase_id = 123458
        p0 = np.array([0., 0., 0.])
        F_expected = np.array([0., 0., 10000.])
        M_expected = np.array([5000., -5000., 0.])
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)

        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

    def test_loads_sum_03(self):
        """tests N/A"""
        if 0:  # pragma: no cover
            model = BDF(log=None, debug=False)
            bdf_filename = os.path.join(model_path, 'iSat', 'ISat_Launch_Sm_4pt.dat')
            model.read_bdf(bdf_filename)
            loadcase_id = 1

            p0 = array([0., 0., 0.])
            F_expected = array([0., 0., 1.])
            M_expected = array([0., 0., 0.])
            eids = None
            nids = None
            F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
            F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
            assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
            assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)

            self.assertTrue(allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
            self.assertTrue(allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

    def test_loads_sum_04(self):
        """
        tests:
          - 1=FORCE
          - 2=LOAD/FORCE
          - 3=LOAD/PLOAD4
          - 4=LOAD/PLOAD4
          - 5=LOAD/PLOAD4
          - 6=LOAD/PLOAD4
          - 10=PLOAD4
          - 11=PLOAD4
        """
        p0 = np.array([0., 0., 0.])
        model = BDF(log=None, debug=None)
        bdf_filename = os.path.join(model_path, 'plate', 'plate.bdf')
        model.read_bdf(bdf_filename)

        loadcase_id = 1
        F_expected = np.array([600., 0., 0.])
        M_expected = np.array([0., 0., -3000.])
        eids = None
        nids = None
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

        loadcase_id = 2
        F_expected = np.array([600., 0., 0.])
        M_expected = np.array([0., 0., -3000.])
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

        #---------
        loadcase_id = 3
        A = 0.
        for e, element in model.elements.items():
            A += element.Area()
        A_expected = 100.
        self.assertTrue(np.allclose(A, A_expected), 'loadcase_id=%s A_expected=%s A=%s' % (loadcase_id, A_expected, A))
        p = 3.
        #Fi = p * A

        eids = None
        nids = None
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)

        self.assertTrue(np.allclose(p*A, F1[2]), 'loadcase_id=%s p*A=%s F1=%s' % (loadcase_id, p*A, F1))

        F_expected = np.array([0., 0., 300.])
        M_expected = np.array([1500., -1500., 0.])
        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

        #---
        loadcase_id = 10
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

        #---
        loadcase_id = 4
        F_expected = np.array([0., 0., 300.])
        M_expected = np.array([1500., -1500., 0.])
        F_expected *= 5.
        M_expected *= 5.
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        #print('F =', F)
        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

        loadcase_id = 5
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        F_expected = np.array([0., 0., 300.])
        M_expected = np.array([1500., -1500., 0.])
        F_expected *= 7.
        M_expected *= 7.
        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

        loadcase_id = 6
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        F_expected = np.array([0., 0., 300.])
        M_expected = np.array([1500., -1500., 0.])
        F_expected *= 7. * 5.
        M_expected *= 7. * 5.
        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

        #---------
        loadcase_id = 11
        A_expected = 4.
        A = 4.
        p = 3.
        #Fi = p * A
        element = model.elements[1]
        normal = element.Normal()
        normal_expected = np.array([0., 0., 1.])
        self.assertTrue(np.allclose(normal_expected, normal), 'loadcase_id=%s normal_expected=%s normal=%s' % (loadcase_id, normal_expected, normal))
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)

        self.assertTrue(np.allclose(p*A, F1[2]), 'loadcase_id=%s p*A=%s F1=%s' % (loadcase_id, p*A, F1))

        F_expected = np.array([0., 0., 12.])
        M_expected = np.array([12., -12., 0.])
        self.assertTrue(np.allclose(F_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F_expected, F1))
        self.assertTrue(np.allclose(M_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M_expected, M1))

    def test_loads_sum_05(self):
        """
        tests:
         - 1=LOAD/PLOAD4
         - 2=LOAD/PLOAD4/FORCE
         - 5=PLOAD4
         - 6=PLOAD4
         - 1001=PLOAD4
         - 1002=1002
         - 1003=PLOAD
        """
        model = BDF(log=None, debug=None)
        bdf_filename = os.path.join(model_path, 'real', 'loads', 'loads.bdf')
        model.read_bdf(bdf_filename)

        p = 3.
        A = 1.
        n = np.array([0., 0., 1.])
        F1001_expected = p * A * n
        r = np.array([0.5, 1.5, 0.])
        p0 = np.array([0., 0., 0.])
        M1001_expected = np.cross(r, F1001_expected)

        loadcase_id = 1001
        eids = None
        nids = None
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        self.assertTrue(np.allclose(F1001_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F1001_expected, F1))
        self.assertTrue(np.allclose(M1001_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M1001_expected, M1))

        loadcase_id = 1002
        r = np.array([4., 2., 0.])
        F1002_expected = np.array([0., 0., 1.])
        M1002_expected = np.cross(r, F1002_expected)
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        self.assertTrue(np.allclose(F1002_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F1002_expected, F1))
        self.assertTrue(np.allclose(M1002_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M1002_expected, M1))

        loadcase_id = 1
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        self.assertTrue(np.allclose(F1001_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F1001_expected, F1))
        self.assertTrue(np.allclose(M1001_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M1001_expected, M1))

        loadcase_id = 2
        F2_expected = F1001_expected + F1002_expected
        M2_expected = M1001_expected + M1002_expected
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        self.assertTrue(np.allclose(F2_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F2_expected, F1))
        self.assertTrue(np.allclose(M2_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M2_expected, M1))


        F6_expected = 2. * (3. * F1001_expected + 13. * F1002_expected)
        M6_expected = 2. * (3. * M1001_expected + 13. * M1002_expected)

        F7_expected = 7. * 11. * F6_expected
        M7_expected = 7. * 11. * M6_expected
        if 0:  # pragma: no cover
            loadcase_id = 6
            F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
            F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
            assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
            assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
            self.assertTrue(np.allclose(F6_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F6_expected, F1))
            self.assertTrue(np.allclose(M6_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M6_expected, M1))

            loadcase_id = 7
            F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
            F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
            assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
            assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
            self.assertTrue(np.allclose(F7_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F7_expected, F1))
            self.assertTrue(np.allclose(M7_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M7_expected, M1))

        loadcase_id = 5
        p = 2.
        A = 1.
        n = np.array([0., 1., 1.]) / np.sqrt(2.)
        F5_expected = p * A * n
        r = np.array([0.5, 0.5, 0.])
        M5_expected = np.cross(r, F5_expected)
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        self.assertTrue(np.allclose(F5_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F5_expected, F1))
        self.assertTrue(np.allclose(M5_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M5_expected, M1))
        #print('loadcase_id=%s F1=%s M1=%s' % (loadcase_id, F1, M1))

        loadcase_id = 6
        p = 2.
        A = 1.
        n = np.array([0., 0., 0.5]) / 0.5
        F6_expected = p * A * n
        r = np.array([0.5, 0.5, 0.])
        M6_expected = np.cross(r, F6_expected)
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        self.assertTrue(np.allclose(F6_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F6_expected, F1))
        self.assertTrue(np.allclose(M6_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M6_expected, M1))
        #print('loadcase_id=%s F1=%s M1=%s' % (loadcase_id, F1, M1))

        loadcase_id = 1003
        p = 9.
        A = 1.
        n = np.array([0., 0., 1.])
        F1003_expected = p * A * n
        r = np.array([0.5, 0.5, 0.])
        M1003_expected = np.cross(r, F1003_expected)
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        self.assertTrue(np.allclose(F1003_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F1003_expected, F1))
        self.assertTrue(np.allclose(M1003_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M1003_expected, M1))

        loadcase_id = 8
        F8_expected = 2. * (3. * F7_expected + 2. * F1003_expected)
        M8_expected = 2. * (3. * M7_expected + 2. * M1003_expected)
        if 0:  # pragma: no cover
            F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
            F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
            assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
            assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
            self.assertTrue(np.allclose(F8_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F8_expected, F1))
            self.assertTrue(np.allclose(M8_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M8_expected, M1))

        loadcase_id = 800
        p = 3.5
        A = 1.
        n = np.array([0., 0., 1.])
        F800_expected = p * A * n
        r = np.array([3.5, 1.5, 0.])
        M800_expected = np.cross(r, F800_expected)
        if 0:  # pragma: no cover
            F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
            F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
            assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
            assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
            self.assertTrue(np.allclose(F800_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F800_expected, F1))
            self.assertTrue(np.allclose(M800_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M800_expected, M1))

        loadcase_id = 801
        F801_expected = F800_expected
        M801_expected = M800_expected
        if 0:  # pragma: no cover
            F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
            F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
            assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
            assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
            self.assertTrue(np.allclose(F801_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F801_expected, F1))
            self.assertTrue(np.allclose(M801_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M801_expected, M1))

        loadcase_id = 802
        p = 3.5
        A = 0.5
        n = np.array([0., 0., 1.])
        F802_expected = p * A * n
        rx = (3. + 4. + 4.) / 3.
        ry = (1. + 1. + 2.) / 3.
        r = np.array([rx, ry, 0.])
        M802_expected = np.cross(r, F802_expected)
        if 0:  # pragma: no cover
            F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
            F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
            assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
            assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
            self.assertTrue(np.allclose(F802_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F802_expected, F1))
            self.assertTrue(np.allclose(M802_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M802_expected, M1))
        bdf_file = StringIO()
        model.write_bdf(bdf_file, close=False)
        bdf_file.seek(0)
        model.write_bdf(bdf_file, size=16)

    def _test_loads_sum_06(self):
        model = BDF(log=None, debug=False)
        bdf_filename = os.path.join(model_path, 'real', 'loads', 'bars.bdf')
        model.read_bdf(bdf_filename)
        p0 = np.array([0., 0., 0.])

        loadcase_id = 1
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        if 0:  # pragma: no cover
            r = array([0., 0., 0.])
            F1_expected = array([0., 0., 1.])
            M1_expected = np.cross(r, F1_expected)

            F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False)
            F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids, include_grav=False)
            assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
            assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
            self.assertTrue(np.allclose(F1_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F1_expected, F1))
            self.assertTrue(np.allclose(M1_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M1_expected, M1))

    def test_loads_sum_radial_01(self):
        model = BDF(log=None, debug=None)
        model.nodes[1] = GRID(1, cp=1, xyz=[0., 0., 0.], cd=0, ps='', seid=0,
                              comment='')
        cid = 1
        origin = [0., 0., 0.]
        zaxis = [0., 0., 1.]
        xaxis = [1., 0., 0.]
        model.add_cord2c(cid, rid=0, origin=origin, zaxis=zaxis, xzplane=xaxis,
                         comment='')

        sid = 1
        node = 1
        cid = 1
        mag = 1.1
        xyz = [1., 0., 0.]
        unused_radial_force = model.add_force(sid, node, mag, xyz, cid=cid, comment='')

        sid = 2
        xyz = [1., 90., 0.]
        mag = 2.2
        unused_theta_force = model.add_force(sid, node, mag, xyz, cid=cid, comment='')
        model.cross_reference()

        p0 = 1
        eids = None
        nids = None

        loadcase_id = 1
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False,
                                    xyz_cid0=None)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids,
                                             include_grav=False,
                                             xyz_cid0=None)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)

        F1_expected = np.array([1.1, 0., 0.])
        M1_expected = np.array([0., 0., 0.])
        self.assertTrue(np.allclose(F1_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F1_expected, F1))
        self.assertTrue(np.allclose(M1_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M1_expected, M1))

        loadcase_id = 2
        F1, M1 = sum_forces_moments(model, p0, loadcase_id, include_grav=False,
                                    xyz_cid0=None)
        F2, M2 = sum_forces_moments_elements(model, p0, loadcase_id, eids, nids,
                                             include_grav=False,
                                             xyz_cid0=None)
        assert np.allclose(F1, F2), 'F1=%s F2=%s' % (F1, F2)
        assert np.allclose(M1, M2), 'M1=%s M2=%s' % (M1, M2)
        F2_expected = np.array([0., 2.2, 0.])
        M2_expected = np.array([0., 0., 0.])
        self.assertTrue(np.allclose(F2_expected, F1), 'loadcase_id=%s F_expected=%s F1=%s' % (loadcase_id, F2_expected, F1))
        self.assertTrue(np.allclose(M2_expected, M1), 'loadcase_id=%s M_expected=%s M1=%s' % (loadcase_id, M2_expected, M1))

    def test_loads_sum_grav_rforce(self):
        """
        GRAV and RFORCE summation vs NX 2412 OLOAD reference data.

        The reference resultants (about the origin) are sums of NX OLOAD
        grid loads for two models:
        - offset-only CONM2s (CID=0, a rotated CID, CID=-1) with rotary
          inertia: GRAV with a non-unit N (|a| = A*|N|) and RFORCE METHOD=1
          with unit alpha along x, y, z (NX counts CONM2 offsets twice)
        - the same kind of CONM2s plus CBARs and a CONROD, where the lumped
          grid mass (not element centroids) is needed to match the moments

        Tests (tolerances):
        - sum_forces_moments and sum_forces_moments_elements match NX
          (atol=1e-4; OLOAD is float32)
        - include_grav / include_rforce default to False and skip the loads
        - PARAM,WTMASS scales GRAV and RFORCE (rtol=1e-12)
        """
        # NX OLOAD resultants about the origin: [Fx, Fy, Fz, Mx, My, Mz]
        offset_expected = {
            4001: [11.772, -19.62, 39.24, 114.0268, 25.9121, -21.252],
            3001: [0.0, 12.45, -5.897056, -55.05058, -2.690508, 1.365665],
            3002: [-12.45, 0.0, 1.627208, 0.170152, -66.54338, 18.79458],
            3003: [5.897056, -1.627208, 0.0, -0.579919, 20.58869, -35.34396],
        }
        p0 = np.zeros(3)

        def offset_model(wtmass: float = 1.0) -> BDF:
            model = BDF(debug=False, log=None)
            model.add_cord2r(10, [1.0, 2.0, 3.0], [1.0, 2.0, 4.0], [2.0, 3.0, 3.0])
            model.add_grid(1, [1.0, 2.0, 3.0])
            model.add_grid(2, [-2.0, 1.0, 4.0])
            model.add_grid(3, [3.0, -1.0, 0.5])
            model.add_conm2(1, 1, 2.0, X=[0.5, -0.3, 0.2], I=[3.0, 0.4, 2.0, -0.3, 0.2, 1.5])
            model.add_conm2(2, 2, 1.5, cid=10, X=[0.1, 0.7, -0.4],
                            I=[1.0, 0.3, 2.5, 0.1, -0.2, 0.8])
            model.add_conm2(3, 3, 0.5, cid=-1, X=[3.4, -0.6, 1.1],
                            I=[0.2, 0.05, 0.3, 0.0, 0.1, 0.4])
            model.add_grav(4001, 9.81, [0.3, -0.5, 1.0])
            for j in range(3):
                r123 = np.zeros(3)
                r123[j] = 1.0
                model.add_rforce(3001 + j, 0, 0.0, r123, method=1, racc=1.0 / (2 * np.pi))
            if wtmass != 1.0:
                model.add_param('WTMASS', [wtmass])
            model.cross_reference()
            return model

        model = offset_model()
        eids = list(model.masses)
        nids = list(model.nodes)
        for load_id, expected in offset_expected.items():
            for force, moment in (
                    sum_forces_moments(model, p0, load_id,
                                       include_grav=True, include_rforce=True),
                    sum_forces_moments_elements(model, p0, load_id, eids, nids,
                                                include_grav=True, include_rforce=True)):
                assert np.allclose(np.hstack([force, moment]), expected, atol=1e-4), (
                    load_id, np.hstack([force, moment]) - expected)

            # the mass summation is skipped unless requested
            force, moment = sum_forces_moments(model, p0, load_id)
            assert np.allclose(np.hstack([force, moment]), 0.0), load_id

        # PARAM,WTMASS scales the mass for both GRAV and RFORCE
        model_half = offset_model(wtmass=0.5)
        for load_id, expected in offset_expected.items():
            force, moment = sum_forces_moments(model_half, p0, load_id,
                                               include_grav=True, include_rforce=True)
            assert np.allclose(np.hstack([force, moment]), 0.5 * np.array(expected),
                               rtol=1e-12, atol=1e-4), load_id

        # CONM2s plus CBARs/CONROD: element mass must be lumped to the grids
        mixed_expected = {
            3001: [0.0, 13.9555, -37.94096, -339.8398, 150.9138, 44.79211],
            3002: [-13.9555, 0.0, 42.61433, 143.0922, -357.198, 80.73134],
            3003: [37.94096, -42.61433, 0.0, 51.24217, 79.78137, -569.8357],
        }
        model = BDF(debug=False, log=None)
        model.add_cord2r(10, [1.0, 2.0, 3.0], [1.0, 2.0, 4.0], [2.0, 3.0, 3.0])
        model.add_grid(1, [0.0, 0.0, 0.0])
        model.add_grid(2, [10.0, 1.0, 0.0])
        model.add_grid(3, [3.0, 8.0, 2.0])
        model.add_grid(4, [5.0, 3.0, 7.0])
        model.add_conm2(11, 1, 2.0, X=[0.5, -0.3, 0.2], I=[3.0, 0.4, 2.0, -0.3, 0.2, 1.5])
        model.add_conm2(12, 2, 1.5, cid=10, X=[0.1, 0.7, -0.4], I=[1.0, 0.3, 2.5, 0.1, -0.2, 0.8])
        model.add_conm2(13, 3, 3.0)
        model.add_conm2(14, 4, 0.5, cid=-1, X=[5.2, 2.6, 7.1], I=[0.2, 0.0, 0.3, 0.0, 0.0, 0.4])
        model.add_conrod(21, 100, [1, 3], A=0.5)
        model.add_mat1(100, 1.0e7, None, 0.3, rho=0.1)
        model.add_pbar(200, 100, 1.0, 1.0, 1.0, 0.0, 1.0)
        for eid, (n1, n2) in enumerate([(1, 2), (2, 3), (3, 4)], start=31):
            model.add_cbar(eid, 200, [n1, n2], [0.0, 0.0, 1.0], None)
        for j in range(3):
            r123 = np.zeros(3)
            r123[j] = 1.0
            model.add_rforce(3001 + j, 0, 0.0, r123, method=1, racc=1.0 / (2 * np.pi))
        model.cross_reference()
        for load_id, expected in mixed_expected.items():
            force, moment = sum_forces_moments(model, p0, load_id, include_rforce=True)
            assert np.allclose(np.hstack([force, moment]), expected, atol=1e-4), (
                load_id, np.hstack([force, moment]) - expected)


    def test_loads_sum_pload1_nx(self):
        """
        PLOAD1 summation vs NX SPC force resultants.

        Models (pre-generated NX OP2s):
        - unit/pload4/pload1: one CBAR (L=sqrt(2)), 9 subcases:
          concentrated FX/FY/FZ/MX/MY/MZ (FR) and distributed MX/MY/MZ with
          a blank P2 (NX treats a blank P2 as 0.0 -> total = L h P1 / 2)
        - sol_101_elements/static_solid_shell_bar_pload1: FORCE + a
          distributed FX PLOAD1 combined with a LOAD card

        Tests (tolerances):
        - sum_forces_moments / sum_forces_moments_elements and the resultant
          of get_forces_moments_array match -sum(SPC forces) about the origin
          (atol=1e-8 for the unit model; rtol=1e-6 for the float32 model)
        - a blank P2 is read as 0.0
        """
        p0 = np.zeros(3)
        cases = [
            (os.path.join(model_path, 'unit', 'pload4', 'pload1'), 1e-8, 0.0),
            (os.path.join(model_path, 'sol_101_elements',
                          'static_solid_shell_bar_pload1'), 1e-6, 1e-4),
        ]
        for base, atol, rtol in cases:
            model = BDF(debug=None)
            model.read_bdf(base + '.bdf')
            op2 = read_op2(base + '.op2', debug=None)
            for isubcase, subcase in sorted(model.subcases.items()):
                if isubcase == 0:
                    continue
                load_id = subcase.get_int_parameter('LOAD')
                spc = op2.spc_forces[isubcase]
                xyz = np.array([model.nodes[nid].get_position()
                                for nid in spc.node_gridtype[:, 0]])
                f_spc = spc.data[0, :, :3]
                expected = -np.hstack([
                    f_spc.sum(axis=0),
                    spc.data[0, :, 3:].sum(axis=0) + np.cross(xyz, f_spc).sum(axis=0)])

                force1, moment1 = sum_forces_moments(model, p0, load_id)
                force2, moment2 = sum_forces_moments_elements(
                    model, p0, load_id, list(model.elements), list(model.nodes))
                force3, moment3 = _forces_moments_array_resultant(model, load_id)
                for actual in (np.hstack([force1, moment1]),
                               np.hstack([force2, moment2]),
                               np.hstack([force3, moment3])):
                    assert np.allclose(actual, expected, atol=atol, rtol=rtol), (
                        base, isubcase, actual, expected)

        # blank P2 -> 0.0 (subcase 7: PLOAD1,700,3,MX,FR,0.5,10.,1.0)
        model = BDF(debug=None)
        model.read_bdf(os.path.join(model_path, 'unit', 'pload4', 'pload1.bdf'))
        pload1 = model.loads[700][0]
        assert pload1.x2 == 1.0 and pload1.p2 == 0.0, pload1

    def test_loads_sum_pload1_hand(self):
        """
        PLOAD1 on a CBAR/CBEAM vs hand calculations.

        Bar: GA=(0,0,0), GB=(3,4,0), L=5, x=(0,0,1)
        -> ihat=(0.6,0.8,0), jhat=(0,0,1), khat=(0.8,-0.6,0)

        The expected resultant (about the origin) uses the trapezoid centroid,
        xbar = x1 + h (p1 + 2 p2) / (3 (p1 + p2)), which is independent of the
        lever-rule split used in the code.

        Tests (atol=1e-10):
        - TYPE: FX/FY/FZ, FXE/FYE/FZE, MX/MY/MZ, MXE/MYE/MZE
        - SCALE: FR, LE, FRPR, LEPR (projected = L sin(theta); ignored on
          FXE..MZE and on concentrated loads)
        - concentrated, uniform, and linearly varying loads
        - LOAD card scale factors, CBEAM, CBAR offsets (WA/WB)
        - sum_forces_moments == sum_forces_moments_elements (element in/out)
        - get_forces_moments_array: same resultant; the GA/GB split of a
          midspan point load is 50/50 plus the offset moment WA x F
        - CBEND is skipped with a warning (zero load)
        """
        xyz_a = np.array([0., 0., 0.])
        xyz_b = np.array([3., 4., 0.])
        length = 5.0
        ihat = np.array([0.6, 0.8, 0.])
        jhat = np.array([0., 0., 1.])
        khat = np.array([0.8, -0.6, 0.])
        dirs = {
            'X': np.array([1., 0., 0.]), 'Y': np.array([0., 1., 0.]),
            'Z': np.array([0., 0., 1.]),
            'XE': ihat, 'YE': jhat, 'ZE': khat,
        }

        def expected_resultant(load_type: str, scale: str, x1: float, p1: float,
                               x2: float, p2: float, offset=np.zeros(3),
                               factor: float=1.0) -> np.ndarray:
            direction = dirs[load_type[1:]]
            if scale in {'LE', 'LEPR'}:
                x1, x2 = x1 / length, x2 / length
            if x1 == x2:
                total = p1
                xbar = x1
            else:
                h = x2 - x1
                length_eff = length
                if scale.endswith('PR') and not load_type.endswith('E'):
                    length_eff *= np.sqrt(1. - (ihat @ direction) ** 2)
                total = length_eff * h * (p1 + p2) / 2.
                xbar = x1 + h * (p1 + 2 * p2) / (3. * (p1 + p2))
            total *= factor
            r = xyz_a + offset + xbar * (xyz_b - xyz_a)
            if load_type[0] == 'F':
                return np.hstack([total * direction, np.cross(r, total * direction)])
            return np.hstack([np.zeros(3), total * direction])

        model = BDF(debug=None, log=None)
        model.add_grid(1, xyz_a)
        model.add_grid(2, xyz_b)
        model.add_grid(3, [1., 1., 0.])
        model.add_mat1(100, 3.0e7, None, 0.3)
        model.add_pbar(10, 100, A=1., i1=1., i2=1., j=1.)
        model.add_pbeam(20, 100, [0.], ['C'], [1.], [1.], [1.], [0.], [1.])
        model.add_cbar(1, 10, [1, 2], [0., 0., 1.], None)
        model.add_cbeam(2, 20, [1, 2], [0., 0., 1.], None)
        model.add_cbar(3, 10, [1, 2], [0., 0., 1.], None, offt='GGG',
                       wa=[0., 0., 1.], wb=[0., 0., 1.])
        model.add_cbend(4, 30, [1, 2], None, [0., 0., 1.], geom=1)
        model.add_pbend(30, 100, 1, 1., 1., 1., 1.,
                        0., 0., 0., 0., 0., 0., 0., 0., None, None,
                        0., 1.0, 0., 0., None, None, None, None, None, None)

        # (load_type, scale, x1, p1, x2, p2)
        cases = []
        for axis in ['X', 'Y', 'Z', 'XE', 'YE', 'ZE']:
            for kind in 'FM':
                load_type = kind + axis
                cases.extend([
                    (load_type, 'FR', 0.3, 7., 0.3, 0.),     # concentrated
                    (load_type, 'LE', 1.0, 2., 4.0, 6.),     # linear
                    (load_type, 'FR', 0.0, 2., 1.0, 2.),     # uniform
                    (load_type, 'FRPR', 0.2, 1., 0.8, 3.),   # projected
                    (load_type, 'LEPR', 0.0, 4., 5.0, 4.),   # projected
                    (load_type, 'LEPR', 2.5, 4., 2.5, 4.),   # projected point
                ])

        p0 = np.zeros(3)
        sid = 0
        for eid in [1, 2]:
            for case in cases:
                sid += 1
                load_type, scale, x1, p1, x2, p2 = case
                model.add_pload1(sid, eid, load_type, scale, x1, p1, x2=x2, p2=p2)
        model.cross_reference()

        sid = 0
        for eid in [1, 2]:
            for case in cases:
                sid += 1
                expected = expected_resultant(*case)
                _check_sum(model, p0, sid, expected, eid, atol=1e-10)

        # spot checks of the reference formula itself
        # FY uniform 2 over L=5 at the midpoint (1.5, 2, 0)
        assert np.allclose(expected_resultant('FY', 'FR', 0., 2., 1., 2.),
                           [0., 10., 0., 0., 0., 15.])
        # FY LEPR on a 3-4-5 bar: projected length is 3 -> F=12
        assert np.allclose(expected_resultant('FY', 'LEPR', 0., 4., 5., 4.)[:3],
                           [0., 12., 0.])

        # offsets: FY=10 at midspan on z+1 line -> r=(1.5,2,1)
        model.add_pload1(1001, 3, 'FY', 'FR', 0.5, 10.)
        # LOAD card scale factor: 2.0 * 1.5 = 3.0
        model.add_load(1002, 2.0, [1.5], [1003])
        model.add_pload1(1003, 1, 'FZE', 'LE', 1., 2., x2=4., p2=6.)
        # CBEND is skipped
        model.add_pload1(1004, 4, 'FY', 'FR', 0.5, 10.)
        model.cross_reference()

        expected = expected_resultant('FY', 'FR', 0.5, 10., 0.5, 0.,
                                      offset=np.array([0., 0., 1.]))
        assert np.allclose(expected, [0., 10., 0., -10., 0., 15.])
        _check_sum(model, p0, 1001, expected, 3, atol=1e-10)
        expected = expected_resultant('FZE', 'LE', 1., 2., 4., 6., factor=3.0)
        _check_sum(model, p0, 1002, expected, 1, atol=1e-10)
        _check_sum(model, p0, 1004, np.zeros(6), 4, atol=0.0)

        # lever-rule split of a midspan load + offset moment WA x F
        nids, forces, moments = get_pload1_nodal_loads(model, model.loads[1001][0], 1.0)
        assert nids == [1, 2]
        assert np.allclose(forces, [[0., 5., 0.], [0., 5., 0.]])
        assert np.allclose(moments, [[-5., 0., 0.], [-5., 0., 0.]])

    def test_forces_moments_array_point_loads(self):
        """
        get_forces_moments_array for nodal loads vs hand calculations.

        Tests (atol=1e-12):
        - FORCE/MOMENT in a rotated CORD2R are rotated to basic
        - FORCE1/FORCE2/MOMENT1/MOMENT2 are included (were skipped)
        - the LOAD card scale factor is applied (including SLOAD)
        - the resultant matches sum_forces_moments
        """
        model = BDF(debug=None, log=None)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [0., 1., 0.])
        model.add_grid(4, [0., 0., 1.])
        # cid=10: x'=y, y'=-x, z'=z (90 deg about z)
        model.add_cord2r(10, [0., 0., 0.], [0., 0., 1.], [0., 1., 0.])
        model.add_load(100, 2.0, [1.0, 0.5], [1, 2])
        model.add_force(1, 2, 3.0, [1., 0., 0.], cid=10)    # 6*y on node 2
        model.add_moment(1, 3, 1.0, [0., 1., 0.], cid=10)   # -2*x on node 3
        model.add_force1(1, 4, 2.0, 1, 2)                   # 4*x on node 4
        model.add_force2(2, 3, 4.0, 1, 2, 1, 3)             # 4*z on node 3
        model.add_moment1(2, 2, 2.0, 1, 4)                  # 2*z on node 2
        model.add_moment2(2, 4, 2.0, 1, 2, 1, 3)            # 2*z on node 4
        model.add_sload(3, [1], [5.0])
        model.add_load(200, 2.0, [1.5], [3])
        model.cross_reference()

        nid_map = {1: 0, 2: 1, 3: 2, 4: 3}
        expected_forces = np.zeros((4, 3))
        expected_moments = np.zeros((4, 3))
        expected_forces[1] = [0., 6., 0.]
        expected_moments[2] = [-2., 0., 0.]
        expected_forces[3] = [4., 0., 0.]
        expected_forces[2] = [0., 0., 4.]
        expected_moments[1] = [0., 0., 2.]
        expected_moments[3] = [0., 0., 2.]

        is_loads, (unused_pressures, forces, moments, unused_spcd) = get_forces_moments_array(
            model, np.zeros(3), 100, {}, 4, np.zeros((0, 3)), set(), nid_map,
            fdtype='float64')
        assert is_loads
        assert np.allclose(forces, expected_forces, atol=1e-12), forces
        assert np.allclose(moments, expected_moments, atol=1e-12), moments

        force, moment = _forces_moments_array_resultant(model, 100)
        force2, moment2 = sum_forces_moments(model, np.zeros(3), 100)
        assert np.allclose(force, force2, atol=1e-12), (force, force2)
        assert np.allclose(moment, moment2, atol=1e-12), (moment, moment2)

        is_loads, (unused_pressures, forces, moments, unused_spcd) = get_forces_moments_array(
            model, np.zeros(3), 200, {}, 4, np.zeros((0, 3)), set(), nid_map,
            fdtype='float64')
        assert np.allclose(forces[0], [15., 0., 0.]), forces


    def test_pressure_faces(self):
        """
        Tests get_pressure_faces on a CHEXA/CTETRA/CPENTA/CQUAD4 model

        Tests (exact unless noted):
         - one face per loaded element face; triangle faces repeat node 1
         - face areas and centroids
         - positive pressure acts into a solid face and along a shell normal
         - the outward normal points away from the solid
         - a face loaded twice in a LOAD combination has the summed pressure
         - PLOAD2 on a shell
         - the summed face forces match sum_forces_moments (atol=1e-8)
        """
        model = get_pressure_faces_model()
        faces = get_pressure_faces(model, 10)
        assert faces.nfaces == 6, faces
        assert faces.eids.tolist() == [1, 1, 2, 3, 3, 4]
        assert faces.nnodes.tolist() == [4, 4, 3, 3, 4, 4]
        assert np.allclose(faces.area, [1., 1., 0.5, 0.5, 1., 1.])
        assert np.allclose(faces.pressure, [5., 2., 3., 4., 6., 7.])
        assert np.allclose(faces.centroid[0], [0.5, 0.5, 1.])
        assert np.allclose(faces.centroid[2], [7/3, 1/3, 0.])
        expected_direction = np.array([
            [0., 0., -1.],  # hexa top -> inward
            [0., 0., 1.],   # hexa bottom -> inward
            [0., 0., 1.],   # tetra z=0 -> inward
            [0., 0., -1.],  # penta top triangle -> inward
            [0., 1., 0.],   # penta y=0 quad -> inward
            [0., 0., 1.],   # quad -> along the normal
        ])
        assert np.allclose(faces.load_direction, expected_direction)
        assert np.allclose(faces.outward[:5], -expected_direction[:5])
        assert np.allclose(faces.outward[5], expected_direction[5])
        assert np.allclose(faces.xyz[2, 3], faces.xyz[2, 0])

        # LOAD 100 = 1*PLOAD4(10) + 2*PLOAD4(11); 11 is the hexa top again
        faces = get_pressure_faces(model, 100)
        assert faces.nfaces == 6, faces
        assert np.allclose(faces.pressure, [15., 2., 3., 4., 6., 7.])

        faces = get_pressure_faces(model, 12)
        assert faces.nfaces == 1, faces
        assert np.allclose(faces.pressure, [1.5])
        assert np.allclose(faces.load_direction, [[0., 0., 1.]])

        p0 = np.zeros(3)
        for load_id in [10, 100, 12]:
            faces = get_pressure_faces(model, load_id)
            force, unused_moment = sum_forces_moments(model, p0, load_id, include_grav=False)
            assert np.allclose(faces.force.sum(axis=0), force, atol=1e-8), (
                load_id, faces.force.sum(axis=0), force)


def get_pressure_faces_model() -> BDF:
    """
    A unit CHEXA, CTETRA, CPENTA and CQUAD4 with PLOAD4/PLOAD2 pressures

    Load sets:
     - 10: PLOAD4 on the hexa top/bottom, a tetra face, the penta
           triangle/quad faces and the quad
     - 11: PLOAD4 on the hexa top (again)
     - 100: LOAD = 1*10 + 2*11
     - 12: PLOAD2 on the quad
    """
    model = BDF(log=None, debug=None)
    xyz = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.),
           (0., 0., 1.), (1., 0., 1.), (1., 1., 1.), (0., 1., 1.)]
    for i, xyzi in enumerate(xyz):
        model.add_grid(i + 1, xyzi)
    model.add_chexa(1, 1, [1, 2, 3, 4, 5, 6, 7, 8])

    xyz = [(2., 0., 0.), (3., 0., 0.), (2., 1., 0.), (2., 0., 1.)]
    for i, xyzi in enumerate(xyz):
        model.add_grid(11 + i, xyzi)
    model.add_ctetra(2, 1, [11, 12, 13, 14])

    xyz = [(4., 0., 0.), (5., 0., 0.), (4., 1., 0.), (4., 0., 1.), (5., 0., 1.), (4., 1., 1.)]
    for i, xyzi in enumerate(xyz):
        model.add_grid(21 + i, xyzi)
    model.add_cpenta(3, 1, [21, 22, 23, 24, 25, 26])

    xyz = [(0., 0., -1.), (1., 0., -1.), (1., 1., -1.), (0., 1., -1.)]
    for i, xyzi in enumerate(xyz):
        model.add_grid(31 + i, xyzi)
    model.add_cquad4(4, 2, [31, 32, 33, 34])

    model.add_psolid(1, 1)
    model.add_pshell(2, mid1=1, t=0.1)
    model.add_mat1(1, 3.0e7, None, 0.3)

    model.add_pload4(10, [1], [5., None, None, None], g1=5, g34=7)    # hexa top
    model.add_pload4(10, [1], [2., None, None, None], g1=1, g34=3)    # hexa bottom
    model.add_pload4(10, [2], [3., None, None, None], g1=11, g34=14)  # tetra z=0
    model.add_pload4(10, [3], [4., None, None, None], g1=24)          # penta top
    model.add_pload4(10, [3], [6., None, None, None], g1=21, g34=25)  # penta y=0
    model.add_pload4(10, [4], [7., None, None, None])                 # quad
    model.add_pload4(11, [1], [5., None, None, None], g1=5, g34=7)    # hexa top
    model.add_load(100, 1., [1., 2.], [10, 11])
    model.add_pload2(12, 1.5, [4])
    model.cross_reference()
    return model


def _forces_moments_array_resultant(model: BDF, load_id: int) -> tuple[np.ndarray, np.ndarray]:
    """sums the get_forces_moments_array nodal loads about the origin"""
    nids = sorted(model.nodes)
    nid_map = {nid: i for i, nid in enumerate(nids)}
    eid_map = {eid: i for i, eid in enumerate(sorted(model.elements))}
    normals = np.zeros((len(eid_map), 3))
    for eid, ieid in eid_map.items():
        elem = model.elements[eid]
        if elem.type in {'CTRIA3', 'CQUAD4', 'CTRIA6', 'CQUAD8', 'CTRIAR', 'CQUADR', 'CSHEAR'}:
            normals[ieid] = elem.Normal()
    is_loads, (unused_pressures, forces, moments, unused_spcd) = get_forces_moments_array(
        model, np.zeros(3), load_id, eid_map, len(nids), normals, set(), nid_map,
        fdtype='float64')
    assert is_loads, load_id
    xyz = np.array([model.nodes[nid].get_position() for nid in nids])
    return forces.sum(axis=0), moments.sum(axis=0) + np.cross(xyz, forces).sum(axis=0)


def _check_sum(model: BDF, p0: np.ndarray, load_id: int, expected: np.ndarray,
               eid: int, atol: float) -> None:
    """
    checks sum_forces_moments, sum_forces_moments_elements (with and without
    the element), and the get_forces_moments_array resultant vs expected
    """
    nids = list(model.nodes)
    force1, moment1 = sum_forces_moments(model, p0, load_id)
    force2, moment2 = sum_forces_moments_elements(model, p0, load_id, [eid], nids)
    force3, moment3 = sum_forces_moments_elements(model, p0, load_id, [-1], nids)
    load = model.loads[load_id][0] if load_id in model.loads else model.load_combinations[load_id][0]
    msg = f'load_id={load_id}\n{load}expected={expected}'
    assert np.allclose(np.hstack([force1, moment1]), expected, atol=atol), (
        f'{msg}\nactual={np.hstack([force1, moment1])}')
    assert np.allclose(np.hstack([force2, moment2]), expected, atol=atol), msg
    assert np.allclose(np.hstack([force3, moment3]), 0.0), msg
    if np.abs(expected).max() > 0.:
        force4, moment4 = _forces_moments_array_resultant(model, load_id)
        assert np.allclose(np.hstack([force4, moment4]), expected, atol=atol), (
            f'{msg}\narray={np.hstack([force4, moment4])}')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
