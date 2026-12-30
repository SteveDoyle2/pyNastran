"""Unit tests for BDFv.write_h5 / load_h5 roundtrips (used by GUI .pynas)."""
from __future__ import annotations
import os
import tempfile
import unittest
import numpy as np

try:
    import tables
    IS_TABLES = True
except ImportError:  # pragma: no cover
    IS_TABLES = False

from cpylog import SimpleLogger
from pyNastran.bdfv.bdf import BDF


@unittest.skipUnless(IS_TABLES, 'PyTables is required for HDF5 roundtrip tests')
class TestBDFvH5Roundtrip(unittest.TestCase):
    def _roundtrip(self, model: BDF) -> BDF:
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmpdir:
            h5_path = os.path.join(tmpdir, 'model.h5')
            model.write_h5_filename(h5_path, write_ifile=True, write_comments=True)
            model2 = BDF(debug=False, log=log)
            model2.load_h5_filename(h5_path)
            return model2

    def test_psolid_options_and_fctn(self):
        log = SimpleLogger(level='warning')
        m = BDF(debug=False, log=log)
        m.add_mat1(1, 3.0e7, None, 0.3)
        m.add_mat10(2, bulk=2.2e9, rho=1000.0, c=1480.0)
        m.add_psolid(1, 1, cordm=0, integ='BUBBLE', stress='GRID', isop='FULL', fctn='SMECH')
        m.add_psolid(2, 1, cordm=0, integ='TWO', stress='GAUSS', isop='REDUCED', fctn='SMECH')
        m.add_psolid(3, 1, cordm=0, integ=0, stress='', isop='', fctn='SMECH')
        m.add_psolid(4, 2, cordm=0, integ='', stress='', isop='', fctn='PFLUID')
        m.setup(run_geom_check=False)

        m2 = self._roundtrip(m)
        self.assertEqual(m2.psolid.n, 4)
        self.assertTrue(np.array_equal(m2.psolid.property_id, [1, 2, 3, 4]))
        self.assertEqual(list(m2.psolid.fctn), ['SMECH', 'SMECH', 'SMECH', 'PFLUID'])

    def test_param_complex_and_mixed(self):
        log = SimpleLogger(level='warning')
        m = BDF(debug=False, log=log)
        m.add_param('POST', [-1])
        m.add_param('WTMASS', [0.00259])
        m.add_param('GRDPNT', [0])
        m.add_param('ALPHA1', [0.1, 0.2])
        m.add_param('AUTOSPC', ['Y', 1e-9, 1, 'Y', 'Y'])
        m.setup(run_geom_check=False)

        m2 = self._roundtrip(m)
        self.assertEqual(m2.params['POST'].values, [-1])
        self.assertAlmostEqual(m2.params['WTMASS'].values[0], 0.00259)
        self.assertEqual(m2.params['ALPHA1'].values, [0.1, 0.2])
        self.assertEqual(m2.params['AUTOSPC'].values, ['Y', 1e-9, 1, 'Y', 'Y'])

    def test_cquad_roundtrip(self):
        log = SimpleLogger(level='warning')
        m = BDF(debug=False, log=log)
        coords = [
            (1, [0., 0., 0.]), (2, [2., 0., 0.]), (3, [2., 2., 0.]), (4, [0., 2., 0.]),
            (5, [1., 0., 0.]), (6, [2., 1., 0.]), (7, [1., 2., 0.]), (8, [0., 1., 0.]),
            (9, [1., 1., 0.]),
        ]
        for nid, xyz in coords:
            m.add_grid(nid, xyz)
        m.add_mat1(1, 3.0e7, None, 0.3)
        m.add_pshell(1, mid1=1, t=0.1)
        m.add_cquad(10, 1, [1, 2, 3, 4, 5, 6, 7, 8, 9], theta_mcid=15.0)
        m.setup(run_geom_check=False)

        m2 = self._roundtrip(m)
        self.assertEqual(m2.cquad.n, 1)
        self.assertEqual(int(m2.cquad.element_id[0]), 10)
        self.assertTrue(np.array_equal(m2.cquad.nodes[0], [1, 2, 3, 4, 5, 6, 7, 8, 9]))
        self.assertAlmostEqual(float(m2.cquad.theta[0]), 15.0)

    def test_empty_grid_roundtrip(self):
        log = SimpleLogger(level='warning')
        m = BDF(debug=False, log=log)
        m.add_param('POST', [-1])
        m.setup(run_geom_check=False)

        m2 = self._roundtrip(m)
        self.assertEqual(m2.grid.n, 0)
        self.assertEqual(m2.params['POST'].values, [-1])

    def test_cbeam_multi_element_roundtrip(self):
        log = SimpleLogger(level='warning')
        m = BDF(debug=False, log=log)
        m.add_grid(1, [0., 0., 0.])
        m.add_grid(2, [1., 0., 0.])
        m.add_grid(3, [2., 0., 0.])
        m.add_mat1(1, 3.0e7, None, 0.3)
        m.add_pbeam(1, 1, [0.0], ['YES'], [1.0], [1.0], [1.0], [0.0], [1.0])
        m.add_cbeam(10, 1, [1, 2], x=[0., 1., 0.], g0=None)
        m.add_cbeam(11, 1, [2, 3], x=[0., 1., 0.], g0=None)
        m.setup(run_geom_check=False)

        m2 = self._roundtrip(m)
        self.assertEqual(m2.cbeam.n, 2)
        self.assertTrue(np.array_equal(m2.cbeam.element_id, [10, 11]))
        self.assertEqual(list(m2.cbeam.offt), ['GGG', 'GGG'])

    def test_pcomp_failure_theories_roundtrip(self):
        log = SimpleLogger(level='warning')
        m = BDF(debug=False, log=log)
        m.add_mat8(1, 2.0e7, 1.5e6, 0.3)
        for pid, ft in [(1, ''), (2, 'HILL'), (3, 'HOFF'), (4, 'TSAI'), (5, 'STRN')]:
            m.add_pcomp(pid, [1], [0.01], [0.0], ['YES'], ft=ft)
        m.setup(run_geom_check=False)

        m2 = self._roundtrip(m)
        self.assertEqual(m2.pcomp.n, 5)
        self.assertEqual(list(m2.pcomp.failure_theory), ['', 'HILL', 'HOFF', 'TSAI', 'STRN'])

    def test_cord1_and_cord2_roundtrip(self):
        log = SimpleLogger(level='warning')
        m = BDF(debug=False, log=log)
        m.add_grid(1, [0., 0., 0.])
        m.add_grid(2, [0., 0., 1.])
        m.add_grid(3, [1., 0., 0.])
        m.add_cord1r(10, 1, 2, 3)
        m.add_cord2r(20, [1., 2., 3.], [1., 2., 4.], [2., 2., 3.], rid=0)
        m.setup(run_geom_check=False)

        m2 = self._roundtrip(m)
        self.assertTrue(np.array_equal(m2.coord.coord_id, [0, 10, 20]))
        i10 = np.where(m2.coord.coord_id == 10)[0][0]
        self.assertEqual(int(m2.coord.icoord[i10]), 1)
        self.assertEqual(str(m2.coord.coord_type[i10]), 'R')
        self.assertTrue(np.array_equal(m2.coord.nodes[i10], [1, 2, 3]))
        self.assertTrue(np.allclose(m2.coord.origin[i10], [0., 0., 0.]))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
