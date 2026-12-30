"""Unit tests for pure BDF/OP2 result queries (no VTK/Qt):
section_cut_result, path_probe, and extract_op2_scalar.
"""
from __future__ import annotations
import os
import tempfile
from pathlib import Path
import unittest

import numpy as np

import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.op2.op2 import read_op2
from pyNastran.tools.result_queries import (
    extract_op2_scalar, path_probe, section_cut_result,
)

MODELS = Path(pyNastran.__path__[0]).parent / 'models'


def _make_strip_bdf() -> BDF:
    """2x1 strip of CQUAD4s on x in [0, 2], y in [0, 1], z = 0."""
    bdf = BDF(debug=False)
    # Bottom row y=0: nodes 1(0,0), 2(1,0), 3(2,0)
    # Top row    y=1: nodes 4(0,1), 5(1,1), 6(2,1)
    bdf.add_grid(1, [0., 0., 0.])
    bdf.add_grid(2, [1., 0., 0.])
    bdf.add_grid(3, [2., 0., 0.])
    bdf.add_grid(4, [0., 1., 0.])
    bdf.add_grid(5, [1., 1., 0.])
    bdf.add_grid(6, [2., 1., 0.])
    bdf.add_mat1(1, 1e7, None, 0.3)
    bdf.add_pshell(1, 1, 0.1)
    bdf.add_cquad4(10, 1, [1, 2, 5, 4])
    bdf.add_cquad4(20, 1, [2, 3, 6, 5])
    bdf.cross_reference()
    return bdf


class TestResultQueries(unittest.TestCase):
    """Tests for pyNastran.tools.result_queries."""

    def test_section_cut_nodal_and_centroid(self):
        bdf = _make_strip_bdf()
        # Linear field f(x, y) = 10*x + 2*y at nodes 1..6
        nids = np.array([1, 2, 3, 4, 5, 6])
        node_vals = np.array([0., 10., 20., 2., 12., 22.])

        with tempfile.TemporaryDirectory() as td:
            csv_path = os.path.join(td, 'cut.csv')
            # Cut at x = 0.5 (intersects element 10 edges (1,2) at y=0 and (4,5) at y=1)
            res = section_cut_result(
                bdf, node_vals, origin=[0.5, 0., 0.], normal=[1., 0., 0.],
                location='node', ids=nids, axis=[0., 1., 0.],
                csv_filename=csv_path)
            self.assertEqual(res['npoints'], 2)
            self.assertEqual(res['element_ids'], [10])
            np.testing.assert_allclose(res['s'], [0.0, 1.0], atol=1e-12)
            np.testing.assert_allclose(res['values'], [5.0, 7.0], atol=1e-12)
            self.assertTrue(os.path.isfile(csv_path))

        # Centroidal cut at x = 1.5 (element 20)
        res_c = section_cut_result(
            bdf, np.array([100.0, 200.0]), origin=[1.5, 0., 0.], normal=[1., 0., 0.],
            location='centroid', ids=[10, 20])
        self.assertEqual(res_c['npoints'], 1)
        self.assertEqual(res_c['element_ids'], [20])
        self.assertAlmostEqual(res_c['values'][0], 200.0)

    def test_path_probe_line_and_polyline(self):
        bdf = _make_strip_bdf()
        nids = np.array([1, 2, 3, 4, 5, 6])
        node_vals = np.array([0., 10., 20., 0., 10., 20.])

        with tempfile.TemporaryDirectory() as td:
            csv_path = os.path.join(td, 'path.csv')
            out = path_probe(
                bdf, node_vals, start=1, end=3, location='node', ids=nids,
                npoints=5, csv_filename=csv_path)
            self.assertAlmostEqual(out['length'], 2.0)
            self.assertAlmostEqual(out['values'][0], 0.0)
            self.assertAlmostEqual(out['values'][2], 10.0)
            self.assertAlmostEqual(out['values'][-1], 20.0)
            self.assertTrue(os.path.isfile(csv_path))

        # Polyline with waypoint
        out_poly = path_probe(
            bdf, node_vals, start=1, end=6, waypoints=[3], location='node',
            ids=nids, npoints=11)
        self.assertAlmostEqual(out_poly['length'], 3.0)
        self.assertAlmostEqual(out_poly['values'][-1], 20.0)

        # max_distance masks far stations
        out_mask = path_probe(
            bdf, node_vals, start=[0., 0., 10.], end=[2., 0., 10.],
            location='node', ids=nids, npoints=5, max_distance=1.0)
        self.assertTrue(np.all(np.isnan(out_mask['values'])))

    def test_extract_op2_scalar_with_plate(self):
        bdf_path = str(MODELS / 'plate' / 'plate.bdf')
        op2_path = str(MODELS / 'plate' / 'plate.op2')
        op2 = read_op2(op2_path, debug=False)

        nids, disp_mag, loc = extract_op2_scalar(op2, 'displacements', 1, 'magnitude')
        self.assertEqual(loc, 'node')
        self.assertGreater(len(nids), 10)
        self.assertGreater(float(np.nanmax(disp_mag)), 0.0)

        cut = section_cut_result(
            bdf_path, disp_mag, origin=[2.5, 0., 0.], normal=[1., 0., 0.],
            location='node', ids=nids)
        self.assertGreater(cut['npoints'], 0)

        eids, vm, loc_e = extract_op2_scalar(
            op2, 'op2_results.stress.cquad4_stress', 1, 'von_mises')
        self.assertEqual(loc_e, 'centroid')
        probe = path_probe(
            bdf_path, vm, start=[0., 2.5, 0.], end=[5., 2.5, 0.],
            location='centroid', ids=eids, npoints=20)
        self.assertEqual(probe['npoints'], 20)
        self.assertGreater(probe['max'], 0.0)

        # BDFv parity (no bdfv import inside result_queries)
        from pyNastran.bdfv.bdf import read_bdf as read_bdfv
        bdfv = read_bdfv(bdf_path, debug=False)
        cut_v = section_cut_result(
            bdfv, disp_mag, origin=[2.5, 0., 0.], normal=[1., 0., 0.],
            location='node', ids=nids)
        np.testing.assert_allclose(cut_v['s'], cut['s'], atol=1e-12)
        np.testing.assert_allclose(cut_v['values'], cut['values'], atol=1e-12)
        probe_v = path_probe(
            bdfv, vm, start=[0., 2.5, 0.], end=[5., 2.5, 0.],
            location='centroid', ids=eids, npoints=20)
        np.testing.assert_allclose(probe_v['values'], probe['values'], atol=1e-12)


if __name__ == '__main__':
    unittest.main()
