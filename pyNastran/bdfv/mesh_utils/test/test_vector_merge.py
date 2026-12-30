"""Tests for vectorized BDF merging (``pyNastran.bdfv.mesh_utils.bdf_merge``)."""
from io import StringIO
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.mesh_utils.bdf_merge import (
    bdf_merge,
    bdf_merge_renumber,
    DuplicateNodeError,
)
from pyNastran.bdfv.mesh_utils.forces_moments import sum_forces_moments
from pyNastran.bdfv.mesh_utils.mass_properties import mass_properties

LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'
PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


def _total_mass_cg(model: BDF, nsm_id: int=0) -> tuple[float, np.ndarray]:
    """Returns (total_mass, cg) from vectorized mass_properties."""
    _, mass_arr, cg_arr, _ = mass_properties(model, nsm_id=nsm_id)
    total_mass = float(np.nansum(mass_arr))
    if total_mass > 0.0:
        cg = np.nansum(mass_arr[:, np.newaxis] * cg_arr, axis=0) / total_mass
    else:
        cg = np.zeros(3, dtype='float64')
    return total_mass, cg


def _make_plate_model(log: SimpleLogger,
                      x_offset: float=0.0,
                      y_offset: float=0.0,
                      z_offset: float=0.0,
                      nid0: int=1,
                      eid0: int=1,
                      pid: int=1,
                      mid: int=1,
                      thickness: float=0.1,
                      rho: float=0.1) -> BDF:
    """Creates a simple 1x1 CQUAD4 plate model with configurable IDs and offset."""
    model = BDF(log=log)
    coords = [
        [x_offset, y_offset, z_offset],
        [x_offset + 1.0, y_offset, z_offset],
        [x_offset + 1.0, y_offset + 1.0, z_offset],
        [x_offset, y_offset + 1.0, z_offset],
    ]
    nids = [nid0 + i for i in range(4)]
    for nid, xyz in zip(nids, coords):
        model.add_grid(nid, xyz)
    model.add_cquad4(eid0, pid, nids)
    model.add_pshell(pid, mid1=mid, t=thickness)
    model.add_mat1(mid, 1.0e7, None, 0.3, rho=rho)
    model.setup(run_geom_check=True)
    return model


def _roundtrip(model: BDF, log: SimpleLogger, size: int=8,
               is_double: bool=False) -> BDF:
    """Writes a model to StringIO and reads it back."""
    buf = StringIO()
    model.write_bdf(buf, size=size, is_double=is_double, interspersed=False, close=False)
    buf.seek(0)
    out = BDF(log=log)
    out.read_bdf(buf, xref=True)
    return out


class TestVectorMerge(unittest.TestCase):
    def setUp(self):
        self.log = SimpleLogger(level=LOG_LEVEL)

    def test_merge_two_and_three_overlapping_models_renumber(self):
        """Merges 2 and 3 models with overlapping IDs (renumber=True) and checks counts & mass."""
        m1 = _make_plate_model(self.log, x_offset=0.0, nid0=10, eid0=10, pid=5, mid=2, thickness=0.1, rho=0.2)
        m2 = _make_plate_model(self.log, x_offset=2.0, nid0=10, eid0=10, pid=5, mid=2, thickness=0.2, rho=0.3)
        m3 = _make_plate_model(self.log, x_offset=4.0, nid0=10, eid0=10, pid=5, mid=2, thickness=0.3, rho=0.5)

        mass1, cg1 = _total_mass_cg(m1)
        mass2, cg2 = _total_mass_cg(m2)
        mass3, cg3 = _total_mass_cg(m3)

        # Merge 2 models
        merged2, mappers2 = bdf_merge([m1, m2], renumber=True, log=self.log)
        self.assertEqual(len(mappers2), 2)
        self.assertEqual(merged2.grid.n, 8)
        self.assertEqual(merged2.cquad4.n, 2)
        self.assertEqual(merged2.pshell.n, 2)
        self.assertEqual(merged2.mat1.n, 2)
        np.testing.assert_array_equal(merged2.grid.node_id, np.arange(1, 9))
        np.testing.assert_array_equal(merged2.cquad4.element_id, [1, 2])
        np.testing.assert_array_equal(merged2.pshell.property_id, [1, 2])
        np.testing.assert_array_equal(merged2.mat1.material_id, [1, 2])

        mass_m2, cg_m2 = _total_mass_cg(merged2)
        self.assertAlmostEqual(mass_m2, mass1 + mass2, places=10)
        expected_cg2 = (mass1 * cg1 + mass2 * cg2) / (mass1 + mass2)
        np.testing.assert_allclose(cg_m2, expected_cg2, rtol=1e-10, atol=1e-12)

        # Verify caller's original models were not mutated
        np.testing.assert_array_equal(m1.grid.node_id, [10, 11, 12, 13])
        np.testing.assert_array_equal(m2.grid.node_id, [10, 11, 12, 13])

        # Merge 3 models
        merged3, mappers3 = bdf_merge([m1, m2, m3], renumber=True, log=self.log)
        self.assertEqual(len(mappers3), 3)
        self.assertEqual(merged3.grid.n, 12)
        self.assertEqual(merged3.cquad4.n, 3)
        self.assertEqual(merged3.pshell.n, 3)
        self.assertEqual(merged3.mat1.n, 3)
        np.testing.assert_array_equal(merged3.grid.node_id, np.arange(1, 13))

        mass_m3, cg_m3 = _total_mass_cg(merged3)
        self.assertAlmostEqual(mass_m3, mass1 + mass2 + mass3, places=10)
        expected_cg3 = (mass1 * cg1 + mass2 * cg2 + mass3 * cg3) / (mass1 + mass2 + mass3)
        np.testing.assert_allclose(cg_m3, expected_cg3, rtol=1e-10, atol=1e-12)

        # Verify mappers map every original node ID to a unique final ID with matching xyz
        seen_nids = set()
        for src, mpr in zip([m1, m2, m3], mappers3):
            src_xyz = src.grid.xyz_cid0()
            merged_xyz = merged3.grid.xyz_cid0()
            for orig_nid, xyz_orig in zip(src.grid.node_id, src_xyz):
                new_nid = mpr['nodes'][int(orig_nid)]
                self.assertNotIn(new_nid, seen_nids)
                seen_nids.add(new_nid)
                idx = merged3.grid.index(np.array([new_nid]))[0]
                np.testing.assert_allclose(merged_xyz[idx], xyz_orig, atol=1e-12)

        # Round-trip write + read
        rt = _roundtrip(merged3, self.log)
        self.assertEqual(rt.grid.n, 12)
        self.assertEqual(rt.cquad4.n, 3)
        mass_rt, cg_rt = _total_mass_cg(rt)
        self.assertAlmostEqual(mass_rt, mass_m3, places=7)
        np.testing.assert_allclose(cg_rt, cg_m3, rtol=1e-6, atol=1e-7)

    def test_merge_disjoint_ids_no_renumber(self):
        """Merges models with disjoint IDs and renumber=False, preserving all original IDs."""
        m1 = _make_plate_model(self.log, x_offset=0.0, nid0=1, eid0=10, pid=100, mid=1000, thickness=0.1, rho=0.1)
        m2 = _make_plate_model(self.log, x_offset=5.0, nid0=50, eid0=60, pid=200, mid=2000, thickness=0.2, rho=0.25)

        mass1, _ = _total_mass_cg(m1)
        mass2, _ = _total_mass_cg(m2)

        merged, mappers = bdf_merge([m1, m2], renumber=False, log=self.log)
        np.testing.assert_array_equal(merged.grid.node_id, [1, 2, 3, 4, 50, 51, 52, 53])
        np.testing.assert_array_equal(merged.cquad4.element_id, [10, 60])
        np.testing.assert_array_equal(merged.pshell.property_id, [100, 200])
        np.testing.assert_array_equal(merged.mat1.material_id, [1000, 2000])

        # Mappers should be identity maps
        self.assertEqual(mappers[0]['nodes'], {1: 1, 2: 2, 3: 3, 4: 4})
        self.assertEqual(mappers[1]['nodes'], {50: 50, 51: 51, 52: 52, 53: 53})
        self.assertEqual(mappers[1]['elements'], {60: 60})
        self.assertEqual(mappers[1]['properties'], {200: 200})
        self.assertEqual(mappers[1]['materials'], {2000: 2000})

        mass_merged, _ = _total_mass_cg(merged)
        self.assertAlmostEqual(mass_merged, mass1 + mass2, places=10)

    def test_merge_coords_loads_constraints_rigid_mass(self):
        """
        Merges two models containing CORD2R/CORD2C, FORCE/PLOAD4/LOAD,
        SPC1/MPC, and RBE2/CONM2; verifies xyz_cid0, resultant forces, and mass/CG.
        """
        deck1 = (
            'SOL 101\n'
            'CEND\n'
            'BEGIN BULK\n'
            'CORD2R,10,0,1.0,2.0,0.0,1.0,2.0,1.0\n'
            ',2.0,2.0,0.0\n'
            'GRID,1,10,0.0,0.0,0.0\n'
            'GRID,2,10,2.0,0.0,0.0\n'
            'GRID,3,10,2.0,2.0,0.0\n'
            'GRID,4,10,0.0,2.0,0.0\n'
            'GRID,5,10,1.0,1.0,1.0\n'
            'MAT1,1,1.0e7,,0.3,0.1\n'
            'PSHELL,1,1,0.2\n'
            'CQUAD4,1,1,1,2,3,4\n'
            'RBE2,2,5,123456,1,2\n'
            'CONM2,3,5,0,3.5\n'
            'FORCE,1,2,10,10.0,1.0,0.0,0.0\n'
            'PLOAD4,2,1,5.0\n'
            'LOAD,10,1.0,1.0,1,1.0,2\n'
            'SPC1,1,123456,1,4\n'
            'MPC,1,3,1,1.0,2,1,-1.0\n'
            'ENDDATA\n'
        )
        deck2 = (
            'SOL 101\n'
            'CEND\n'
            'BEGIN BULK\n'
            'CORD2C,10,0,10.0,0.0,0.0,10.0,0.0,1.0\n'
            ',11.0,0.0,0.0\n'
            'GRID,1,10,1.0,0.0,0.0\n'
            'GRID,2,10,2.0,0.0,0.0\n'
            'GRID,3,10,2.0,90.0,0.0\n'
            'GRID,4,10,1.0,90.0,0.0\n'
            'GRID,5,0,10.0,0.0,2.0\n'
            'MAT1,1,2.0e7,,0.3,0.2\n'
            'PSHELL,1,1,0.25\n'
            'CQUAD4,1,1,1,2,3,4\n'
            'RBE2,2,5,123,3,4\n'
            'CONM2,3,5,0,4.5\n'
            'FORCE,1,3,0,20.0,0.0,1.0,0.0\n'
            'PLOAD4,2,1,3.0\n'
            'LOAD,10,2.0,1.0,1,0.5,2\n'
            'SPC1,1,123,1,2\n'
            'MPC,1,4,2,1.0,3,2,-1.0\n'
            'ENDDATA\n'
        )
        m1 = BDF(log=self.log)
        m1.read_bdf(StringIO(deck1))
        m2 = BDF(log=self.log)
        m2.read_bdf(StringIO(deck2))

        mass1, cg1 = _total_mass_cg(m1)
        mass2, cg2 = _total_mass_cg(m2)
        p0 = np.array([0.0, 0.0, 0.0])
        f1, mom1 = sum_forces_moments(m1, p0, 10, include_grav=False)
        f2, mom2 = sum_forces_moments(m2, p0, 10, include_grav=False)

        merged, mappers = bdf_merge([m1, m2], renumber=True, log=self.log)

        # cid=0 must not be duplicated; 2 user coords + cid=0 => 3 coords total
        self.assertEqual(int(np.sum(merged.coord.coord_id == 0)), 1)
        self.assertEqual(merged.coord.n, 3)

        # Verify counts
        self.assertEqual(merged.grid.n, 10)
        self.assertEqual(merged.cquad4.n, 2)
        self.assertEqual(merged.rbe2.n, 2)
        self.assertEqual(merged.conm2.n, 2)
        self.assertEqual(merged.force.n, 2)
        self.assertEqual(merged.pload4.n, 2)
        self.assertEqual(merged.load_card.n, 2)
        self.assertEqual(merged.spc1.n, 2)
        self.assertEqual(merged.mpc.n, 2)

        # Verify xyz_cid0 matches for every node from both models
        merged_xyz = merged.grid.xyz_cid0()
        for src, mpr in zip([m1, m2], mappers):
            src_xyz = src.grid.xyz_cid0()
            for orig_nid, p_orig in zip(src.grid.node_id, src_xyz):
                new_nid = mpr['nodes'][int(orig_nid)]
                idx = merged.grid.index(np.array([new_nid]))[0]
                np.testing.assert_allclose(merged_xyz[idx], p_orig, rtol=1e-12, atol=1e-12)

        # Verify resultant forces and moments for each remapped LOAD ID
        load1_new = mappers[0]['LOAD'][10]
        load2_new = mappers[1]['LOAD'][10]
        self.assertNotEqual(load1_new, load2_new)
        f1_new, mom1_new = sum_forces_moments(merged, p0, load1_new, include_grav=False)
        f2_new, mom2_new = sum_forces_moments(merged, p0, load2_new, include_grav=False)
        np.testing.assert_allclose(f1_new, f1, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(mom1_new, mom1, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(f2_new, f2, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(mom2_new, mom2, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(f1_new + f2_new, f1 + f2, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(mom1_new + mom2_new, mom1 + mom2, rtol=1e-10, atol=1e-10)

        # Verify mass and CG match combined inputs (including CONM2 + CQUAD4)
        mass_merged, cg_merged = _total_mass_cg(merged)
        self.assertAlmostEqual(mass_merged, mass1 + mass2, places=10)
        expected_cg = (mass1 * cg1 + mass2 * cg2) / (mass1 + mass2)
        np.testing.assert_allclose(cg_merged, expected_cg, rtol=1e-10, atol=1e-12)

        # Verify RBE2, SPC1, MPC node references point to valid merged GRIDs
        merged_nids = set(merged.grid.node_id.tolist())
        self.assertTrue(set(merged.rbe2.independent_node.tolist()).issubset(merged_nids))
        self.assertTrue(set(merged.rbe2.dependent_nodes.tolist()).issubset(merged_nids))
        self.assertTrue(set(merged.spc1.node_id.tolist()).issubset(merged_nids))
        self.assertTrue(set(merged.mpc.node_id.tolist()).issubset(merged_nids))
        self.assertEqual(len(np.unique(merged.spc1.spc_id)), 2)
        self.assertEqual(len(np.unique(merged.mpc.mpc_id)), 2)

        # Round-trip write_bdf + read_bdf
        rt = _roundtrip(merged, self.log, size=16)
        np.testing.assert_allclose(rt.grid.xyz_cid0(), merged_xyz, rtol=1e-10, atol=1e-10)
        mass_rt, cg_rt = _total_mass_cg(rt)
        self.assertAlmostEqual(mass_rt, mass_merged, places=9)
        np.testing.assert_allclose(cg_rt, cg_merged, rtol=1e-9, atol=1e-10)
        f1_rt, mom1_rt = sum_forces_moments(rt, p0, load1_new, include_grav=False)
        f2_rt, mom2_rt = sum_forces_moments(rt, p0, load2_new, include_grav=False)
        np.testing.assert_allclose(f1_rt + f2_rt, f1 + f2, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(mom1_rt + mom2_rt, mom1 + mom2, rtol=1e-9, atol=1e-9)

    def test_merge_blind(self):
        """Tests blind merge welding shared GRIDs, DuplicateNodeError, and dup_node_tol."""
        def make_deck(nids, xyzs):
            model = BDF(log=self.log)
            for nid, xyz in zip(nids, xyzs):
                model.add_grid(nid, xyz)
            model.add_prod(100, 1000, A=1.0, j=0.0)
            model.add_mat1(1000, 3.0e7, None, 0.3, rho=0.1)
            for i in range(len(nids) - 1):
                model.add_crod(10 + i, 100, [nids[i], nids[i + 1]])
            model.setup(run_geom_check=True)
            return model

        left = [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]]
        right_ok = [[2., 0., 0.], [3., 0., 0.], [4., 0., 0.]]

        merged, _ = bdf_merge(
            [make_deck([1, 2, 3], left), make_deck([3, 4, 5], right_ok)],
            blind=True, log=self.log)
        np.testing.assert_array_equal(merged.grid.node_id, [1, 2, 3, 4, 5])
        self.assertEqual(merged.crod.n, 4)
        self.assertEqual(merged.prod.n, 2)
        self.assertEqual(merged.mat1.n, 2)

        # blind=True implies renumber=False
        merged_r, _ = bdf_merge(
            [make_deck([1, 2, 3], left), make_deck([3, 4, 5], right_ok)],
            blind=True, renumber=True, log=self.log)
        np.testing.assert_array_equal(merged_r.grid.node_id, [1, 2, 3, 4, 5])

        # Same nid, different xyz -> DuplicateNodeError naming nid=3
        right_bad = [[2., 0., 99.], [3., 0., 0.], [4., 0., 0.]]
        with self.assertRaises(DuplicateNodeError) as cm:
            bdf_merge(
                [make_deck([1, 2, 3], left), make_deck([3, 4, 5], right_bad)],
                blind=True, log=self.log)
        self.assertIn('nid=3', str(cm.exception))

        # Near-coincident node rejected by default (tol=0.0) and accepted with dup_node_tol
        right_close = [[2. + 1e-6, 0., 0.], [3., 0., 0.], [4., 0., 0.]]
        with self.assertRaises(DuplicateNodeError):
            bdf_merge(
                [make_deck([1, 2, 3], left), make_deck([3, 4, 5], right_close)],
                blind=True, log=self.log)
        merged_tol, _ = bdf_merge(
            [make_deck([1, 2, 3], left), make_deck([3, 4, 5], right_close)],
            blind=True, dup_node_tol=1e-3, log=self.log)
        np.testing.assert_array_equal(merged_tol.grid.node_id, [1, 2, 3, 4, 5])

        # Non-blind merge with renumber=False still shifts overlapping GRIDs apart
        merged_plain, _ = bdf_merge(
            [make_deck([1, 2, 3], left), make_deck([3, 4, 5], right_ok)],
            renumber=False, log=self.log)
        self.assertEqual(merged_plain.grid.n, 6)

    def test_merge_file_paths_and_write_out(self):
        """Merges BDFs from str and Path file paths, writes bdf_filename_out, and re-reads."""
        m1 = _make_plate_model(self.log, x_offset=0.0, nid0=1, eid0=1, pid=1, mid=1, thickness=0.1, rho=0.2)
        m2 = _make_plate_model(self.log, x_offset=3.0, nid0=1, eid0=1, pid=1, mid=1, thickness=0.3, rho=0.4)
        mass_expected = _total_mass_cg(m1)[0] + _total_mass_cg(m2)[0]

        with tempfile.TemporaryDirectory() as tmpdir:
            f1 = os.path.join(tmpdir, 'part1.bdf')
            f2 = Path(tmpdir) / 'part2.bdf'
            fout_8 = os.path.join(tmpdir, 'merged_8.bdf')
            fout_16 = Path(tmpdir) / 'merged_16.bdf'

            m1.write_bdf(f1, size=8, interspersed=False)
            m2.write_bdf(f2, size=8, interspersed=False)

            merged8, _ = bdf_merge(
                [f1, f2], bdf_filename_out=fout_8,
                renumber=True, size=8, is_double=False,
                skip_case_control_deck=True, log=self.log)
            self.assertTrue(os.path.exists(fout_8))

            re_read8 = BDF(log=self.log)
            re_read8.read_bdf(fout_8, xref=True)
            self.assertEqual(re_read8.grid.n, 8)
            self.assertEqual(re_read8.cquad4.n, 2)
            self.assertAlmostEqual(_total_mass_cg(re_read8)[0], mass_expected, places=6)

            merged16, _ = bdf_merge(
                [f1, f2], bdf_filename_out=fout_16,
                renumber=False, size=16, is_double=True, log=self.log)
            self.assertTrue(fout_16.exists())

            re_read16 = BDF(log=self.log)
            re_read16.read_bdf(fout_16, xref=True)
            self.assertEqual(re_read16.grid.n, merged16.grid.n)
            self.assertAlmostEqual(_total_mass_cg(re_read16)[0], mass_expected, places=10)

    def test_merge_real_models(self):
        """Merges real Nastran models from the repository test suite."""
        f1 = os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.bdf')
        f2 = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        if not (os.path.exists(f1) and os.path.exists(f2)):
            self.skipTest('Repository test models not found')

        m1 = BDF(log=self.log)
        m1.read_bdf(f1, xref=True)
        m2 = BDF(log=self.log)
        m2.read_bdf(f2, xref=True)

        mass1, _ = _total_mass_cg(m1)
        mass2, _ = _total_mass_cg(m2)

        merged, mappers = bdf_merge([f1, f2], renumber=True, log=self.log)
        self.assertEqual(len(mappers), 2)
        self.assertEqual(merged.grid.n, m1.grid.n + m2.grid.n)
        mass_merged, _ = _total_mass_cg(merged)
        self.assertAlmostEqual(mass_merged, mass1 + mass2, places=6)

        rt = _roundtrip(merged, self.log, size=16)
        self.assertEqual(rt.grid.n, merged.grid.n)
        self.assertAlmostEqual(_total_mass_cg(rt)[0], mass_merged, places=6)

    def test_merge_validation_errors(self):
        """Tests input validation errors on bdf_merge."""
        m1 = _make_plate_model(self.log)
        with self.assertRaises(TypeError):
            bdf_merge(m1)  # type: ignore[arg-type]
        with self.assertRaises(RuntimeError):
            bdf_merge([m1])
        with self.assertRaises(TypeError):
            bdf_merge([m1, 12345])  # type: ignore[list-item]

    def test_bdf_merge_renumber_helper(self):
        """Tests the bdf_merge_renumber helper directly."""
        m1 = _make_plate_model(self.log, x_offset=0.0, nid0=1, eid0=1, pid=1, mid=1)
        m2 = _make_plate_model(self.log, x_offset=2.0, nid0=1, eid0=1, pid=1, mid=1)
        mapper, nwelded = bdf_merge_renumber(m1, m2, renumber=True, log=self.log)
        self.assertEqual(nwelded, 0)
        self.assertEqual(m1.grid.n, 8)
        self.assertEqual(m1.cquad4.n, 2)
        self.assertEqual(set(mapper['nodes'].values()), {5, 6, 7, 8})
        m1.setup(run_geom_check=True)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
