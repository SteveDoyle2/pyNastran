"""Unit tests for FastOP2 memory-mapped OP2 reader."""
import unittest
from pathlib import Path
import numpy as np

from pyNastran.op2.fast_op2 import FastOP2
from pyNastran.op2.op2 import read_op2
from pyNastran.op2.fast.tables import ElementTable
from pyNastran.op2.result_objects.matrix import Matrix

PKG_PATH = Path(__file__).resolve().parent.parent.parent


class TestFastOP2(unittest.TestCase):
    """Test suite for FastOP2 mmap reader."""

    @classmethod
    def setUpClass(cls):
        cls.gpsc1_op2 = PKG_PATH / "op2" / "test" / "matrices" / "gpsc1.op2"
        cls.legacy_model = read_op2(cls.gpsc1_op2, debug=False)

    def test_open_and_scan(self):
        """Test sub-millisecond block scanning and metadata extraction."""
        with FastOP2(self.gpsc1_op2) as op2:
            self.assertIn("DELTAK", op2)
            self.assertIn("DELTAM", op2)
            self.assertIn("LAMA", op2)
            self.assertIn("OUGV1", op2)
            self.assertNotIn("NONEXISTENT_BLOCK", op2)

            self.assertEqual(op2.label, "NX8.0")
            self.assertEqual(op2.date, (3, 2, 11))
            self.assertGreater(len(op2.block_names), 10)

    def test_read_matrices(self):
        """Verify numerical accuracy of GINO column-string matrix parsing."""
        with FastOP2(self.gpsc1_op2) as op2:
            # 1. DELTAK (17x221, float64, rectangular)
            deltak = op2.read_matrix("DELTAK")
            self.assertEqual(deltak.shape, (17, 221))
            self.assertEqual(deltak.dtype, np.float64)

            leg_deltak = self.legacy_model.matrices["DELTAK"].data
            if hasattr(leg_deltak, "toarray"):
                leg_deltak = leg_deltak.toarray()
            np.testing.assert_allclose(deltak, leg_deltak)

            # 2. DELTAM (17x221, float64, rectangular)
            deltam = op2.read_matrix("DELTAM")
            self.assertEqual(deltam.shape, (17, 221))
            leg_deltam = self.legacy_model.matrices["DELTAM"].data
            if hasattr(leg_deltam, "toarray"):
                leg_deltam = leg_deltam.toarray()
            np.testing.assert_allclose(deltam, leg_deltam)

            # 3. DELTAM0 (6x78, float64)
            deltam0 = op2.read_matrix("DELTAM0")
            self.assertEqual(deltam0.shape, (6, 78))
            leg_deltam0 = self.legacy_model.matrices["DELTAM0"].data
            if hasattr(leg_deltam0, "toarray"):
                leg_deltam0 = leg_deltam0.toarray()
            np.testing.assert_allclose(deltam0, leg_deltam0)

            # 4. RBM0 (6x6, float64, symmetric)
            rbm0 = op2.read_matrix("RBM0")
            self.assertEqual(rbm0.shape, (6, 6))
            leg_rbm0 = self.legacy_model.matrices["RBM0"].data
            if hasattr(leg_rbm0, "toarray"):
                leg_rbm0 = leg_rbm0.toarray()
            np.testing.assert_allclose(rbm0, leg_rbm0)

    def test_to_pyNastran_matrix(self):
        """Verify conversion to pyNastran Matrix object."""
        with FastOP2(self.gpsc1_op2) as op2:
            mat = op2.to_pyNastran_matrix("DELTAK")
            self.assertIsInstance(mat, Matrix)
            self.assertEqual(mat.name, "DELTAK")
            self.assertEqual(mat.shape, (17, 221))
            self.assertEqual(mat.form, 2)

    def test_read_eigenvalues(self):
        """Verify LAMA real eigenvalue table parsing against pyNastran."""
        with FastOP2(self.gpsc1_op2) as op2:
            lama = op2.read_eigenvalues("LAMA")
            self.assertEqual(len(lama.modes), 17)
            self.assertEqual(list(lama.modes), list(range(1, 18)))

            leg_eig = list(self.legacy_model.eigenvalues.values())[0]
            np.testing.assert_array_equal(lama.modes, leg_eig.mode)
            np.testing.assert_allclose(lama.eigenvalues, leg_eig.eigenvalues, rtol=1e-5)
            np.testing.assert_allclose(lama.cycles, leg_eig.cycles, rtol=1e-5)
            np.testing.assert_allclose(lama.radians, leg_eig.radians, rtol=1e-5)

    def test_read_displacements_eigenvectors(self):
        """Verify mode shape / displacement vector extraction from OUGV1."""
        with FastOP2(self.gpsc1_op2) as op2:
            disps = op2.read_displacements("OUGV1")
            self.assertEqual(len(disps), 17)

            leg_eigs = self.legacy_model.eigenvectors[1]
            leg_nodes = leg_eigs.node_gridtype[:, 0]

            for mode_id in [1, 5, 10, 17]:
                nodes, dofs = disps[mode_id]
                np.testing.assert_array_equal(nodes, leg_nodes)
                # Mode index is mode_id - 1
                np.testing.assert_allclose(dofs, leg_eigs.data[mode_id - 1], rtol=1e-5)

    def test_read_op2_method_mmap(self):
        """Verify read_op2(..., method='mmap') returns FastOP2 instance."""
        op2 = read_op2(self.gpsc1_op2, method="mmap")
        self.assertIsInstance(op2, FastOP2)
        try:
            self.assertIn("DELTAK", op2)
            mat = op2.read_matrix("DELTAK")
            self.assertEqual(mat.shape, (17, 221))
        finally:
            op2.close()

    def test_summary_and_block_info(self):
        """Test summary printing and block metadata extraction."""
        with FastOP2(self.gpsc1_op2) as op2:
            summary = op2.summary()
            self.assertIn("DELTAK", summary)
            self.assertIn("LAMA", summary)
            self.assertIn("Total: 25 data blocks", summary)
            self.assertEqual(str(op2), summary)
            self.assertIn("FastOP2(path='gpsc1.op2'", repr(op2))

            # Test block info
            info_deltak = op2.block_info("DELTAK")
            self.assertEqual(info_deltak["type"], "Matrix")
            self.assertEqual(info_deltak["shape"], (17, 221))
            self.assertEqual(info_deltak["dtype"], "float64")

            info_lama = op2.block_info("LAMA")
            self.assertEqual(info_lama["type"], "Table: Eigenvalues")
            self.assertEqual(info_lama["modes"], 17)

    def test_dict_interface(self):
        """Test universal dictionary-style access (op2['DELTAK'], op2['LAMA'], etc.)."""
        with FastOP2(self.gpsc1_op2) as op2:
            self.assertEqual(len(op2), 25)
            self.assertEqual(len(op2.keys()), 25)
            self.assertIn("DELTAK", list(op2))

            # 1. Matrix access via op2[...]
            deltak = op2["DELTAK"]
            self.assertIsInstance(deltak, np.ndarray)
            self.assertEqual(deltak.shape, (17, 221))

            # 2. Eigenvalues access via op2[...]
            lama = op2["LAMA"]
            self.assertEqual(len(lama.modes), 17)

            # 3. Displacements access via op2[...]
            ougv1 = op2["OUGV1"]
            self.assertIsInstance(ougv1, dict)
            self.assertEqual(len(ougv1), 17)

            # 4. Fallback records access
            geom1_recs = op2["GEOM1"]
            self.assertIsInstance(geom1_recs, list)
            self.assertGreater(len(geom1_recs), 0)

            # 5. .get() method
            self.assertIsNone(op2.get("NONEXISTENT"))
            self.assertEqual(op2.get("NONEXISTENT", 42), 42)

    def test_msc_2014_header(self):
        """Verify support for MSC 2014+ extended header label and data blocks."""
        msc_op2 = PKG_PATH.parent / "models" / "bugs" / "msc_2014" / "sdof_crod_2014.op2"
        if msc_op2.exists():
            with FastOP2(msc_op2) as op2:
                self.assertIn("GEOM1", op2)
                self.assertIn("OUG1", op2)
                self.assertGreater(len(op2.block_names), 5)
                # Verify reading displacements from 2014+ format
                disps = op2["OUG1"]
                self.assertIsInstance(disps, dict)
                self.assertIn(1, disps)
                nodes, vals = disps[1]
                np.testing.assert_array_equal(nodes, [7, 8])
                self.assertAlmostEqual(vals[0, 2], 0.1, places=5)

    def test_64bit_op2_support(self):
        """Verify support for 64-bit OP2 binary files (PARAM,OP2FMT,64)."""
        d173_path = PKG_PATH.parent / "models" / "msc" / "64_bit" / "d173.op2"
        if d173_path.exists():
            with FastOP2(d173_path) as op2:
                self.assertEqual(op2.word_size, 8)
                self.assertIn("OUGV1", op2)
                self.assertIn("64-bit", repr(op2))

                disps = op2["OUGV1"]
                self.assertIn(1, disps)
                self.assertIn(2, disps)
                nodes, vals = disps[1]
                self.assertEqual(len(nodes), 172)
                self.assertEqual(vals.shape, (172, 6))

        sdr11_path = PKG_PATH.parent / "models" / "other" / "sdr11se_s2dclg.op2"
        if sdr11_path.exists():
            with FastOP2(sdr11_path) as op2:
                self.assertEqual(op2.word_size, 8)
                self.assertIn("BHH", op2)
                self.assertIn("KHH", op2)

                bhh = op2["BHH"]
                self.assertEqual(bhh.shape, (13, 13))
                self.assertEqual(bhh.dtype, np.float64)

                khh = op2["KHH"]
                self.assertEqual(khh.shape, (13, 13))

    def test_complex_displacements_and_spc(self):
        """Verify reading complex mode shapes (OUGV1) and SPC forces (OQG1)."""
        complex_op2 = PKG_PATH.parent / "models" / "elements" / "modes_complex_elements.op2"
        if complex_op2.exists():
            with FastOP2(complex_op2) as op2:
                # 1. Complex mode shapes
                self.assertIn("OUGV1", op2)
                disps = op2["OUGV1"]
                self.assertIn(1, disps)
                nodes, dofs = disps[1]
                self.assertEqual(dofs.dtype, np.complex64)
                self.assertEqual(len(nodes), 43)

                # 2. Complex SPC forces
                self.assertIn("OQG1", op2)
                spc = op2["OQG1"]
                self.assertIn(1, spc)
                spc_nodes, spc_dofs = spc[1]
                self.assertEqual(spc_dofs.dtype, np.complex64)

                # Compare against pyNastran legacy reader
                leg = read_op2(complex_op2, debug=False)
                np.testing.assert_array_equal(nodes, leg.eigenvectors[1].node_gridtype[:, 0])
                np.testing.assert_allclose(dofs, leg.eigenvectors[1].data[0], rtol=1e-5)
                np.testing.assert_array_equal(spc_nodes, leg.spc_forces[1].node_gridtype[:, 0])
                np.testing.assert_allclose(spc_dofs, leg.spc_forces[1].data[0], rtol=1e-5)

    def test_model_sweep_representative_sample(self):
        """Verify FastOP2 across a diverse set of solver models (NX, MSC, 32-bit, 64-bit)."""
        sample_relpaths = [
            "models/bugs/msc_2014/sdof_crod_2014.op2",
            "models/elements/static_elements.op2",
            "models/elements/time_elements.op2",
            "models/solid_bending/solid_bending.op2",
            "models/msc/64_bit/d173.op2",
            "models/other/sdr11se_s2dclg.op2",
            "models/aero/bah_plane/bah_plane.op2",
            "models/sol200/model_200.op2",
        ]
        for rel in sample_relpaths:
            path = PKG_PATH.parent / rel
            if path.exists():
                with FastOP2(path) as op2:
                    self.assertGreater(len(op2), 0)
                    summary = op2.summary()
                    self.assertIn("FastOP2:", summary)
                    # Test accessing at least one block via dict
                    first_block = op2.block_list[0].name
                    data = op2[first_block]
                    self.assertIsNotNone(data)

    def test_failure_indices(self):
        """Verify composite failure index reading (OEFIT, OESRT)."""
        fi_path = PKG_PATH.parent / "models" / "msc" / "failure_indices_strength_ratio" / "TestStressTemp.op2"
        if fi_path.exists():
            with FastOP2(fi_path) as op2:
                self.assertIn("OEFIT", op2)
                fi_dict = op2.read_failure_indices("OEFIT")
                self.assertIn(1, fi_dict)
                fi = fi_dict[1]
                self.assertEqual(len(fi.element_ids), 140)
                self.assertIn("FailureIndices", repr(fi))

                # Verify numerical match against legacy pyNastran
                leg = read_op2(fi_path, debug=False)
                leg_fi = leg.op2_results.failure_indices.cquad4_composite_force[1]
                np.testing.assert_array_equal(fi.element_ids, leg_fi.element_layer[:, 0])
                np.testing.assert_array_equal(fi.ply_ids, leg_fi.element_layer[:, 1])
                np.testing.assert_allclose(fi.direct_index, leg_fi.data[0, :, 0], rtol=1e-5)
                np.testing.assert_allclose(fi.shear_index, leg_fi.data[0, :, 1], rtol=1e-5)

    def test_element_stresses_and_forces(self):
        """Verify element stresses (OES1) and element forces (OEF1) reading."""
        elem_path = PKG_PATH.parent / "models" / "elements" / "static_elements.op2"
        if elem_path.exists():
            with FastOP2(elem_path) as op2:
                # 1. Stresses
                self.assertIn("OES1X1", op2)
                stresses = op2.read_stresses("OES1X1")
                self.assertIn(1, stresses)
                self.assertIn("CBAR", stresses[1])
                self.assertIn("CTRIA3", stresses[1])
                cbar_s = stresses[1]["CBAR"]
                self.assertEqual(len(cbar_s.element_ids), 1)
                self.assertIn("ElementTable", repr(cbar_s))

                # 2. Forces
                self.assertIn("OEF1X", op2)
                forces = op2.read_forces("OEF1X")
                self.assertIn(1, forces)
                self.assertIn("CTRIA3", forces[1])
                tria_f = forces[1]["CTRIA3"]
                self.assertEqual(len(tria_f.element_ids), 8)

                # Compare against legacy pyNastran
                leg = read_op2(elem_path, debug=False)
                leg_tria_f = leg.op2_results.force.ctria3_force[1]
                np.testing.assert_array_equal(tria_f.element_ids, leg_tria_f.element)
                np.testing.assert_allclose(tria_f.data, leg_tria_f.data[0], rtol=1e-5)

    def test_grid_point_weight(self):
        """Verify Grid Point Weight Generator (OGPWG) parsing against pyNastran."""
        with FastOP2(self.gpsc1_op2) as op2:
            self.assertIn("OGPWG", op2)
            gpw = op2.read_grid_point_weight("OGPWG")
            self.assertIn("GridPointWeightData", repr(gpw))
            self.assertEqual(gpw.MO.shape, (6, 6))
            self.assertEqual(gpw.S.shape, (3, 3))
            self.assertEqual(gpw.mass.shape, (3,))
            self.assertEqual(gpw.cg.shape, (3, 3))

            # Numerical match against legacy
            leg_w = list(self.legacy_model.grid_point_weight.values())[0]
            np.testing.assert_allclose(gpw.MO, leg_w.MO, rtol=1e-5)
            np.testing.assert_allclose(gpw.S, leg_w.S, rtol=1e-5)
            np.testing.assert_allclose(gpw.mass, leg_w.mass, rtol=1e-5)
            np.testing.assert_allclose(gpw.cg, leg_w.cg, rtol=1e-5)
            np.testing.assert_allclose(gpw.IS, leg_w.IS, rtol=1e-5)
            np.testing.assert_allclose(gpw.IQ, leg_w.IQ, rtol=1e-5)
            np.testing.assert_allclose(gpw.Q, leg_w.Q, rtol=1e-5)

    def test_strain_energy_and_grid_point_forces(self):
        """Verify strain energy (ONRGY1) and grid point forces (OGPFB1)."""
        elem_path = PKG_PATH.parent / "models" / "elements" / "static_elements.op2"
        if elem_path.exists():
            with FastOP2(elem_path) as op2:
                # 1. Strain energy
                self.assertIn("ONRGY1", op2)
                se_dict = op2.read_strain_energy("ONRGY1")
                self.assertIn(1, se_dict)
                self.assertIn("BAR", se_dict[1])
                bar_se = se_dict[1]["BAR"]
                self.assertEqual(len(bar_se.element_ids), 1)
                self.assertIn("StrainEnergyTable", repr(bar_se))

                # 2. Grid Point Force Balance
                self.assertIn("OGPFB1", op2)
                gpf_dict = op2.read_grid_point_forces("OGPFB1")
                self.assertIn(1, gpf_dict)
                gpf = gpf_dict[1]
                self.assertEqual(len(gpf.node_ids), 173)
                self.assertEqual(gpf.data.shape, (173, 6))
                self.assertIn("GridPointForcesTable", repr(gpf))

                # Compare against legacy pyNastran
                leg = read_op2(elem_path, debug=False)
                leg_gpf = leg.grid_point_forces[1]
                np.testing.assert_array_equal(gpf.node_ids, leg_gpf.node_element[0, :, 0])
                np.testing.assert_array_equal(gpf.element_ids, leg_gpf.node_element[0, :, 1])
                np.testing.assert_allclose(gpf.data, leg_gpf.data[0], rtol=1e-5)

    def test_grid_point_stresses(self):
        """Verify grid point stresses (OGS1) parsing."""
        ogs_path = PKG_PATH.parent / "models" / "ogs" / "ogs.op2"
        if ogs_path.exists():
            with FastOP2(ogs_path) as op2:
                self.assertIn("OGS1", op2)
                gps_dict = op2.read_grid_point_stresses("OGS1")
                self.assertIn(1, gps_dict)
                gps = gps_dict[1]
                self.assertEqual(len(gps.node_ids), 99)
                self.assertEqual(gps.data.shape, (99, 10))
                self.assertIn("GridPointStressTable", repr(gps))

    def test_oesvm1_ostr1elc_rascons(self):
        """Verify specialized tables OESVM1 (von Mises), OSTR1ELC (ply strains), and RASCONS (constraint modes)."""
        # 1. OESVM1 (NX von Mises stress)
        freq2_path = PKG_PATH.parent / "models" / "elements" / "freq_elements2.op2"
        if freq2_path.exists():
            with FastOP2(freq2_path) as op2:
                self.assertIn("OESVM1", op2)
                stresses = op2["OESVM1"]
                self.assertIn(1, stresses)
                self.assertIn("CBAR", stresses[1])
                cbar = stresses[1]["CBAR"]
                self.assertEqual(len(cbar.element_ids), 1)
                self.assertEqual(len(cbar.steps), 5)
                self.assertEqual(cbar.data.shape, (5, 1, 9))

        # 2. OSTR1ELC (NX composite shell ply elastic strains)
        lam_path = PKG_PATH.parent / "models" / "nx" / "laminate" / "laminate_elstrn_fiber_center.op2"
        if lam_path.exists():
            with FastOP2(lam_path) as op2:
                self.assertIn("OSTR1ELC", op2)
                strains = op2["OSTR1ELC"]
                self.assertIn(1, strains)
                self.assertIn("CQUAD4_COMPOSITE", strains[1])
                cq4 = strains[1]["CQUAD4_COMPOSITE"]
                self.assertEqual(len(cq4.element_ids), 40)
                self.assertEqual(cq4.data.shape, (40, 10))

        # 3. RASCONS (Constraint mode element stresses)
        rscon_path = PKG_PATH.parent / "models" / "beam_modes" / "beam_modes_rscon.op2"
        if rscon_path.exists():
            with FastOP2(rscon_path) as op2:
                self.assertIn("RASCONS", op2)
                self.assertIn("RADCONS", op2)
                self.assertIn("RAFCONS", op2)

                # Stresses
                rascons = op2["RASCONS"]
                self.assertIn(1, rascons)
                self.assertIn("CBAR", rascons[1])
                cbar_rs = rascons[1]["CBAR"]
                self.assertEqual(len(cbar_rs.element_ids), 9)

                # Displacements
                radcons = op2["RADCONS"]
                self.assertIn(1, radcons)
                nodes, dofs = radcons[1]
                self.assertEqual(dofs.shape[1], 6)

    def test_modal_flutter_vectors_fphh1_interface(self):
        """Verify modal flutter eigenvector matrix reading interface."""
        # Use existing in-repo gpsc1 matrix to verify candidate resolution logic
        with FastOP2(self.gpsc1_op2) as op2:
            # Fallback error when no flutter matrix exists
            with self.assertRaises(KeyError):
                op2.read_modal_flutter_vectors()

    def test_bolt_results(self):
        """Verify bolt pretension results (OBOLT1) parsing."""
        bolt_path = PKG_PATH.parent / "models" / "nx" / "bolt" / "s402bolt304.test_op2.op2"
        if bolt_path.exists():
            with FastOP2(bolt_path) as op2:
                self.assertIn("OBOLT1", op2)
                bolt_dict = op2.read_bolt_results("OBOLT1")
                self.assertIn(2, bolt_dict)
                bolts = bolt_dict[2]
                self.assertEqual(len(bolts.bolt_ids), 4)
                self.assertEqual(bolts.data.shape, (4, 5))
                self.assertIn("BoltResultsTable", repr(bolts))

    def test_geometry_coords_and_desvars(self):
        """Verify basic geometry coordinates (BGPDT) and design variables (DBCOPT)."""
        with FastOP2(self.gpsc1_op2) as op2:
            # 1. Geometry Coordinates
            self.assertIn("BGPDT", op2)
            bgpdt = op2.read_geometry_coords("BGPDT")
            self.assertEqual(len(bgpdt.node_ids), 51)
            self.assertEqual(bgpdt.xyz.shape, (51, 3))
            self.assertIn("GeometryCoordsTable", repr(bgpdt))

            # Numerical match against legacy
            leg = read_op2(self.gpsc1_op2, debug=False)
            np.testing.assert_allclose(bgpdt.xyz, leg.op2_results.bgpdt.xyz, rtol=1e-5)

            # 2. Design Variables History
            self.assertIn("DBCOPT", op2)
            desvars = op2.read_design_variables("DBCOPT")
            self.assertEqual(len(desvars.desvar_ids), 13)
            self.assertEqual(len(desvars.values), 13)
            self.assertIn("DesignVariablesTable", repr(desvars))

    def test_edge_cases_and_slicing(self):
        """Test formatting utilities, slicing, and edge cases."""
        import tempfile
        from pyNastran.op2.fast import FastOP2Error, Eigenvalues
        from pyNastran.op2.fast.descriptions import format_bytes

        # format_bytes across scales
        self.assertEqual(format_bytes(100), "100 B")
        self.assertEqual(format_bytes(2048), "2.0 KB")
        self.assertEqual(format_bytes(5 * 1024 * 1024), "5.0 MB")
        self.assertEqual(format_bytes(3 * 1024 * 1024 * 1024), "3.00 GB")

        # Empty Eigenvalues repr
        e_empty = Eigenvalues(title="", modes=np.array([]), eigenvalues=np.array([]),
                              radians=np.array([]), cycles=np.array([]),
                              generalized_mass=np.array([]), generalized_stiffness=np.array([]))
        self.assertEqual(repr(e_empty), "Eigenvalues(empty)")

        with FastOP2(self.gpsc1_op2) as op2:
            # Symmetrize=False
            mat_raw = op2.read_matrix("RBM0", symmetrize=False)
            self.assertEqual(mat_raw.shape, (6, 6))

            # Record slicing with start/stop
            recs = op2.records("DELTAK")
            slice_bytes = op2.read_record_bytes(recs[0], start=2, stop=6)
            self.assertEqual(len(slice_bytes), 4)

        # Corrupt file error
        with tempfile.TemporaryDirectory() as tmpdir:
            corrupt_path = Path(tmpdir) / "corrupt.op2"
            corrupt_path.write_bytes(b"CORRUPT_HEADER_BYTES")
            with self.assertRaises(FastOP2Error):
                FastOP2(corrupt_path)

    def test_errors(self):
        """Verify expected exceptions for missing files and missing blocks."""
        with self.assertRaises(FileNotFoundError):
            FastOP2("/non/existent/path/file.op2")

        with FastOP2(self.gpsc1_op2) as op2:
            with self.assertRaises(KeyError):
                op2.read_matrix("NON_EXISTENT_MATRIX")
            with self.assertRaises(KeyError):
                op2.read_eigenvalues("NON_EXISTENT_TABLE")

    def test_multistep_element_table_ac10901a(self):
        """Verify element tables accumulate all time steps without overwriting (ac10901a)."""
        ac_path = PKG_PATH.parent / "models" / "other" / "ac10901a.op2"
        if ac_path.exists():
            with FastOP2(ac_path) as op2:
                self.assertIn("OEF1X", op2)
                forces = op2["OEF1X"]
                self.assertIn(1, forces)
                self.assertIn("CELAS2", forces[1])
                celas2 = forces[1]["CELAS2"]
                self.assertEqual(len(celas2.steps), 401)
                self.assertEqual(celas2.data.shape, (401, 1, 1))

    def test_multi_tablecode_steps_fmondsp(self):
        """Verify multiple table codes and steps do not collide (fmondsp)."""
        fm_path = PKG_PATH.parent / "models" / "aero" / "fmondsp.op2"
        if fm_path.exists():
            with FastOP2(fm_path) as op2:
                self.assertIn("OUGV1", op2)
                ougv = op2["OUGV1"]
                disp = ougv[(20, 1)]
                acc = ougv[(20, 11)]
                self.assertEqual(disp.data.shape, (151, 7, 6))
                self.assertEqual(acc.data.shape, (151, 1, 6))
                self.assertTrue(disp.is_sort1)
                self.assertFalse(disp.is_thermal)
                self.assertEqual(len(disp.grid_type), 7)

    def test_duplicate_block_names_rotor049(self):
        """Verify duplicate block names are all parsed (rotor049)."""
        rot_path = PKG_PATH.parent / "models" / "nx" / "rotor" / "rotor049.op2"
        if rot_path.exists():
            with FastOP2(rot_path) as op2:
                ougv_blocks = op2.get_blocks("OUGV1")
                self.assertEqual(len(ougv_blocks), 119)
                ougv = op2["OUGV1"]
                self.assertIn(1, ougv)
                vtab = ougv.get_table(1)
                self.assertEqual(vtab.data.shape, (476, 1, 6))
                self.assertEqual(len(vtab.modes), 476)

    def test_complex_polar_format3_conversion(self):
        """Verify polar magnitude/phase format_code 3 conversion (freq_elements2)."""
        freq_path = PKG_PATH.parent / "models" / "elements" / "freq_elements2.op2"
        if freq_path.exists():
            with FastOP2(freq_path) as op2:
                ougv = op2["OUGV1"]
                vtab = ougv[1]
                self.assertTrue(np.iscomplexobj(vtab.data))
                self.assertTrue(np.isclose(np.max(np.abs(vtab.data)), 0.08893777, rtol=1e-5))

    def test_complex_clama_eigenvalues(self):
        """Verify complex eigenvalue extraction (CLAMA) layout."""
        clama_path = PKG_PATH.parent / "models" / "other" / "rot063akd2s_107.op2"
        if clama_path.exists():
            with FastOP2(clama_path) as op2:
                self.assertIn("CLAMA", op2)
                clama = op2["CLAMA"]
                self.assertEqual(len(clama.modes), 12)
                self.assertEqual(len(clama.extraction_order), 12)
                self.assertTrue(np.iscomplexobj(clama.eigenvalues))

    def test_gpdt_and_bgpdt_coordinates(self):
        """Verify 7-word GPDT and 4-word BGPDT coordinate table decoding."""
        flut_path = PKG_PATH.parent / "models" / "aero" / "2_mode_flutter" / "0012_flutter.op2"
        if flut_path.exists():
            with FastOP2(flut_path) as op2:
                self.assertIn("BGPDT", op2)
                self.assertIn("GPDT", op2)
                bgpdt = op2["BGPDT"]
                gpdt = op2["GPDT"]
                self.assertEqual(bgpdt.xyz.shape, (243, 3))
                self.assertEqual(gpdt.xyz.shape, (243, 3))
                self.assertEqual(len(gpdt.node_ids), 243)

    def test_eid_device_heuristic_removal_dbxdra7(self):
        """Verify element IDs ending in 0 are divided by 10 in SORT1 (dbxdra7)."""
        dbx_path = PKG_PATH.parent / "models" / "other" / "dbxdra7.op2"
        if dbx_path.exists():
            with FastOP2(dbx_path) as op2:
                self.assertIn("ONRGY1", op2)
                onrgy = op2["ONRGY1"]
                ename = list(onrgy[1].keys())[0]
                self.assertEqual(onrgy[1][ename].element_ids[0], 100000000)

    def test_complex_grid_point_forces(self):
        """Verify complex grid point force balance parsing (OGPFB1)."""
        freq_path = PKG_PATH.parent / "models" / "elements" / "freq_elements2.op2"
        if freq_path.exists():
            with FastOP2(freq_path) as op2:
                self.assertIn("OGPFB1", op2)
                ogpf = op2["OGPFB1"]
                self.assertIn(1, ogpf)
                tbl = ogpf[1]
                self.assertEqual(len(tbl.steps), 5)
                self.assertTrue(np.iscomplexobj(tbl.data[0]))
                self.assertEqual(tbl.data[0].shape, (167, 6))

    def test_gpdt_double_precision_10words(self):
        """Verify 10-word double precision GPDT table decoding."""
        test_path = PKG_PATH.parent / "models" / "nx" / "composite_solids" / "test.op2"
        if test_path.exists():
            with FastOP2(test_path) as op2:
                self.assertIn("GPDT", op2)
                gpdt = op2["GPDT"]
                self.assertEqual(len(gpdt.node_ids), 36)
                self.assertEqual(gpdt.xyz.shape, (36, 3))
                self.assertEqual(gpdt.node_ids[0], 1)

    def test_64bit_node_ids_sdr11se(self):
        """Verify 64-bit node IDs are preserved without 32-bit integer overflow."""
        sdr_path = PKG_PATH.parent / "models" / "other" / "sdr11se_s2dclg.op2"
        if sdr_path.exists():
            with FastOP2(sdr_path) as op2:
                self.assertIn("BOUGV1", op2)
                bougv = op2["BOUGV1"]
                tab = bougv.get_table(list(bougv.keys())[0])
                self.assertIn(80000000001, tab.node_ids)
                self.assertTrue(np.all(tab.node_ids > 0))

    def test_superelement_displacements_see101(self):
        """Verify superelements with differing node counts in BOUGV1 do not crash np.stack."""
        see_path = PKG_PATH.parent / "models" / "other" / "see101nd.op2"
        if see_path.exists():
            with FastOP2(see_path) as op2:
                self.assertIn("BOUGV1", op2)
                bougv = op2["BOUGV1"]
                self.assertGreater(len(bougv), 1)

    def test_multistep_ogpfb1_transient(self):
        """Verify OGPFB1 captures all time steps in transient analysis."""
        trans_path = PKG_PATH.parent / "models" / "sol_101_elements" / "transient_solid_shell_bar.op2"
        if trans_path.exists():
            with FastOP2(trans_path) as op2:
                self.assertIn("OGPFB1", op2)
                ogpf = op2["OGPFB1"]
                self.assertIn(1, ogpf)
                tbl = ogpf[1]
                self.assertEqual(len(tbl.steps), 21)
                self.assertEqual(tbl.data.shape, (21, 130, 6))

    def test_multiblock_ogpwg_sdr11se(self):
        """Verify OGPWG parses multiple superelement blocks and supports attribute forwarding."""
        sdr_path = PKG_PATH.parent / "models" / "other" / "sdr11se_s2dclg.op2"
        if sdr_path.exists():
            with FastOP2(sdr_path) as op2:
                self.assertIn("OGPWG", op2)
                gpw = op2["OGPWG"]
                self.assertEqual(len(gpw), 7)
                self.assertEqual(len(gpw.mass), 3)

    def test_element_table_raw_floats_not_corrupted_by_polar(self):
        """Verify CBEAM stations and element table columns are not corrupted into complex."""
        api3_path = PKG_PATH.parent / "models" / "other" / "api3.op2"
        if api3_path.exists():
            with FastOP2(api3_path) as op2:
                self.assertIn("OES1X", op2)
                oes = op2["OES1X"]
                self.assertEqual(sum(len(t.steps) for s in oes.values() for t in s.values()), 66)

    def test_dmig_matk_onrgy1_ab4(self):
        """Verify DMIG strain energy retains string element ID MATK."""
        ab4_path = PKG_PATH.parent / "models" / "other" / "ab4.op2"
        if ab4_path.exists():
            with FastOP2(ab4_path) as op2:
                onr = op2["ONRGY1"]
                self.assertIn("DMIG", onr[1])
                self.assertIn("MATK", onr[1]["DMIG"].element_ids)

    def test_random_onrgy1_rms_tri(self):
        """Verify 5-word random strain energy parsing (BAR, QUAD4, TRIA3)."""
        rms_path = PKG_PATH.parent / "models" / "random" / "rms_tri_oesrmx1.op2"
        if rms_path.exists():
            with FastOP2(rms_path) as op2:
                onr = op2["ONRGY1"]
                self.assertIn("BAR", onr[1])
                self.assertIn("QUAD4", onr[1])
                self.assertIn("TRIA3", onr[1])

    def test_ogpfb1_padded_shape_freq_elements2(self):
        """Verify OGPFB1 step 4 padding matches 167 entries."""
        freq_path = PKG_PATH.parent / "models" / "elements" / "freq_elements2.op2"
        if freq_path.exists():
            with FastOP2(freq_path) as op2:
                ogpf = op2["OGPFB1"]
                self.assertEqual(ogpf[1].data.shape, (5, 167, 6))

    def test_good_sine_all_606_steps(self):
        """Verify all 606 steps in good_sine OEF1X are preserved."""
        sine_path = PKG_PATH.parent / "models" / "freq_sine" / "good_sine.op2"
        if sine_path.exists():
            with FastOP2(sine_path) as op2:
                oef = op2["OEF1X"]
                total = sum(len(t.steps) for s in oef.values() for t in s.values())
                self.assertEqual(total, 606)

    def test_vector_table_block_identity(self):
        """Verify block_index, design_cycle, and se_id on VectorTable."""
        see_path = PKG_PATH.parent / "models" / "other" / "see101nd.op2"
        if see_path.exists():
            with FastOP2(see_path) as op2:
                bougv = op2["BOUGV1"]
                first = bougv.get_table(list(bougv.keys())[0])
                self.assertTrue(hasattr(first, "block_index"))
                self.assertTrue(hasattr(first, "design_cycle"))
                self.assertTrue(hasattr(first, "se_id"))

    def test_nx_ogstr_all_3_tables(self):
        """Verify nx_ogstr OGS1 has exactly 3 canonical tables."""
        nx_path = PKG_PATH.parent / "models" / "ogs" / "nx_ogstr.op2"
        if nx_path.exists():
            with FastOP2(nx_path) as op2:
                ogs = op2["OGS1"]
                self.assertEqual(len(ogs), 3)
                self.assertIn((1, 26), ogs)
                self.assertIn((1, 27), ogs)
                self.assertIn((1, 28), ogs)

    def test_semantic_properties_and_op2_results(self):
        """Verify semantic pyNastran API properties and op2_results proxy on FastOP2."""
        elem_path = PKG_PATH.parent / "models" / "elements" / "static_elements.op2"
        if elem_path.exists():
            with FastOP2(elem_path) as op2:
                disp = op2.displacements[1]
                self.assertEqual(disp.translations.shape, (1, 42, 3))
                self.assertEqual(disp.rotations.shape, (1, 42, 3))
                self.assertEqual(disp.node_gridtype.shape, (42, 2))

                stress = op2.op2_results.stress.cquad4_stress[1]
                self.assertGreater(len(stress.element), 0)

                force = op2.op2_results.force.cbar_force[1]
                self.assertGreater(len(force.element), 0)

                energy = op2.op2_results.strain_energy.cquad4_strain_energy[1]
                self.assertGreater(len(energy.element_ids), 0)

    def test_standalone_geometry_nodes_elements(self):
        """Verify standalone node and element reading from BGPDT and GEOM2."""
        elem_path = PKG_PATH.parent / "models" / "elements" / "static_elements.op2"
        if elem_path.exists():
            with FastOP2(elem_path) as op2:
                self.assertEqual(len(op2.nodes), 39)
                self.assertEqual(len(op2.node_ids), 42)
                self.assertEqual(op2.xyz.shape, (42, 3))
                self.assertIn(1, op2.nodes)

                self.assertGreater(len(op2.elements), 0)
                self.assertIn(6, op2.elements)
                elem6 = op2.elements[6]
                self.assertEqual(elem6.element_name, "CQUAD4")
                self.assertEqual(len(elem6.node_ids), 4)

    def test_read_op2_method_parameter(self):
        """Verify read_op2 method parameter ('mmap', 'auto', 'full')."""
        elem_path = PKG_PATH.parent / "models" / "elements" / "static_elements.op2"
        if elem_path.exists():
            m1 = read_op2(elem_path, method="mmap")
            self.assertIsInstance(m1, FastOP2)
            self.assertIn(1, m1.displacements)
            m1.close()

            m2 = read_op2(elem_path, method="auto")
            self.assertIsInstance(m2, FastOP2)
            self.assertIn(1, m2.displacements)
            m2.close()

            m3 = read_op2(elem_path, method="full")
            self.assertNotIsInstance(m3, FastOP2)
            self.assertIn(1, m3.displacements)

    def test_block_identity_and_multiblock(self):
        """Verify block identity and multi-block access across design cycles and superelements."""
        # 1. model_200.op2 (design cycles 0 and 1)
        m200_path = PKG_PATH.parent / "models" / "sol200" / "model_200.op2"
        if m200_path.exists():
            with FastOP2(m200_path) as op2:
                disps = op2.displacements
                self.assertIn(1, disps)
                tables_sc1 = disps.get_tables(1)
                self.assertEqual(len(tables_sc1), 2)
                self.assertEqual(tables_sc1[0].design_cycle, 0)
                self.assertEqual(tables_sc1[1].design_cycle, 53)

        # 2. see101nd.op2 (superelements)
        see_path = PKG_PATH.parent / "models" / "other" / "see101nd.op2"
        if see_path.exists():
            with FastOP2(see_path) as op2:
                disps = op2.displacements
                self.assertIn(1, disps)
                self.assertIn(2, disps)
                self.assertEqual(len(disps.get_tables(1)), 1)
                self.assertEqual(len(disps.get_tables(2)), 7)

        # 3. rotor049.op2 (modal continuation)
        rotor_path = PKG_PATH.parent / "models" / "nx" / "rotor" / "rotor049.op2"
        if rotor_path.exists():
            with FastOP2(rotor_path) as op2:
                eigs = op2.eigenvectors
                self.assertIn(1, eigs)
                self.assertEqual(len(eigs[1].steps), 119 * 4)

    def test_coordinate_transformation(self):
        """Verify VectorTable coordinate transformation methods."""
        rand_path = PKG_PATH.parent / "models" / "other" / "randvar2.op2"
        if rand_path.exists():
            with FastOP2(rand_path) as op2:
                self.assertIn(2, op2.coords)
                vtab = op2.displacements[1]

                # Uniform 3x3 rotation: rotate 90 deg about Z
                theta = np.pi / 2
                R_z = np.array([
                    [np.cos(theta), -np.sin(theta), 0.0],
                    [np.sin(theta),  np.cos(theta), 0.0],
                    [0.0,            0.0,           1.0],
                ])
                vtab_rot = vtab.transform(R_z)
                with np.errstate(under="ignore", invalid="ignore"):
                    norm_orig = np.linalg.norm(vtab.data[..., :3], axis=-1)
                    norm_rot = np.linalg.norm(vtab_rot.data[..., :3], axis=-1)
                np.testing.assert_allclose(norm_orig, norm_rot, atol=1e-5)

                # Transform to CID 2 from op2.coords
                vtab_cid2 = vtab.transform_to_cid(2, op2.coords)
                with np.errstate(under="ignore", invalid="ignore"):
                    norm_cid2 = np.linalg.norm(vtab_cid2.data[..., :3], axis=-1)
                np.testing.assert_allclose(norm_orig, norm_cid2, atol=1e-5)

                # Transform to global (CID 0)
                vtab_glob = vtab.transform_to_global()
                self.assertEqual(vtab_glob.data.shape, vtab.data.shape)

    def test_optimization_responses_and_history(self):
        """Verify standalone R1TABRG and HISADD optimization table decoding."""
        m200_path = PKG_PATH.parent / "models" / "sol200" / "model_200.op2"
        if m200_path.exists():
            with FastOP2(m200_path) as op2:
                self.assertIn("R1TABRG", op2)
                self.assertIn("HISADD", op2)

                # R1TABRG responses
                resp = op2.optimization_responses
                self.assertIsNotNone(resp)
                self.assertEqual(len(resp), 5)
                self.assertEqual(resp[0].response_label, "DISP1")
                self.assertEqual(resp[0].response_type_name, "DISP")

                # HISADD history
                hist = op2.optimization_history
                self.assertIsNotNone(hist)
                self.assertEqual(len(hist), 54)
                self.assertEqual(hist.iterations[0], 1)
                self.assertEqual(hist.iterations[-1], 54)
                self.assertAlmostEqual(hist.objective_final[-1], 0.01757, places=4)
                self.assertEqual(hist.desvar_values.shape, (54, 3))

    def test_extended_geometry_properties(self):
        """Verify PSHELL properties and CORD2 coordinate system decoding."""
        # PCOMP in composite_plate_2022.op2
        plate_path = PKG_PATH.parent / "models" / "optistruct" / "composite_strain_bug" / "composite_plate_2022.op2"
        if plate_path.exists():
            with FastOP2(plate_path) as op2:
                self.assertIn(1, op2.pcomp)
                prop = op2.pcomp[1]
                self.assertEqual(prop.pid, 1)
                self.assertAlmostEqual(prop.thickness, 0.02376, places=4)
                self.assertEqual(prop.nplies, 4)

        # PSHELL in modes_elements.op2 (verifying fake PSHELLs 6, 7, 9 are filtered out)
        modes_path = PKG_PATH.parent / "models" / "elements" / "modes_elements.op2"
        if modes_path.exists():
            with FastOP2(modes_path) as op2:
                self.assertIn(4, op2.pshell)
                self.assertNotIn(6, op2.pshell)
                self.assertIn(6, op2.pcomp)

        # CORD2R in test_model_cfast.op2
        cfast_path = PKG_PATH.parent / "models" / "msc" / "test_model_cfast.op2"
        if cfast_path.exists():
            with FastOP2(cfast_path) as op2:
                self.assertIn(1, op2.coords)
                coord = op2.coords[1]
                self.assertEqual(coord.cid, 1)
                self.assertEqual(coord.coord_type, "R")
                self.assertEqual(coord.transformation_matrix.shape, (3, 3))
                # Rotation matrix should be orthogonal: R @ R.T == I
                R = coord.rotation_matrix
                np.testing.assert_allclose(R @ R.T, np.eye(3), atol=1e-5)

    def test_complex_element_fixes_and_dispatchers(self):
        """Verify CBEND, OSTRVM1/OSTRVM1C dispatchers, complex OES1C/OEF1X, and numpy subcases."""
        # 1. Subcases with numpy int
        with FastOP2(self.gpsc1_op2, subcases=np.int64(1)) as op2:
            self.assertEqual(op2.subcases, {1})
        with FastOP2(self.gpsc1_op2, subcases=[np.int64(1), np.int32(2)]) as op2:
            self.assertEqual(op2.subcases, {1, 2})

        # 2. CBEND in api3.op2
        api3_path = PKG_PATH.parent / "models" / "other" / "api3.op2"
        if api3_path.exists():
            with FastOP2(api3_path) as op2:
                self.assertIn("OEF1X", op2)
                self.assertIn("CBEND", op2["OEF1X"][1])
                self.assertIn("CBEND", op2["OES1X"][1])

        # 3. OSTRVM1 & OSTRVM1C in freq_elements2.op2
        freq2_path = PKG_PATH.parent / "models" / "elements" / "freq_elements2.op2"
        if freq2_path.exists():
            with FastOP2(freq2_path) as op2:
                self.assertIn("OSTRVM1", op2)
                self.assertIn("OSTRVM1C", op2)
                self.assertEqual(op2["OSTRVM1C"][1]["CTRIA3_COMPOSITE"].data.dtype, np.complex64)
                # Verify alias lookup
                self.assertIn("TRIA3-nonlinear", op2["OSTRVM1C"][1])
                self.assertEqual(op2["OSTRVM1C"][1]["TRIA3-nonlinear"].data.shape, (5, 18, 6))

        # 4. OES1C in ranco07a.op2 (numwide 12 -> 5 complex stresses)
        ranco_path = PKG_PATH.parent / "models" / "other" / "ranco07a.op2"
        if ranco_path.exists():
            with FastOP2(ranco_path) as op2:
                self.assertIn("OES1C", op2)
                tbl = op2["OES1C"][1]["CQUAD4_COMPOSITE"]
                self.assertEqual(tbl.data.dtype, np.complex64)
                self.assertEqual(tbl.data.shape, (131, 6, 5))

        # 5. Corner shell forces and expand_rows() view in freq_elements2.op2
        if freq2_path.exists():
            leg_ref = read_op2(freq2_path, debug=False)
            with FastOP2(freq2_path) as op2:
                cquad4_force = op2["OEF1X"][1]["CQUAD4"]
                self.assertEqual(cquad4_force.data.dtype, np.complex64)
                self.assertEqual(cquad4_force.data.shape, (5, 5, 40))  # 5 points x 8 complex forces; the grid ids are element_node
                exp_force = cquad4_force.expand_rows()
                ref_force = leg_ref.get_result("force.cquad4_force")[1]
                np.testing.assert_allclose(exp_force, ref_force.data, rtol=1e-5, atol=1e-5)

                chexa = op2["OESVM1"][1]["CHEXA"]
                exp_chexa = chexa.expand_rows()
                ref_chexa = leg_ref.get_result("modal_contribution.chexa_stress")[1]
                np.testing.assert_allclose(exp_chexa, ref_chexa.data, rtol=1e-5, atol=1e-5)


class TestFastOP2AgainstReadOp2(unittest.TestCase):
    """FastOP2 results against the classic reader (read_op2) on the pyNastran test models."""

    @staticmethod
    def _model(*parts):
        path = PKG_PATH.parent / "models" / Path(*parts)
        if not path.exists():
            raise unittest.SkipTest(f"model {path} is not available")
        return path

    @staticmethod
    def _assert_close(test, fast, ref, what=""):
        """rtol=1e-6 of the step maximum (the real and imaginary parts of polar data cancel)."""
        fast = np.asarray(fast)
        ref = np.asarray(ref)
        test.assertEqual(fast.shape, ref.shape, what)
        scale = max(float(np.max(np.abs(ref))) if ref.size else 0.0, 1e-30)
        np.testing.assert_allclose(fast, ref, rtol=1e-6, atol=1e-6 * scale, err_msg=what)

    def test_polar_conversion_in_double_precision_ogpfb1(self):
        """OGPFB1 of freq_elements2 (polar, format code 3): every step equals read_op2, also the last one."""
        path = self._model("elements", "freq_elements2.op2")
        ref = read_op2(path, debug=False).grid_point_forces[1]
        with FastOP2(path) as op2:
            tbl = op2["OGPFB1"][1]
        self.assertEqual(tbl.data.shape, ref.data.shape)
        for i in range(ref.data.shape[0]):
            self._assert_close(self, tbl.data[i], ref.data[i], f"step {i}")
        # 1 ulp of float32 per value (the polar conversion is done in float64, then rounded once)
        for part in ("real", "imag"):
            f = getattr(tbl.data, part).astype(np.float64)
            r = getattr(ref.data, part).astype(np.float64)
            with np.errstate(under="ignore"):
                tol = np.spacing(np.abs(r).astype(np.float32)).astype(np.float64)
            self.assertTrue(bool(np.all(np.abs(f - r) <= tol)), part)

    @staticmethod
    def _fast_pool(table):
        """All values (real and imaginary parts) of a FastOP2 element/vector result as one float64 array."""
        out = []

        def walk(x):
            if isinstance(x, np.ndarray):
                if x.dtype.kind == "c":
                    out.extend([x.real.ravel(), x.imag.ravel()])
                elif x.dtype.kind == "f":
                    out.append(x.ravel())
            elif isinstance(x, dict):
                for v in x.values():
                    walk(v)
            elif hasattr(x, "__dataclass_fields__"):
                for k in x.__dataclass_fields__:
                    walk(getattr(x, k))

        walk(table)
        return np.unique(np.concatenate(out).astype(np.float64))

    def _assert_steps_contained(self, path, table_name, ref_table_name=None, subcases=None):
        """Every step of every read_op2 object of `table_name` (nonzero values, real and imaginary parts) occurs in FastOP2."""
        ref_op2 = read_op2(path, debug=False)
        with FastOP2(path) as op2:
            pool = self._fast_pool(op2[table_name])
        nobj = 0
        for name in ref_op2.get_table_types():
            res = ref_op2.get_result(name)
            if not isinstance(res, dict):
                continue
            for obj in res.values():
                if getattr(obj, "table_name", None) not in (table_name, ref_table_name):
                    continue
                if not isinstance(getattr(obj, "data", None), np.ndarray):
                    continue
                data = obj.data
                for i in range(data.shape[0] if data.ndim == 3 else 1):
                    step = data[i] if data.ndim == 3 else data
                    vals = np.concatenate([step.real.ravel(), step.imag.ravel()]).astype(np.float64)
                    vals = np.unique(vals[np.isfinite(vals) & (vals != 0)])
                    if vals.size == 0:
                        continue
                    pos = np.clip(np.searchsorted(pool, vals), 1, pool.size - 1)
                    near = np.where(np.abs(vals - pool[pos - 1]) <= np.abs(vals - pool[pos]), pool[pos - 1], pool[pos])
                    with np.errstate(under="ignore"):
                        tol = np.maximum(np.spacing(np.abs(vals).astype(np.float32)), 1e-6 * np.abs(vals))
                    tol = np.maximum(tol, 4e-7 * float(np.max(np.abs(vals))))
                    bad = np.abs(vals - near) > tol
                    if bad.any():
                        self.fail(f"{table_name} {type(obj).__name__} step {i}: {int(bad.sum())} values of read_op2 "
                                  f"not in FastOP2 (first {vals[bad][0]!r})")
                    nobj += 1
        self.assertGreater(nobj, 0)

    def test_polar_element_layouts_freq_elements2(self):
        """Nodal shell forces and von Mises stresses (polar) of freq_elements2: OEF1X and OESVM1 equal read_op2 in every step."""
        path = self._model("elements", "freq_elements2.op2")
        self._assert_steps_contained(path, "OEF1X")
        self._assert_steps_contained(path, "OESVM1")

    def test_polar_element_layouts_api3(self):
        """Beam/bend forces, shell and solid stresses (polar) of api3: OEF1X and OES1X equal read_op2 in every step."""
        path = self._model("other", "api3.op2")
        self._assert_steps_contained(path, "OEF1X")
        self._assert_steps_contained(path, "OES1X")

    def test_polar_element_layouts_good_sine(self):
        """good_sine OEF1X: all 606 steps equal read_op2."""
        self._assert_steps_contained(self._model("freq_sine", "good_sine.op2"), "OEF1X")

    def test_ogpfb1_ids_per_step_freq_elements2(self):
        """OGPFB1 of freq_elements2: steps of 161 and 167 rows keep their own node and element ids (as in read_op2)."""
        path = self._model("elements", "freq_elements2.op2")
        ref = read_op2(path, debug=False).grid_point_forces[1]
        with FastOP2(path) as op2:
            tbl = op2["OGPFB1"][1]
        self.assertEqual(tbl.n_rows.tolist(), [161, 161, 161, 161, 167])
        for i, n in enumerate(tbl.n_rows):
            np.testing.assert_array_equal(tbl.node_ids_by_step[i, :n], ref.node_element[i, :n, 0])
            np.testing.assert_array_equal(tbl.element_ids_by_step[i, :n], ref.node_element[i, :n, 1])
            self._assert_close(self, tbl.data[i, :n], ref.data[i, :n], f"step {i}")

    @staticmethod
    def _strain_energy_objects(ref_op2):
        return [obj for name in ref_op2.get_table_types() if name.startswith("strain_energy.")
                for obj in ref_op2.get_result(name).values()]

    def _assert_strain_energy_equal(self, path, tables):
        """Every step of every read_op2 strain energy object is found by element id in one of the FastOP2 tables."""
        ref_op2 = read_op2(path, debug=False)
        with FastOP2(path) as op2:
            fast = [op2[t] for t in tables if t in op2]
        objs = self._strain_energy_objects(ref_op2)
        self.assertGreater(len(objs), 0)
        for obj in objs:
            ids2d = np.asarray(obj.element)
            if ids2d.ndim == 1:
                ids2d = np.tile(ids2d, (obj.data.shape[0], 1))
            for i in range(obj.data.shape[0]):
                ids = ids2d[i]
                keep = ids != 0
                ok = False
                for res in fast:
                    tbl = res.get(obj.isubcase, {}).get(obj.element_name)
                    if tbl is None:
                        continue
                    pos = {e: j for j, e in enumerate(tbl.element_ids.tolist())}
                    if not all(e in pos for e in ids[keep].tolist()):
                        continue
                    cols = [pos[e] for e in ids[keep].tolist()]
                    for j in range(tbl.energy.shape[0] if tbl.energy.ndim == 2 else 1):
                        en = tbl.energy[j] if tbl.energy.ndim == 2 else tbl.energy
                        pe = tbl.percent[j] if tbl.percent.ndim == 2 else tbl.percent
                        de = tbl.density[j] if tbl.density.ndim == 2 else tbl.density
                        got = np.stack([en[cols], pe[cols], de[cols]], axis=-1)
                        with np.errstate(under="ignore", invalid="ignore"):
                            if np.allclose(got, obj.data[i][keep][:, :3], rtol=1e-6, atol=0, equal_nan=True):
                                ok = True
                                break
                    if ok:
                        break
                self.assertTrue(ok, f"{obj.element_name} subcase {obj.isubcase} step {i} not found in {tables}")

    def test_strain_energy_modes_elements(self):
        """ONRGY1 and ONRGY2 of modes_elements (read_op2 files the ONRGY2 results under the same table name): all 105 steps."""
        self._assert_strain_energy_equal(self._model("elements", "modes_elements.op2"), ("ONRGY1", "ONRGY2"))

    def test_strain_energy_random_aux_value_rms_tri(self):
        """The 5-word random record: the fourth value (read_op2 data column 3) is returned as `aux`."""
        path = self._model("random", "rms_tri_oesrmx1.op2")
        self._assert_strain_energy_equal(path, ("ONRGY1",))
        ref_op2 = read_op2(path, debug=False)
        with FastOP2(path) as op2:
            quad = op2["ONRGY1"][1]["QUAD4"]
        ref = ref_op2.op2_results.strain_energy.cquad4_strain_energy
        ref = next(iter(ref.values()))
        np.testing.assert_allclose(quad.aux.reshape(ref.data[:, :, 3].shape), ref.data[:, :, 3], rtol=1e-6)

    def test_strain_energy_dmig_text_id_ab4(self):
        """ab4: the DMIG entry keeps the text id MATK and equals read_op2."""
        path = self._model("other", "ab4.op2")
        self._assert_strain_energy_equal(path, ("ONRGY1",))
        with FastOP2(path) as op2:
            self.assertIn("MATK", op2["ONRGY1"][1]["DMIG"].element_ids)

    def test_unit_kinetic_energy_onrgy2(self):
        """Verify ONRGY2 unit kinetic energy reading, table_name, eigns and mode_cycles against LAMA and read_op2."""
        path = self._model("elements", "modes_elements_ese_sort2.op2")
        ref_op2 = read_op2(path, debug=False)
        lama = list(ref_op2.eigenvalues.values())[0]

        with FastOP2(path) as op2:
            self.assertIn("ONRGY2", op2)
            self.assertIn("OEKE1", op2)
            unit_ke = op2.unit_kinetic_energy
            self.assertIn(1, unit_ke)
            quad = unit_ke[1]["QUAD4"]
            self.assertEqual(quad.table_name, "ONRGY2")
            np.testing.assert_allclose(quad.eigns, lama.eigenvalues, rtol=1e-5)
            np.testing.assert_allclose(quad.mode_cycles, lama.cycles, rtol=1e-5)

            ref_quad = ref_op2.op2_results.unit_kinetic_energy.cquad4_kinetic_energy[1]
            pos = {e: j for j, e in enumerate(quad.element_ids)}
            for i in range(len(quad.steps)):
                ref_eids = ref_quad.element[i] if ref_quad.element.ndim == 2 else ref_quad.element
                keep = ref_eids != 0
                cols = [pos[e] for e in ref_eids[keep]]
                np.testing.assert_allclose(quad.energy[i, cols], ref_quad.data[i, keep, 0], rtol=1e-5)
                np.testing.assert_allclose(quad.percent[i, cols], ref_quad.data[i, keep, 1], rtol=1e-5)

    BLOCK_IDENTITY_MODELS = (
        "aero/aerobeam.op2", "aero/cpmopt.op2", "nx/normalized_mass_density/s200tpgdsobj2e.op2",
        "nx/normalized_mass_density/s200tpgext1.op2", "other/cc508a.op2", "other/dofm12.op2", "other/see101nd.op2",
        "other/see101ta.op2", "sol200/model_200.op2", "sol_101_elements/transient_solid_shell_bar.op2",
        "sol_101_elements/buckling_solid_shell_bar.op2")

    def _vector_tables(self, path, names=("OUGV1", "BOUGV1", "OPG1", "OQG1")):
        with FastOP2(path) as op2:
            out = {}
            for name in names:
                if name in op2:
                    seen = {}
                    for tbl in dict.values(op2[name]):
                        seen[id(tbl)] = tbl
                    out[name] = list(seen.values())
        return out

    def test_block_identity_vector_tables_equal_read_op2(self):
        """Every read_op2 vector object of the several-blocks models has exactly one FastOP2 table with the same subcase,
        nodes and values (the blocks that read_op2 keeps apart are separate tables)."""
        for rel in self.BLOCK_IDENTITY_MODELS:
            path = self._model(*rel.split("/"))
            tables = self._vector_tables(path)
            ref_op2 = read_op2(path, debug=False)
            nref = 0
            for name in ref_op2.get_table_types():
                res = ref_op2.get_result(name)
                if not isinstance(res, dict):
                    continue
                for obj in res.values():
                    tn = getattr(obj, "table_name", None)
                    tn = tn.decode() if isinstance(tn, bytes) else tn
                    if tn not in tables or getattr(getattr(obj, "data", None), "ndim", 0) != 3:
                        continue
                    nref += 1
                    nodes = np.asarray(obj.node_gridtype)[:, 0]
                    scale = max(float(np.max(np.abs(obj.data))), 1e-30)
                    cands = [t for t in tables[tn]
                             if t.subcase == obj.isubcase and t.data.shape[0] == obj.data.shape[0]
                             and np.array_equal(t.node_ids, nodes)
                             and float(np.max(np.abs(t.data[:, :, :obj.data.shape[2]] - obj.data))) <= 2e-5 * scale]
                    self.assertEqual(len(cands), 1, f"{rel} {tn} subcase {obj.isubcase}: {len(cands)} matching FastOP2 tables")
            self.assertGreater(nref, 0, rel)

    def test_block_identity_design_cycle_and_superelement(self):
        """The design cycle is the DESCYC number of the block, the superelement id the one of the block title."""
        tabs = self._vector_tables(self._model("sol200", "model_200.op2"))["OUGV1"]
        self.assertEqual(sorted(t.design_cycle for t in tabs), [0, 53])
        tabs = self._vector_tables(self._model("aero", "aerobeam.op2"))["OUGV1"]
        self.assertEqual(sorted({t.design_cycle for t in tabs}), [0, 4])
        self.assertEqual(len({t.block_index for t in tabs}), 2)
        tabs = self._vector_tables(self._model("other", "see101nd.op2"))["BOUGV1"]
        self.assertEqual(sorted(t.se_id for t in tabs), list(range(8)))
        for t in tabs:
            self.assertEqual(t.superelement, f"SUPERELEMENT {t.se_id},1")
            self.assertTrue(t.title.startswith("LOOP STRUCTURE WITH SELOC"), t.title)
        tabs = self._vector_tables(self._model("sol_101_elements", "buckling_solid_shell_bar.op2"))["OUGV1"]
        self.assertEqual(sorted(t.analysis_code for t in tabs), [1, 8])  # statics and buckling are separate tables

    def test_composite_von_mises_polar_freq_elements2(self):
        """OESVM1C (95/97/232/233, 13 words, magnitude/phase): every element, ply and step equals read_op2 (rtol 1e-6)."""
        path = self._model("elements", "freq_elements2.op2")
        ref_op2 = read_op2(path, debug=False)
        names = {"cquad4_composite_stress": "CQUAD4_COMPOSITE", "cquadr_composite_stress": "CQUADR_COMPOSITE",
                 "ctria3_composite_stress": "CTRIA3_COMPOSITE", "ctriar_composite_stress": "CTRIAR_COMPOSITE"}
        nsteps = 0
        with FastOP2(path) as op2:
            for rname, fname in names.items():
                ref = ref_op2.get_result("modal_contribution." + rname)[1]
                fast = op2["OESVM1C"][1][fname]
                self.assertEqual(fast.data.shape, ref.data.shape, fname)
                np.testing.assert_array_equal(fast.element_ids, ref.element_layer[:, 0])
                if fast.layer_ids is not None:
                    np.testing.assert_array_equal(fast.layer_ids, ref.element_layer[:, 1])
                    np.testing.assert_array_equal(fast.element_layer, ref.element_layer)
                for step in range(ref.data.shape[0]):
                    got = fast.data[step]
                    want = ref.data[step]
                    with np.errstate(under="ignore"):
                        tol = 1e-6 * np.abs(want) + np.spacing(np.abs(want).astype(np.float32))
                    self.assertTrue(bool(np.all(np.abs(got - want) <= tol)), f"{fname} step {step}")
                    nsteps += 1
        self.assertEqual(nsteps, 20)


    def test_corner_force_grid_ids_are_integers(self):
        """Corner shell forces keep the grid ids as an integer array (element_node), taken from the int32 view."""
        path = self._model("elements", "freq_elements2.op2")
        ref_op2 = read_op2(path, debug=False)
        names = {"CQUAD4": "cquad4_force", "CQUAD8": "cquad8_force", "CQUADR": "cquadr_force",
                 "CTRIA6": "ctria6_force", "CTRIAR": "ctriar_force"}
        with FastOP2(path) as op2:
            for name, rname in names.items():
                tbl = op2["OEF1X"][1][name]
                ref = ref_op2.get_result("force." + rname)[1]
                self.assertEqual(tbl.element_node.dtype.kind, "i", name)
                self.assertEqual(tbl.data.dtype, np.complex64, name)
                self.assertEqual(tbl.data.shape[-1], 8 * tbl.element_node.shape[1], name)
                eids, nodes = tbl.expand_ids()
                np.testing.assert_array_equal(eids, ref.element_node[:, 0], name)
                np.testing.assert_array_equal(nodes, ref.element_node[:, 1], name)
                self.assertGreater(int(nodes.max()), 1, name)  # real grid ids, not denormals that cast to 0
                self._assert_close(self, tbl.expand_rows(), ref.data, name)

    def test_expand_rows_real_tables_unchanged(self):
        """Real tables are never expanded, whatever their width; expand_ids() then returns the element ids only."""
        eids = np.arange(3)
        for ename, width in (("CQUAD4", 86), ("CTRIA3", 16), ("CHEXA", 129), ("CQUAD4", 40)):
            data = np.random.default_rng(1).random((2, 3, width)).astype(np.float32)
            tbl = ElementTable(subcase=1, element_type=33, element_name=ename, numwide=width + 1, element_ids=eids,
                               steps=np.array([0., 1.]), data=data, format_code=1)
            self.assertIs(tbl.expand_rows(), data, ename)
            self.assertIs(tbl.expand_ids()[0], eids, ename)
            self.assertIsNone(tbl.expand_ids()[1], ename)
        path = self._model("elements", "static_elements.op2")
        with FastOP2(path) as op2:
            for table in ("OES1X1", "OSTR1X"):
                if table not in op2:
                    continue
                for tbl in op2[table][1].values():
                    self.assertIs(tbl.expand_rows(), tbl.data, tbl.element_name)

    def test_expand_rows_dtype_follows_the_table_format(self):
        """A complex table whose imaginary parts are all zero still expands to a complex array."""
        eids = np.arange(2)
        solid = np.zeros((1, 2, 129), dtype=np.float32)
        solid[..., 4:10] = 1.0  # real parts only
        tbl = ElementTable(subcase=1, element_type=67, element_name="CHEXA", numwide=130, element_ids=eids,
                           steps=np.array([1.0]), data=solid, format_code=2)
        out = tbl.expand_rows()
        self.assertEqual(out.dtype, np.complex64)
        self.assertEqual(out.shape, (1, 18, 7))
        self.assertFalse(bool(np.any(out.imag)))
        nodal = np.zeros((1, 2, 86), dtype=np.float32)
        tbl = ElementTable(subcase=1, element_type=144, element_name="CQUAD4", numwide=87, element_ids=eids,
                           steps=np.array([1.0]), data=nodal, format_code=3)
        self.assertEqual(tbl.expand_rows().dtype, np.complex64)
        self.assertEqual(tbl.expand_rows().shape, (1, 20, 4))

    def test_expand_rows_corner_case_checks_element_name_and_width(self):
        """The corner force expansion needs the element name and a matching element_node; a width match alone is not enough."""
        eids = np.arange(2)
        data = np.ones((1, 2, 40), dtype=np.complex64)
        nodes = np.arange(10).reshape(2, 5)
        ok = ElementTable(subcase=1, element_type=144, element_name="CQUAD4", numwide=87, element_ids=eids,
                          steps=np.array([1.0]), data=data, format_code=2, element_node=nodes)
        self.assertEqual(ok.expand_rows().shape, (1, 10, 8))
        np.testing.assert_array_equal(ok.expand_ids()[1], np.arange(10))
        np.testing.assert_array_equal(ok.expand_ids()[0], np.repeat(eids, 5))
        for ename, node in (("CBAR", nodes), ("CQUAD4", None)):
            other = ElementTable(subcase=1, element_type=34, element_name=ename, numwide=41, element_ids=eids,
                                 steps=np.array([1.0]), data=data, format_code=2, element_node=node)
            self.assertIs(other.expand_rows(), data, ename)

    def test_von_mises_tables_freq_elements2_equal_read_op2_after_expand_rows(self):
        """OESVM1 / OSTRVM1 (shell and solid von Mises, polar): expand_rows() and expand_ids() equal read_op2 row by row."""
        path = self._model("elements", "freq_elements2.op2")
        ref_op2 = read_op2(path, debug=False)
        elements = {"CQUAD4": "cquad4", "CQUAD8": "cquad8", "CTRIA3": "ctria3", "CTRIA6": "ctria6",
                    "CHEXA": "chexa", "CPENTA": "cpenta", "CTETRA": "ctetra"}
        nchecked = 0
        with FastOP2(path) as op2:
            for table, kind in (("OESVM1", "stress"), ("OSTRVM1", "strain")):
                for name, rname in elements.items():
                    tbl = op2[table][1][name]
                    ref = ref_op2.get_result("modal_contribution.%s_%s" % (rname, kind))[1]
                    eids, nodes = tbl.expand_ids()
                    np.testing.assert_array_equal(eids, ref.element_node[:, 0], name)
                    if nodes is not None:
                        np.testing.assert_array_equal(nodes, ref.element_node[:, 1], name)
                    self._assert_close(self, tbl.expand_rows(), ref.data, "%s %s" % (table, name))
                    nchecked += 1
        self.assertEqual(nchecked, 14)

    def test_composite_von_mises_strain_freq_elements2(self):
        """OSTRVM1C equals read_op2 element by element, ply by ply and step by step (rtol 1e-6)."""
        path = self._model("elements", "freq_elements2.op2")
        ref_op2 = read_op2(path, debug=False)
        names = {"cquad4_composite_strain": "CQUAD4_COMPOSITE", "cquadr_composite_strain": "CQUADR_COMPOSITE",
                 "ctria3_composite_strain": "CTRIA3_COMPOSITE", "ctriar_composite_strain": "CTRIAR_COMPOSITE"}
        with FastOP2(path) as op2:
            for rname, fname in names.items():
                ref = ref_op2.get_result("modal_contribution." + rname)[1]
                fast = op2["OSTRVM1C"][1][fname]
                self.assertEqual(fast.element_layer.shape, ref.element_layer.shape)
                np.testing.assert_array_equal(fast.element_layer, ref.element_layer)
                self._assert_close(self, fast.data, ref.data, fname)

    def test_read_op2_default_and_invalid_method(self):
        """Default read_op2 returns classic OP2; invalid method raises ValueError."""
        from pyNastran.op2.op2 import OP2
        path = self._model("solid_bending", "solid_bending.op2")

        default_model = read_op2(path, debug=False)
        self.assertIsInstance(default_model, OP2)
        self.assertNotIsInstance(default_model, FastOP2)

        with self.assertRaises(ValueError):
            read_op2(path, debug=False, method="not_a_real_method")

    def test_symmetrize_does_not_double_full_matrix(self):
        """Symmetric (form=6) matrix with both triangles stored and slight roundoff must not double off-diagonals."""
        import struct
        from types import SimpleNamespace
        from pyNastran.op2.fast.matrix import read_matrix
        from pyNastran.op2.fast.mmap_io import DataBlock, LogicalRecord

        # 2x2 float64 form=6 matrix with both triangles populated and asymmetry 1e-6 > 1e-12
        col0 = struct.pack("<q2d", 1, 10.0, 2.0)
        col1 = struct.pack("<q2d", 1, 2.0 + 1e-6, 30.0)
        buf = col0 + col1
        recs = [
            LogicalRecord(rtype=1, chunks=[(0, len(col0))]),
            LogicalRecord(rtype=2, chunks=[(len(col0), len(col1))]),
        ]
        blk = DataBlock(name="KFULL", trailer=(101, 2, 2, 6, 2), start=0, end=len(buf))
        fake_op2 = SimpleNamespace(
            blocks={"KFULL": blk},
            block_names=["KFULL"],
            word_size=8,
            endian="<",
            mm=buf,
            records=lambda name: recs,
        )
        mat = read_matrix(fake_op2, "KFULL", symmetrize=True)
        np.testing.assert_allclose(mat, [[10.0, 2.0 + 1e-6], [2.0, 30.0]])

        # Strictly lower-triangular 2x2 form=6 matrix should still be mirrored
        col0_lt = struct.pack("<q2d", 1, 10.0, 2.0)
        col1_lt = struct.pack("<q1d", 2, 30.0)
        buf_lt = col0_lt + col1_lt
        recs_lt = [
            LogicalRecord(rtype=1, chunks=[(0, len(col0_lt))]),
            LogicalRecord(rtype=2, chunks=[(len(col0_lt), len(col1_lt))]),
        ]
        blk_lt = DataBlock(name="KLT", trailer=(101, 2, 2, 6, 2), start=0, end=len(buf_lt))
        fake_op2_lt = SimpleNamespace(
            blocks={"KLT": blk_lt},
            block_names=["KLT"],
            word_size=8,
            endian="<",
            mm=buf_lt,
            records=lambda name: recs_lt,
        )
        mat_lt = read_matrix(fake_op2_lt, "KLT", symmetrize=True)
        np.testing.assert_allclose(mat_lt, [[10.0, 2.0], [2.0, 30.0]])

    def test_del_closes_mmap_and_file_handle(self):
        """FastOP2.__del__ closes mmap and underlying file handle to prevent leaks."""
        path = self._model("solid_bending", "solid_bending.op2")
        op2 = FastOP2(path)
        mm = op2.mm
        fh = op2._fh
        self.assertFalse(mm.closed)
        self.assertFalse(fh.closed)
        op2.__del__()
        self.assertTrue(mm.closed)
        self.assertTrue(fh.closed)

    def test_coord_transforms_cylindrical_spherical_and_chained(self):
        """Verify CORD2R/C/S point transforms, chained rid != 0 resolution, and VectorTable CD->basic->CID."""
        from pyNastran.op2.fast.geom import CoordSystem
        from pyNastran.op2.fast.tables import VectorTable

        # Rectangular coord rotated 90 deg about Z, shifted by (10, 0, 0)
        c_rect = CoordSystem(
            cid=1, coord_type="R", rid=0,
            origin=np.array([10.0, 0.0, 0.0]),
            z_axis_point=np.array([10.0, 0.0, 1.0]),
            xz_plane_point=np.array([10.0, 1.0, 0.0]),  # local +x = basic +y
        )
        np.testing.assert_allclose(c_rect.to_basic([2.0, 3.0, 4.0]), [7.0, 2.0, 4.0], atol=1e-12)

        # Cylindrical coord aligned with basic: (R=2, theta=90 deg, z=5) -> (0, 2, 5)
        c_cyl = CoordSystem(
            cid=2, coord_type="C", rid=0,
            origin=np.array([0.0, 0.0, 0.0]),
            z_axis_point=np.array([0.0, 0.0, 1.0]),
            xz_plane_point=np.array([1.0, 0.0, 0.0]),
        )
        np.testing.assert_allclose(c_cyl.to_basic([2.0, 90.0, 5.0]), [0.0, 2.0, 5.0], atol=1e-12)

        # Spherical coord aligned with basic: (rho=4, theta=90 deg, phi=90 deg) -> (0, 4, 0)
        c_sph = CoordSystem(
            cid=3, coord_type="S", rid=0,
            origin=np.array([0.0, 0.0, 0.0]),
            z_axis_point=np.array([0.0, 0.0, 1.0]),
            xz_plane_point=np.array([1.0, 0.0, 0.0]),
        )
        np.testing.assert_allclose(c_sph.to_basic([4.0, 90.0, 90.0]), [0.0, 4.0, 0.0], atol=1e-12)

        # VectorTable transform_to_global with per-node CD (node 1 in basic, node 2 in cylindrical at (0, 2, 0))
        # At (0, 2, 0) (theta=90 deg): local e_r = (0, 1, 0), e_theta = (-1, 0, 0), e_z = (0, 0, 1)
        # So local radial disp (1, 0, 0) -> basic (0, 1, 0)
        coords = {1: c_rect, 2: c_cyl}
        node_cds = {1: 0, 2: 2}
        nodes = {1: np.array([1.0, 0.0, 0.0]), 2: np.array([0.0, 2.0, 0.0])}
        vtab = VectorTable(
            subcase=1, table_name="OUGV1", table_code=1, sort_code=0,
            is_sort1=True, is_sort2=False, is_thermal=False, format_code=1,
            steps=np.array([0.0]), modes=np.array([0]),
            node_ids=np.array([1, 2], dtype=np.int32),
            grid_type=np.array([1, 1], dtype=np.int32),
            data=np.array([[[1.0, 2.0, 3.0, 0.0, 0.0, 0.0],
                            [1.0, 0.0, 5.0, 0.0, 0.0, 0.0]]]),
        )
        v_basic = vtab.transform_to_global(coords=coords, node_cds=node_cds, nodes=nodes)
        np.testing.assert_allclose(v_basic.data[0, 0, :3], [1.0, 2.0, 3.0], atol=1e-12)
        np.testing.assert_allclose(v_basic.data[0, 1, :3], [0.0, 1.0, 5.0], atol=1e-12)

        # Round-trip node 2 back to cylindrical CID=2
        v_cyl = v_basic.transform_to_cid(2, coords=coords, nodes=nodes)
        np.testing.assert_allclose(v_cyl.data[0, 1, :3], [1.0, 0.0, 5.0], atol=1e-12)

    def test_sort2_displacements_and_element_tables(self):
        """SORT2 OUGV2 and OES2C decode node/element IDs from header and steps from data word 0."""
        p_disp = self._model("other", "tr1091x.op2")
        ref_disp = read_op2(p_disp, debug=False)
        rv = ref_disp.displacements[next(iter(ref_disp.displacements))]
        with FastOP2(p_disp) as op2:
            vt = op2["OUGV2"][1]
            self.assertTrue(vt.is_sort2)
            np.testing.assert_array_equal(vt.node_ids, rv.node_gridtype[:, 0])
            np.testing.assert_allclose(vt.steps, rv._times, rtol=1e-6)
            np.testing.assert_allclose(vt.data, rv.data, rtol=1e-6)

        p_comp = self._model("other", "trncomp12.op2")
        ref_comp = read_op2(p_comp, debug=False)
        d = ref_comp.op2_results.stress.cquad8_composite_stress
        rc = d[next(iter(d))]
        with FastOP2(p_comp) as op2:
            ft = op2["OES2C"][1]["CQUAD8_COMPOSITE"]
            self.assertFalse(ft.is_sort1)
            np.testing.assert_array_equal(ft.element_ids, rc.element_layer[:, 0])
            np.testing.assert_array_equal(ft.layer_ids, rc.element_layer[:, 1])
            np.testing.assert_allclose(ft.steps, rc._times, rtol=1e-6)
            np.testing.assert_allclose(ft.data[:, :, 1:], rc.data, rtol=1e-6)

    def test_load_geometry_false_does_not_import_bdf(self):
        """Gated BDF import: load_geometry=False must not import pyNastran.bdf.bdf or op2_geom."""
        import subprocess
        import sys

        path = self._model("solid_bending", "solid_bending.op2")
        code = (
            "import sys\n"
            "from pyNastran.op2.op2 import read_op2\n"
            f"m = read_op2(r'{path}', method='fast', load_geometry=False, debug=False)\n"
            "assert m.is_geometry is False\n"
            "_ = m.displacements\n"
            "m.close()\n"
            "for mod in ('pyNastran.bdf.bdf', 'pyNastran.op2.op2_geom', 'pyNastran.op2.fast.geom_bdf'):\n"
            "    assert mod not in sys.modules, f'unexpectedly imported {mod}'\n"
        )
        proc = subprocess.run(
            [sys.executable, "-c", code],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr or proc.stdout)

    def test_load_geometry_fast_op2_geom_matches_op2_geom(self):
        """load_geometry=True returns FastOP2Geom(BDF, FastOP2) matching OP2Geom geometry."""
        from pyNastran.bdf.bdf import BDF
        from pyNastran.op2.fast.geom_bdf import FastOP2Geom

        for rel in (
            ("solid_bending", "solid_bending.op2"),
            ("elements", "static_elements.op2"),
        ):
            path = self._model(*rel)
            ref = read_op2(path, load_geometry=True, method="full", debug=False)

            fast = read_op2(path, load_geometry=True, method="fast", debug=False)
            try:
                self.assertIsInstance(fast, FastOP2Geom)
                self.assertIsInstance(fast, BDF)
                self.assertIsInstance(fast, FastOP2)
                self.assertTrue(fast.is_geometry)

                self.assertEqual(set(fast.nodes.keys()), set(ref.nodes.keys()))
                self.assertEqual(set(fast.elements.keys()), set(ref.elements.keys()))
                self.assertEqual(set(fast.properties.keys()), set(ref.properties.keys()))
                self.assertEqual(set(fast.materials.keys()), set(ref.materials.keys()))
                self.assertEqual(set(fast.coords.keys()), set(ref.coords.keys()))
                self.assertEqual(set(fast.params.keys()), set(ref.params.keys()))

                # Verify cross-referencing populated *_ref attributes
                first_elem = next(iter(fast.elements.values()))
                self.assertIsNotNone(first_elem.nodes_ref)

                # Verify lazy FastOP2 result access still works on FastOP2Geom
                self.assertIn(1, fast.displacements)
            finally:
                fast.close()

            # Direct FastOP2(..., load_geometry=True) also returns FastOP2Geom
            with FastOP2(path, load_geometry=True) as direct:
                self.assertIsInstance(direct, FastOP2Geom)
                self.assertEqual(set(direct.nodes.keys()), set(ref.nodes.keys()))
                self.assertEqual(set(direct.elements.keys()), set(ref.elements.keys()))

            # method='auto' with load_geometry=True stays on FastOP2Geom for supported models
            auto_m = read_op2(path, load_geometry=True, method="auto", debug=False)
            try:
                self.assertIsInstance(auto_m, FastOP2Geom)
                self.assertEqual(set(auto_m.nodes.keys()), set(ref.nodes.keys()))
            finally:
                auto_m.close()

    def test_read_params_non_mmapped(self):
        """FastOP2 reads PVT/PVT0 PARAM cards using pyNastran's routine without mmap."""
        gpsc1_op2 = PKG_PATH / "op2" / "test" / "matrices" / "gpsc1.op2"
        for path in (
            gpsc1_op2,
            self._model("elements", "static_elements.op2"),
        ):
            ref = read_op2(path, debug=False)
            with FastOP2(path) as op2:
                self.assertFalse(op2.is_geometry)
                params = op2.params
                self.assertGreater(len(params), 0)
                self.assertEqual(set(params.keys()), set(ref.params.keys()))
                for key, ref_param in ref.params.items():
                    self.assertEqual(params[key].values, ref_param.values)
                # Dict dispatch op2['PVT0'] returns the same PARAMs
                if "PVT0" in op2:
                    self.assertEqual(set(op2["PVT0"].keys()), set(ref.params.keys()))

    def test_block_list_checking_and_skip_tables(self):
        """Verify unsupported_blocks(), check_blocks(), skip_tables control, and method='auto' fallback."""
        from pyNastran.op2.fast_op2 import DEFAULT_SKIP_TABLES, FastOP2Error
        from pyNastran.op2.op2 import OP2

        for expected in ("CASECC", "XCASECC", "ICASE", "IBULK", "GPL", "EQEXIN", "CSTM", "FRL"):
            self.assertIn(expected, DEFAULT_SKIP_TABLES)
        self.assertNotIn("XSOP2DIR", DEFAULT_SKIP_TABLES)

        # solid_bending.op2: all blocks supported
        sb_path = self._model("solid_bending", "solid_bending.op2")
        with FastOP2(sb_path) as op2:
            self.assertEqual(op2.unsupported_blocks(), [])
            op2.check_blocks()

        # gpsc1.op2: MRGGT and UEXPT are not in TABLE_DISPATCHERS or DEFAULT_SKIP_TABLES
        gpsc1_op2 = PKG_PATH / "op2" / "test" / "matrices" / "gpsc1.op2"
        with FastOP2(gpsc1_op2) as op2:
            self.assertEqual(op2.unsupported_blocks(), ["MRGGT", "UEXPT"])
            with self.assertRaises(FastOP2Error):
                op2.check_blocks()
            # User can override skip_tables to allow them
            self.assertEqual(
                op2.unsupported_blocks(skip_tables=set(DEFAULT_SKIP_TABLES) | {"MRGGT", "UEXPT"}),
                [],
            )

        # method='auto' falls back to full OP2 on gpsc1.op2 by default
        auto_fallback = read_op2(gpsc1_op2, method="auto", debug=False)
        self.assertIsInstance(auto_fallback, OP2)
        self.assertNotIsInstance(auto_fallback, FastOP2)

        # Passing custom skip_tables lets method='auto' stay on FastOP2
        auto_fast = read_op2(
            gpsc1_op2,
            method="auto",
            skip_tables=list(DEFAULT_SKIP_TABLES) + ["MRGGT", "UEXPT"],
            debug=False,
        )
        try:
            self.assertIsInstance(auto_fast, FastOP2)
        finally:
            auto_fast.close()

        # Passing skip_tables=[] on static_elements.op2 forces fallback (CASECC / EQEXINS not skipped)
        se_path = self._model("elements", "static_elements.op2")
        with FastOP2(se_path, skip_tables=[]) as op2:
            self.assertEqual(op2.unsupported_blocks(), ["CASECC", "EQEXINS"])
        auto_strict = read_op2(se_path, method="auto", skip_tables=[], debug=False)
        self.assertIsInstance(auto_strict, OP2)
        self.assertNotIsInstance(auto_strict, FastOP2)


if __name__ == "__main__":
    unittest.main()
