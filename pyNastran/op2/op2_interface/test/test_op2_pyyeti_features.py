"""
Tests for OP2 directory indexing, superelement/CLA/DRM table readers,
64-bit data-recovery tables, and content-based dispatch using pyyeti OP2 fixtures.
"""
from __future__ import annotations
from pathlib import Path
import unittest

import numpy as np
import pyNastran
from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_interface.op2_scalar import MATRIX_TABLES, RESULT_TABLES
IS_DEV = pyNastran.DEV
if IS_DEV:  # pragma: no cover
    from pyNastran.op2.dev.op2_directory import OP2Directory, get_op2_directory


PYYETI_TESTS = Path(r'C:\work\code\other\pyyeti\pyyeti\tests')
HAS_PYYETI_FIXTURES = PYYETI_TESTS.is_dir()


def _dense(matrix_obj) -> np.ndarray:
    data = matrix_obj.data
    return data.toarray() if hasattr(data, 'toarray') else np.asarray(data)


@unittest.skipUnless(HAS_PYYETI_FIXTURES, f'pyyeti fixtures not found at {PYYETI_TESTS}')
class TestOP2DirectoryAndSuperelementTables(unittest.TestCase):
    """Verify fast OP2 directory, SE/DRM readers, 64-bit DR tables, and dispatch."""

    @unittest.skipIf(not IS_DEV, 'requires pyNastran.op2.dev.op2_directory')
    def test_directory_endian_and_word_size(self) -> None:
        cases = [
            ('nastran_op2_data/single_le.op2', '<', 4, 4),
            ('nastran_op2_data/single_be.op2', '>', 4, 4),
            ('nastran_op2_data/double_le.op2', '<', 4, 4),
            ('nastran_op2_data/double_be.op2', '>', 4, 4),
            ('nastran_op2_data/tugd_2020_32bit.op2', '<', 4, 14),
            ('nastran_op2_data/tugd_2020_64bit.op2', '<', 8, 14),
        ]
        for rel_path, expected_endian, expected_size, expected_nblocks in cases:
            directory = get_op2_directory(PYYETI_TESTS / rel_path)
            self.assertIsInstance(directory, OP2Directory)
            self.assertEqual(directory.endian, expected_endian, rel_path)
            self.assertEqual(directory.size, expected_size, rel_path)
            self.assertEqual(len(directory), expected_nblocks, rel_path)
            # Byte offsets must be strictly increasing and contiguous
            self.assertTrue(np.all(directory.starts < directory.stops))
            self.assertTrue(np.array_equal(directory.stops[:-1], directory.starts[1:]))

    @unittest.skipIf(not IS_DEV, 'requires pyNastran.op2.dev.op2_directory')
    def test_directory_filtering_and_duplicates(self) -> None:
        directory = get_op2_directory(PYYETI_TESTS / 'nas2cam_extseout/assemble.op2')
        self.assertIn('KHH', directory)
        self.assertEqual(len(directory.blocks_by_name['BGPDTS']), 3)
        self.assertNotEqual(
            directory.get_block('BGPDTS', 0).start,
            directory.get_block('BGPDTS', -1).start,
        )

        # Wildcard + dbtype filtering
        k_matrices = directory.find_blocks(names=['K*'], dbtype=1)
        self.assertEqual([b.name for b in k_matrices], ['KHH'])
        self.assertTrue(k_matrices[0].is_matrix)
        self.assertGreater(k_matrices[0].size[0], 0)

        # (ACODE, TCODE) header filtering for OUGV1 real eigenvectors (22, 7)
        oug_blocks = directory.find_blocks(acode_tcode=[(22, 7)])
        self.assertGreaterEqual(len(oug_blocks), 1)
        self.assertTrue(all(b.name == 'OUGV1' for b in oug_blocks))

        listing = directory.format_directory(with_headers=True, with_trailers=True)
        self.assertIn('Matrix KHH', listing)
        self.assertIn('Table  OUGV1', listing)

    def test_endian_and_precision_matrix_dispatch(self) -> None:
        def read_matrices(rel_path: str) -> dict[str, np.ndarray]:
            model = OP2(debug=False)
            model.stop_on_unclosed_file = False
            model.read_op2(PYYETI_TESTS / rel_path, skip_undefined_matrices=True)
            return {name: _dense(mat) for name, mat in model.matrices.items()}

        single_le = read_matrices('nastran_op2_data/single_le.op2')
        single_be = read_matrices('nastran_op2_data/single_be.op2')
        self.assertEqual(set(single_le.keys()), {'ZUZR04', 'ZUZR05', 'ZUZR06'})
        for name in single_le:
            np.testing.assert_allclose(single_le[name], single_be[name], rtol=1e-6, atol=1e-7)

        double_le = read_matrices('nastran_op2_data/double_le.op2')
        double_be = read_matrices('nastran_op2_data/double_be.op2')
        self.assertEqual(set(double_le.keys()), {'ZUZR01', 'ZUZR02', 'ZUZR03'})
        for name in double_le:
            np.testing.assert_allclose(double_le[name], double_be[name], rtol=1e-12, atol=1e-14)

        # Strict mode (skip_undefined_matrices=False) must still reject unregistered matrices
        strict_model = OP2(debug=False)
        strict_model.stop_on_unclosed_file = False
        with self.assertRaises(NotImplementedError):
            strict_model.read_op2(
                PYYETI_TESTS / 'nastran_op2_data/single_le.op2',
                skip_undefined_matrices=False,
            )

        # Registries must remain intact
        self.assertIn(b'KHH', MATRIX_TABLES)
        self.assertIn(b'OUGV1', RESULT_TABLES)

    def test_tugd_32bit_and_64bit_equivalence(self) -> None:
        m32 = OP2(debug=False)
        m32.stop_on_unclosed_file = False
        m32.read_op2(PYYETI_TESTS / 'nastran_op2_data/tugd_2020_32bit.op2')

        m64 = OP2(debug=False)
        m64.stop_on_unclosed_file = False
        m64.read_op2(PYYETI_TESTS / 'nastran_op2_data/tugd_2020_64bit.op2')

        for table_name in ('TUGD', 'TEFD'):
            t32 = m32.op2_results.se.tables[table_name]
            t64 = m64.op2_results.se.tables[table_name]
            np.testing.assert_array_equal(t32['directory'], t64['directory'])
            np.testing.assert_array_equal(t32['dof_table'], t64['dof_table'])
            self.assertEqual(t32['dof_table'].shape[1], 3)
            self.assertGreater(len(t32['dof_table']), 0)

    def test_superelement_tables_nas2cam_csuper(self) -> None:
        model = OP2(debug=False)
        model.stop_on_unclosed_file = False
        model.read_op2(PYYETI_TESTS / 'nas2cam_csuper/nas2cam.op2')

        se = model.op2_results.se
        # SLIST -> se.tree: 3 superelements
        self.assertIsNotNone(se.tree)
        self.assertEqual(se.tree.shape, (3, 2))
        self.assertEqual(int(se.tree[-1, 0]), 0)

        # EMAP -> se.summary + se.downstream_boundary_grids
        self.assertIsNotNone(se.summary)
        self.assertEqual(se.summary.shape, (3, 7))
        self.assertGreater(len(se.downstream_boundary_grids), 0)

        # USET: 3 occurrences, S-set bit 2 cleared
        self.assertEqual(len(se.uset_list), 3)
        for uset in se.uset_list:
            s_set = (uset & (2 | 4)) != 0
            if np.any(s_set):
                self.assertTrue(np.all((uset[s_set] & 2) == 0))

        # MAPS matrix & multi-SE BGPDTS preserved
        self.assertIn('MAPS', model.matrices)
        self.assertEqual(len(se.aset_maps), 1)
        self.assertEqual(_dense(se.aset_maps[0]).shape, (36, 36))
        self.assertEqual(len(se.bgpdt_list), 3)

    def test_superelement_tables_nas2cam_extseout_and_nx2021(self) -> None:
        for rel_path, expected_nse in (
            ('nas2cam_extseout/nas2cam.op2', 3),
            ('nas2cam_extseout/nas2cam_notall6_nx2021.op2', 2),
        ):
            model = OP2(debug=False)
            model.stop_on_unclosed_file = False
            model.read_op2(PYYETI_TESTS / rel_path)
            self.assertEqual(model.op2_results.se.tree.shape, (expected_nse, 2))
            self.assertEqual(len(model.op2_results.se.uset_list), expected_nse)
            self.assertEqual(len(model.op2_results.se.bgpdt_list), expected_nse)

    def test_drm12_tables(self) -> None:
        model = OP2(debug=False)
        model.stop_on_unclosed_file = False
        model.read_op2(PYYETI_TESTS / 'nastran_drm12/drm12.op2')

        drm = model.op2_results.se.drm_tables
        expected_names = {
            'XYCDBDRS', 'TOUGV1', 'TOUGS1', 'TOUGD1',
            'TOQGS1', 'TOQGD1', 'TOEFS1', 'TOEFD1', 'TOESS1', 'TOESD1',
        }
        self.assertEqual(set(drm.keys()), expected_names)
        self.assertEqual(drm['XYCDBDRS']['drs'].shape[1], 6)
        self.assertGreater(len(drm['XYCDBDRS']['dr']), 0)
        for name in expected_names - {'XYCDBDRS'}:
            self.assertEqual(drm[name]['directory'].shape[1], 4)
            self.assertEqual(drm[name]['dof_table'].shape[1], 3)
            self.assertGreater(len(drm[name]['dof_table']), 0)

    def test_bgpdt_9word_fields(self) -> None:
        model = OP2(debug=False)
        model.stop_on_unclosed_file = False
        model.read_op2(PYYETI_TESTS / 'nas2cam_extseout/nas2cam.op2')

        bgpdt_list = model.op2_results.se.bgpdt_list
        self.assertEqual(len(bgpdt_list), 3)
        for bgpdt in bgpdt_list:
            nnodes = bgpdt.xyz.shape[0]
            self.assertEqual(len(bgpdt.cd), nnodes)
            self.assertEqual(len(bgpdt.internal_id), nnodes)
            self.assertEqual(len(bgpdt.nid), nnodes)
            self.assertEqual(len(bgpdt.dof_type), nnodes)
            self.assertEqual(len(bgpdt.ps), nnodes)
            self.assertEqual(len(bgpdt.boundary_grid_id), nnodes)
            self.assertTrue(np.all(bgpdt.nid > 0))
        # Downstream residual SE in SECONCT run has non-zero boundary_grid_id (upids)
        self.assertTrue(np.any(bgpdt_list[-1].boundary_grid_id > 0))

    def test_cstm_2block_and_seload(self) -> None:
        # 2-record CSTMS from nas2cam_csuper
        model = OP2(debug=False)
        model.stop_on_unclosed_file = False
        model.read_op2(PYYETI_TESTS / 'nas2cam_csuper/nas2cam.op2')
        self.assertIsNotNone(model.op2_results.cstm)
        self.assertEqual(model.op2_results.cstm.data.shape[1], 16)

        # GEOM1._read_seload (32-bit and 64-bit)
        import struct
        from pyNastran.op2.op2_geom import OP2Geom
        for size, fmt in ((4, '<3i'), (8, '<3q')):
            geom = OP2Geom(debug=False)
            geom._endian = b'<'
            geom._uendian = '<'
            geom._set_structs(size)
            payload = struct.pack(fmt, 10, 101, 20) + struct.pack(fmt, 10, 102, 30)
            n_end = geom.reader_geom1._read_seload(payload, 0)
            self.assertEqual(n_end, len(payload))
            self.assertEqual(geom.card_count['SELOAD'], 2)
            self.assertEqual(set(geom.seload.keys()), {101, 102})
            self.assertEqual(geom.seload[101].lid_s0, 10)
            self.assertEqual(geom.seload[101].lid_se, 20)
            self.assertEqual(geom.seload[102].lid_se, 30)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
