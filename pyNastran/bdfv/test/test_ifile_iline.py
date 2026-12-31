"""Unit tests for ``ifile_iline`` tracking on ``pyNastran.bdfv`` cards."""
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
from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
from pyNastran.bdfv.bdf import BDF, read_bdf


class TestIfileIline(unittest.TestCase):
    def test_read_bdf_ifile_iline_and_sorting(self):
        log = SimpleLogger(level='warning')
        bdf_lines = [
            'SOL 101\n',
            'CEND\n',
            'BEGIN BULK\n',
            'GRID,20,,1.,0.,0.\n',
            'GRID,10,,0.,0.,0.\n',
            'GRID,30,,1.,1.,0.\n',
            'GRID,40,,0.,1.,0.\n',
            'CQUAD4,100,1,10,20,30,40\n',
            ',,0,0.1,0.1,0.1,0.1\n',
            'PSHELL,1,1,0.1\n',
            'MAT1,1,3.0e7,,0.3\n',
            'CORD2R,5,0,0.,0.,0.,0.,0.,1.,\n',
            ',1.,0.,0.\n',
            'ENDDATA\n',
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_path = os.path.join(tmpdir, 'model.bdf')
            with open(bdf_path, 'w', encoding='ascii') as f:
                f.writelines(bdf_lines)

            model = read_bdf(bdf_path, xref=True, log=log, debug=False)

            # GRIDs are sorted by node_id: [10, 20, 30, 40]
            # 0-based line indices in model.bdf:
            #   iline 3: GRID 20
            #   iline 4: GRID 10
            #   iline 5: GRID 30
            #   iline 6: GRID 40
            self.assertEqual(model.grid.ifile_iline.shape, (4, 2))
            self.assertEqual(model.grid.ifile_iline.dtype, np.int32)
            self.assertTrue(np.array_equal(model.grid.node_id, [10, 20, 30, 40]))
            self.assertTrue(np.array_equal(model.grid.ifile, [0, 0, 0, 0]))
            self.assertTrue(np.array_equal(model.grid.iline, [4, 3, 5, 6]))
            self.assertTrue(np.array_equal(model.grid.ifile_iline[:, 0], model.grid.ifile))
            self.assertTrue(np.array_equal(model.grid.ifile_iline[:, 1], model.grid.iline))

            # Multi-line CQUAD4 starts on iline 7
            self.assertEqual(model.cquad4.ifile_iline.shape, (1, 2))
            self.assertTrue(np.array_equal(model.cquad4.ifile_iline[0], [0, 7]))

            # PSHELL on iline 9, MAT1 on iline 10
            self.assertTrue(np.array_equal(model.pshell.ifile_iline[0], [0, 9]))
            self.assertTrue(np.array_equal(model.mat1.ifile_iline[0], [0, 10]))

            # COORD: cid=0 has (0, -1), cid=5 starts on iline 11
            self.assertTrue(np.array_equal(model.coord.coord_id, [0, 5]))
            self.assertTrue(np.array_equal(model.coord.ifile_iline[0], [0, -1]))
            self.assertTrue(np.array_equal(model.coord.ifile_iline[1], [0, 11]))

            # Slicing preserves ifile_iline
            grid_sub = model.grid.slice_card_by_id(np.array([40, 20]))
            self.assertTrue(np.array_equal(grid_sub.node_id, [40, 20]))
            self.assertTrue(np.array_equal(grid_sub.iline, [6, 3]))
            self.assertTrue(np.array_equal(grid_sub.ifile, [0, 0]))

    def test_include_file_ifile_iline(self):
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmpdir:
            inc_path = os.path.join(tmpdir, 'nodes.inc')
            main_path = os.path.join(tmpdir, 'main.bdf')
            with open(inc_path, 'w', encoding='ascii') as f:
                f.write('$ included nodes\n')
                f.write('GRID,2,,1.,0.,0.\n')
                f.write('GRID,3,,1.,1.,0.\n')
            with open(main_path, 'w', encoding='ascii') as f:
                f.write('SOL 101\n')
                f.write('CEND\n')
                f.write('BEGIN BULK\n')
                f.write('GRID,1,,0.,0.,0.\n')
                f.write("INCLUDE 'nodes.inc'\n")
                f.write('GRID,4,,0.,1.,0.\n')
                f.write('ENDDATA\n')

            model = read_bdf(main_path, xref=True, log=log, debug=False)
            self.assertTrue(np.array_equal(model.grid.node_id, [1, 2, 3, 4]))
            self.assertTrue(np.array_equal(model.grid.ifile, [0, 1, 1, 0]))
            self.assertTrue(np.array_equal(model.grid.iline, [3, 1, 2, 5]))

    def test_programmatic_add_defaults_iline_to_minus_one(self):
        log = SimpleLogger(level='warning')
        model = BDF(debug=False, log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.grid.add_card(BDFCard(['GRID', 3, 0, 1., 1., 0.]), ifile=2)
        model.grid.add_card(BDFCard(['GRID', 4, 0, 0., 1., 0.]), ifile=2, iline=42)
        model.setup(run_geom_check=False)

        self.assertTrue(np.array_equal(model.grid.node_id, [1, 2, 3, 4]))
        self.assertTrue(np.array_equal(model.grid.ifile, [0, 0, 2, 2]))
        self.assertTrue(np.array_equal(model.grid.iline, [-1, -1, -1, 42]))

    @unittest.skipUnless(IS_TABLES, 'PyTables is required for HDF5 roundtrip tests')
    def test_h5_roundtrip_preserves_ifile_iline(self):
        log = SimpleLogger(level='warning')
        bdf_text = (
            'SOL 101\n'
            'CEND\n'
            'BEGIN BULK\n'
            'GRID,1,,0.,0.,0.\n'
            'GRID,2,,1.,0.,0.\n'
            'GRID,3,,1.,1.,0.\n'
            'GRID,4,,0.,1.,0.\n'
            'CQUAD4,10,1,1,2,3,4\n'
            'PSHELL,1,1,0.1\n'
            'MAT1,1,3.0e7,,0.3\n'
            'ENDDATA\n'
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_path = os.path.join(tmpdir, 'model.bdf')
            h5_path = os.path.join(tmpdir, 'model.h5')
            with open(bdf_path, 'w', encoding='ascii') as f:
                f.write(bdf_text)

            m1 = read_bdf(bdf_path, xref=True, log=log, debug=False)
            m1.write_h5_filename(h5_path, write_ifile=True, write_comments=False)

            m2 = BDF(debug=False, log=log)
            m2.load_h5_filename(h5_path)

            self.assertTrue(np.array_equal(m2.grid.ifile_iline, m1.grid.ifile_iline))
            self.assertTrue(np.array_equal(m2.cquad4.ifile_iline, m1.cquad4.ifile_iline))
            self.assertTrue(np.array_equal(m2.pshell.ifile_iline, m1.pshell.ifile_iline))
            self.assertTrue(np.array_equal(m2.mat1.ifile_iline, m1.mat1.ifile_iline))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
