"""Unit tests for reading MSC-style HDF5 /NASTRAN/INPUT/TABLE entries in bdfv."""
from __future__ import annotations
import os
from pathlib import Path
import tempfile
import unittest
import numpy as np

try:
    import tables
    IS_TABLES = True
except ImportError:  # pragma: no cover
    IS_TABLES = False

from cpylog import SimpleLogger
import pyNastran
from pyNastran.bdfv.bdf import BDF

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models' / 'elements'


@unittest.skipUnless(IS_TABLES, 'PyTables is required for HDF5 table tests')
class TestBDFvH5Tables(unittest.TestCase):
    def test_freq_elements_h5_tables(self):
        h5_path = MODEL_PATH / 'freq_elements.h5'
        self.assertTrue(h5_path.exists(), str(h5_path))

        log = SimpleLogger(level='warning')
        model = BDF(debug=False, log=log)
        model.read_h5(str(h5_path))

        self.assertEqual(sorted(model.tables_d.keys()), [42, 43, 44, 45, 8003, 8004])
        self.assertEqual(sorted(model.tables_m.keys()), [42, 43, 44, 45])

        # TABLED1
        t42 = model.tables_d[42]
        self.assertEqual(t42.type, 'TABLED1')
        self.assertEqual(t42.xaxis, 'LINEAR')
        self.assertEqual(t42.yaxis, 'LINEAR')
        self.assertTrue(np.allclose(t42.x, [0., 5., 12., 30.]))
        self.assertTrue(np.allclose(t42.y, [0., 100., 200., 400.]))

        t8003 = model.tables_d[8003]
        self.assertEqual(t8003.type, 'TABLED1')
        self.assertEqual(len(t8003.x), 9)
        self.assertAlmostEqual(float(t8003.x[4]), 40.0)
        self.assertAlmostEqual(float(t8003.y[4]), 10141.996972, places=5)

        t8004 = model.tables_d[8004]
        self.assertEqual(t8004.type, 'TABLED1')
        self.assertTrue(np.allclose(t8004.x, t8003.x))
        self.assertTrue(np.allclose(t8004.y, t8003.y))

        # TABLED2
        t43 = model.tables_d[43]
        self.assertEqual(t43.type, 'TABLED2')
        self.assertAlmostEqual(t43.x1, 0.0)
        self.assertTrue(np.allclose(t43.x, [0., 5., 12., 30.]))
        self.assertTrue(np.allclose(t43.y, [0., 100., 200., 400.]))

        # TABLED3
        t44 = model.tables_d[44]
        self.assertEqual(t44.type, 'TABLED3')
        self.assertAlmostEqual(t44.x1, 0.0)
        self.assertAlmostEqual(t44.x2, 0.1)
        self.assertTrue(np.allclose(t44.x, [0., 5., 12., 30.]))
        self.assertTrue(np.allclose(t44.y, [0., 100., 200., 400.]))

        # TABLED4
        t45 = model.tables_d[45]
        self.assertEqual(t45.type, 'TABLED4')
        self.assertAlmostEqual(t45.x1, 0.0)
        self.assertAlmostEqual(t45.x2, 0.1)
        self.assertAlmostEqual(t45.x3, 0.0)
        self.assertAlmostEqual(t45.x4, 1.0)
        self.assertTrue(np.allclose(t45.a, [0., 0., 5., 100., 12., 200., 30., 400.]))

        # TABLEM1..4
        tm42 = model.tables_m[42]
        self.assertEqual(tm42.type, 'TABLEM1')
        self.assertEqual(tm42.xaxis, 'LINEAR')
        self.assertEqual(tm42.yaxis, 'LINEAR')
        self.assertTrue(np.allclose(tm42.x, [0., 5., 12., 30.]))
        self.assertTrue(np.allclose(tm42.y, [0., 100., 200., 400.]))

        tm43 = model.tables_m[43]
        self.assertEqual(tm43.type, 'TABLEM2')
        self.assertAlmostEqual(tm43.x1, 0.0)
        self.assertTrue(np.allclose(tm43.x, [0., 5., 12., 30.]))

        tm44 = model.tables_m[44]
        self.assertEqual(tm44.type, 'TABLEM3')
        self.assertAlmostEqual(tm44.x1, 0.0)
        self.assertAlmostEqual(tm44.x2, 0.1)
        self.assertTrue(np.allclose(tm44.y, [0., 100., 200., 400.]))

        tm45 = model.tables_m[45]
        self.assertEqual(tm45.type, 'TABLEM4')
        self.assertAlmostEqual(tm45.x1, 0.0)
        self.assertAlmostEqual(tm45.x2, 0.1)
        self.assertAlmostEqual(tm45.x3, 0.0)
        self.assertAlmostEqual(tm45.x4, 1.0)
        self.assertTrue(np.allclose(tm45.a, [0., 0., 5., 100., 12., 200., 30., 400.]))

        for tbl in list(model.tables_d.values()) + list(model.tables_m.values()):
            tbl.validate()
            self.assertTrue(len(str(tbl)) > 0)

    def test_all_reference_elements_h5_tables(self):
        expected = {
            'freq_elements2.h5': ([42, 43, 44, 45, 8003, 8004], [42, 43, 44, 45]),
            'modes_complex_elements.h5': ([42, 43, 44, 45], [42, 43, 44, 45]),
            'modes_elements.h5': ([42, 43, 44, 45], [42, 43, 44, 45]),
            'static_elements.h5': ([42, 43, 44, 45], [42, 43, 44, 45]),
            'time_elements.h5': ([42, 43, 44, 45, 8003], [42, 43, 44, 45]),
            'time_thermal_elements.h5': ([400], []),
        }
        log = SimpleLogger(level='warning')
        for filename, (exp_d, exp_m) in expected.items():
            h5_path = MODEL_PATH / filename
            self.assertTrue(h5_path.exists(), str(h5_path))
            model = BDF(debug=False, log=log)
            model.read_h5(str(h5_path))
            self.assertEqual(sorted(model.tables_d.keys()), exp_d, filename)
            self.assertEqual(sorted(model.tables_m.keys()), exp_m, filename)

        # Spot-check time_thermal_elements.h5 TABLED1 400
        m_th = BDF(debug=False, log=log)
        m_th.read_h5(str(MODEL_PATH / 'time_thermal_elements.h5'))
        t400 = m_th.tables_d[400]
        self.assertTrue(np.allclose(t400.x, [0., 1000., 2000., 3000., 4000.]))
        self.assertTrue(np.allclose(t400.y, [0., 1., 1., 0., 0.]))

    def test_synthetic_tables_log_extrap_and_extra_types(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            h5_path = os.path.join(tmpdir, 'tables.h5')
            with tables.open_file(h5_path, 'w') as h5:
                nastran = h5.create_group('/', 'NASTRAN')
                inp = h5.create_group(nastran, 'INPUT')
                tbl = h5.create_group(inp, 'TABLE')

                # TABLED1 with LOG axes, EXTRAP, and an internal ID >= 100_000_000
                g = h5.create_group(tbl, 'TABLED1')
                ident = np.array(
                    [(10, 0, 1, 1, 0, 2, 1),
                     (11, 1, 0, 0, 2, 2, 1),
                     (100_000_001, 0, 0, 0, 0, 2, 1)],
                    dtype=[('ID', '<i8'), ('CODEX', '<i8'), ('CODEY', '<i8'),
                           ('EXTRAP', '<i8'), ('POS', '<i8'), ('LEN', '<i8'),
                           ('DOMAIN_ID', '<i8')],
                )
                xy = np.array(
                    [(1.0, 10.0), (2.0, 20.0), (3.0, 30.0), (4.0, 40.0)],
                    dtype=[('X', '<f8'), ('Y', '<f8')],
                )
                h5.create_table(g, 'IDENTITY', obj=ident)
                h5.create_table(g, 'XY', obj=xy)

                # TABLES1
                g = h5.create_group(tbl, 'TABLES1')
                ident = np.array(
                    [(30, 2, 0, 2, 1)],
                    dtype=[('ID', '<i8'), ('TYPE', '<i8'), ('POS', '<i8'),
                           ('LEN', '<i8'), ('DOMAIN_ID', '<i8')],
                )
                xy = np.array(
                    [(0.0, 0.0), (0.01, 15000.0)],
                    dtype=[('X', '<f8'), ('Y', '<f8')],
                )
                h5.create_table(g, 'IDENTITY', obj=ident)
                h5.create_table(g, 'XY', obj=xy)

                # TABLEST
                g = h5.create_group(tbl, 'TABLEST')
                ident = np.array(
                    [(31, 0, 2, 1)],
                    dtype=[('ID', '<i8'), ('POS', '<i8'), ('LEN', '<i8'),
                           ('DOMAIN_ID', '<i8')],
                )
                xy = np.array(
                    [(20.0, 30), (100.0, 30)],
                    dtype=[('T', '<f8'), ('TID', '<i8')],
                )
                h5.create_table(g, 'IDENTITY', obj=ident)
                h5.create_table(g, 'XY', obj=xy)

                # TABDMP1
                g = h5.create_group(tbl, 'TABDMP1')
                ident = np.array(
                    [(40, b'CRIT    ', 0, 2, 1)],
                    dtype=[('ID', '<i8'), ('TYPE', 'S8'), ('POS', '<i8'),
                           ('LEN', '<i8'), ('DOMAIN_ID', '<i8')],
                )
                xy = np.array(
                    [(0.0, 0.02), (100.0, 0.05)],
                    dtype=[('F', '<f8'), ('G', '<f8')],
                )
                h5.create_table(g, 'IDENTITY', obj=ident)
                h5.create_table(g, 'XY', obj=xy)

                # TABRND1
                g = h5.create_group(tbl, 'TABRND1')
                ident = np.array(
                    [(50, 1, 1, 0, 2, 1)],
                    dtype=[('ID', '<i8'), ('CODEX', '<i8'), ('CODEY', '<i8'),
                           ('POS', '<i8'), ('LEN', '<i8'), ('DOMAIN_ID', '<i8')],
                )
                xy = np.array(
                    [(1.0, 0.1), (10.0, 0.2)],
                    dtype=[('F', '<f8'), ('G', '<f8')],
                )
                h5.create_table(g, 'IDENTITY', obj=ident)
                h5.create_table(g, 'XY', obj=xy)

                # TABRNDG
                tabrndg = np.array(
                    [(52, 1, 0.5, 10.0, 1)],
                    dtype=[('ID', '<i8'), ('TYPE', '<i8'), ('LU', '<f8'),
                           ('WG', '<f8'), ('DOMAIN_ID', '<i8')],
                )
                h5.create_table(tbl, 'TABRNDG', obj=tabrndg)

            log = SimpleLogger(level='warning')
            model = BDF(debug=False, log=log)
            model.read_h5(h5_path)

            self.assertEqual(sorted(model.tables_d.keys()), [10, 11])
            self.assertEqual(model.tables_d[10].xaxis, 'LINEAR')
            self.assertEqual(model.tables_d[10].yaxis, 'LOG')
            self.assertEqual(model.tables_d[10].extrap, 1)
            self.assertEqual(model.tables_d[11].xaxis, 'LOG')
            self.assertEqual(model.tables_d[11].yaxis, 'LINEAR')

            self.assertIn(30, model.tables)
            self.assertEqual(model.tables[30].Type, 2)
            self.assertIn(31, model.tables)
            self.assertTrue(np.allclose(model.tables[31].x, [20.0, 100.0]))
            self.assertTrue(np.array_equal(model.tables[31].y, [30, 30]))

            self.assertIn(40, model.tables_sdamping)
            self.assertEqual(model.tables_sdamping[40].Type, 'CRIT')
            self.assertTrue(np.allclose(model.tables_sdamping[40].y, [0.02, 0.05]))

            self.assertIn(50, model.random_tables)
            self.assertEqual(model.random_tables[50].xaxis, 'LOG')
            self.assertEqual(model.random_tables[50].yaxis, 'LOG')

            self.assertIn(52, model.random_tables)
            self.assertEqual(model.random_tables[52].psd_type, 1)
            self.assertAlmostEqual(model.random_tables[52].LU, 0.5)
            self.assertAlmostEqual(model.random_tables[52].WG, 10.0)

    def test_synthetic_msc_aero_design_and_rigid_cards(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            h5_path = os.path.join(tmpdir, 'msc_cards.h5')
            with tables.open_file(h5_path, 'w') as h5:
                nastran = h5.create_group('/', 'NASTRAN')
                inp = h5.create_group(nastran, 'INPUT')

                # TABLE: MKAERO1, MKAERO2
                tbl = h5.create_group(inp, 'TABLE')
                mkaero1 = np.array(
                    [(0.9, 0.001, 1.2, 0.01, 0.0, 0.1, 0.0, 0.5,
                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1)],
                    dtype=[(f'M{i}', '<f8') if j == 0 else (f'K{i}', '<f8')
                           for i in range(1, 9) for j in range(2)]
                    + [('DOMAIN_ID', '<i8')],
                )
                h5.create_table(tbl, 'MKAERO1', obj=mkaero1)

                mkaero2 = np.array(
                    [(0.5, 0.1, 0.8, 0.2, 0.0, 0.0, 0.0, 0.0, 1)],
                    dtype=[(f'M{i}', '<f8') if j == 0 else (f'K{i}', '<f8')
                           for i in range(1, 5) for j in range(2)]
                    + [('DOMAIN_ID', '<i8')],
                )
                h5.create_table(tbl, 'MKAERO2', obj=mkaero2)

                # DESIGN: DTABLE, DCONSTR, DCONADD
                des = h5.create_group(inp, 'DESIGN')
                g_dt = h5.create_group(des, 'DTABLE')
                h5.create_table(
                    g_dt, 'IDENTITY',
                    obj=np.array([(0, 2, 1)],
                                 dtype=[('START', '<i8'), ('LEN', '<i8'), ('DOMAIN_ID', '<i8')]),
                )
                h5.create_table(
                    g_dt, 'VALUES',
                    obj=np.array([(b'L1      ', 1.0, 0), (b'L2      ', 0.25, 0)],
                                 dtype=[('LABEL', 'S8'), ('VALUE', '<f8'), ('VALUEI', '<i8')]),
                )
                h5.create_table(
                    des, 'DCONSTR',
                    obj=np.array(
                        [(10, 1, -100.0, 100.0, 0.0, 1e20, 0, 1)],
                        dtype=[('DCID', '<i8'), ('RID', '<i8'), ('LALLOW', '<f8'),
                               ('UALLOW', '<f8'), ('LOWFQ', '<f8'), ('HIGHFQ', '<f8'),
                               ('DTYPE', '<i8'), ('DOMAIN_ID', '<i8')],
                    ),
                )
                g_da = h5.create_group(des, 'DCONADD')
                h5.create_table(
                    g_da, 'IDENTITY',
                    obj=np.array([(20, 0, 2, 1)],
                                 dtype=[('DCID', '<i8'), ('DCLIST_POS', '<i8'),
                                        ('DCLIST_LEN', '<i8'), ('DOMAIN_ID', '<i8')]),
                )
                h5.create_table(
                    g_da, 'DCLIST',
                    obj=np.array([(10,), (11,)], dtype=[('DC', '<i8')]),
                )

                # PARAMETER: AERO, FLFACT, FLUTTER
                prm = h5.create_group(inp, 'PARAMETER')
                h5.create_table(
                    prm, 'AERO',
                    obj=np.array(
                        [(0, 100.0, 2.0, 1.225, 1, 0, 1)],
                        dtype=[('ACSID', '<i8'), ('VELOCITY', '<f8'), ('REFC', '<f8'),
                               ('RHOREF', '<f8'), ('SYMXZ', '<i8'), ('SYMXY', '<i8'),
                               ('DOMAIN_ID', '<i8')],
                    ),
                )
                g_flf = h5.create_group(prm, 'FLFACT')
                h5.create_table(
                    g_flf, 'IDENTITY',
                    obj=np.array([(1, 0, 2, 1), (2, 2, 1, 1)],
                                 dtype=[('SID', '<i8'), ('FIS_POS', '<i8'),
                                        ('FIS_LEN', '<i8'), ('DOMAIN_ID', '<i8')]),
                )
                h5.create_table(
                    g_flf, 'FIS',
                    obj=np.array([(1.0,), (0.5,), (0.9,)], dtype=[('FI', '<f8')]),
                )
                h5.create_table(
                    prm, 'FLUTTER',
                    obj=np.array(
                        [(30, b'PK      ', 1, 2, 3, b'L       ', 0, 5, 0.0, 1e-3, 1)],
                        dtype=[('SID', '<i8'), ('METHOD', 'S8'), ('DENS', '<i8'),
                               ('MACH', '<i8'), ('RFREQ', '<i8'), ('IMETH', 'S8'),
                               ('SFLG', '<i8'), ('NVALUE', '<i8'), ('OMAX', '<f8'),
                               ('EPS', '<f8'), ('DOMAIN_ID', '<i8')],
                    ),
                )

                # ELEMENT: CAERO1, RBAR, RBE2
                elm = h5.create_group(inp, 'ELEMENT')
                h5.create_table(
                    elm, 'CAERO1',
                    obj=np.array(
                        [(1000, 1, 0, 4, 2, 0, 0, 1,
                          0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.0, 1.0, 1)],
                        dtype=[('EID', '<i8'), ('PID', '<i8'), ('CP', '<i8'),
                               ('NSPAN', '<i8'), ('NCHORD', '<i8'), ('LSPAN', '<i8'),
                               ('LCHORD', '<i8'), ('IGID', '<i8'),
                               ('X1', '<f8'), ('Y1', '<f8'), ('Z1', '<f8'), ('X12', '<f8'),
                               ('X4', '<f8'), ('Y4', '<f8'), ('Z4', '<f8'), ('X43', '<f8'),
                               ('DOMAIN_ID', '<i8')],
                    ),
                )
                h5.create_table(
                    elm, 'RBAR',
                    obj=np.array(
                        [(101, 1, 2, 123456, 0, 0, 123456, 1.2e-5, 1)],
                        dtype=[('EID', '<i8'), ('GA', '<i8'), ('GB', '<i8'),
                               ('CNA', '<i8'), ('CNB', '<i8'), ('CMA', '<i8'),
                               ('CMB', '<i8'), ('ALPHA', '<f8'), ('DOMAIN_ID', '<i8')],
                    ),
                )
                g_rbe2 = h5.create_group(elm, 'RBE2')
                h5.create_table(
                    g_rbe2, 'IDENTITY',
                    obj=np.array([(102, 10, 123456, 0, 2, 0.0, 1)],
                                 dtype=[('EID', '<i8'), ('GN', '<i8'), ('CM', '<i8'),
                                        ('GM_POS', '<i8'), ('GM_LEN', '<i8'),
                                        ('ALPHA', '<f8'), ('DOMAIN_ID', '<i8')]),
                )
                h5.create_table(
                    g_rbe2, 'GM',
                    obj=np.array([(11,), (12,)], dtype=[('ID', '<i8')]),
                )

            log = SimpleLogger(level='warning')
            model = BDF(debug=False, log=log)
            model.read_h5(h5_path)
            model.setup(run_geom_check=False)

            self.assertEqual(len(model.mkaeros), 2)
            self.assertTrue(np.allclose(model.mkaeros[0].machs, [0.9, 1.2]))
            self.assertTrue(np.allclose(model.mkaeros[0].reduced_freqs, [0.001, 0.01, 0.1, 0.5]))
            self.assertTrue(np.allclose(model.mkaeros[1].machs, [0.5, 0.8]))
            self.assertTrue(np.allclose(model.mkaeros[1].reduced_freqs, [0.1, 0.2]))

            self.assertIsNotNone(model.dtable)
            self.assertAlmostEqual(model.dtable.default_values['L1'], 1.0)
            self.assertAlmostEqual(model.dtable.default_values['L2'], 0.25)
            self.assertEqual(model.dconstr.n, 1)
            self.assertEqual(model.dconadd.n, 1)

            self.assertIsNotNone(model.aero)
            self.assertAlmostEqual(model.aero.cref, 2.0)
            self.assertEqual(model.flfact.n, 2)
            self.assertEqual(model.flutter.n, 1)

            self.assertEqual(model.caero1.n, 1)
            self.assertEqual(model.rbar.n, 1)
            self.assertEqual(model.rbe2.n, 1)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
