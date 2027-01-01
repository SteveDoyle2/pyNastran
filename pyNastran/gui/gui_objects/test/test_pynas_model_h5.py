"""Unit tests for write_h5 / load_h5 across all GUI format IO classes."""
from __future__ import annotations
from collections import defaultdict, OrderedDict
from importlib import import_module
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from cpylog import SimpleLogger
try:
    import scipy
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False
try:
    import pandas
    IS_PANDAS = True
except ModuleNotFoundError:  # pragma: no cover
    IS_PANDAS = False

import pyNastran
from pyNastran.utils import h5_tables
from pyNastran.gui.formats import FORMAT_MODULES
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.gui_objects.pynas_io import write_pynas, load_pynas
from pyNastran.gui.gui_objects.pynas_model_h5 import write_object_h5, load_object_h5

PKG_PATH = Path(pyNastran.__file__).parent
CONVERTERS_PATH = PKG_PATH / 'converters'


class _DummyChild:
    def __init__(self, name: str, data: np.ndarray):
        self.name = name
        self.data = data


class _DummyParent:
    def __init__(self, log):
        self.log = log
        self.scalar = 42
        self.flag = True
        self.path = Path('some/model.dat')
        self.tags = {'a', 'b'}
        self.coords = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype='float64')
        self.empty = np.empty((0, 3), dtype='float32')
        self.names = np.array(['alpha', 'beta'], dtype='<U8')
        self.parts = {
            1: _DummyChild('part_one', np.arange(6, dtype='int32').reshape(2, 3)),
            'a/b': _DummyChild('part_slash', np.array([1.5, 2.5])),
        }
        self.ordered = OrderedDict([('x', np.array([1, 2])), ('y', np.array([3, 4]))])
        self.grouped = defaultdict(list)
        self.grouped[10].append(np.array([7, 8]))
        # Cyclic back-reference should be skipped safely without infinite recursion
        self.self_ref = self


class _DummyGui:
    def __init__(self):
        self.log = SimpleLogger(level='warning')
        self.model = None
        self.geom_model = None


class TestPynasModelH5(unittest.TestCase):
    def test_write_and_load_object_h5_roundtrip(self):
        log1 = SimpleLogger(level='warning')
        log2 = SimpleLogger(level='warning')
        src = _DummyParent(log1)

        with tempfile.TemporaryDirectory() as tmpdir:
            h5_path = os.path.join(tmpdir, 'obj.h5')
            with h5_tables.File(h5_path, 'w') as h5:
                grp = h5.create_group('model')
                write_object_h5(grp, src)

            with h5_tables.File(h5_path, 'r') as h5:
                dst = load_object_h5(h5['model'], log=log2)

        self.assertIsInstance(dst, _DummyParent)
        self.assertIs(dst.log, log2)
        self.assertEqual(dst.scalar, 42)
        self.assertTrue(dst.flag)
        self.assertEqual(dst.path, Path('some/model.dat'))
        self.assertEqual(dst.tags, {'a', 'b'})
        np.testing.assert_array_equal(dst.coords, src.coords)
        self.assertEqual(dst.empty.shape, (0, 3))
        self.assertEqual(dst.empty.dtype, np.float32)
        np.testing.assert_array_equal(dst.names, src.names)
        self.assertEqual(set(dst.parts.keys()), {1, 'a/b'})
        self.assertEqual(dst.parts[1].name, 'part_one')
        np.testing.assert_array_equal(dst.parts[1].data, src.parts[1].data)
        np.testing.assert_array_equal(dst.parts['a/b'].data, src.parts['a/b'].data)
        self.assertIsInstance(dst.ordered, OrderedDict)
        self.assertEqual(list(dst.ordered.keys()), ['x', 'y'])
        np.testing.assert_array_equal(dst.ordered['x'], np.array([1, 2]))
        self.assertIsInstance(dst.grouped, defaultdict)
        np.testing.assert_array_equal(dst.grouped[10][0], np.array([7, 8]))

    @unittest.skipUnless(IS_SCIPY and IS_PANDAS, 'requires scipy and pandas')
    def test_all_format_classes_have_write_and_load_h5(self):
        """Every GUI format IO class in FORMAT_MODULES must expose write_h5 and load_h5."""
        dummy_gui = _DummyGui()
        seen: set[tuple[str, str]] = set()

        with tempfile.TemporaryDirectory() as tmpdir:
            h5_path = os.path.join(tmpdir, 'empty_formats.h5')
            with h5_tables.File(h5_path, 'w') as h5:
                idx = 0
                for fmt, candidates in FORMAT_MODULES.items():
                    for mod_name, cls_name in candidates:
                        key = (mod_name, cls_name)
                        if key in seen:
                            continue
                        seen.add(key)
                        mod = import_module(mod_name)
                        cls = getattr(mod, cls_name)
                        self.assertTrue(
                            callable(getattr(cls, 'write_h5', None)),
                            f'{fmt}: {mod_name}.{cls_name} missing write_h5',
                        )
                        self.assertTrue(
                            callable(getattr(cls, 'load_h5', None)),
                            f'{fmt}: {mod_name}.{cls_name} missing load_h5',
                        )
                        # Verify empty instance round-trip does not error
                        # (NastranIO/NastranV require a real BDF on write_h5/load_h5)
                        if fmt in ('nastran', 'nastran_aero', 'nastranv', 'fluent'):
                            continue
                        obj = cls(dummy_gui)
                        grp = h5.create_group(f'f_{idx}')
                        obj.write_h5(grp)
                        obj2 = cls(dummy_gui)
                        obj2.load_h5(grp)
                        idx += 1

    @unittest.skipUnless(IS_SCIPY, 'requires scipy')
    def test_pynas_roundtrip_other_gui_formats(self):
        """Full headless GUI load -> write_pynas -> load_pynas round-trip for converter formats."""
        format_cases = [
            ('stl', CONVERTERS_PATH / 'stl' / 'sphere.stl', 'nodes'),
            ('cart3d', CONVERTERS_PATH / 'cart3d' / 'models' / 'half_bjet.a.tri', 'nodes'),
            ('panair', CONVERTERS_PATH / 'panair' / 'M100' / 'M100.inp', 'patches'),
            ('shabp', CONVERTERS_PATH / 'shabp' / 'models' / 'flap' / 'flap_inviscid.mk5', 'X'),
            ('abaqus', CONVERTERS_PATH / 'abaqus' / 'models' / 'test_xform.inp', 'parts'),
            ('avl', CONVERTERS_PATH / 'avl' / 'examples' / 'b737.avl', 'surfaces'),
            ('lawgs', CONVERTERS_PATH / 'lawgs' / 'tmx1242.wgs', 'panels'),
            ('tecplot', CONVERTERS_PATH / 'tecplot' / 'models' / 'ascii.plt', 'zones'),
            ('tetgen', CONVERTERS_PATH / 'tetgen' / 'gear.smesh', 'nodes'),
            ('surf', CONVERTERS_PATH / 'aflr' / 'ugrid' / 'models' / 'two_blade_wake_sym_extended.surf', 'nodes'),
            ('ugrid', CONVERTERS_PATH / 'aflr' / 'ugrid' / 'models' / 'box.b8.ugrid', 'nodes'),
            ('bedge', CONVERTERS_PATH / 'aflr' / 'aflr2' / 'm3.bedge', 'nodes'),
            ('fast', CONVERTERS_PATH / 'fast' / 'flow_demo1' / 'om6inviscid.fgrid', 'nodes'),
            ('fld', CONVERTERS_PATH / 'fld' / 'test.fld', 'xyzp'),
            ('su2', CONVERTERS_PATH / 'su2' / 'fea_fsi_wall_channel_2d_mesh_fea.su2', None),
            ('usm3d', CONVERTERS_PATH / 'usm3d' / 'box' / 'box.cogsg', None),
        ]

        gui1 = create_headless_gui(default_settings=True)
        gui2 = create_headless_gui(default_settings=True)
        with tempfile.TemporaryDirectory() as tmpdir:
            for fmt, model_path, check_attr in format_cases:
                with self.subTest(fmt=fmt):
                    self.assertTrue(model_path.exists(), f'Missing test model: {model_path}')

                    gui1.on_load_geometry(str(model_path), geometry_format=fmt)

                    pynas_path = os.path.join(tmpdir, f'{fmt}_session.pynas')
                    write_warnings = write_pynas(gui1, pynas_path)
                    model_write_warns = [
                        w for w in write_warnings
                        if 'no write_h5' in w or 'Failed to write model' in w
                    ]
                    self.assertEqual(model_write_warns, [], f'{fmt} write warnings: {model_write_warns}')

                    load_warnings = load_pynas(gui2, pynas_path)
                    model_load_warns = [
                        w for w in load_warnings
                        if 'no load_h5' in w or 'Failed to load model' in w
                    ]
                    self.assertEqual(model_load_warns, [], f'{fmt} load warnings: {model_load_warns}')

                    io1 = gui1.load_actions.model_objs.get('main')
                    io2 = gui2.load_actions.model_objs.get('main')
                    self.assertIsNotNone(io1, f'{fmt}: missing original main model_obj')
                    self.assertIsNotNone(io2, f'{fmt}: missing loaded main model_obj')
                    self.assertIs(type(io2), type(io1))
                    self.assertIsNotNone(io2.model, f'{fmt}: loaded io.model is None')
                    self.assertIs(type(io2.model), type(io1.model))

                    if check_attr is not None:
                        v1 = getattr(io1.model, check_attr)
                        v2 = getattr(io2.model, check_attr)
                        if isinstance(v1, np.ndarray):
                            np.testing.assert_array_equal(v2, v1)
                        elif isinstance(v1, dict):
                            self.assertEqual(set(v2.keys()), set(v1.keys()))
                        else:
                            self.assertEqual(len(v2), len(v1))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
