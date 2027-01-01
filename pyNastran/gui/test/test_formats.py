"""tests pyNastran/gui/formats.py (lazy format imports; no Qt required)"""
import os
import subprocess
import sys
import tempfile
import unittest

try:
    import tables
    IS_TABLES = True
except ImportError:  # pragma: no cover
    IS_TABLES = False

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.converters.cart3d.cart3d_io import Cart3dIO
from pyNastran.converters.nastran.gui.nastran_io import NastranIO
from pyNastran.converters.fluent.fluent import read_fluent
from pyNastran.gui.arg_handling import determine_format, get_h5_format
from pyNastran.gui.formats import (
    CLASS_MAP, DEV_FORMATS, FORMAT_MODULES, FormatClassMap, reset_missing_formats)


class TestFormats(unittest.TestCase):
    def test_import_is_lazy(self) -> None:
        """
        Tests (exact checks, no tolerances):
         - importing pyNastran.gui.formats imports no converter module
           (run in a fresh interpreter, so other tests can't pollute sys.modules)
         - CLASS_MAP['obj'] only imports the obj module
        """
        code = (
            'import sys\n'
            'from pyNastran.gui.formats import CLASS_MAP, FORMAT_MODULES\n'
            'modules = {mod for cands in FORMAT_MODULES.values() for mod, _ in cands}\n'
            'loaded = sorted(mod for mod in modules if mod in sys.modules)\n'
            'assert loaded == [], loaded\n'
            'CLASS_MAP["obj"]\n'
            'loaded = sorted(mod for mod in modules if mod in sys.modules)\n'
            'assert loaded == ["pyNastran.converters.dev.obj.obj_io"], loaded\n'
        )
        out = subprocess.run([sys.executable, '-c', code],
                             capture_output=True, text=True, check=False)
        self.assertEqual(out.returncode, 0, msg=out.stderr)

    def test_format_class_map(self) -> None:
        """
        Tests (exact checks, no tolerances):
         - built-in lookup, nastran/nastran_aero -> NastranIO, unknown -> KeyError / not in
         - iterating lists the formats without importing them
         - overrides win and don't modify CLASS_MAP
        """
        self.assertIs(CLASS_MAP['cart3d'], Cart3dIO)
        self.assertIn('cart3d', CLASS_MAP)
        self.assertIs(CLASS_MAP['nastran'], NastranIO)
        self.assertIs(CLASS_MAP['nastran_aero'], NastranIO)
        self.assertEqual(FORMAT_MODULES['nastran_aero'], [
            ('pyNastran.converters.nastran.gui.nastran_io', 'NastranIO'),
            ('pyNastran.bdfv.nastran_io3', 'NastranV'),
        ])
        self.assertNotIn('fake_format', CLASS_MAP)
        with self.assertRaises(KeyError):
            CLASS_MAP['fake_format']
        for fmt in DEV_FORMATS:
            self.assertIn(fmt, FORMAT_MODULES)
        self.assertIn('vrml', list(CLASS_MAP))

        class UserCart3d:
            pass
        user_map = FormatClassMap({'cart3d': UserCart3d, 'user': UserCart3d})
        self.assertIs(user_map['cart3d'], UserCart3d)
        self.assertIs(user_map['user'], UserCart3d)
        self.assertTrue(user_map.is_loaded('user'))
        self.assertIs(CLASS_MAP['cart3d'], Cart3dIO)
        self.assertNotIn('user', CLASS_MAP)
        self.assertEqual(list(user_map).count('cart3d'), 1)

    def test_reset_missing_formats(self) -> None:
        """
        Tests (exact checks, no tolerances):
         - a format with a missing module is not in CLASS_MAP
         - reset_missing_formats forgets it, so it's retried (Reload Formats)
        """
        FORMAT_MODULES['tmp_missing'] = [('pyNastran.tmp_does_not_exist', 'Missing')]
        try:
            self.assertNotIn('tmp_missing', CLASS_MAP)
            self.assertNotIn('tmp_missing', list(CLASS_MAP))
            self.assertIn('tmp_missing', reset_missing_formats())
            self.assertIn('tmp_missing', list(CLASS_MAP))
        finally:
            del FORMAT_MODULES['tmp_missing']
            reset_missing_formats()

    @unittest.skipIf(not IS_TABLES, 'PyTables is required to read the .h5 format')
    def test_h5_format(self) -> None:
        """
        .h5 is shared by nastran (pyNastran BDF/OP2), fluent and nastranv
        (MSC); the file says which.  Tests (exact string checks):
         - BDF/OP2 h5 exports tag the root with format='pynastran' (GUI format nastran)
         - the fluent h5 cache is tagged format='fluent'
         - an untagged (older) file is identified by its groups: BDF h5
           ('minor_attributes'), fluent ('/format' dataset), MSC h5 ('/NASTRAN')
         - a missing or non-HDF5 .h5 gets None from get_h5_format and
           nastranv from determine_format (the old extension mapping)
        """
        model_path = os.path.join(pyNastran.__path__[0], '..', 'models')
        bdf_filename = os.path.join(model_path, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(model_path, 'sol_101_elements', 'static_solid_shell_bar.op2')
        msc_h5_filename = os.path.join(model_path, 'elements', 'static_elements.h5')
        vrt_filename = os.path.join(pyNastran.__path__[0], 'converters', 'aflr', 'ugrid',
                                    'models', 'box.vrt')
        with tempfile.TemporaryDirectory() as dirname:
            bdf_h5_filename = os.path.join(dirname, 'tmp_model.h5')
            op2_h5_filename = os.path.join(dirname, 'tmp_model_op2.h5')
            fluent_h5_filename = os.path.join(dirname, 'tmp_fluent.h5')
            bad_h5_filename = os.path.join(dirname, 'tmp_bad.h5')
            read_bdf(bdf_filename, debug=None).export_hdf5_filename(bdf_h5_filename)
            read_op2(op2_filename, debug=None).export_hdf5_filename(op2_h5_filename)
            fluent = read_fluent(vrt_filename, auto_read_write_h5=False)
            fluent.write_h5(fluent_h5_filename)
            with open(bad_h5_filename, 'w') as bad_file:
                bad_file.write('not an h5 file\n')

            expected = [
                (bdf_h5_filename, 'nastran'),
                (op2_h5_filename, 'nastran'),
                (fluent_h5_filename, 'fluent'),
                (msc_h5_filename, 'nastranv'),
            ]
            for h5_filename in [bdf_h5_filename, op2_h5_filename]:
                with tables.open_file(h5_filename, 'r') as h5_file:
                    self.assertEqual(str(h5_file.root._v_attrs['format']), 'pynastran')
            for h5_filename, h5_format in expected:
                self.assertEqual(get_h5_format(h5_filename), h5_format, h5_filename)
                self.assertEqual(determine_format(h5_filename), h5_format, h5_filename)

            # files written before the root attribute
            for h5_filename, h5_format in expected[:3]:
                with tables.open_file(h5_filename, 'a') as h5_file:
                    del h5_file.root._v_attrs['format']
                self.assertEqual(get_h5_format(h5_filename), h5_format, h5_filename)

            missing_h5_filename = os.path.join(dirname, 'tmp_missing.h5')
            for h5_filename in [bad_h5_filename, missing_h5_filename]:
                self.assertIsNone(get_h5_format(h5_filename), h5_filename)
                self.assertEqual(determine_format(h5_filename), 'nastranv', h5_filename)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
