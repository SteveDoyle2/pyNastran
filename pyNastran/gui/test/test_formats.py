"""tests pyNastran/gui/formats.py (lazy format imports; no Qt required)"""
import subprocess
import sys
import unittest

from pyNastran.converters.cart3d.cart3d_io import Cart3dIO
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
         - built-in lookup, nastran_aero -> None, unknown -> KeyError / not in
         - iterating lists the formats without importing them
         - overrides win and don't modify CLASS_MAP
        """
        self.assertIs(CLASS_MAP['cart3d'], Cart3dIO)
        self.assertIn('cart3d', CLASS_MAP)
        self.assertIsNone(CLASS_MAP['nastran_aero'])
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


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
