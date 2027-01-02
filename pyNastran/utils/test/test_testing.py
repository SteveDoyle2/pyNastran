"""Tests for ``pyNastran.utils.testing``."""
import importlib.util
import io
import sys
import types
import unittest
from contextlib import redirect_stdout

from pyNastran.utils.testing import (
    ban_modules,
    unban_modules,
    banned_modules,
    init_test_env,
    parse_unittest_args,
)


class TestTestingUtils(unittest.TestCase):
    def test_parse_unittest_args(self):
        quiet, show_warn, verb, banned, rem = parse_unittest_args(['prog'])
        self.assertEqual((quiet, show_warn, verb, banned, rem),
                         (False, False, 1, [], ['prog']))

        quiet, show_warn, verb, banned, rem = parse_unittest_args(
            ['prog', '--quiet', '--warnings', '--verbosity', '2',
             '--ban', 'scipy,matplotlib', '--ban', 'tables', 'TestFoo'])
        self.assertTrue(quiet)
        self.assertTrue(show_warn)
        self.assertEqual(verb, 2)
        self.assertEqual(banned, ['scipy', 'matplotlib', 'tables'])
        self.assertEqual(rem, ['prog', 'TestFoo'])

        quiet, show_warn, verb, banned, rem = parse_unittest_args(
            ['prog', '-q', '-v'])
        self.assertTrue(quiet)
        self.assertFalse(show_warn)
        self.assertEqual(verb, 2)
        self.assertEqual(banned, [])

    def _test_banned_modules_context_manager(self):
        # Create a fake loaded package + submodule to test deletion and restoration
        pkg_name = '_pynastran_dummy_pkg_for_test'
        sub_name = f'{pkg_name}.submod'
        pkg = types.ModuleType(pkg_name)
        sub = types.ModuleType(sub_name)
        sys.modules[pkg_name] = pkg
        sys.modules[sub_name] = sub
        try:
            with banned_modules(pkg_name):
                self.assertIsNone(sys.modules[pkg_name])
                self.assertNotIn(sub_name, sys.modules)
                self.assertIsNone(importlib.util.find_spec(pkg_name))
                with self.assertRaises(ModuleNotFoundError):
                    __import__(pkg_name)
                with self.assertRaises(ModuleNotFoundError):
                    __import__(sub_name)

            # Restored after context exit
            self.assertIs(sys.modules.get(pkg_name), pkg)
            self.assertIs(sys.modules.get(sub_name), sub)
        finally:
            sys.modules.pop(sub_name, None)
            sys.modules.pop(pkg_name, None)

    def test_ban_and_unban_real_module(self):
        # Use a small stdlib module (xmlrpc) so we don't disturb test runner state
        with banned_modules('xmlrpc'):
            self.assertIsNone(importlib.util.find_spec('xmlrpc'))
            with self.assertRaises(ModuleNotFoundError):
                import xmlrpc  # noqa: F401
            with self.assertRaises(ModuleNotFoundError):
                import xmlrpc.client  # noqa: F401

        ban_modules('_fake_mod_a,_fake_mod_b')
        try:
            self.assertIsNone(sys.modules['_fake_mod_a'])
            self.assertIsNone(sys.modules['_fake_mod_b'])
        finally:
            unban_modules(['_fake_mod_a', '_fake_mod_b'])
        self.assertNotIn('_fake_mod_a', sys.modules)
        self.assertNotIn('_fake_mod_b', sys.modules)

    def test_ban_dotted_submodule_and_alias(self):
        # Test banning a submodule (e.g. xmlrpc.client) while parent remains importable
        import xmlrpc
        import xmlrpc.client  # pre-load to ensure parent attr is also stripped

        with banned_modules('xmlrpc.client'):
            self.assertIsNotNone(xmlrpc)
            self.assertIsNone(importlib.util.find_spec('xmlrpc.client'))
            with self.assertRaises(ModuleNotFoundError):
                import xmlrpc.client as sp  # noqa: F401
            with self.assertRaises(ImportError):
                from xmlrpc import client  # noqa: F401
            with self.assertRaises(ImportError):
                from xmlrpc import client as sp  # noqa: F401

        # Restored cleanly on exit
        from xmlrpc import client as restored_client
        self.assertIsNotNone(restored_client)

    def test_help_includes_pynastran_options(self):
        buf = io.StringIO()
        with redirect_stdout(buf):
            with self.assertRaises(SystemExit) as ctx:
                init_test_env(['all_tests_no_gui.py', '--help'])
        self.assertEqual(ctx.exception.code, 0)
        help_text = buf.getvalue()
        self.assertIn('pyNastran options:', help_text)
        self.assertIn('--ban, --ban-modules', help_text)
        self.assertIn('--show-warnings, --warnings', help_text)
        self.assertIn('--verbosity', help_text)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
