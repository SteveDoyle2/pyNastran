"""
tests Run Nastran on a headless GUI

Nastran is never run: a python script stands in for it and copies a
reference OP2 (or writes a FATAL f06).
"""
import os
import shutil
import sys
import tempfile
import time
import unittest

from qtpy.QtWidgets import QApplication

import pyNastran
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.menus.run_nastran.run_nastran import (
    build_nastran_command, get_nastran_output_filenames, find_f06_fatal_messages, is_new_file)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'solid_bending')

#: stands in for nastran: <script> deck.bdf mode
#:   mode='ok' -> deck.f06 + deck.op2 (a copy of solid_bending.op2)
#:   mode='fatal' -> deck.f06 with a FATAL message
#:   mode='no_op2' -> deck.f06 only
FAKE_NASTRAN = '''import os, shutil, sys
bdf_filename, mode = sys.argv[1], sys.argv[2]
base = os.path.splitext(bdf_filename)[0]
print('fake nastran: running', bdf_filename)
with open(base + '.f06', 'w') as f06_file:
    f06_file.write('header\\n')
    if mode == 'fatal':
        f06_file.write(' *** USER FATAL MESSAGE 316 (IFPDRV)\\n')
        f06_file.write('     ILLEGAL DATA ON BULK DATA ENTRY CQUAD4\\n')
if mode == 'ok':
    shutil.copyfile(sys.argv[3], base + '.op2')
'''


class TestRunNastran(unittest.TestCase):
    def test_run_nastran_utils(self):
        """
        Tests the Run Nastran helpers (exact)

         - the command uses the deck's base name (the job runs in its folder)
         - an unset executable is an error
         - the output names are next to the deck
         - FATAL messages include the following lines; a missing f06 has none
         - is_new_file: missing / older than the run -> False
        """
        command = build_nastran_command(' nastran.exe ', os.path.join('a', 'wing.bdf'),
                                        'scr=yes  old=no')
        self.assertEqual(command, ['nastran.exe', 'wing.bdf', 'scr=yes', 'old=no'])
        self.assertEqual(build_nastran_command('nastran', 'wing.bdf', ' '), ['nastran', 'wing.bdf'])
        with self.assertRaises(ValueError):
            build_nastran_command('  ', 'wing.bdf')

        filenames = get_nastran_output_filenames(os.path.join('a', 'wing.bdf'))
        self.assertEqual(filenames['op2'], os.path.abspath(os.path.join('a', 'wing.op2')))
        self.assertEqual(sorted(filenames), ['f04', 'f06', 'log', 'op2'])

        with tempfile.TemporaryDirectory() as dirname:
            f06_filename = os.path.join(dirname, 'tmp_wing.f06')
            self.assertEqual(find_f06_fatal_messages(f06_filename), [])
            self.assertFalse(is_new_file(f06_filename, 0.))
            with open(f06_filename, 'w') as f06_file:
                f06_file.write('a\n*** USER FATAL MESSAGE 316\n  bad card\n\n  more\nb\nc\n')
            messages = find_f06_fatal_messages(f06_filename, nlines_after=3)
            self.assertEqual(messages, ['*** USER FATAL MESSAGE 316\n  bad card\n  more'])
            self.assertTrue(is_new_file(f06_filename, time.time()))
            self.assertFalse(is_new_file(f06_filename, time.time() + 100.))

    def test_run_nastran_gui(self):
        """
        Tests the Run Nastran dialog with a fake Nastran

         - the plugin loads (Tools menu) and the dialog defaults to the loaded deck
         - ok: the geometry and the OP2 are loaded (results are added)
         - fatal: nothing is loaded; status='fatal'
         - no new OP2 (e.g., a stale one from a previous run): status='no_op2'
         - a missing deck / unset executable doesn't start a job
         - the executable/arguments are saved to the Nastran settings
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_solid_bending.bdf')
            shutil.copyfile(os.path.join(MODEL_PATH, 'solid_bending.bdf'), bdf_filename)
            op2_reference = os.path.abspath(os.path.join(MODEL_PATH, 'solid_bending.op2'))
            script = os.path.join(dirname, 'tmp_fake_nastran.py')
            with open(script, 'w') as script_file:
                script_file.write(FAKE_NASTRAN)

            gui.on_load_geometry(bdf_filename, geometry_format='nastran')
            ncases0 = len(gui.result_cases)
            # the plugin is only in the Tools menu for nastran models
            plugin = gui.modules['run_nastran']
            self.assertEqual(plugin.formats, ('nastran',))
            window = plugin.set_menu()
            self.assertEqual(window.bdf_edit.text(), os.path.abspath(bdf_filename))

            def run(mode: str) -> str:
                command = [sys.executable, script, os.path.basename(bdf_filename), mode,
                           op2_reference]
                self.assertTrue(window.run(bdf_filename, command))
                self.assertTrue(window.process.waitForFinished(60_000))
                QApplication.processEvents()
                return window.status

            self.assertEqual(run('fatal'), 'fatal')
            self.assertIn('USER FATAL MESSAGE 316', window.output_edit.toPlainText())
            self.assertEqual(len(gui.result_cases), ncases0)

            self.assertEqual(run('ok'), 'loaded')
            self.assertIn('fake nastran: running', window.output_edit.toPlainText())
            self.assertGreater(len(gui.result_cases), ncases0)

            # the OP2 of the last run is older than this run
            os.utime(bdf_filename[:-4] + '.op2', (time.time() - 100., time.time() - 100.))
            self.assertEqual(run('no_op2'), 'no_op2')

            window.bdf_edit.setText(os.path.join(dirname, 'tmp_missing.bdf'))
            self.assertFalse(window.on_run())
            window.bdf_edit.setText(bdf_filename)
            window.executable_edit.setText('')
            self.assertFalse(window.on_run())

            # a bad executable fails to start; the settings are saved
            window.executable_edit.setText(os.path.join(dirname, 'tmp_not_nastran.exe'))
            window.args_edit.setText('scr=yes bat=no')
            self.assertTrue(window.on_run())
            window.process.waitForFinished(10_000)
            QApplication.processEvents()
            self.assertEqual(window.status, 'failed')
            nastran_settings = gui.settings.nastran_settings
            self.assertEqual(nastran_settings.executable, os.path.join(dirname, 'tmp_not_nastran.exe'))
            self.assertEqual(nastran_settings.run_args, 'scr=yes bat=no')
            data = nastran_settings.add_settings_to_dict({})
            self.assertEqual(data['nastran_run_args'], 'scr=yes bat=no')
            window.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
