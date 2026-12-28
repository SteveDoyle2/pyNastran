"""
tests the Test BDF plugin (Tools -> Test BDF...) on a headless GUI

test_bdf really runs (it's a python script; Nastran is never run).
"""
import os
import shutil
import sys
import tempfile
import unittest

from qtpy.QtWidgets import QApplication

try:
    import scipy  # pylint: disable=unused-import
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False

import pyNastran
from pyNastran.bdf.test.test_bdf import parse_args
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.menus.run_test_bdf.run_test_bdf import (
    TestBdfOptions, build_test_bdf_command, get_test_bdf_environment,
    summarize_test_bdf_output, TEST_BDF_MODULE)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'solid_bending')

#: a CQUAD4 with 3 missing GRIDs -> CrossReferenceError
BAD_DECK = 'SOL 101\nCEND\nBEGIN BULK\nGRID,1,,0.,0.,0.\nCQUAD4,10,99,1,2,3,4\nENDDATA\n'


class TestRunTestBdf(unittest.TestCase):
    def test_run_test_bdf_utils(self):
        """
        Tests the Test BDF helpers (exact)

         - default options -> the deck, --msc, and --nerrors 100
         - every option -> its flag, and test_bdf's own parse_args reads the
           flags back as the options (so a renamed flag fails here)
         - skip_all drops the individual skip flags and --breakdown
         - card lists are upper-cased and comma-joined
         - bad version/field format, negative nerrors, safe without xref,
           and stop without check are errors
         - from_dict ignores unknown keys and wrong types; to_dict round trips
         - update is strict (unknown key / wrong type -> ValueError)
         - the environment puts this pyNastran first on PYTHONPATH
         - summary: pass, logged ERROR lines, and a traceback
        """
        deck = os.path.abspath('wing.bdf')
        command = build_test_bdf_command('wing.bdf', python='python')
        self.assertEqual(command, ['python', '-m', TEST_BDF_MODULE, deck, '--msc',
                                   '--nerrors', '100'])
        args = parse_args(['test_bdf'] + command[3:])
        self.assertEqual(args['version'], 'msc')
        self.assertTrue(args['xref'])  # store_false: True -> cross-reference
        self.assertFalse(args['check'])  # store_true: False -> run the checks
        self.assertTrue(args['breakdown'])  # store_false: True -> no mass breakdown

        # every option flipped from its default
        options = TestBdfOptions(
            version='nx', encoding='latin-1', punch=True, lax=True, duplicate=True,
            allow_tabs=False, comments=False, ifile=True,
            skip_cards=' dmig, DMI ', remove_cards='rbe2',
            safe_xref=True, nerrors=5, unique_eids=True,
            run_loads=False, run_mass=False, run_aero=False, run_skin=False,
            run_mcid=False, run_eid_checks=False, mass_breakdown=True,
            field_format='double', sort_cards=False, dumplines=True, dictsort=True,
            hdf5=True, obj=True, pickle=True,
            stop=True, quiet=True, profile=True, crash_cards='cgen egrid',
            extra_args='--skip_cards DMIG')
        command = build_test_bdf_command('wing.bdf', options, python='python')
        self.assertEqual(command[4:], [
            '--nx', '--encoding', 'latin-1', '--punch', '--lax', '--duplicate', '--notabs',
            '--nocomments', '--ifile', '--skip_cards', 'DMIG,DMI', '--remove_cards', 'RBE2',
            '--safe', '--no_similar_eid', '--nerrors', '5',
            '--skip_loads', '--skip_mass', '--skip_aero', '--skip_skin', '--skip_mcid',
            '--skip_eid_checks', '--breakdown',
            '--double', '--nosort', '--dumplines', '--dictsort', '--hdf5', '--obj', '--pickle',
            '--stop', '--quiet', '--profile', '--crash', 'CGEN,EGRID',
            '--skip_cards', 'DMIG'])
        args = parse_args(['test_bdf'] + command[3:-2])
        expected = {
            'version': 'nx', 'encoding': 'latin-1', 'punch': True, 'lax': True,
            'duplicate': True, 'notabs': True, 'nocomments': True, 'ifile': True,
            'skip_cards': ['DMIG,DMI'], 'remove_cards': ['RBE2'],
            'xref': True, 'safe': True, 'check': False, 'no_similar_eid': True, 'nerrors': 5,
            'skip_all': False, 'skip_loads': True, 'skip_mass': True, 'skip_aero': True,
            'skip_skin': True, 'skip_mcid': True, 'skip_eid_checks': True,
            'breakdown': False, 'large': False, 'double': True, 'nosort': True,
            'dumplines': True, 'dictsort': True, 'hdf5': True, 'obj': True, 'pickle': True,
            'stop': True, 'quiet': True, 'profile': True, 'crash': ['CGEN,EGRID'],
        }
        self.assertEqual({key: args[key] for key in expected}, expected)

        # xref/check off add the disabling flags; skip_all drops the individual skips
        options = TestBdfOptions(xref=False, check=False, skip_all=True, run_mass=False,
                                 mass_breakdown=True, field_format='large')
        command = build_test_bdf_command('wing.bdf', options, python='python')
        self.assertEqual(command[4:], ['--msc', '--xref', '--check', '--nerrors', '100',
                                       '--skip_all', '--large'])
        args = parse_args(['test_bdf'] + command[3:])
        self.assertEqual((args['xref'], args['check'], args['skip_all'], args['large']),
                         (False, True, True, True))

        for bad in [TestBdfOptions(version='abaqus'), TestBdfOptions(field_format='huge'),
                    TestBdfOptions(nerrors=-1), TestBdfOptions(xref=False, safe_xref=True),
                    TestBdfOptions(check=False, stop=True)]:
            with self.assertRaises(ValueError):
                build_test_bdf_command('wing.bdf', bad)

        options2 = TestBdfOptions.from_dict(options.to_dict())
        self.assertEqual(options2, options)
        options3 = TestBdfOptions.from_dict({'version': 'abaqus', 'nerrors': 'a', 'cat': 1,
                                             'field_format': 'huge', 'xref': 1, 'punch': True})
        self.assertEqual(options3, TestBdfOptions(punch=True))
        options3.update({'hdf5': True, 'nerrors': 3})
        self.assertEqual((options3.hdf5, options3.nerrors), (True, 3))
        with self.assertRaises(ValueError):
            options3.update({'cat': True})
        with self.assertRaises(ValueError):
            options3.update({'nerrors': True})  # a bool isn't an int option

        env = get_test_bdf_environment()
        pkg_parent = os.path.dirname(os.path.abspath(PKG_PATH))
        self.assertEqual(env['PYTHONPATH'].split(os.pathsep)[0], pkg_parent)
        self.assertEqual(env['PYTHONUNBUFFERED'], '1')

        summary = summarize_test_bdf_output(
            'INFO:    a.py:1   ok\nWARNING: b.py:2   hmm\ntotal time:  0.03 sec\n', 0)
        self.assertTrue(summary['passed'])
        self.assertEqual(summary['message'], 'Passed: 0 errors, 1 warning')

        summary = summarize_test_bdf_output('ERROR:   c.py:3   bad\nERROR:   c.py:4   bad2\n', 0)
        self.assertFalse(summary['passed'])
        self.assertEqual(summary['errors'], ['ERROR:   c.py:3   bad', 'ERROR:   c.py:4   bad2'])
        self.assertEqual(summary['message'], 'Failed (exit code 0): 2 errors, 0 warnings')

        output = ('Traceback (most recent call last):\n  File "x.py", line 1, in <module>\n'
                  '    main()\npyNastran.bdf.errors.CrossReferenceError: There are errors\n'
                  'KeyError: nids\n')
        summary = summarize_test_bdf_output(output, 1)
        self.assertFalse(summary['passed'])
        self.assertEqual(summary['exception'], 'pyNastran.bdf.errors.CrossReferenceError: There are errors')
        self.assertEqual(summary['message'], 'Failed: ' + summary['exception'])

    @unittest.skipIf(not IS_SCIPY, 'No scipy')
    def test_run_test_bdf_gui(self):
        """
        Tests the Test BDF plugin with a real test_bdf run (exact statuses)

         - the plugin loads for nastran models and the dialog defaults to the loaded deck
         - a good deck (solid_bending, --skip_all) passes in the dialog (QProcess)
         - a deck with missing GRIDs fails with a CrossReferenceError
           (dialog and the run_test_bdf script method)
         - a missing deck doesn't start a run (dialog) / raises (script method)
         - widgets <-> options round trip for every option; skip_all disables
           the extras, card checks off disables (and drops) stop
         - script method options={...} (strict: unknown option -> ValueError)
         - the dialog's options are saved in the plugin state and restored
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_solid_bending.bdf')
            shutil.copyfile(os.path.join(MODEL_PATH, 'solid_bending.bdf'), bdf_filename)
            bad_filename = os.path.join(dirname, 'tmp_bad.bdf')
            with open(bad_filename, 'w') as bdf_file:
                bdf_file.write(BAD_DECK)

            gui.on_load_geometry(bdf_filename, geometry_format='nastran')
            plugin = gui.modules['run_test_bdf']
            self.assertEqual(plugin.formats, ('nastran', 'nastranv'))
            self.assertIn('test_bdf', gui.actions)
            window = plugin.set_menu()
            self.assertEqual(window.bdf_edit.text(), os.path.abspath(bdf_filename))
            # every option through the widgets and back
            all_options = TestBdfOptions(
                version='mystran', encoding='latin-1', punch=True, lax=True, duplicate=True,
                allow_tabs=False, comments=False, ifile=True, skip_cards='DMIG',
                remove_cards='RBE2', safe_xref=True, nerrors=7, unique_eids=True,
                run_loads=False, run_mass=False, run_aero=False, run_skin=False,
                run_mcid=False, run_eid_checks=False, mass_breakdown=True,
                field_format='large', sort_cards=False, dumplines=True, dictsort=True,
                hdf5=True, obj=True, pickle=True, stop=True, quiet=True, profile=True,
                crash_cards='CGEN', extra_args='--skip_cards DMI')
            window.set_options(all_options)
            # the GUI loads the plugin file as its own module, so compare dicts, not classes
            self.assertEqual(window.get_options().to_dict(), all_options.to_dict())
            self.assertEqual(window.xref_combo.currentText(), 'safe')
            window.set_options(TestBdfOptions(xref=False))
            self.assertEqual(window.xref_combo.currentText(), 'off')
            self.assertEqual(window.get_options().to_dict(), TestBdfOptions(xref=False).to_dict())

            window.set_options(TestBdfOptions())
            window.skip_all_checkbox.setChecked(True)
            self.assertFalse(window.run_mass_checkbox.isEnabled())
            window.stop_checkbox.setChecked(True)
            window.check_checkbox.setChecked(False)
            self.assertFalse(window.stop_checkbox.isEnabled())
            self.assertFalse(window.get_options().stop)
            window.check_checkbox.setChecked(True)
            window.stop_checkbox.setChecked(False)
            window.version_combo.setCurrentText('nx')

            def run() -> str:
                self.assertTrue(window.on_run())
                self.assertTrue(window.process.waitForFinished(120_000))
                QApplication.processEvents()
                return window.status

            self.assertEqual(run(), 'passed', window.output_edit.toPlainText())
            self.assertIn('total time:', window.output_edit.toPlainText())
            self.assertEqual(window.summary['nerrors'], 0)

            window.set_bdf_filename(bad_filename)
            self.assertEqual(run(), 'failed')
            self.assertIn('CrossReferenceError', window.summary['exception'])

            window.set_bdf_filename(os.path.join(dirname, 'tmp_missing.bdf'))
            self.assertFalse(window.on_run())

            # script method: defaults to the loaded deck and the saved options
            state = plugin.get_state()
            self.assertEqual(state['options']['version'], 'nx')
            self.assertTrue(state['options']['skip_all'])
            summary = plugin.run_test_bdf()
            self.assertTrue(summary['passed'], summary['output'])
            self.assertEqual(summary['bdf_filename'], os.path.abspath(bdf_filename))
            self.assertIn('--nx', summary['command'])
            self.assertEqual(summary['command'][0], sys.executable)

            summary = plugin.run_test_bdf(options={'field_format': 'large', 'run_mass': False})
            self.assertTrue(summary['passed'], summary['output'])
            self.assertIn('--large', summary['command'])
            self.assertNotIn('--skip_mass', summary['command'])  # skip_all is saved
            with self.assertRaises(ValueError):
                plugin.run_test_bdf(options={'cat': True})

            summary = plugin.run_test_bdf(bad_filename)
            self.assertFalse(summary['passed'])
            self.assertIn('CrossReferenceError', summary['exception'])
            with self.assertRaises(FileNotFoundError):
                plugin.run_test_bdf(os.path.join(dirname, 'tmp_missing.bdf'))
            window.close()

            # a new plugin gets the saved options
            plugin2 = type(plugin)(gui)
            plugin2.set_state(state)
            window2 = plugin2.set_menu()
            self.assertEqual(window2.version_combo.currentText(), 'nx')
            self.assertTrue(window2.skip_all_checkbox.isChecked())
            window2.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
