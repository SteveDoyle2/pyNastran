"""
Tests for ``run_nastran`` without Nastran: the Python interpreter is the
"nastran" executable and the deck is a Python script that writes fake
outputs into its working directory.

What is tested (exact)
----------------------
- run_in_bdf_dir=True: outputs land next to the deck, the deck is passed
  by base name, and the caller's working directory never changes
- run_in_bdf_dir=False: outputs land in the caller's working directory
- cleanup removes .f04/.log from the output directory and keeps the .op2
- run_if_op2_exists=False skips the run when the .op2 exists
- run=False returns the command without running anything
"""
import os
import sys
import tempfile
import unittest

from pyNastran.utils.nastran_utils import run_nastran

FAKE_NASTRAN = """\
import os
import sys
base = os.path.splitext(os.path.basename(sys.argv[0]))[0]
for ext in ('.op2', '.f04', '.log'):
    with open(base + ext, 'w') as out_file:
        out_file.write(os.getcwd())
sys.exit(1)
"""


class TestRunNastran(unittest.TestCase):
    """run_nastran with a fake executable"""

    def test_run_nastran(self):
        """output directory, unchanged cwd, cleanup, skip, and run=False"""
        pwd = os.getcwd()
        with tempfile.TemporaryDirectory() as bdf_dir, tempfile.TemporaryDirectory() as cwd:
            bdf = os.path.join(bdf_dir, 'tmp_fake.bdf')
            with open(bdf, 'w') as bdf_file:
                bdf_file.write(FAKE_NASTRAN)
            op2 = os.path.join(bdf_dir, 'tmp_fake.op2')

            code, args = run_nastran(bdf, nastran_cmd=sys.executable, keywords=['old=no'],
                                     cleanup=True)
            self.assertEqual(code, 1)
            self.assertEqual(args[1:], ['tmp_fake.bdf', 'old=no'])
            self.assertEqual(os.getcwd(), pwd)
            with open(op2) as op2_file:
                self.assertEqual(os.path.normcase(op2_file.read()), os.path.normcase(bdf_dir))
            self.assertFalse(os.path.exists(os.path.join(bdf_dir, 'tmp_fake.f04')))
            self.assertFalse(os.path.exists(os.path.join(bdf_dir, 'tmp_fake.log')))

            os.remove(op2)
            os.chdir(cwd)
            try:
                code, args = run_nastran(bdf, nastran_cmd=sys.executable,
                                         keywords=['old=no'], run_in_bdf_dir=False)
                self.assertEqual(os.getcwd(), cwd)
            finally:
                os.chdir(pwd)
            self.assertEqual(args[1], bdf)
            self.assertTrue(os.path.exists(os.path.join(cwd, 'tmp_fake.op2')))
            self.assertFalse(os.path.exists(op2))

            with open(op2, 'w') as op2_file:
                op2_file.write('existing')
            code, _args = run_nastran(bdf, nastran_cmd=sys.executable, keywords=['old=no'],
                                      run_if_op2_exists=False)
            self.assertIsNone(code)
            with open(op2) as op2_file:
                self.assertEqual(op2_file.read(), 'existing')

            os.remove(op2)
            code, args = run_nastran(bdf, nastran_cmd='nastran_not_installed', run=False)
            self.assertIsNone(code)
            self.assertEqual(args[:2], ['nastran_not_installed', 'tmp_fake.bdf'])
            self.assertFalse(os.path.exists(op2))

    def test_background_console_log_and_njobs_max(self):
        """tests background=True, console_log=, and njobs_max (0=unbounded, int>=0)"""
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf = os.path.join(tmpdir, 'tmp_bg.bdf')
            with open(bdf, 'w') as fh:
                fh.write('import time; time.sleep(0.5); print("bg_done")\n')

            for bad in (None, -1, True):
                with self.assertRaises(ValueError):
                    run_nastran(bdf, nastran_cmd=sys.executable, run=False, njobs_max=bad)

            log1 = os.path.join(tmpdir, 'console1.log')
            p1, _args = run_nastran(
                bdf, nastran_cmd=sys.executable, keywords=['old=no'],
                background=True, njobs_max=1, console_log=log1)
            with self.assertRaises(RuntimeError):
                run_nastran(
                    bdf, nastran_cmd=sys.executable, keywords=['old=no'],
                    background=True, njobs_max=1)

            # njobs_max=0 is unbounded
            p2, _args = run_nastran(
                bdf, nastran_cmd=sys.executable, keywords=['old=no'],
                background=True, njobs_max=0)
            p1.wait()
            p2.wait()
            p1._console_log_file.close()
            with open(log1) as fh:
                self.assertIn('bg_done', fh.read())

            # After both finish, njobs_max=1 accepts a new job
            p3, _args = run_nastran(
                bdf, nastran_cmd=sys.executable, keywords=['old=no'],
                background=True, njobs_max=1)
            p3.wait()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
