"""
Tests the case control / DOF-set / mass breakdown checks used by ``test_bdf``
"""
import os
import csv
import tempfile
import unittest
from io import StringIO

import numpy as np
from cpylog import SimpleLogger
try:
    from cpylog import capture_log
except ImportError:
    # TODO: remove once cpylog>1.6.0 (with capture_log) is released and required
    def capture_log(level: str = 'info') -> tuple[SimpleLogger, list[str]]:
        msgs = []
        log = SimpleLogger(level=level,
                           log_func=lambda typ, filename, lineno, msg: msgs.append(msg))
        return log, msgs

from pyNastran.bdf.bdf import BDF, CaseControlDeck, read_bdf
from pyNastran.bdf.test.test_bdf import (
    get_dof_map, verify_dof_map, write_mass_breakdown,
    check_case, check_sol, require_cards, require_either_cards,
    stop_if_max_error, _check_initial_conditions, _get_cards,
    run_bdf, suppress_prints, main as test_bdf_main)

DIRNAME = os.path.dirname(__file__)


def _build_model(log: SimpleLogger, add_duplicate_aset: bool=False) -> BDF:
    """
    Builds a 1x1 plate with:
     - CQUAD4 10 (PSHELL 100) and CQUAD4 11 (PCOMP 200) on GRIDs 1-4
     - CONM2 20 on GRID 3
     - RBE2 30: GRID 4 -> GRID 5 (123456)
     - SPC1 1 (123) on GRIDs 1, 2
     - SUPORT1 5 (12) on GRID 3; SUPORT (3) on GRID 4
     - FORCE 2 on GRID 3
     - TIC 7 on GRID 3

    """
    model = BDF(log=log)
    model.add_grid(1, [0., 0., 0.])
    model.add_grid(2, [1., 0., 0.])
    model.add_grid(3, [1., 1., 0.])
    model.add_grid(4, [0., 1., 0.])
    model.add_grid(5, [0., 2., 0.])
    model.add_mat1(1, 3.0e7, None, 0.3, rho=0.1)
    model.add_pshell(100, mid1=1, t=0.1, mid2=1, mid3=1,
                     comment='Femap Property 100 : skin, upper')
    model.add_pcomp(200, [1, 1], [0.05, 0.05], thetas=[0., 90.])
    model.add_cquad4(10, 100, [1, 2, 3, 4])
    model.add_cquad4(11, 200, [1, 2, 3, 4])
    model.add_conm2(20, 3, 2.0)
    model.add_rbe2(30, 4, '123456', [5])
    model.add_spc1(1, '123', [1, 2])
    model.add_suport1(5, [3], ['12'])
    model.add_suport([4], ['3'])
    model.add_force(2, 3, 1.0, [0., 0., 1.])
    model.add_tic(7, [3], [1], u0=0.1)
    model.add_aset1([3], '1')
    if add_duplicate_aset:
        model.add_aset([3], ['1'])

    # round trip, so card_count is filled like a real deck
    bdf_file = StringIO()
    model.write_bdf(bdf_file, close=False)
    bdf_file.seek(0)
    model = read_bdf(bdf_file, punch=True, xref=True, log=log)
    return model


def _get_subcase(model: BDF, lines: list[str], isubcase: int=1):
    """sets the case control deck and returns the subcase"""
    model.case_control_deck = CaseControlDeck(lines + ['BEGIN BULK'], log=model.log)
    return model.subcases[isubcase]


class TestDofMap(unittest.TestCase):
    def test_get_dof_map(self):
        """
        Tests get_dof_map/verify_dof_map (exact matches; no tolerances)
         - SPC1 -> s-set
         - SUPORT1 and SUPORT -> r-set (SUPORT1 used to go to the s-set)
         - RBE2 dependent -> m-set
         - ASET1 -> a-set
         - duplicate ASET DOFs raise at the end of the function, unless
           stop_on_failure=False, in which case they're just logged
         - a DOF in 2 sets is logged by verify_dof_map
        """
        log = SimpleLogger(level='error')
        model = _build_model(log)
        dof_map = get_dof_map(model, subcase_id=1, spc_id=1, suport1_id=5)
        assert dof_map['s'] == {1: '123', 2: '123'}, dof_map['s']
        assert dof_map['r'] == {3: '12', 4: '3'}, dof_map['r']
        assert sorted(dof_map['m']) == [5], dof_map['m']
        assert dof_map['a'] == {3: '1'}, dof_map['a']

        # duplicate a-set DOFs
        log, msgs = capture_log(level='warning')
        model = _build_model(log, add_duplicate_aset=True)
        with self.assertRaises(RuntimeError):
            get_dof_map(model, subcase_id=1, spc_id=1, suport1_id=5)

        msgs.clear()
        dof_map = get_dof_map(model, subcase_id=1, spc_id=1, suport1_id=5,
                              stop_on_failure=False)
        assert dof_map['a'] == {3: '11'}, dof_map['a']
        assert any('a-set: duplicate_nids=[3]' in msg for msg in msgs), msgs

        # DOF (3, '1') is in the s-set and r-set
        msgs.clear()
        assert verify_dof_map(model, {'s': {3: '1'}, 'r': {3: '21'}})
        assert any("dof=(3, '1') is used by multiple sets: s, r" in msg for msg in msgs), msgs
        assert not any("(3, '2')" in msg for msg in msgs), msgs


class TestMassBreakdown(unittest.TestCase):
    def test_write_mass_breakdown(self):
        """
        Tests write_mass_breakdown

        Checks (rtol=1e-12):
         - every data row has the same number of columns as the header
           (names/PCOMP MIDs with commas are quoted)
         - PSHELL mass = rho*t*A = 0.1*0.1*1 = 0.01
         - CONM2 row: Structural = Total = 2.0; NSM = 0.0; CG = GRID 3
         - Total row = PSHELL + PCOMP + CONM2
        """
        log = SimpleLogger(level='error')
        model = _build_model(log)
        csv_filename = os.path.join(DIRNAME, 'tmp_mass_breakdown.csv')
        write_mass_breakdown(model, csv_filename)
        with open(csv_filename, 'r', newline='') as csv_file:
            rows = [row for row in csv.reader(csv_file)
                    if row and not row[0].startswith('#')]
        os.remove(csv_filename)

        header = rows[0]
        nheader = len(header)
        assert nheader == 17, header
        rows_dict = {}
        for row in rows[1:]:
            assert len(row) == nheader, row
            rows_dict[(row[0], row[1])] = dict(zip(header, row))

        pshell = rows_dict[('Property', '100')]
        assert pshell['Name'] == 'Femap Property 100 : skin, upper', pshell
        assert np.isclose(float(pshell['Structural']), 0.01, rtol=1e-12), pshell

        pcomp = rows_dict[('Property', '200')]
        assert pcomp['MID'] == '1,1', pcomp

        conm2 = rows_dict[('Mass Element', '20')]
        assert float(conm2['Structural']) == 2.0, conm2
        assert float(conm2['NSM']) == 0.0, conm2
        assert float(conm2['Total']) == 2.0, conm2
        cg = [float(conm2['CG_X']), float(conm2['CG_Y']), float(conm2['CG_Z'])]
        assert np.allclose(cg, [1., 1., 0.], rtol=1e-12), cg

        total = rows_dict[('Total', '')]
        expected_total = (float(pshell['Total']) + float(pcomp['Total']) +
                          float(conm2['Total']))
        assert np.isclose(float(total['Total']), expected_total, rtol=1e-12), total


class TestErrorCounting(unittest.TestCase):
    def test_error_helpers(self):
        """
        Tests the ierror/nerrors counting of the check helpers (exact counts)
         - stop_if_max_error: with nerrors=N, the (N+1)th error raises
         - check_sol: a wrong SOL counts as an error
         - require_cards: each missing card counts
         - require_either_cards: 1 error only if all are missing
         - _get_cards: '--crash GRIDG,cgen' -> ['GRIDG', 'CGEN']
        """
        log = SimpleLogger(level='critical')
        model = _build_model(log)
        subcase = _get_subcase(model, ['SUBCASE 1', '  LOAD = 2'])

        assert stop_if_max_error('msg', RuntimeError, 0, 1) == 1
        with self.assertRaises(RuntimeError):
            stop_if_max_error('msg', RuntimeError, 1, 1)
        with self.assertRaises(RuntimeError):
            stop_if_max_error('msg', RuntimeError, 0, 0)

        # wrong sol & missing METHOD
        assert check_sol(101, subcase, [103], 'METHOD', log, 0, 10) == 2
        assert check_sol(101, subcase, [101], 'LOAD', log, 0, 10) == 0

        assert require_cards(['LOAD', 'METHOD', 'SPC'], log, 'STATICS', 101,
                             subcase, RuntimeError, 0, 10) == 2
        assert require_either_cards(['LOAD', 'DLOAD'], log, 'X', 101,
                                    subcase, RuntimeError, 0, 10) == 0
        assert require_either_cards(['DLOAD', 'TSTEP'], log, 'X', 101,
                                    subcase, RuntimeError, 0, 10) == 1
        with self.assertRaises(RuntimeError):
            require_either_cards(['DLOAD', 'TSTEP'], log, 'X', 101,
                                 subcase, RuntimeError, 0, 0)

        assert _get_cards({'crash': ['GRIDG,cgen']}, 'crash') == ['GRIDG', 'CGEN']
        assert _get_cards({'crash': None}, 'crash') == []

    def test_sol_200_error_counting(self):
        """
        Tests that SOL 200 errors are counted and returned (exact counts)
         - DESOBJ=99 (no DRESP) and DESSUB=98 (no DCONSTR) -> 2 errors
         - nerrors=1 -> raises on the 2nd error
         - a valid SOL 200 subcase -> 0 errors
        """
        log = SimpleLogger(level='critical')
        model = _build_model(log)
        lines = [
            'SUBCASE 1',
            '  ANALYSIS = STATICS',
            '  SPC = 1',
            '  LOAD = 2',
            '  DESOBJ = 99',
            '  DESSUB = 98',
        ]
        subcase = _get_subcase(model, lines)
        p0 = np.zeros(3)
        ierror = check_case(200, subcase, model, p0, 1, model.subcases,
                            ierror=0, nerrors=10)
        assert ierror == 2, ierror

        with self.assertRaises(RuntimeError):
            check_case(200, subcase, model, p0, 1, model.subcases,
                       ierror=0, nerrors=1)

        # valid
        subcase = _get_subcase(model, lines[:4])
        ierror = check_case(200, subcase, model, p0, 1, model.subcases,
                            ierror=0, nerrors=10)
        assert ierror == 0, ierror

    def test_initial_conditions(self):
        """
        Tests IC(option)=n with a DLOAD (exact error counts)
         - IC=7 (TIC exists) in SOL 109 -> 0
         - IC=8 (no TIC) in SOL 109 -> 1
         - IC=7 in SOL 101 -> 1 (wrong SOL)
         - IC(MODAL)=7 in SOL 112 -> 0
         - IC(STATSUB)=1 (subcase exists) in SOL 112 -> 0
         - IC(STATSUB)=9 (no subcase) in SOL 112 -> 1
         - IC(TZERO)=1 and IC=0 -> 0 (not checked)
        """
        log = SimpleLogger(level='critical')
        model = _build_model(log)
        cases = [
            ('IC = 7', 109, 0),
            ('IC = 8', 109, 1),
            ('IC = 7', 101, 1),
            ('IC(MODAL) = 7', 112, 0),
            ('IC(STATSUB) = 1', 112, 0),
            ('IC(STATSUB) = 9', 112, 1),
            ('IC(TZERO) = 1', 109, 0),
            ('IC = 0', 109, 0),
        ]
        for line, sol, expected_ierror in cases:
            subcase = _get_subcase(model, ['SUBCASE 1', f'  {line}'])
            ierror = _check_initial_conditions(model, subcase, sol, 0, 10)
            assert ierror == expected_ierror, (line, sol, ierror)


class TestCleanup(unittest.TestCase):
    def test_run_bdf_cleanup_default_and_cli(self):
        """
        Verifies cleanup defaults:
         - run_bdf defaults to cleanup=True (removes .test_bdf.bdf, .obj,
           mass_breakdown.csv, etc. and leaves CWD clean)
         - run_bdf(..., cleanup=False) keeps outputs
         - main(argv=...) (CLI) defaults to cleanup=False (keeps outputs),
           and main(argv=..., cleanup=True) cleans them up
        """
        log = SimpleLogger(level='error')
        model = _build_model(log)

        orig_cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmpdir:
            model_dir = os.path.join(tmpdir, 'model')
            cwd_dir = os.path.join(tmpdir, 'cwd')
            os.makedirs(model_dir)
            os.makedirs(cwd_dir)
            bdf_filename = os.path.join(model_dir, 'plate.bdf')
            model.write_bdf(bdf_filename)

            try:
                os.chdir(cwd_dir)

                # 1. Programmatic / test default: cleanup=True
                run_bdf('', bdf_filename, punch=True, quiet=True,
                        write_obj=True, run_mass_breakdown=True, log=log)
                self.assertEqual(os.listdir(model_dir), ['plate.bdf'])
                self.assertEqual(os.listdir(cwd_dir), [])

                # 2. Explicit cleanup=False keeps files
                run_bdf('', bdf_filename, punch=True, quiet=True,
                        write_obj=True, run_mass_breakdown=True,
                        cleanup=False, log=log)
                self.assertTrue(os.path.exists(os.path.join(model_dir, 'plate.test_bdf.bdf')))
                self.assertTrue(os.path.exists(os.path.join(model_dir, 'plate.test_bdf.obj')))
                self.assertTrue(os.path.exists(os.path.join(cwd_dir, 'mass_breakdown.csv')))

                # Clean manually before testing CLI
                os.remove(os.path.join(model_dir, 'plate.test_bdf.bdf'))
                os.remove(os.path.join(model_dir, 'plate.test_bdf.obj'))
                os.remove(os.path.join(cwd_dir, 'mass_breakdown.csv'))

                # 3. CLI default (main): cleanup=False -> keeps .test_bdf.bdf
                test_bdf_main(argv=['test_bdf', bdf_filename, '-p', '-q'])
                self.assertTrue(os.path.exists(os.path.join(model_dir, 'plate.test_bdf.bdf')))
                os.remove(os.path.join(model_dir, 'plate.test_bdf.bdf'))

                # 4. CLI with cleanup=True -> removes .test_bdf.bdf
                test_bdf_main(argv=['test_bdf', bdf_filename, '-p', '-q'], cleanup=True)
                self.assertEqual(os.listdir(model_dir), ['plate.bdf'])
                self.assertEqual(os.listdir(cwd_dir), [])
            finally:
                os.chdir(orig_cwd)


class TestQuietAndVerify(unittest.TestCase):
    def test_suppress_prints_context_manager(self):
        """Verifies suppress_prints suppresses stdout prints, preserves file/logger output, and logs to warn_path."""
        import builtins
        import contextlib

        orig_print = builtins.print
        with tempfile.TemporaryDirectory() as tmpdir:
            warn_path = os.path.join(tmpdir, 'print_warnings.log')
            stdout_buf = StringIO()
            other_buf = StringIO()

            with contextlib.redirect_stdout(stdout_buf):
                with suppress_prints(enabled=True, warn_path=warn_path):
                    print('should be suppressed')
                    print('kept in file', file=other_buf)
                    log = SimpleLogger(level='warning')
                    log.warning('kept warning')

            self.assertIs(builtins.print, orig_print)
            self.assertNotIn('should be suppressed', stdout_buf.getvalue())
            self.assertEqual(other_buf.getvalue(), 'kept in file\n')
            self.assertIn('kept warning', stdout_buf.getvalue())

            with open(warn_path, 'r', encoding='utf-8') as f:
                warn_text = f.read()
            self.assertIn('WARNING:', warn_text)
            self.assertIn('test_bdf_checks.py:', warn_text)
            self.assertIn("print('should be suppressed')", warn_text)

        # Disabled mode is a no-op
        stdout_buf = StringIO()
        with contextlib.redirect_stdout(stdout_buf):
            with suppress_prints(enabled=False):
                print('visible')
        self.assertEqual(stdout_buf.getvalue(), 'visible\n')

        # Restores builtins.print on exception
        with self.assertRaises(ValueError):
            with suppress_prints(enabled=True):
                raise ValueError('boom')
        self.assertIs(builtins.print, orig_print)

    def test_run_bdf_quiet_no_info_or_debug(self):
        """Verifies run_bdf(..., quiet=True) emits no INFO/DEBUG messages even with default debug=False."""
        import contextlib

        log = SimpleLogger(level='error')
        model = _build_model(log)
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_filename = os.path.join(tmpdir, 'plate.bdf')
            model.write_bdf(bdf_filename)
            stdout_buf = StringIO()
            stderr_buf = StringIO()
            with contextlib.redirect_stdout(stdout_buf), contextlib.redirect_stderr(stderr_buf):
                run_bdf('', bdf_filename, punch=True, quiet=True)
            combined = stdout_buf.getvalue() + stderr_buf.getvalue()
            self.assertNotIn('INFO:', combined)
            self.assertNotIn('DEBUG:', combined)

    def test_spline345_verify(self):
        """Verifies SPLINE3, SPLINE4, SPLINE5 implement _verify for xref=False and xref=True without printing."""
        import contextlib

        log = SimpleLogger(level='error')
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_aeros(1.0, 1.0, 1.0)
        model.add_paero1(1)
        model.add_caero1(100, 1, 1, [0., 0., 0.], 1.0, [0., 1., 0.], 1.0,
                         nspan=2, nchord=2)
        model.add_aelist(10, [100, 101, 102, 103])
        model.add_set1(20, [1, 2, 3, 4])

        s3 = model.add_spline3(301, 100, 100, 3, [1, 2], [3, 3], [0.5, 0.5])
        s4 = model.add_spline4(401, 100, 10, 20, 0.0, 'IPS', 'BOTH', 10, 10)
        s5 = model.add_spline5(501, 100, 10, 20, 1.0, 1.0)

        stdout_buf = StringIO()
        with contextlib.redirect_stdout(stdout_buf):
            for spline in (s3, s4, s5):
                spline._verify(xref=False)
            model.cross_reference()
            for spline in (s3, s4, s5):
                spline._verify(xref=True)
        self.assertEqual(stdout_buf.getvalue(), '')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
