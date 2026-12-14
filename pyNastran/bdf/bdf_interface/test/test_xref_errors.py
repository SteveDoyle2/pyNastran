"""
Tests for cross-reference error handling (``cross_reference_obj``).

What is tested
--------------
- strict ``cross_reference`` reports every bad reference in one
  CrossReferenceError (GRID CP, CORD2R RID, CQUAD4 grid, PSHELL MID, CONM2
  grid, 2 SPC1 grids, FORCE grid: exactly 8 ``card:`` blocks), each with
  the file the card came from (main deck or INCLUDE), without
  ``save_file_structure``
- ``safe_cross_reference`` on the same deck never raises, leaves the bad
  references unlinked (``*_ref`` is None), logs a warning, and keeps
  coords with a missing RID out of setup
- ``nxref_errors=0`` raises the original KeyError; ``nxref_errors=2``
  raises a CrossReferenceError once the 3rd error is stored
- after a failed pass, pop_xref_errors still raises; once the deck is fixed
  the next cross_reference passes (old errors are not re-raised)
- a DCONSTR that fails to cross-reference is removed with a warning; two
  bad DCONSTRs under one id are both removed (no IndexError)
- ``add_card_fields`` / ``add_card_lines`` keep the card comment;
  ``add_card`` records ``ifile`` (None for cards added in code)
"""
import os
import tempfile
import unittest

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
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.errors import CrossReferenceError

LOG = SimpleLogger(level='error')

MAIN_DECK = (
    'CEND\n'
    'BEGIN BULK\n'
    'GRID,1,,0.,0.,0.\n'
    'GRID,2,,1.,0.,0.\n'
    'GRID,3,,1.,1.,0.\n'
    'GRID,4,,0.,1.,0.\n'
    'GRID,5,99,0.,1.,0.\n'                      # missing CP
    'CORD2R,7,98,0.,0.,0.,0.,0.,1.\n,1.,0.,0.\n'  # missing RID
    'MAT1,1,1.e7,,0.3\n'
    'PSHELL,1,1,0.1,1\n'
    'PSHELL,2,55,0.1\n'                          # missing MID
    'CQUAD4,10,1,1,2,3,4\n'
    'CONM2,20,88,,1.\n'                          # missing grid
    'SPC1,1,123456,1,88\n'                       # missing grid
    'SPC1,1,123456,89\n'                         # missing grid
    'FORCE,2,66,0,1.,0.,0.,1.\n'                 # missing grid
    "INCLUDE 'tmp_xref_include.blk'\n"
    'ENDDATA\n'
)
INCLUDE_DECK = 'CQUAD4,12,1,1,2,3,77\n'          # missing grid


class TestXrefErrors(unittest.TestCase):
    """strict and safe cross-reference error handling"""

    def setUp(self) -> None:
        self._dirname = tempfile.TemporaryDirectory()
        dirname = self._dirname.name
        self.bdf_filename = os.path.join(dirname, 'tmp_xref.bdf')
        with open(self.bdf_filename, 'w') as bdf_file:
            bdf_file.write(MAIN_DECK)
        with open(os.path.join(dirname, 'tmp_xref_include.blk'), 'w') as include_file:
            include_file.write(INCLUDE_DECK)

    def tearDown(self) -> None:
        self._dirname.cleanup()

    def test_strict_reports_every_error(self) -> None:
        """one CrossReferenceError lists all 8 bad cards with their files"""
        model = read_bdf(self.bdf_filename, xref=False, log=LOG)
        with self.assertRaises(CrossReferenceError) as context:
            model.cross_reference()
        msg = str(context.exception)
        self.assertEqual(msg.count('card:'), 8, msg)
        for text in ('GRID nid=5', 'CORD2R cid=7', 'CQUAD4 eid=12', 'PSHELL pid=2',
                     'CONM2 eid=20', 'nids=[88]', 'nids=[89]', 'FORCE sid=2'):
            self.assertIn(text, msg)
        # the bad CQUAD4 names its INCLUDE (default parser, no save_file_structure)
        include_block = msg.split('CQUAD4 eid=12')[0].rsplit('file=', 1)[1]
        self.assertTrue(include_block.startswith(
            os.path.join(self._dirname.name, 'tmp_xref_include.blk')), include_block)
        self.assertEqual(msg.count(f'file={self.bdf_filename}\n'), 7)

    def test_safe_never_raises(self) -> None:
        """bad references are skipped, logged, and left as None"""
        log, messages = capture_log('warning')
        model = read_bdf(self.bdf_filename, xref=False, log=log)
        model.safe_cross_reference()
        self.assertIsNone(model.properties[2].mid1_ref)
        self.assertIsNone(model.nodes[5].cp_ref)
        self.assertIsNotNone(model.properties[1].mid1_ref)
        self.assertFalse(model.coords[7].is_resolved)
        self.assertTrue(any('coords' in message for message in messages), messages)
        self.assertTrue(any('properties' in message for message in messages), messages)
        self.assertEqual(model.xref_obj._stored_xref_errors, [])

    def test_error_storage_limits(self) -> None:
        """nxref_errors=0 raises the first error itself; 2 raises on the 3rd"""
        model = read_bdf(self.bdf_filename, xref=False, log=LOG)
        model.set_error_storage(nxref_errors=0)
        with self.assertRaises(KeyError):
            model.cross_reference()

        model = read_bdf(self.bdf_filename, xref=False, log=LOG)
        model.set_error_storage(nxref_errors=2)
        with self.assertRaises(CrossReferenceError) as context:
            model.cross_reference()
        self.assertEqual(str(context.exception).count('card:'), 3)

    def test_errors_cleared_per_pass(self) -> None:
        """a fixed deck cross-references cleanly after a failed pass"""
        model = BDF(log=LOG)
        model.add_grid(1, [0., 0., 0.])
        model.add_conrod(10, 1000, [1, 2], A=1.0)
        model.add_mat1(1000, 3.0e7, None, 0.3)
        with self.assertRaises(CrossReferenceError):
            model.cross_reference()
        with self.assertRaises(CrossReferenceError):
            model.pop_xref_errors()
        model.uncross_reference()
        model.add_grid(2, [1., 0., 0.])
        model.cross_reference()
        model.pop_xref_errors()

    def test_bad_dconstrs_removed(self) -> None:
        """two bad DCONSTRs with one id are both removed with a warning"""
        log, messages = capture_log('warning')
        model = BDF(log=log)
        model.add_dconstr(1, 100)
        model.add_dconstr(1, 101)
        model.cross_reference()
        self.assertEqual(model.dconstrs[1], [])
        self.assertEqual(sum('removing DCONSTR' in message for message in messages), 2)

    def test_add_card_comment_and_ifile(self) -> None:
        """comments survive add_card_fields/add_card_lines; ifile is recorded"""
        model = BDF(log=LOG)
        model.add_card_fields(['GRID', 1, None, 0., 0., 0.], 'GRID', comment='fields')
        model.add_card_lines(['GRID,2,,0.,0.,0.'], 'GRID', comment='lines')
        model.add_card(['GRID,3,,0.,0.,0.'], 'GRID', is_list=False)
        self.assertEqual(model.nodes[1].comment, '$fields\n')
        self.assertEqual(model.nodes[2].comment, '$lines\n')
        self.assertIsNone(model.nodes[3].ifile)

        model = read_bdf(self.bdf_filename, xref=False, log=LOG)
        self.assertEqual(model.elements[10].ifile, 0)
        self.assertEqual(model.elements[12].ifile, 1)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
