import os
import unittest
import tempfile
from pathlib import Path
from io import StringIO

from cpylog import SimpleLogger
try:
    from cpylog import capture_log
except ImportError:
    def capture_log(level: str = 'info') -> tuple[SimpleLogger, list[str]]:
        msgs = []
        log = SimpleLogger(level=level,
                           log_func=lambda typ, filename, lineno, msg: msgs.append(msg))
        return log, msgs
import pyNastran
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.bdf_interface.pybdf import BDFInputPy
from pyNastran.bdf.bdf_interface.include_file import (
    split_filename_into_tokens, get_include_filename,
    PurePosixPath, PureWindowsPath,
) # ,_split_to_tokens
from pyNastran.utils import print_bad_path
from pyNastran.bdf.bdf_interface.test.test_case_control_deck import compare_lines

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

ROOT_PATH = Path(pyNastran.__path__[0])
TEST_PATH = ROOT_PATH / 'bdf' / 'test' / 'unit'
MESH_UTILS_PATH = ROOT_PATH / 'bdf' / 'mesh_utils' / 'test'
MODEL_PATH = ROOT_PATH / '..' / 'models'


class TestReadWriteFiles(unittest.TestCase):
    def test_read_include_dir_upper_lower_upper(self):
        """
        paths should be able to go down or up the file
        chain relative to the local deck
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = os.path.join(TEST_PATH, 'include_dir2', 'level2', 'file1.bdf')
        model = read_bdf(bdf_filename, log=log)
        assert len(model.nodes) == 5, model.nodes

    def test_read_include_dir_2_files(self):
        """tests a model that will write to multiple files"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(log=log, debug=False)
        bdf_filename = TEST_PATH / 'test_include2.bdf'
        #print(bdf_filename)
        model = read_bdf(
            bdf_filename, xref=True, punch=False,
            save_file_structure=True, log=log)

        all_lines, ilines = model.include_zip(bdf_filename, encoding=None)
        #for (ifile, iline), line in zip(ilines, all_lines):
            #print(ifile, iline, line.rstrip())
        #print(ilines)

        out_filenames = {}
        for filename in model.active_filenames:
            dirname = os.path.dirname(filename)
            basename = os.path.basename(filename)
            filename2 = os.path.join(dirname, 'out_' + basename)
            abs_path = os.path.abspath(filename)
            out_filenames[abs_path] = filename2

        model.write_bdfs(out_filenames, encoding=None,
                         size=8, is_double=False,
                         enddata=None, close=True, relative_dirname='')
        #read_bdf('out_test_include2.bdf')

        model.write_bdfs(out_filenames, encoding=None,
                         size=8, is_double=False,
                         enddata=None, close=True, relative_dirname=None)
        #read_bdf('out_test_include2.bdf')

        out_filenames2 = {abs_path : filename2}
        model.write_bdfs(out_filenames2, encoding=None,
                         size=8, is_double=False,
                         enddata=None, close=True)
        #read_bdf('out_test_include2.bdf')
        #os.remove('out_test_include2.bdf')


    def test_isat_fast(self):
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = MODEL_PATH / 'iSat' / 'iSat_launch_100Hz.dat'
        model = BDF(log=log, debug=False)

        model._parse = False
        skip_cards = ['CQUAD4', 'CBAR', 'GRID']
        model.disable_cards(skip_cards)
        # elif read_cards:
        #     model.enable_cards(read_cards)
        model.read_bdf(bdf_filename)
        assert len(model.elements) == 161, len(model.elements)

    def test_solid_bending_fast(self):
        #from pyNastran.bdf.mesh_utils.remove_cards import
        bdf_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.bdf'

    def test_isat_files(self):
        """read/writes the isat model with the file structure"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = MODEL_PATH / 'iSat' / 'iSat_launch_100Hz.dat'
        model = read_bdf(bdf_filename, validate=True, xref=False, punch=False,
                         save_file_structure=True, skip_cards=None, read_cards=None,
                         encoding=None, log=log, debug=False, mode='msc')
        assert len(model.include_filenames) == 1, len(model.include_filenames)
        assert len(model.include_filenames[0]) == 2, len(model.include_filenames[0])

        out_filenames = {}
        out_filenames2 = {}
        for i, fname in enumerate(model.active_filenames):
            dirname = os.path.dirname(fname)
            basename = os.path.basename(fname)
            out_filenames[fname] = os.path.join(dirname, 'out_' + basename)
            if 'antenna_pressure' not in fname:
                out_filenames2[fname] = os.path.join(dirname, 'out2_' + basename)

        all_lines, ilines = model.include_zip(bdf_filename, encoding=None)

        assert len(model.include_filenames) == 1, len(model.include_filenames)
        assert len(model.include_filenames[0]) == 2, len(model.include_filenames[0])
        model.log.debug('saving model')
        model.write_bdfs(out_filenames, relative_dirname='')

        model.log.debug('saving new model')
        model.write_bdfs(out_filenames2, relative_dirname='')

        try:
            bdf_filename = os.path.abspath(bdf_filename)
            read_bdf(out_filenames[bdf_filename])
            read_bdf(out_filenames2[bdf_filename])
        finally:
            for fname in out_filenames.values():
                if os.path.exists(fname):
                    os.remove(fname)
            for fname in out_filenames2.values():
                if os.path.exists(fname):
                    os.remove(fname)

class TestReadWrite(unittest.TestCase):
    """various BDF I/O tests"""

    def test_write_1(self):
        """
        Tests 1 read method and various write methods
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')

        bdf_name = MESH_UTILS_PATH / 'test_mass.dat'
        model = read_bdf(bdf_name, log=log)
        model.write_bdf(MESH_UTILS_PATH / 'test_mass1a.out', size=8)
        model.write_bdf(MESH_UTILS_PATH / 'test_mass2a.out', size=8)
        msg = model.get_bdf_stats(return_type='list')
        str('\n'.join(msg))

        model.write_bdf(MESH_UTILS_PATH / 'test_mass1b.out', size=8, interspersed=False)
        model.write_bdf(MESH_UTILS_PATH / 'test_mass2b.out', size=8, interspersed=True)
        model.write_bdf(MESH_UTILS_PATH / 'test_mass3b.out', size=8, interspersed=False, is_csv=True)
        model.write_bdf(MESH_UTILS_PATH / 'test_mass4b.out', size=16, interspersed=False, is_csv=True)
        os.remove(MESH_UTILS_PATH / 'test_mass1a.out')
        os.remove(MESH_UTILS_PATH / 'test_mass2a.out')
        os.remove(os.path.join(MESH_UTILS_PATH, 'test_mass1b.out'))
        os.remove(os.path.join(MESH_UTILS_PATH, 'test_mass2b.out'))
        os.remove(os.path.join(MESH_UTILS_PATH, 'test_mass3b.out'))
        os.remove(os.path.join(MESH_UTILS_PATH, 'test_mass4b.out'))

    def test_punch_1(self):
        """Tests punch file reading"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(log=log, debug=False)
        bdf_name = os.path.join(TEST_PATH, 'include_dir', 'include_alt.inc')
        model.read_bdf(bdf_name, xref=False, punch=True)

        model2 = BDF(log=log, debug=False)
        #bdf_name = os.path.join(TEST_PATH, 'include_dir', 'include.inc')
        model2.read_bdf(bdf_name, xref=False, punch=True)

    def test_read_include_dir_1(self):
        """Tests various read methods using various include files"""
        # fails correctly
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = TEST_PATH / 'test_include.bdf'
        model = read_bdf(bdf_filename, xref=True, punch=False, log=log)
        #self.assertRaises(IOError, model.read_bdf, bdf_name, xref=True, punch=False)

        # passes
        #full_path = os.path.join(TEST_PATH, 'include_dir')
        bdf_filename = TEST_PATH / 'test_include.bdf'
        model2 = read_bdf(bdf_filename, xref=True, punch=False, log=log)

    def test_read_include_dir_2(self):
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = TEST_PATH / 'test_include2.bdf'
        model = read_bdf(bdf_filename, xref=True, punch=False, log=log)
        #model.write_bdf('junk.bdf')

    def test_enddata_1(self):
        """There is an ENDDATA is in the baseline BDF, so None -> ENDDATA"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')

        bdf_filename = TEST_PATH / 'test_include.bdf'
        model2 = read_bdf(bdf_filename, xref=True, punch=False, log=log)

        cases = [
            ('enddata1.bdf', True, None),
            ('enddata2.bdf', True, True),
            ('enddata3.bdf', False, False),
        ]
        for out_filename, is_enddata, write_flag in cases:
            out_filename = os.path.join(TEST_PATH, out_filename)
            bdf_filename_out = out_filename + '.out'
            model2.write_bdf(
                out_filename=bdf_filename_out,
                interspersed=True, size=8,
                is_double=False, enddata=write_flag)

            with open(bdf_filename_out, 'r') as bdf_file:
                data = bdf_file.read()

            if is_enddata:
                self.assertTrue('ENDDATA' in data)
            else:
                self.assertFalse('ENDDATA' in data)
            os.remove(bdf_filename_out)

    def test_enddata_2(self):
        """
        There is no ENDDATA is in the baseline BDF, so None -> no ENDDATA
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_name = MESH_UTILS_PATH / 'test_mass.dat'
        model2 = read_bdf(bdf_name, xref=True, punch=False, log=log)

        cases = [
            ('test_mass1.dat', False, None),
            ('test_mass2.dat', True, True),
            ('test_mass3.dat', False, False)
        ]
        for out_filename, is_enddata, write_flag in cases:
            model2.write_bdf(out_filename=out_filename, interspersed=True, size=8,
                             is_double=False, enddata=write_flag)

            with open(out_filename, 'r') as bdf_file:
                data = bdf_file.read()

            msg = 'outfilename=%r expected=%r write_flag=%s card_count=%r' % (
                out_filename, is_enddata, write_flag, model2.card_count.keys())
            if is_enddata:
                self.assertTrue('ENDDATA' in data, msg)
            else:
                self.assertFalse('ENDDATA' in data, msg)
            os.remove(out_filename)

    def test_add_card_skip(self):
        """tests that a fake card 'JUNK' is skipped"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(log=log, debug=False)

        card_name = 'JUNK'
        card_lines1 = ['JUNK', 1, 2, 3]
        card_lines2 = ['JUNK,a,b,c']
        model.add_card(card_lines1, card_name)
        model.add_card(card_lines2, card_name, comment='', is_list=False,
                       has_none=True)
        bdf_file = StringIO()
        model.write_bdf(bdf_file, close=False)
        msg = bdf_file.getvalue()
        bdf_file.close()
        assert 'JUNK           1       2       3' in msg, msg
        assert 'JUNK           a       b       c' in msg, msg

    def test_reject_card_location(self):
        """
        Tests that a short rejected card reports its source file and line

        Tests:
         - a bad 'B' card inside an INCLUDE'd file is still rejected
         - the error message lists the INCLUDE'd filename (not main.bdf)
         - the error message lists the 1-based line number (line=3)
        Tolerances: exact string matching
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(log=log, debug=False)
        errors: list[str] = []
        model.log.error = errors.append

        with tempfile.TemporaryDirectory() as dirname:
            main_filename = os.path.join(dirname, 'main.bdf')
            include_filename = os.path.join(dirname, 'inc.blk')
            with open(main_filename, 'w') as bdf_file:
                bdf_file.write('CEND\nBEGIN BULK\nGRID,1\nINCLUDE inc.blk\nENDDATA\n')
            with open(include_filename, 'w') as bdf_file:
                bdf_file.write('$ comment\nGRID,2\nB\n')
            model.read_bdf(main_filename, validate=False, xref=False)

        assert len(model.reject_lines) == 1, model.reject_lines
        msgs = [msg for msg in errors if "card_name='B'" in msg]
        assert len(msgs) == 1, errors
        msg = msgs[0]
        assert f'file={include_filename!r}' in msg, msg
        assert 'line=3' in msg, msg

    def test_add_card_fail(self):
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        model = BDF(log=log, debug=False)
        card_lines1 = ['GRID', 1, 'a', 'b', 'c']
        card_lines2 = ['GRID', 1, 'd', 'e', 'f']
        with self.assertRaises(SyntaxError):
            model.add_card(card_lines1, 'GRID')

        model.set_error_storage(nparse_errors=100, stop_on_parsing_error=True,
                                nxref_errors=100,
                                stop_on_xref_error=True)

        card_lines3 = ['GMSPC', 1, 'd', 'e', 'f']
        model.add_card(card_lines3, 'GMSPC')

        card_lines4 = ['GRDSET', 1, 'd2', 'e2', 'f2']
        model.add_card(card_lines4, 'GRDSET')

    def test_stringio_parse_error_no_index_error(self):
        """save_traceback_file should not raise IndexError when active_filenames is empty."""
        log = SimpleLogger(level='warning', encoding='utf-8')
        model = BDF(log=log, debug=False)
        bdf_text = 'MDLPRM,HDF5,1ss\nENDDATA\n'
        with self.assertRaises(SyntaxError):
            model.read_bdf(StringIO(bdf_text), punch=True, encoding='utf-8')

    def test_include_end(self):
        """tests multiple levels of includes"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        with open('include_end_a.bdf', 'w') as bdf_file:
            bdf_file.write('CEND\n')
            bdf_file.write('BEGIN BULK\n')
            bdf_file.write('GRID,1,,1.0\n')
            bdf_file.write("INCLUDE 'include_end_b.bdf'\n\n")

        with open('include_end_b.bdf', 'w') as bdf_file:
            bdf_file.write('GRID,2,,2.0\n')
            bdf_file.write("INCLUDE 'include_end_c.bdf'\n\n")

        with open('include_end_c.bdf', 'w') as bdf_file:
            bdf_file.write('GRID,3,,3.0\n\n')
            bdf_file.write("ENDDATA\n")

        model =read_bdf('include_end_a.bdf', log=log)
        model.write_bdf('include_end_a.out.bdf')

        self.assertEqual(len(model.nodes), 3)
        self.assertEqual(model.nnodes, 3, 'nnodes=%s' % model.nnodes)

        model = BDF(log=log, debug=False)
        lines, ilines = model.include_zip(bdf_filename='include_end_a.bdf', encoding=None)
        assert len(lines) == 11, len(lines)

        os.remove('include_end_a.bdf')
        os.remove('include_end_b.bdf')
        os.remove('include_end_c.bdf')
        os.remove('include_end_a.out.bdf')

    def test_include_end_02(self):
        """tests multiple levels of includes"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        with open('include_02_a.bdf', 'w') as bdf_file:
            bdf_file.write('CEND\n')
            bdf_file.write('BEGIN BULK\n')
            bdf_file.write('GRID,1,,1.0\n')
            bdf_file.write("INCLUDE 'include_02_b.bdf'\n\n")
            bdf_file.write('GRID,4,,4.0\n')

        with open('include_02_b.bdf', 'w') as bdf_file:
            bdf_file.write('GRID,2,,2.0\n')
            bdf_file.write("INCLUDE 'include_02_c.bdf'\n\n")
            bdf_file.write('GRID,5,,5.0\n')

        with open('include_02_c.bdf', 'w') as bdf_file:
            bdf_file.write('GRID,3,,3.0\n\n')

        model = read_bdf('include_02_a.bdf', log=log)
        model.write_bdf('include_02_a.out.bdf')

        os.remove('include_02_a.bdf')
        os.remove('include_02_b.bdf')
        os.remove('include_02_c.bdf')
        os.remove('include_02_a.out.bdf')
        self.assertEqual(len(model.nodes), 5)
        self.assertEqual(model.nnodes, 5, 'nnodes=%s' % model.nnodes)

    def test_include_03(self):
        """tests executive/case control includes"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        with open('include_03_a.bdf', 'w') as bdf_file:
            bdf_file.write("INCLUDE 'include_03_executive_control.inc'\n\n")
            bdf_file.write('CEND\n')
            bdf_file.write("INCLUDE 'include_03_case_control.inc'\n\n")
            bdf_file.write('BEGIN BULK\n')
            bdf_file.write('GRID,1,,1.0\n')
            bdf_file.write("INCLUDE 'include_03_b.bdf'\n\n")
            bdf_file.write('GRID,4,,4.0\n')

        with open('include_03_executive_control.inc', 'w') as bdf_file:
            bdf_file.write('SOL = 103\n')

        with open('include_03_case_control.inc', 'w') as bdf_file:
            bdf_file.write('DISP = ALL\n')

        with open('include_03_b.bdf', 'w') as bdf_file:
            bdf_file.write('GRID,2,,2.0\n')
            bdf_file.write("INCLUDE 'include_03_c.bdf'\n\n")
            bdf_file.write('GRID,5,,5.0\n')

        with open('include_03_c.bdf', 'w') as bdf_file:
            bdf_file.write('GRID,3,,3.0\n\n')

        model = read_bdf('include_03_a.bdf', log=log)
        model.write_bdf('include_03_a.out.bdf')

        os.remove('include_03_a.bdf')
        os.remove('include_03_b.bdf')
        os.remove('include_03_c.bdf')
        os.remove('include_03_executive_control.inc')
        os.remove('include_03_case_control.inc')

        os.remove('include_03_a.out.bdf')
        self.assertEqual(len(model.nodes), 5)
        self.assertEqual(model.nnodes, 5, 'nnodes=%s' % model.nnodes)

    def test_include_04(self):
        """tests pyNastran: punch=True with includes"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        with open('include4.bdf', 'w') as bdf_file:
            bdf_file.write('$ pyNastran: punch=True\n')
            bdf_file.write('$ pyNastran: dumplines=True\n')
            bdf_file.write("INCLUDE 'include4b.inc'\n\n")

        with open('include4b.inc', 'w') as bdf_file:
            bdf_file.write('$ GRID comment\n')
            bdf_file.write('GRID,2,,2.0\n')

        model = read_bdf('include4.bdf', log=log)
        model.write_bdf('include4.out.bdf')

        os.remove('include4.out.bdf')
        os.remove('include4b.inc')
        os.remove('include4.bdf')
        #os.remove('include4.inc')
        # os.remove('c.bdf')
        # os.remove('executive_control.inc')
        # os.remove('case_control.inc')

        self.assertEqual(len(model.nodes), 1)
        self.assertEqual(model.nnodes, 1, 'nnodes=%s' % model.nnodes)

    def test_include_05(self):
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        with open('include_05.bdf', 'w') as bdf_file:
            bdf_file.write('$ pyNastran: punch=True\n')
            bdf_file.write('$ pyNastran: dumplines=True\n')
            bdf_file.write("INCLUDE 'include_05b.inc'\n\n")

        with open('include_05b.inc', 'w') as bdf_file:
            bdf_file.write('ECHOON\n')
            bdf_file.write('$ GRID comment\n')
            bdf_file.write('GRID,2,,2.0\n')
            bdf_file.write('ECHOOFF\n')
            bdf_file.write('GRID,3,,3.0\n')
            bdf_file.write('grid,4,,4.0\n')
            bdf_file.write('grid ,5,,5.0\n')

        model = read_bdf('include_05.bdf', log=log)
        assert model.echo is False, model.echo
        #model.write_bdf('include5.out.bdf')

        self.assertEqual(len(model.nodes), 4)
        self.assertEqual(model.nnodes, 4, 'nnodes=%s' % model.nnodes)

        model2 = read_bdf(bdf_filename='include_05.bdf', xref=True, punch=False,
                          log=log, encoding=None)
        self.assertEqual(len(model2.nodes), 4)
        self.assertEqual(model2.nnodes, 4, 'nnodes=%s' % model.nnodes)
        os.remove('include_05.bdf')
        #os.remove('include_05.out.bdf')
        os.remove('include_05b.inc')
        os.remove('pyNastran_dump.bdf')


    def test_encoding_write(self):
        """tests encodings in BDF header"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = TEST_PATH / 'encoding_write.bdf'
        mesh = BDF(log=log, debug=False)
        mesh.add_card(['GRID', 100000, 0, 43.91715, -29., .8712984], 'GRID')
        mesh.write_bdf(bdf_filename)
        lines_expected = [
            '$pyNastran: version=msc',
            '$pyNastran: punch=True',
            '$pyNastran: encoding=utf-8\n',
            '$NODES',
            'GRID      100000        43.91715    -29..8712984',
        ]
        with open(bdf_filename, 'r', encoding='ascii') as bdf_file:
            lines = bdf_file.readlines()
            compare_lines(self, lines, lines_expected, has_endline=False)


    def test_encoding_read_header(self):
        """read_bdf(encoding='latin1') reads non-utf-8 comment bytes.

        Tested: a comment with 0x91/0x92 (Word quotes) and 0x81 (undefined in
        cp1252, invalid in utf-8, so the platform default fails on Windows and
        Linux):
        - read_bdf(encoding='latin1'): the GRID is read
        - the header parse with encoding='utf-8' does not raise: the flag
          before the bad line is parsed (punch=True), the bad line is logged
          once as a warning, and the header read stops there
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        comment = b"$ ALTER \x91IF (DDRMM >=-1)\x92 \x81\n"
        with tempfile.TemporaryDirectory() as tmp:
            bdf_filename = Path(tmp) / 'latin1.bdf'
            bdf_filename.write_bytes(
                comment + b"CEND\nBEGIN BULK\nGRID,1,,1.0,2.0,3.0\nENDDATA\n")
            model = read_bdf(bdf_filename, xref=False, encoding='latin1', log=log)
            self.assertEqual(list(model.nodes), [1])

            # Auto fallback when encoding is None: should automatically decode without error
            model_auto = read_bdf(bdf_filename, xref=False, encoding=None, log=log)
            self.assertEqual(list(model_auto.nodes), [1])
            self.assertEqual(model_auto._encoding, 'latin1')

            bdf_filename.write_bytes(
                b"$pyNastran: punch=True\n" + comment +
                b"$pyNastran: dumplines=True\nGRID,1,,1.0,2.0,3.0\n")
            log2, msgs = capture_log(level='warning')
            model = BDF(log=log2)
            model._encoding = 'utf-8'
            model.punch = False
            model._parse_primary_file_header(bdf_filename)
        self.assertTrue(model.punch)
        self.assertFalse(model.dumplines)  # after the bad (non-flag) line
        self.assertEqual(len(msgs), 1, msgs)
        self.assertIn('line 2', msgs[0])

    def test_include_stop(self):
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        with open('include_stop_a.bdf', 'w') as bdf_file:
            bdf_file.write('CEND\n')
            bdf_file.write('BEGIN BULK\n')
            bdf_file.write("INCLUDE 'include_stop_b.bdf'\n\n")
            bdf_file.write('GRID,1,,1.0\n')

        model = BDF(log=log)
        with self.assertRaises(IOError):
            model.read_bdf(
                bdf_filename='include_stop_a.bdf', xref=True, punch=False,
                read_includes=True, encoding=None)
        with self.assertRaises(IOError):
            read_bdf(bdf_filename='include_stop_a.bdf', xref=True, punch=False,
                     encoding=None, log=log)
        model.read_bdf(
            bdf_filename='include_stop_a.bdf', xref=True, punch=False,
            read_includes=False, encoding=None)
        model.write_bdf('include_stop_out.bdf')
        os.remove('include_stop_a.bdf')
        os.remove('include_stop_out.bdf')
        #os.remove('pyNastran_crash.bdf')

    def test_read_bad_01(self):
        """tests you can't read the same file twice"""
        read_includes = True
        dumplines = False
        encoding = 'ascii'
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        model = BDFInputPy(read_includes, dumplines, encoding,
                           log=log, debug=False)
        model.active_filenames = ['fake.file']
        with self.assertRaises(IOError):
            model._open_file('fake.file')

    def test_read_bad_02_bulk_only(self):
        """tests when users don't add punch=True to read_bdf(...)"""
        lines = [
            'GRID     1000177       0      1.      0.      0.       0\n',
            'GRID     1000178       0      0.      1.      0.       0\n',
            'GRID     1000186       0      0.      0.      1.       0\n',
            'GRID     1000187       0      1.      1.      1.       0\n',
            'GRID    15000014       0      2.      1.      1.       0\n',
            'RBE2    1500002215000014  123456 1000177 1000178 1000186 1000187\n',
        ]
        bdf_filename = TEST_PATH / 'xref_test.bdf'
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        with open(bdf_filename, 'w') as bdf_file:
            bdf_file.writelines(lines)

        model_old = BDF(log=log, mode='msc', debug=False)
        model_old.use_new_deck_parser = False
        with self.assertRaises(RuntimeError):
            model_old.read_bdf(bdf_filename, validate=False, xref=False,
                               punch=False, encoding=None)

        model_new = BDF(log=log, mode='msc', debug=False)
        model_new.read_bdf(bdf_filename, validate=False, xref=False,
                           punch=None, encoding=None)
        os.remove(bdf_filename)

    def test_disable_cards(self):
        """tests disabling cards"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.bdf'
        model = read_bdf(bdf_filename, skip_cards=['CTETRA'], log=log)
        assert len(model.elements) == 0, len(model.elements)

    def test_solid_shell_bar_buckling(self):
        bdf_filename = MODEL_PATH / 'sol_101_elements' / 'buckling_solid_shell_bar.bdf'
        bdf_filename2 = MODEL_PATH / 'sol_101_elements' / 'buckling_solid_shell_bar2.bdf'
        model = read_bdf(bdf_filename, debug=False)
        model.write_bdf(bdf_filename2)

        model2 = read_bdf(bdf_filename2, debug=False)
        #print(model2.get_bdf_stats())

        eigb = model2.methods[42]
        assert eigb.comment == '$ this is a preload buckling case\n', 'comment=%r\n%s' % (eigb.comment, str(eigb))
        os.remove(bdf_filename2)

    def test_paths(self):
        """tests parsing paths"""
        include_dir = ''
        filename = 'model.bdf'
        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=True)
        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=True, debug=False)
        assert filename_out == PureWindowsPath('model.bdf'), 'filename_out=%r windows' % filename_out

        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=False)
        assert filename_out == PurePosixPath('model.bdf'), 'filename_out=%r linux/mac' % filename_out
        #-----------------------------------------------------------------------

        include_dir = 'dir'
        filename = 'model.bdf'
        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=True)
        assert filename_out == PureWindowsPath('dir/model.bdf'), 'filename_out=%r windows' % filename_out

        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=False)
        assert filename_out == PurePosixPath('dir/model.bdf'), 'filename_out=%r linux/mac' % filename_out
        #-----------------------------------------------------------------------
        include_dir = 'dir1'
        filename = 'dir2/model.bdf'
        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=True)
        assert filename_out == PureWindowsPath('dir1', 'dir2', 'model.bdf'), 'filename_out=%r windows' % filename_out

        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=False)
        assert filename_out == PurePosixPath('dir1', 'dir2', 'model.bdf'), 'filename_out=%r linux/mac' % filename_out
        #-----------------------------------------------------------------------
        include_dir = 'dir1/'
        filename = '/dir2/model.bdf'
        with self.assertRaises(SyntaxError):
            filename_out = split_filename_into_tokens(include_dir, filename, is_windows=True)
        #assert filename_out == PureWindowsPath('dir1', 'dir2', 'model.bdf'), 'filename_out=%r windows' % filename_out

        #with self.assertRaises(SyntaxError):
        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=False)
        assert filename_out == PurePosixPath('/dir2', 'model.bdf'), 'filename_out=%r linux/mac' % filename_out

        #-----------------------------------------------------------------------
        include_dir = ''
        filename = 'C:/dir2/model.bdf'
        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=True)
        assert filename_out == PureWindowsPath('C:/dir2/model.bdf'), 'filename_out=%r linux/mac' % filename_out

        with self.assertRaises(SyntaxError):
            filename_out = split_filename_into_tokens(include_dir, filename, is_windows=False)
        #assert filename_out == PurePosixPath('C:', 'dir2', 'model.bdf'), 'filename_out=%r linux/mac' % filename_out

        #-----------------------------------------------------------------------
        include_dir = ''
        filename = '/dir2/model.bdf'
        with self.assertRaises(SyntaxError):
            filename_out = split_filename_into_tokens(include_dir, filename, is_windows=True)
        #assert filename_out == PureWindowsPath('dir2', 'model.bdf'), 'filename_out=%r linux/mac' % filename_out

        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=False)
        assert filename_out == PurePosixPath('/dir2', 'model.bdf'), 'filename_out=%r linux/mac' % filename_out
        #-----------------------------------------------------------------------
        include_dir = ''
        filename = '\\\\nas\\dir2\\model.bdf'
        filename_out = split_filename_into_tokens(include_dir, filename, is_windows=True)
        assert filename_out == PureWindowsPath('\\\\nas\\dir2\\model.bdf'), 'filename_out=%r linux/mac' % filename_out

        with self.assertRaises(SyntaxError):
            filename_out = split_filename_into_tokens(include_dir, filename, is_windows=False)
        #assert filename_out == PurePosixPath('\\\\nas\\dir2\\model.bdf'), 'filename_out=%r linux/mac' % filename_out
        #-----------------------------------------------------------------------

    def test_paths_sat(self):
        """runs through the various satellite includes on windows and linux"""
        log = SimpleLogger(level=LOG_LEVEL)
        sat_path = (MODEL_PATH / 'Satellite_V02').absolute()
        paths = {
            'Satellite_V02_base': sat_path,
            'Satellite_V02_BULK': sat_path / 'BULK',
            'Satellite_V02_bddm': sat_path / 'BULK' / 'MATERIAUX',
            'Satellite_V02_INCLUDE': sat_path / 'INCLUDE',
        }
        set_path_keys(paths)
        pths = [
            "INCLUDE 'Satellite_V02_bddm:Satellite_V02_Materiaux.blk'",
            "INCLUDE 'Satellite_V02_BULK:CONM2/Satellite_V02_CONM2.blk'",
            "INCLUDE 'Satellite_V02_BULK:RBE2/Satellite_V02_RBE2.blk'",
            "INCLUDE 'Satellite_V02_BULK:TUBE/Satellite_V02_TubeCentral.blk'",
            "INCLUDE 'Satellite_V02_BULK:TUBE/Satellite_V02_Barre_TubeCentral.blk'",
            "INCLUDE 'Satellite_V02_INCLUDE:Satellite_V02_Panneau_Etoile.dat'",
            "INCLUDE 'Satellite_V02_BULK:ETOILE/Satellite_V02_Barre_Panneau_Etoile.blk'",
            "INCLUDE 'Satellite_V02_BULK:TOP/Satellite_V02_Panneau_PZ.blk'",
            "INCLUDE 'Satellite_V02_BULK:TOP/Satellite_V02_Barre_Panneau_PZ.blk'",
            "INCLUDE 'Satellite_V02_BULK:BOTTOM/Satellite_V02_Panneau_MZ.blk'",
            "INCLUDE 'Satellite_V02_INCLUDE:Satellite_V02_Tube_Cone.dat'",
            "INCLUDE 'Satellite_V02_BULK:COORDS/satellite_V02_Coord.blk'",
            "INCLUDE 'Satellite_V02_INCLUDE:Satellite_V02_Panneau_Externe.dat'",
        ]
        for pth in pths:
            print('-'*60)
            pth2 = get_include_filename(
                log, [pth], include_dirs='', replace_includes={},
                is_windows=True, debug=False)
            #if not os.path.exists(pth2):
                #msg = 'Invalid Path\nold:  %r\nnew:  %r' % (pth, pth2)
                #msg += print_bad_path(pth2)
                #raise RuntimeError(msg)
            #print('pth1 =', pth2)

            #print('-'*60)
            pth2 = get_include_filename(
                log, [pth], include_dirs='', replace_includes={},
                is_windows=False, debug=False)
            #print('pth2 =', pth2, '\n')
        #filename_tokens = _split_to_tokens(r'\\nas3\dir1\dir2', is_windows=True)

        #Satellite_V02_base = M:\ACA\Satellite_V02
        #Satellite_V02_bddm = M:\ACA\Satellite_V02/BULK/MATERIAUX
        #Satellite_V02_BULK = M:\ACA\Satellite_V02/INCLUDE
        #Satellite_V02_INCLUDE = M:\ACA\Satellite_V02/BULK
        #split_filename_into_tokens

    def test_paths_sat_02_relative_path(self):
        """the satellite model should work"""
        sat_path = (MODEL_PATH / 'Satellite_V02').absolute()
        paths = {
            'Satellite_V02_base': sat_path,
            'Satellite_V02_BULK': sat_path / 'BULK',
            'Satellite_V02_bddm': sat_path / 'BULK' / 'MATERIAUX',
            'Satellite_V02_INCLUDE': sat_path / 'INCLUDE',
        }
        set_path_keys(paths)
        bdf_filename = sat_path / 'JOBS' / 'QS' / 'relative_path.bdf'
        reader = BDFInputPy(
            read_includes=True, dumplines=False, encoding='ascii',
            debug=False)
        reader.use_new_parser = True
        reader.get_lines(bdf_filename)
        read_bdf(bdf_filename, debug=False)

    def test_paths_sat_02_environment_variables(self):
        """the satellite model should work"""
        sat_path = (MODEL_PATH / 'Satellite_V02').absolute()
        paths = {
            'Satellite_V02_base': sat_path,
            'Satellite_V02_BULK': sat_path / 'BULK',
            'Satellite_V02_bddm': sat_path / 'BULK' / 'MATERIAUX',
            'Satellite_V02_INCLUDE': sat_path / 'INCLUDE',
        }
        set_path_keys(paths)
        bdf_filename = sat_path / 'JOBS' / 'QS' / 'environment_vars.bdf'
        reader = BDFInputPy(
            read_includes=True, dumplines=False, encoding='ascii',
            debug=False)
        reader.use_new_parser = True
        reader.get_lines(bdf_filename)
        read_bdf(bdf_filename, debug=False)

    def test_two_envs(self):
        """fails for two environment variables"""
        log = SimpleLogger(level=LOG_LEVEL)
        sat_path = (MODEL_PATH / 'Satellite_V02').absolute()
        paths = {
            'Satellite_V02_base': sat_path,
            #'Satellite_V02_BULK': sat_path / 'BULK',
            'Satellite_V02_bddm': sat_path / 'BULK' / 'MATERIAUX',
            #'Satellite_V02_INCLUDE': sat_path / 'INCLUDE',
        }
        set_path_keys(paths)
        pth = "INCLUDE 'Satellite_V02_base:Satellite_V02_bddm:Satellite_V02_Materiaux.blk'"
        with self.assertRaises(SyntaxError):
            pth2 = get_include_filename(log, [pth], include_dirs=r'C:\dir\dir2', replace_includes={}, is_windows=True)
        with self.assertRaises(SyntaxError):
            pth2 = get_include_filename(log, [pth], include_dirs=r'C:\dir\dir2', replace_includes={}, is_windows=False)

        #print('Path:\nold:  %r\nnew:  %r' % (pth, pth2))

    def test_dollar_envs(self):
        """tests sane environment variables"""
        log = None
        sat_path = (MODEL_PATH / 'Satellite_V02').absolute()
        paths = {
            'Satellite_V02_base': sat_path,
            #'Satellite_V02_BULK': sat_path / 'BULK',
            'Satellite_V02_bddm': sat_path / 'BULK' / 'MATERIAUX',
            #'Satellite_V02_INCLUDE': sat_path / 'INCLUDE',
        }
        set_path_keys(paths)

        pth = "INCLUDE '%Satellite_V02_bddm%:Satellite_V02_Materiaux.blk'"
        pth2 = get_include_filename(
            log, [pth], include_dirs='', replace_includes={},
            is_windows=True, debug=False)
        #print(pth2)

        #pth = "INCLUDE '$Satellite_V02_bddm:Satellite_V02_Materiaux.blk'"
        #pth2 = get_include_filename(log, [pth], include_dir='', is_windows=False)
        #print(pth2)

    def test_system_control_parsing(self):
        """tests parsing of system cells and DMAP alters without crashing"""
        from pyNastran.bdf.bdf_interface.utils import parse_system_control_lines
        bdf_text = (
            "INIT MASTER(S)\n"
            "NASTRAN SYSTEM(187)='cat', SYSTEM(1)=53, SYSTEM(3)=4.0 $ inline comment\n"
            "NASTRAN SYSTEM(442)=-1,\n"
            "        PARALLEL=8, FEMAO=YES\n"
            "ASSIGN OUTPUT4='kt.op4', UNIT=25, UNFORMATTED\n"
            "SOL 145\n"
            "COMPILE FLUTTER,SOUIN=MSCSOU,LIST,NOREF\n"
            "ALTER 'DO WHILE ( FLOOP>=0 )' $\n"
            "MATPRN MHH,BHH,KHH// $\n"
            "ENDALTER\n"
            "MALTER 'MALTER:(KGG, BGG)' $\n"
            "OUTPUT2 KGG//-3/-12/KGG// $\n"
            "CEND\n"
            "BEGIN BULK\n"
            "GRID,1,,0.,0.,0.\n"
            "ENDDATA\n"
        )
        model = BDF(debug=False)
        model.read_bdf(StringIO(bdf_text), xref=False)

        self.assertEqual(model.system_codes, {
            187: 'cat',
            1: 53,
            3: 4.0,
            442: -1,
            'PARALLEL': 8,
            'FEMAO': 'YES',
        })
        self.assertIn('FLUTTER', model.system_dmap)
        self.assertEqual(len(model.system_dmap['FLUTTER']), 4)
        self.assertIn('MALTER:(KGG, BGG)', model.system_dmap)
        self.assertEqual(len(model.system_dmap['MALTER:(KGG, BGG)']), 2)

        # verify get_bdf_stats works and default writing is preserved
        stats = model.get_bdf_stats(return_type='string')
        self.assertIsInstance(stats, str)
        out = StringIO()
        model.write_bdf(out, close=False)
        written = out.getvalue()
        self.assertIn("NASTRAN SYSTEM(187)='cat'", written)
        self.assertIn("COMPILE FLUTTER,SOUIN=MSCSOU,LIST,NOREF", written)
        self.assertIn("ENDALTER", written)

        # malformed / garbage inputs must never crash
        codes, dmap = parse_system_control_lines(
            ["NASTRAN === ???", "NASTRAN SYSTEM(bad)=1, SYSTEM(2)=unterminated'", None, 123],
            ["COMPILE", "ALTER", "ENDALTER", "MALTER ''", "CEND"],
        )
        self.assertIsInstance(codes, dict)
        self.assertIsInstance(dmap, dict)

    def test_system_cell_alias_conflict_and_fms_exec_parsing(self):
        """tests alias conflict errors, ASSIGN, GEOMCHECK, DIAG, RESTART, and DMAP I/O"""
        from pyNastran.bdf.bdf_interface.utils import (
            parse_system_control_lines, parse_fms_and_exec_control, parse_dmap_io_statements,
        )
        # Specifying both SYSTEM(270) and QUARTICDLM (in either order) must raise ValueError
        with self.assertRaises(ValueError):
            parse_system_control_lines([
                "NASTRAN SYSTEM(270)=1",
                "NASTRAN QUARTICDLM=0",
            ])
        with self.assertRaises(ValueError):
            parse_system_control_lines([
                "NASTRAN QUARTICDLM=1",
                "NASTRAN SYSTEM(270)=0",
            ])
        with self.assertRaises(ValueError):
            parse_system_control_lines(["NASTRAN,PARALLEL=4,SYSTEM(107)=8"])
        with self.assertRaises(ValueError):
            parse_system_control_lines(["NASTRAN PARALLEL=4, SMP=8"])

        # Same form repeated still overrides cleanly (later wins)
        codes, _ = parse_system_control_lines([
            "NASTRAN,SYSTEM(270)=1",
            "NASTRAN SYSTEM(270)=0",
        ])
        self.assertEqual(codes, {270: 0})

        bdf_text = (
            "RESTART VERSION=1, KEEP\n"
            "ASSIGN OUTPUT4='kt.op4', UNIT=25, UNFORMATTED, STATUS=UNKNOWN\n"
            "ASSIGN OUTPUT2='OUTDIR:se10.op2',\n"
            "       UNIT=20, FORM=UNFORMATTED, DELETE\n"
            "ASSIGN INPUTT4='ext.op4', UNIT=31, FORMATTED\n"
            "GEOMCHECK Q4_SKEW = 10.0, Q4_WARP=0.05,\n"
            "          TET_AR=100.0, MSGLIMIT=50, FATAL\n"
            "GEOMCHECK SUMMARY\n"
            "SOL 106\n"
            "DIAG 22, 8 14, 8\n"
            "COMPILE NLSTATIC,SOUIN=MSCSOU,NOLIST,NOREF\n"
            "ALTER 'CALL XADD5  KLLT0,BKAA,KDLL,,/KLLRH'\n"
            "OUTPUT4 KLLRH,KLLT0,KDLL,,//-1/-25 $\n"
            "OUTPUT2 KGG//-3/-20/KGG// $\n"
            "ENDALTER\n"
            "CEND\n"
            "BEGIN BULK\n"
            "GRID,1,,0.,0.,0.\n"
            "ENDDATA\n"
        )
        model = BDF(debug=False)
        model.read_bdf(StringIO(bdf_text), xref=False)

        self.assertTrue(model.is_restart)
        self.assertEqual(model.diag, [8, 14, 22])
        self.assertEqual(model.geomcheck, {
            'Q4_SKEW': 10.0,
            'Q4_WARP': 0.05,
            'TET_AR': 100.0,
            'MSGLIMIT': 50,
            'MSGTYPE': 'FATAL',
            'SUMMARY': True,
        })
        self.assertEqual(model.system_assigns, [
            {'type': 'OUTPUT4', 'filename': 'kt.op4', 'unit': 25, 'form': 'UNFORMATTED', 'status': 'UNKNOWN'},
            {'type': 'OUTPUT2', 'filename': 'OUTDIR:se10.op2', 'unit': 20, 'form': 'UNFORMATTED', 'delete': True},
            {'type': 'INPUTT4', 'filename': 'ext.op4', 'unit': 31, 'form': 'FORMATTED'},
        ])

        dmap_io = parse_dmap_io_statements(model.system_dmap)
        self.assertEqual(dmap_io, [
            {
                'module': 'NLSTATIC',
                'op': 'OUTPUT4',
                'matrices': ['KLLRH', 'KLLT0', 'KDLL'],
                'params': [-1, -25],
                'unit': 25,
            },
            {
                'module': 'NLSTATIC',
                'op': 'OUTPUT2',
                'matrices': ['KGG'],
                'params': [-3, -20, 'KGG', None, None],
                'unit': 20,
            },
        ])

        # malformed inputs must not crash parse_fms_and_exec_control
        assigns, gc, diag, is_restart = parse_fms_and_exec_control(
            ["ASSIGN", "GEOMCHECK ===", "DIAG abc", None, 123],
            ["DIAG"],
        )
        self.assertEqual(assigns, [])
        self.assertIsInstance(gc, dict)
        self.assertEqual(diag, [])
        self.assertFalse(is_restart)

def set_path_keys(paths: dict[str, Path]) -> None:
    """sets environment variables"""
    for key, path in paths.items():
        assert os.path.exists(path), print_bad_path(path)
        os.environ[key] = os.path.abspath(path)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
