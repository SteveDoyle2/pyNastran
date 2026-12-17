"""tests the CaseControlDeck"""
import io
import os
import tempfile
import unittest

import pyNastran
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.case_control_deck import CaseControlDeck
from pyNastran.bdf.bdf_interface.subcase.utils import write_set, collapse_thru_packs
from pyNastran.bdf.bdf_interface.encoding import decode_lines
from pyNastran.bdf.cards.test.utils import IS_TABLES

PKG_PATH = pyNastran.__path__[0]
TEST_PATH = os.path.join(PKG_PATH, 'bdf', 'test')


class CaseControlTest(unittest.TestCase):
    def test_decode_lines(self):
        alines = ['aaa', 'bbb']
        blines = [b'aaa', b'bbb']
        lines = decode_lines(blines, 'utf8')
        assert lines == alines
        lines = decode_lines(blines, 'utf-8')
        assert lines == alines

        lines = decode_lines(alines, 'utf-8')
        assert lines == alines

        clines = [1, 'aaa']
        with self.assertRaises(TypeError):
            decode_lines(clines)

    def test_remove_parameter(self):
        """remove_parameter deletes a parameter and ignores a missing one"""
        deck = CaseControlDeck(['SUBCASE 1', '  DLOAD = 3', '  TSTEP = 1'])
        subcase = deck.subcases[1]
        subcase.remove_parameter('DLOAD')
        subcase.remove_parameter('DLOAD')   # missing: no KeyError
        assert 'DLOAD' not in subcase
        assert 'TSTEP' in subcase

    def test_case_control_null_1(self):
        model = BDF(debug=False)
        model.create_subcases()
    def test_case_control_null_2(self):
        model = BDF(debug=False)
        model.create_subcases(1)
    def test_case_control_null_3(self):
        model = BDF(debug=False)
        model.create_subcases(subcase_ids=[1, 2])

    def test_subcase_op2(self):
        model = BDF(debug=False)
        subcases = model.create_subcases(1)
        data_code_dict = {
            'table_name': b'OUGV1',  # disp
            'table_code': 1,   # disp
            'sort_code': 1,    # sort2?
            'device_code': 1,  # plot
            'thermal': 0,      # not thermal

            'title': 'mytitle',
            'subtitle': 'subtitle',
            'label': 'label',
        }
        msg = ''
        log = model.log
        subcase = subcases[1]
        subcase.add_op2_data(data_code_dict, msg, log)

        data_code_dict.update({'thermal': 1})
        subcase.add_op2_data(data_code_dict, msg, log)

        data_code_dict.update({'table_name': b'OAG1', 'table_code': 11,
                               'thermal': 0})
        subcase.add_op2_data(data_code_dict, msg, log)

        data_code_dict.update({'table_name': b'OAGPSD1'})
        subcase.add_op2_data(data_code_dict, msg, log)
        # data_code_dict.update({'table_name': b'OAGATO1'})
        # subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'OAGCRM1'})
        subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'OAGRMS1'})
        subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'OAGNO1'})
        subcase.add_op2_data(data_code_dict, msg, log)

        data_code_dict.update({'table_name': b'OUPV1', 'table_code': 1})
        subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'OUPV1', 'table_code': 10})
        subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'OUPV1', 'table_code': 11})
        subcase.add_op2_data(data_code_dict, msg, log)

        data_code_dict.update({'table_name': b'OUXY1', 'table_code': 15})
        subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'OUXY1', 'table_code': 16})
        subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'OUXY1', 'table_code': 17})
        subcase.add_op2_data(data_code_dict, msg, log)

        data_code_dict.update({'table_name': b'OESC1', 'table_code': -1})
        subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'DOES1', 'table_code': -1})
        subcase.add_op2_data(data_code_dict, msg, log)

        data_code_dict.update({'table_name': b'OESXRM1C', 'table_code': 805})
        subcase.add_op2_data(data_code_dict, msg, log)
        data_code_dict.update({'table_name': b'OESXNO1C', 'table_code': 905})
        subcase.add_op2_data(data_code_dict, msg, log)

        data_code_dict.update({'table_name': b'TOUGV1', 'table_code': 11})
        subcase.add_op2_data(data_code_dict, msg, log)


    def test_get_op2_data(self):
        model = BDF(debug=False)
        subcases = model.create_subcases(1)
        subcase = subcases[1]
        subcase.add_result_type('TITLE', 'mytitle', [])
        subcase.add_result_type('ECHO', 'UNSORT', [])
        subcase.add_integer_type('LOAD', 4)
        subcase.add_result_type('DISP', 'ALL', ['PLOT', 'SORT1', 'PHASE'])
        subcase.add_result_type('ACCEL', 'ALL', ['PUNCH', 'SORT2', 'REAL'])
        subcase.add_result_type('STRESS', 'ALL', ['PRINT', 'IMAG', 'VONMISES', 'FIBER'])
        subcase.add_result_type('STRAIN', 'ALL', ['PRINT', 'RANDOM'])
        subcase.add_result_type('FORCE', 'ALL', ['SORT2'])
        subcase.add_result_type('GPFORCE', '5', ['PRINT', 'SORT1'])

        solmap_to_value = model._solmap_to_value
        subcase.get_op2_data(101, solmap_to_value)
        subcase.suppress_output()
        subcase.get_op2_data(101, solmap_to_value)

    def test_case_control_01(self):
        lines = ['SPC=2',
                 'MPC =3',
                 'STRESS= ALL',
                 'DISPLACEMENT(PLOT,PUNCH) = 8', ]

        deck = CaseControlDeck(lines)
        deck.write_begin_bulk = False
        self.assertTrue(deck.has_parameter(0, 'SPC'))
        self.assertTrue(deck.has_parameter(0, 'sPC'))
        self.assertFalse(deck.has_parameter(0, 'JUNK'))
        #print("get_subcase_parameter(MPC) 3 = ", deck.get_subcase_parameter(0, 'MPC'))

        deck.add_parameter_to_global_subcase('GPFORCE = 7')

        deck.create_new_subcase(1)
        deck.create_new_subcase(2)

        deck.add_parameter_to_local_subcase(1, 'STRAIN = 7')

        unused_out = deck.get_subcase_parameter(0, 'GPFORCE')

        deck.add_parameter_to_local_subcase(1, 'ANALYSIS = SAERO')
        deck.add_parameter_to_local_subcase(2, 'ANALYSIS = STATIC')
        unused_out = deck.get_subcase_parameter(2, 'ANALYSIS')

        deck.add_parameter_to_local_subcase(1, 'SET 1 = 100')
        deck.add_parameter_to_local_subcase(1, 'SET 2 = 200')

        lines_expected = [
            'DISPLACEMENT(PLOT,PUNCH) = 8',
            'GPFORCE = 7',
            'MPC = 3',
            'SPC = 2',
            'STRESS = ALL',
            'SUBCASE 1',
            '    SET 1 = 100',
            '    SET 2 = 200',
            '    ANALYSIS = SAERO',
            '    STRAIN = 7',
            'SUBCASE 2',
            '    ANALYSIS = STATIC',]
        deck_string = '%s' % deck
        deck_lines = deck_string.strip().splitlines()

        msg = '\n' + '\n'.join(deck_lines)
        self.assertEqual(lines_expected, deck_lines, msg=msg)
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_case_control_02(self):
        bdf_filename = os.path.join(TEST_PATH, 'unit', 'case_control.dat')
        bdf_filename2 = os.path.join(TEST_PATH, 'unit', 'case_control_out.dat')

        mesh = BDF(debug=False, log=None)
        mesh.read_bdf(bdf_filename, xref=True)
        str(mesh.case_control_deck)

        mesh.case_control_deck.create_new_subcase(1)

        #with self.assertRaises(AssertionError):
        str(mesh.case_control_deck)
        subcase1 = mesh.case_control_deck.subcases[1]
        str(subcase1)

        mesh.case_control_deck.add_parameter_to_local_subcase(1, 'LOAD=1')
        str(mesh.case_control_deck)

        mesh.case_control_deck.create_new_subcase(2)
        mesh.case_control_deck.add_parameter_to_local_subcase(2, 'LOAD=2')
        mesh.write_bdf(bdf_filename2)
        #print("---cc 3---\n%s" % str(mesh.case_control_deck))

        with open(bdf_filename2, 'r') as bdf_file:
            lines = bdf_file.readlines()

        lines_expected = [
            '$pyNastran: version=msc',
            '$pyNastran: punch=False',
            '$pyNastran: encoding=utf-8',
            '$EXECUTIVE CONTROL DECK',
            'SOL 101',
            'CEND',
            '$CASE CONTROL DECK',
            'TITLE = STATIC',
            'SUBCASE 1',
            '    LOAD = 1',
            'SUBCASE 2',
            '    LOAD = 2',
            'BEGIN BULK',
            '$PARAMS',
            'PARAM    AUTOSPC     YES',
            'PARAM     NOFISR       0',
            '$NODES',
            'GRID           1              0.      0.      0.',
            'ENDDATA',
        ]
        for line, line_expected in zip(lines, lines_expected):
            line = line.rstrip()
            msg = 'The lines are not the same...\n'
            msg += 'line     = %r\n' % line
            msg += 'expected = %r' % line_expected
            self.assertEqual(line, line_expected, msg)

    def test_case_control_03(self):
        values = [
            11, 12, 13, 14, 15, 16, 17, 18,
            19, 20, 21, 22, 23, 24, 25, 26,
            1000000000000000000000000000000000000000000000000000000, 33]
        spaces = '    '
        set_id = 10

        singles, doubles = collapse_thru_packs(values)
        assert singles == [33, 1000000000000000000000000000000000000000000000000000000], singles
        assert doubles == [[11, 'THRU', 26]], doubles
        unused_msg = write_set(set_id, values, spaces)

        set_id = 11
        values = ['ALL']
        unused_msg = write_set(set_id, values, spaces)

    def test_case_control_04(self):
        seti = 'SET 88 = 5, 6, 7, 8, 9, 10 THRU 55 EXCEPT 15, 16, 77, 78, 79, 100 THRU 300'
        lines = []
        deck = CaseControlDeck(lines)
        deck.create_new_subcase(2)
        deck.add_parameter_to_local_subcase(2, seti)
        values, set_id = deck.get_subcase_parameter(2, 'SET 88')

        check = [
            (7, True),
            (13, True),
            (15, False),
            (16, False),
            (55, True),
            (77, True),
            (99, False),
            (150, True),
        ]
        for value, exists in check:
            if exists:
                assert value in values, 'value=%s should be in values=%s' % (value, values)
            else:
                assert value not in values, 'value=%s should NOT be in values=%s' % (value, values)

        unused_msg = write_set(set_id, values)

        singles, doubles = collapse_thru_packs(values)
        assert singles == [77, 78, 79], singles
        assert doubles == [[5, 'THRU', 14], [17, 'THRU', 55], [100, 'THRU', 300]], doubles


    def test_case_control_05(self):
        lines = [
            'SUBCASE 1',
            '    ACCELERATION(PLOT,PRINT,PHASE) = ALL',
            '    DISPLACEMENT(PLOT,PRINT,PHASE) = ALL',
            '    DLOAD = 32',
            '    M2GG = 111',
            '    SET 88  = 5, 6, 7, 8, 9, 10 THRU 55 EXCEPT 15, 16, 77, 78, 79, '
            '100 THRU 300',
            '    SET 99  = 1 THRU 10',
            '    SET 105 = 1.009, 10.2, 13.4, 14.0, 15.0',
            '    SET 111 = MAAX1,MAAX2',
            '    SET 1001 = 101/T1, 501/T3, 991/R3',
            #'    SET = ALL',
            '    SET 20 = ALL',
            '    SPC = 42',
            '    TSTEPNL = 22',
            '    VELOCITY(PLOT,PRINT,PHASE) = ALL',
            'BEGIN BULK',
            ]
        deck = CaseControlDeck(lines)
        deck.create_new_subcase(2)
        deck.add_parameter_to_local_subcase(
            2, 'SET 2 = 11,12,13,14,15,16,17,18,'
            '19,20,21,22,23,24,25,26,'
            '1000000000000000000000000000000000000000000000000000000,33')
        deck_msg = '%s' % deck
        #print('%r' % deck_lines)
        deck_lines = deck_msg.split('\n')

        lines_expected = [
            'SUBCASE 1',
            #'    SET = ALL',
            '    SET 20 = ALL',
            '    SET 88 = 77, 78, 79, 5 THRU 14, 17 THRU 55, 100 THRU 300',
            '    SET 99 = 1 THRU 10',
            '    SET 105 = 1.009, 10.2, 13.4, 14.0, 15.0',
            '    SET 111 = MAAX1, MAAX2',
            '    SET 1001 = 101/T1, 501/T3, 991/R3',
            '    ACCELERATION(PLOT,PRINT,PHASE) = ALL',
            '    DISPLACEMENT(PLOT,PRINT,PHASE) = ALL',
            '    DLOAD = 32',
            '    M2GG = 111',
            '    SPC = 42',
            '    TSTEPNL = 22',
            '    VELOCITY(PLOT,PRINT,PHASE) = ALL',
            'SUBCASE 2',
            '    SET 2 = 33,',
            '            1000000000000000000000000000000000000000000000000000000,',
            '            11 THRU 26',
        ]
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_case_control_06(self):
        lines_expected = [
            'ACCELERATION(PLOT,PRINT,PHASE) = ALL',
            'DISPLACEMENT(PLOT,PRINT,PHASE) = ALL',
            'BEGIN BULK',
        ]
        deck = CaseControlDeck(lines_expected)
        deck_msg = '%s' % deck
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_case_control_07(self):
        lines = [
            'TITLE= VIBRATION OF A BEAM.',
            'dsaprt=(end=sens)',
            'ECHO = UNSORT',
            'OLOAD = ALL',
            'DISP = ALL',
            'DESSUB = 2',
            'METHOD = 1',
            'ANALYSIS = MODES',
            'DESOBJ = 1',
            'SUBCASE 1',
            'DESSUB = 1',
            ' SUPER 1',
            'SUBCASE 2',
            'BEGIN BULK',
        ]
        lines_expected = [
            'ANALYSIS = MODES',
            'DESOBJ = 1',
            'DESSUB = 2',
            'DISPLACEMENT = ALL',
            'dsaprt=(end=sens)',
            'ECHO = UNSORT',
            'METHOD = 1',
            'OLOAD = ALL',
            'TITLE = VIBRATION OF A BEAM.',
            'SUBCASE 1',
            '    SUPER 1',
            '    DESSUB = 1',
            'SUBCASE 2',
            '    ANALYSIS = MODES',
            '    DESOBJ = 1',
            '    DESSUB = 2',
            '    DISPLACEMENT = ALL',
            '    dsaprt=(end=sens)',
            '    ECHO = UNSORT',
            '    METHOD = 1',
            '    OLOAD = ALL',
            '    TITLE = VIBRATION OF A BEAM.',
            'BEGIN BULK',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        #print "--------"
        #print deck_msg
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_case_control_08(self):
        lines_expected = [
            '$pyNastran: version=msc\n',
            '$pyNastran: punch=True\n',
            '$pyNastran: encoding=utf-8\n',
            '$NODES\n',
            'GRID,100000,,43.91715,-29.,.8712984\n',
        ]
        bdf_filename = 'test7.bdf'
        bdf_filename2 = 'test7_bad.bdf'
        with open(bdf_filename, 'w', encoding='ascii') as bdf_file:
            for line in lines_expected:
                bdf_file.write(line)
        bdf = BDF(debug=False)
        bdf.read_bdf(bdf_filename)
        bdf.write_bdf(bdf_filename2)

        with open(bdf_filename, 'r', encoding='ascii') as bdf_file:
            lines = bdf_file.readlines()
            compare_lines(self, lines, lines_expected, has_endline=True)
        os.remove(bdf_filename)
        os.remove(bdf_filename2)

    def test_case_control_09(self):
        lines = [
            'GROUNDCHECK(PRINT,SET=(G,N,N+AUTOSPC,F,A),',
            'DATAREC=NO)=YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
        ]
        lines_expected = [
            'GROUNDCHECK(PRINT, SET=(G,N,N+AUTOSPC,F,A), DATAREC=NO) = YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_case_control_10(self):
        lines = [
            'GROUNDCHECK(PRINT,SET=(G,N,N+AUTOSPC,F,A),',
            'THRESH=1e-2,DATAREC=NO)=YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
        ]
        lines_expected = [
            'GROUNDCHECK(PRINT, SET=(G,N,N+AUTOSPC,F,A), THRESH=0.01, DATAREC=NO) = YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
            'BEGIN BULK',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_case_control_11(self):
        """
        this test checks that subcase 3 uses its local definition of
        set 100 and subcase 4 uses the default definition
        """
        lines = [
            'SET 100 = 100',
            'DISP = 100',
            'SUBCASE 1',
            '     SPC = 1',
            '     LOAD = 1',
            'SUBCASE 2',
            '     SPC = 2',
            '     LOAD = 2',
            '     DISP = ALL',
            'SUBCASE 3',
            '     SET 100 = 100, 101',
            '     SPC = 3',
            '     LOAD = 3',
            '     DISP = 100',
            'SUBCASE 4',
            '     SPC = 3',
            '     LOAD = 3',
            '     DISP = 100',
        ]

        deck = CaseControlDeck(lines)

        default = deck.subcases[0]
        sc3 = deck.subcases[3]
        sc4 = deck.subcases[4]

        assert default.params['SET 100'] == [[100], 100, 'SET-type']
        assert sc3.params['SET 100'] == [[100, 101], 100, 'SET-type']
        assert sc4.params['SET 100'] == [[100], 100, 'SET-type']

    def test_echo_str(self):
        """tests ECHO"""
        lines = [
            'ECHO = UNSORT'
        ]
        lines_expected = lines

        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_echo_str_str(self):
        """tests ECHO"""
        lines = [
            'ECHO = PUNCH,SORT',
        ]
        lines_expected = lines

        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_echo_list_list(self):
        """tests ECHO"""
        lines = [
            'ECHO = SORT(EXCEPT DMI,DMIG),PUNCH(BSTBULK)',
        ]
        lines_expected = lines

        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_echo_str_list(self):
        """tests ECHO"""
        lines = [
            'ECHO = PUNCH,SORT(MAT1,PARAM)',
        ]
        lines_expected = lines

        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_echo_list(self):
        """tests ECHO"""
        lines = [
            'ECHO = SORT(EXCEPT DMI,DMIG)',
        ]
        lines_expected = lines

        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_echo_list_long(self):
        """tests ECHO"""
        lines = [
            'ECHO = SORT(PARAM,EIGC,EIGRL,FREQ,DESVAR,DCONSTR,DRESP1,DRESP2,',
            '       DVPREL1)',
        ]
        lines_expected = lines

        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_echo_list_long_str(self):
        """tests ECHO"""
        lines = [
            'ECHO = SORT(PARAM,EIGC,EIGRL,FREQ,DESVAR,DCONSTR,DRESP1,DRESP2),',
            '       PUNCH',
        ]
        lines_expected = lines

        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

        #ECHO = SORT(PARAM,EIGC,EIGRL,FREQ,DESVAR,DCONSTR,DRESP1,DRESP2,DEQATN,DVPREL1)
        #ECHO = PUNCH,SORT(MAT1,PARAM)

    def test_flstcnt(self):
        """
        Tests FLSTCNT (NX fluid-structure control; exact checks)
         - one keyword, several space/comma separated keywords, a
           continuation line and Nastran reals (2.-5, 1.0D-6)
         - other global lines (SOL) aren't overwritten (multi-keyword lines
           used to fall into the raw catch-all, key='')
         - get() returns the NX defaults for keywords not on the card
         - write -> read round trip keeps the keywords
         - an unknown keyword or an invalid value raises
         - the hdf5 round trip keeps the keywords (if tables is installed)
        """
        cases = [
            (['FLSTCNT PREFDB=2.0E-5'], {'PREFDB': 2e-5}),
            (['FLSTCNT ACOUT=RMS PREFDB=1.0E-06'], {'ACOUT': 'RMS', 'PREFDB': 1e-6}),
            (['FLSTCNT ACOUT=RMS, PREFDB=2.-5'], {'ACOUT': 'RMS', 'PREFDB': 2e-5}),
            (['flstcnt acsym=no ascoup=no,', '        skinout=stop, prefdb=1.0D-6'],
             {'ACSYM': 'NO', 'ASCOUP': 'NO', 'SKINOUT': 'STOP', 'PREFDB': 1e-6}),
            (['FLSTCNT AGGPCH=YES SFEF70=NO PREFDB=1'], {'AGGPCH': 'YES', 'SFEF70': 'NO', 'PREFDB': 1.0}),
        ]
        for lines, data in cases:
            deck = CaseControlDeck(['SOL 108', 'CEND'] + lines +
                                   ['SUBCASE 1', '  DISP=ALL', 'BEGIN BULK'])
            params = deck.subcases[0].params
            assert params[''][0] == 'SOL 108', params['']
            flstcnt = params['FLSTCNT']
            assert flstcnt.data == data, (lines, flstcnt.data)
            assert flstcnt.get('PREFDB') == data['PREFDB']
            assert flstcnt.get('ACOUT') == data.get('ACOUT', 'PEAK')
            assert flstcnt.get('SKINOUT') == data.get('SKINOUT', 'NONE')

            deck2 = CaseControlDeck(str(deck).splitlines())
            assert deck2.subcases[0].params['FLSTCNT'].data == data, str(deck)

        for line, error in [('FLSTCNT BADKEY=YES', KeyError),
                            ('FLSTCNT ACOUT=MAX', ValueError),
                            ('FLSTCNT PREFDB', SyntaxError)]:
            with self.assertRaises(error):
                CaseControlDeck([line, 'BEGIN BULK'])

        if not IS_TABLES:  # pragma: no cover
            return
        model = BDF(debug=None)
        model.case_control_deck = CaseControlDeck(
            ['SOL 108', 'CEND', 'FLSTCNT ACOUT=RMS PREFDB=2.0E-5', 'SUBCASE 1',
             '  DISP=ALL', 'BEGIN BULK'], log=model.log)
        model.add_grid(1, [0., 0., 0.])
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_flstcnt.bdf')
            hdf5_filename = os.path.join(dirname, 'tmp_flstcnt.h5')
            model.write_bdf(bdf_filename)
            model1 = read_bdf(bdf_filename, debug=None)
            model1.export_hdf5_filename(hdf5_filename)
            model2 = BDF(debug=None)
            model2.load_hdf5_filename(hdf5_filename)
        flstcnt = model2.case_control_deck.subcases[0].params['FLSTCNT']
        assert flstcnt.data == {'ACOUT': 'RMS', 'PREFDB': 2e-5}, flstcnt.data

    def test_real_matrices_1(self):
        """tests real matrices without a Subcase"""
        lines = [
            #'SET 1 = 1.*MAT1,2.*MAT2,3.*MAT3,4.*MAT4,5.*MAT5,6.*MAT6,'
            #' 7.*MAT7,8.*MAT8,9.*MAT9',
            'K2GG = 1.*MAT1,2.*MAT2,3.*MAT3,4.*MAT4,5.*MAT5,6.*MAT6,'
            ' 7.*MAT7,8.*MAT8,9.*MAT9',
            'DISPLACEMENT = ALL',
        ]
        lines_expected = [
            #'SET 1 = 1.*MAT1,2.*MAT2,3.*MAT3,4.*MAT4,5.*MAT5,6.*MAT6,'
            #' 7.*MAT7,8.*MAT8,9.*MAT9',
            'DISPLACEMENT = ALL',
            'K2GG = 1.0*MAT1,2.0*MAT2,3.0*MAT3,4.0*MAT4,5.0*MAT5,6.0*MAT6,',
            ' 7.0*MAT7,8.0*MAT8,9.0*MAT9',
            #'BEGIN BULK',
            #'',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_real_matrices_2(self):
        """tests real matrix with a Subcase"""
        lines = [
            'SUBCASE 1',
            '  K2GG = 1.*MAT1,2.*MAT2,3.*MAT3,4.*MAT4,5.*MAT5,6.*MAT6,'
            '   7.*MAT7,8.*MAT8,9.*MAT9',
            '  DISPLACEMENT = ALL',
        ]
        lines_expected = [
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
            '    K2GG = 1.0*MAT1,2.0*MAT2,3.0*MAT3,4.0*MAT4,5.0*MAT5,6.0*MAT6,',
            '     7.0*MAT7,8.0*MAT8,9.0*MAT9',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_a2gg_complex_scale(self):
        """
        A2GG takes complex in-line scale factors (NX 2412 applies (1.5,0.3) as
        1.5 + 0.3i); other real matrix cards reject them. Exact round trip.
        """
        deck = CaseControlDeck(['A2GG = (1.5,0.3)*AGG1, 2.0*AGG2', 'DISPLACEMENT = ALL'])
        value = deck.subcases[0].get_parameter('A2GG')[0]
        assert value == [(1.5 + 0.3j, 'AGG1'), (2.0, 'AGG2')], value
        deck_lines = str(deck).split('\n')
        assert 'A2GG = (1.5,0.3)*AGG1,2.0*AGG2' in deck_lines, deck_lines
        deck2 = CaseControlDeck(deck_lines)
        assert deck2.subcases[0].get_parameter('A2GG')[0] == value
        with self.assertRaises(SyntaxError):
            CaseControlDeck(['K2GG = (1.5,0.3)*KDMIG'])

    def test_imag_matrices_1(self):
        """tests imaginary matrices without a Subcase"""
        lines = [
            'K2PP = (1.,1.)*MAT1,(2.,2.)*MAT2,(3.,3.)*MAT3,(4.,4.)*MAT4,(5.,5.)*MAT5,(6.,6.)*MAT6,'
            ' (7.,7.)*MAT7,(8.,8.)*MAT8,(9.,9.)*MAT9',
            'DISPLACEMENT = ALL',
        ]
        lines_expected = [
            'DISPLACEMENT = ALL',
            'K2PP = (1.0,1.0)*MAT1,(2.0,2.0)*MAT2,(3.0,3.0)*MAT3,(4.0,4.0)*MAT4,',
            ' (5.0,5.0)*MAT5,(6.0,6.0)*MAT6,(7.0,7.0)*MAT7,(8.0,8.0)*MAT8,',
            ' (9.0,9.0)*MAT9',
            #'BEGIN BULK',
            #'',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_imag_matrices_2(self):
        """tests imaginary matrix with a Subcase"""
        lines = [
            'SUBCASE 1',
            '  K2PP = (1.,1.)*MAT1,(2.,2.)*MAT2,(3.,3.)*MAT3,(4.,4.)*MAT4,(5.,5.)*MAT5,(6.123456,6.123456)*MAT6,'
            '   (7.,7.)*MAT7,(8.,8.)*MAT8,(9.,9.)*MAT9',
            '  DISPLACEMENT = ALL',
        ]
        lines_expected = [
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
            '    K2PP = (1.0,1.0)*MAT1,(2.0,2.0)*MAT2,(3.0,3.0)*MAT3,(4.0,4.0)*MAT4,',
            '     (5.0,5.0)*MAT5,(6.123456,6.123456)*MAT6,(7.0,7.0)*MAT7,',
            '     (8.0,8.0)*MAT8,(9.0,9.0)*MAT9',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_groundcheck_1(self):
        """tests GROUNDCHECk"""
        lines = [
            'GROUNDCHECK(PRINT,',
            'THRESH=1e-2,DATAREC=NO)=YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
        ]
        lines_expected = [
            'GROUNDCHECK(PRINT, THRESH=0.01, DATAREC=NO) = YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_groundcheck_2(self):
        lines = [
            'GROUNDCHECK(PRINT,SET=(G,N,N+AUTOSPC,F,A),THRESH=1e-2,DATAREC=NO,FAKE)=YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
        ]
        with self.assertRaises(KeyError):  # FAKE is not a key
            unused_deck = CaseControlDeck(lines)

    def test_groundcheck_3(self):
        lines = [
            'GROUNDCHECK(SET=ALL)=YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
        ]
        lines_expected = [
            'GROUNDCHECK(SET=ALL) = YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
            'BEGIN BULK',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

        lines = [
            'GROUNDCHECK(PRINT, THRESH=0.01, DATAREC=NO, SET=ALL)=YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
        ]
        lines_expected = [
            'GROUNDCHECK(PRINT, THRESH=0.01, DATAREC=NO, SET=ALL) = YES',
            'SUBCASE 1',
            '    DISPLACEMENT = ALL',
            'BEGIN BULK',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_weightcheck(self):
        weightchecks = [
            'WEIGHTCHECK=YES',
            'WEIGHTCHECK(GRID=12,SET=(G,N,A),MASS)=YES',
        ]
        for weightcheck in weightchecks:
            deck = CaseControlDeck([weightcheck])
            str(deck)

    def test_groundcheck(self):
        groundchecks = [
            'groundcheck=YES',
            'groundcheck(set=(g),datarec=yes,rthresh=.8)=yes',
        ]
        for groundcheck in groundchecks:
            deck = CaseControlDeck([groundcheck])
            str(deck)

    def test_sets(self):
        lines = [
            'SET 1 = 1,2, 21,THRU,25, 31,THRU,37',
            'SET 11 = 11, 12, 121 THRU 125, 131 THRU 137',
        ]
        lines_expected = [
            'SET 1 = 1, 2, 21 THRU 25, 31 THRU 37',
            'SET 11 = 11, 12, 121 THRU 125, 131 THRU 137',
            'BEGIN BULK',
        ]
        deck = CaseControlDeck(lines)
        deck_msg = '%s' % deck
        #print('%s' % deck_msg)
        deck_lines = deck_msg.split('\n')
        compare_lines(self, deck_lines, lines_expected, has_endline=False)

    def test_subcase_equals(self):
        lines = [
            'SET 100 = 100',
            'DISP = 100',
            'SUBCASE 1',
            '     SPC = 1',
            '     LOAD = 1',
            'SUBCASE= 2',
            '     SPC = 2',
            '     LOAD = 2',
            '     DISP = ALL',
            'SUBCASE =3',
            '     SET 100 = 100, 101',
            '     SPC = 3',
            '     LOAD = 3',
            '     DISP = 100',
            'SUBCASE=4',
            '     SPC = 3',
            '     LOAD = 3',
            '     DISP = 100',
        ]

        deck = CaseControlDeck(lines)
        unused_default = deck.subcases[0]
        unused_sc3 = deck.subcases[3]
        unused_sc4 = deck.subcases[4]

        #-------------------------------------
        lines = [
            'DISP = 100',
            'SUBCASEBAD',
            '     SPC = 3',
            '     LOAD = 3',
            '     DISP = 100',
        ]
        with self.assertRaises(SyntaxError):
            deck = CaseControlDeck(lines)

        #-------------------------------------
        lines = [
            'DISP = 100',
            'SUBCASE BAD',
            '     SPC = 3',
            '     LOAD = 3',
            '     DISP = 100',
        ]
        with self.assertRaises(ValueError):
            deck = CaseControlDeck(lines)

    def test_case_control_set(self):
        """tests adding SETs"""
        deck = CaseControlDeck([], log=None)
        subcase = deck.create_new_subcase(1)
        subcase.params['SET 42'] = [[1, 2, 3, 4, 5], 42, 'SET-type']
        set_str = write_set(41, [1, 2, 3]).rstrip()
        set_str2 = set_str.split('=', 1)[1]
        assert set_str2 == ' 1, 2, 3', set_str2
        subcase.add('SET 52', set_str2, 52, 'SET-type')
        subcase.add_set_from_values(100, [1, 2, 10])
        # subcase.add('SET', value, options, param_type)  # TODO: doesn't work

    def test_case_control_simple(self):
        model = BDF(debug=False)
        model.sol = 101
        model.case_control_deck = CaseControlDeck([])

        subcase = model.case_control_deck.create_new_subcase(1)
        set_str = ' 1, 2, 3'
        subcase.add('SET 52', set_str, 52, 'SET-type')
        subcase.add_set_from_values(100, [1, 2, 10])
        subcase.add('DISP', 'ALL', ['PLOT'], 'STRESS-type')
        subcase.add('TSTEP', 10, [], 'STRESS-type')
        subcase.add_integer_type('METHOD', 11)
        subcase.add_result_type('ACCEL', 'ALL', ['PLOT'])
        #print(model.case_control_deck)
        bdf_file = io.StringIO()
        model.write_bdf(bdf_file, close=False)
        bdf_file.seek(0)
        msg = bdf_file.readlines()
        print(msg)

    def test_case_control_long_key_type(self):
        """A long KEY-type entry with commas (MEFFMASS with every option) is written wrapped
        at the commas; each line is short (the whole entry is longer than a line), and the
        wrapped text reads back and writes the same."""
        lines = ['SUBCASE 1',
                 '  MEFFMASS(PLOT,GRID=0,PARTFAC,MEFFM,SUMMARY) = YES']
        deck = CaseControlDeck(lines, log=None)
        text = str(deck)
        assert all(len(line) < 72 for line in text.splitlines()), text
        for option in ('MEFFMASS(PLOT', 'GRID=0', 'PARTFAC', 'MEFFM', 'SUMMARY) = YES'):
            assert option in text, (option, text)
        deck2 = CaseControlDeck(text.splitlines(), log=None)
        assert str(deck2) == text, (str(deck2), text)

    def test_case_control_acoustic_output(self):
        """Acoustic output requests and SETMC round trip exactly.

        Tested:
         - ACPOWER(AMLREG=ALL,PRINT)=YES, TRPOWER(GROUP=5)=ALL, INPOWER(FACES=7)=ALL
           (two '=' signs) are parsed as STRESS-type with their options; they
           used to land in the raw catch-all (key='') and overwrite each other
         - SETMC keeps its RTYPE/ID(COMP) entries in order (no SET sorting)
           and SET 121 / SETMC 121 don't collide
         - ACPOWER(GROUP=11) / INPOWER(FACES=6,PRINT) (one '=', inside the
           parentheses, no value) round trip on one line; they used to be
           written as 'ACPOWER(GROUP) = 11)'
        """
        lines = ['SET 121 = 1,2,3',
                 'SETMC 121 = ACCE/99(T3),1200(T1),1399(R2)',
                 'ACPOWER(AMLREG=ALL,PRINT) = YES',
                 'TRPOWER(GROUP=5) = ALL',
                 'INPOWER(FACES=7) = ALL',
                 'SUBCASE 1',
                 '  ACPOWER(AMLREG=123) = YES',
                 'SUBCASE 2',
                 '  ACPOWER(GROUP=11)',
                 '  INPOWER(FACES=6,PRINT)',
                 '  TRLOSS']
        deck = CaseControlDeck(lines, log=None)
        subcase0 = deck.subcases[0]
        assert subcase0.get_parameter('ACPOWER') == ('YES', ['AMLREG=ALL', 'PRINT'])
        assert subcase0.get_parameter('TRPOWER') == ('ALL', ['GROUP=5'])
        assert subcase0.get_parameter('INPOWER') == ('ALL', ['FACES=7'])
        assert deck.subcases[1].get_parameter('ACPOWER') == ('YES', ['AMLREG=123'])

        text = str(deck)
        for line in ('SET 121 = 1, 2, 3',
                     'SETMC 121 = ACCE/99(T3), 1200(T1), 1399(R2)',
                     'ACPOWER(AMLREG=ALL,PRINT) = YES',
                     'TRPOWER(GROUP=5) = ALL',
                     'INPOWER(FACES=7) = ALL',
                     '    ACPOWER(AMLREG=123) = YES',
                     '    ACPOWER(GROUP=11)',
                     '    INPOWER(FACES=6,PRINT)',
                     '    TRLOSS'):
            assert line in text.splitlines(), (line, text)
        deck2 = CaseControlDeck(text.splitlines(), log=None)
        assert str(deck2) == text, (str(deck2), text)

    def test_case_control_fluid_method(self):
        """METHOD(FLUID) / SDAMPING(FLUID) / DAMPING(FLUID) don't replace the structural ones.

        Vibro-acoustic decks (SOL 103/111) carry both in one subcase; they used
        to share the 'METHOD' key, so the second one silently replaced the first.
        Tested: both kept in the same subcase (any order, abbreviations),
        inherited into a subcase that sets only one, lookup by either name,
        add_integer_type('METHOD(FLUID)'), and an exact write/read round trip.
        """
        lines = ['METH(FLUID) = 2',
                 'METHOD(STRUCTURE) = 1',
                 'SDAMPING = 6',
                 'SDAMP(FLUID) = 5',
                 'DAMPING(FLUID) = 3',
                 'DAMPING(STRUCTURE) = 4',
                 'SUBCASE 1',
                 '  DISP = ALL',
                 'SUBCASE 2',
                 '  METHOD = 7']
        deck = CaseControlDeck(lines, log=None)
        subcase1 = deck.subcases[1]
        assert subcase1.get_parameter('METHOD') == (1, ['STRUCTURE'])
        assert subcase1.get_parameter('METHOD(FLUID)') == (2, [])
        assert subcase1.get_parameter('method(fluid)') == (2, [])
        assert subcase1.get_parameter('SDAMPING') == (6, [])
        assert subcase1.get_parameter('SDAMPING(FLUID)') == (5, [])
        assert subcase1.get_parameter('DAMPING') == (4, ['STRUCTURE'])
        assert subcase1.get_int_parameter('DAMPING') == 4
        assert subcase1.get_parameter('DAMPING(FLUID)') == (3, [])
        subcase2 = deck.subcases[2]
        assert subcase2.get_parameter('METHOD') == (7, [])
        assert subcase2.get_parameter('METHOD(FLUID)') == (2, [])  # inherited

        text = str(deck)
        for line in ('METHOD(STRUCTURE) = 1', 'METHOD(FLUID) = 2', 'SDAMPING(FLUID) = 5',
                     'DAMPING(FLUID) = 3', 'DAMPING(STRUCTURE) = 4'):
            assert line in text, (line, text)
        deck2 = CaseControlDeck(text.splitlines(), log=None)
        assert str(deck2) == text, (str(deck2), text)

        subcase2.add_integer_type('METHOD(FLUID)', 9)
        assert subcase2.get_parameter('METHOD(FLUID)') == (9, [])
        assert subcase2.get_parameter('METHOD') == (7, [])


def compare_lines(self, lines, lines_expected, has_endline):
    i = 0
    for line, line_expected in zip(lines, lines_expected):
        line = line.rstrip()
        line_expected = line_expected.rstrip()
        msg = f'The lines are not the same...i=%{i:d}\n'
        msg += 'line     = %r\n' % line
        msg += 'expected = %r\n' % line_expected
        if has_endline:
            msg += '-------------\n--Actual--\n%s' % ''.join(lines)
            msg += '-------------\n--Expected--\n%s' % ''.join(lines_expected)
        else:
            msg += '-------------\n--Actual--\n%s' % '\n'.join(lines)
            msg += '-------------\n--Expected--\n%s' % '\n'.join(lines_expected)
        self.assertEqual(line, line_expected, msg)
        i += 1


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
