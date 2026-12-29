"""Tests for pyNastran.bdf.bdf_interface.utils (to_fields, expand_tabs)."""
import unittest
from io import StringIO

from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.bdf_interface.utils import to_fields, expand_tabs, wrap_free_field_lines
from pyNastran.bdf.errors import CardParseSyntaxError


class TestExpandTabs(unittest.TestCase):
    """Tests for expand_tabs: replaces tabs with spaces, rejects tab+comma mix."""

    def test_no_tabs(self):
        """Line without tabs passes through unchanged."""
        line = 'GRID           1       0     0.0     0.0     0.0'
        self.assertEqual(expand_tabs(line), line)

    def test_tabs_expanded(self):
        """Tabs are expanded to spaces."""
        line = 'GRID\t1\t\t1.0\t2.0\t3.0'
        result = expand_tabs(line)
        self.assertNotIn('\t', result)
        self.assertIn('GRID', result)
        self.assertIn('1.0', result)

    def test_tabs_and_commas_raises(self):
        """Mixing tabs and commas raises CardParseSyntaxError."""
        line = 'GRID,1,\t,1.0'
        with self.assertRaises(CardParseSyntaxError):
            expand_tabs(line)

    def test_single_tab(self):
        """Single tab in a line is expanded."""
        line = 'A\tB'
        result = expand_tabs(line)
        self.assertNotIn('\t', result)
        self.assertIn('A', result)
        self.assertIn('B', result)


class TestToFields(unittest.TestCase):
    """Tests for to_fields: converts card lines into field strings.
    Interactions tested: small/large field, CSV/fixed-width, continuation lines, tabs.
    """

    def test_small_field_fixed_width(self):
        """Standard 8-column small field format.
        Tolerances: exact field count (9 for first line).
        """
        # 80 chars: 8 + 8*8 = 72 (fields occupy cols 1-72)
        line = 'GRID           1       0     0.0     0.0     0.0       0               '
        fields = to_fields([line], 'GRID')
        self.assertEqual(fields[0].strip(), 'GRID')
        self.assertEqual(len(fields), 9)
        self.assertEqual(fields[1].strip(), '1')
        self.assertEqual(fields[2].strip(), '0')

    def test_small_field_csv(self):
        """CSV small field format (comma-separated).
        Tolerances: exact field values.
        """
        line = 'GRID,1,,1.0,2.0,3.0'
        fields = to_fields([line], 'GRID')
        self.assertEqual(fields[0], 'GRID')
        self.assertEqual(fields[1], '1')
        self.assertEqual(fields[2], '')
        self.assertEqual(fields[3], '1.0')
        self.assertEqual(fields[4], '2.0')
        self.assertEqual(fields[5], '3.0')
        # pads to 9 fields
        self.assertEqual(len(fields), 9)

    def test_large_field_fixed_width(self):
        """Large field format (16-char fields, * in card name).
        Tolerances: 5 fields for first line.
        """
        # Large field: 8 + 16 + 16 + 16 + 16 = 72
        line = 'GRID*                  1               0             0.0             0.0'
        fields = to_fields([line], 'GRID')
        self.assertEqual(len(fields), 5)
        self.assertEqual(fields[0].strip(), 'GRID*')
        self.assertEqual(fields[1].strip(), '1')

    def test_large_field_csv(self):
        """Large field CSV format.
        Tolerances: 5 fields for first line.
        """
        line = 'GRID*,1,,1.0,2.0'
        fields = to_fields([line], 'GRID')
        self.assertEqual(len(fields), 5)
        self.assertEqual(fields[0], 'GRID*')
        self.assertEqual(fields[1], '1')

    def test_continuation_small_field(self):
        """Small field with continuation line.
        Tolerances: field count = 9 + 8 = 17 for two lines.
        """
        line1 = 'PBAR           1       1    1.0    2.0    3.0    4.0                    '
        line2 = '             5.0    6.0    7.0    8.0    9.0   10.0   11.0   12.0'
        fields = to_fields([line1, line2], 'PBAR')
        self.assertEqual(len(fields), 9 + 8)
        self.assertEqual(fields[0].strip(), 'PBAR')
        self.assertEqual(fields[1].strip(), '1')

    def test_continuation_csv(self):
        """CSV with continuation line.
        Tolerances: correct field count.
        """
        line1 = 'GRID,1,,1.0,2.0,3.0,,,,'
        line2 = ',100'
        fields = to_fields([line1, line2], 'GRID')
        # first line: 9 fields, continuation: 8 fields
        self.assertEqual(len(fields), 9 + 8)
        self.assertEqual(fields[0], 'GRID')
        # field index 9 is the first continuation field
        self.assertEqual(fields[9], '100')

    def test_tabs_in_line(self):
        """Tabs in card lines are expanded (allow_tabs=True default).
        Tolerances: fields extracted correctly.
        """
        line = 'GRID\t       1       0     0.0     0.0     0.0'
        fields = to_fields([line], 'GRID')
        self.assertEqual(fields[0].strip(), 'GRID')

    def test_tabs_disallowed(self):
        """allow_tabs=False raises RuntimeError when tabs present."""
        line = 'GRID\t1'
        with self.assertRaises(RuntimeError):
            to_fields([line], 'GRID', allow_tabs=False)

    def test_equal_sign_raises(self):
        """Equal sign in card line raises CardParseSyntaxError (replication not supported here)."""
        line = 'GRID    =1'
        with self.assertRaises(CardParseSyntaxError):
            to_fields([line], 'GRID')

    def test_blank_fields_preserved(self):
        """Blank fields in fixed-width format are empty strings.
        Tolerances: blank fields are whitespace-only strings.
        """
        line = 'GRID           1                     0.0     0.0     0.0                '
        fields = to_fields([line], 'GRID')
        # field 2 (cp) should be blank (all spaces)
        self.assertEqual(fields[2].strip(), '')

    def test_csv_trailing_commas(self):
        """Trailing commas produce empty string fields.
        Tolerances: padded to 9 fields.
        """
        line = 'FORCE,1,2,0,1.0,,,'
        fields = to_fields([line], 'FORCE')
        self.assertEqual(len(fields), 9)
        self.assertEqual(fields[0], 'FORCE')
        self.assertEqual(fields[5], '')
        self.assertEqual(fields[6], '')

    def test_continuation_large_field(self):
        """Large field continuation line (16-char fields).
        Tolerances: 4 fields per continuation line.
        """
        line1 = 'GRID*                  1                             1.0             2.0'
        line2 = '*                    3.0                                                '
        fields = to_fields([line1, line2], 'GRID')
        # first line: 5 fields, continuation: 4 fields
        self.assertEqual(len(fields), 5 + 4)
        self.assertEqual(fields[5].strip(), '3.0')

    def test_continuation_marker_stripped_first_line(self):
        """A '+' continuation marker in field 9 (cols 65-72) of the first line
        is stripped so it doesn't appear as data.
        Tolerances: field 8 (0-indexed) is blank, continuation data appears in fields 9+.
        """
        # TRIM card with '+' continuation marker in cols 65-72
        line1 = 'TRIM    1       0.789   1.5     PITCH   0.0     URDD3   2.5     +'
        line2 = '+       URDD5   0.0'
        fields = to_fields([line1, line2], 'TRIM')
        self.assertEqual(fields[0].strip(), 'TRIM')
        self.assertEqual(fields[1].strip(), '1')
        self.assertEqual(fields[7].strip(), '2.5')
        # field 8 (cols 65-72) had '+' which should be stripped
        self.assertEqual(fields[8].strip(), '')
        # continuation line data
        self.assertEqual(fields[9].strip(), 'URDD5')
        self.assertEqual(fields[10].strip(), '0.0')

    def test_continuation_marker_stripped_continuation_line(self):
        """A '+' continuation marker in field 9 (cols 65-72) of a continuation
        line is stripped so it doesn't appear as data.
        Tolerances: the marker field is blank, subsequent continuation data is correct.
        """
        line1 = 'CQUAD4  1       1       1       2       3       4               +'
        line2 = '+       5.0     6.0     7.0     8.0     9.0     10.0    11.0    +'
        line3 = '+       12.0'
        fields = to_fields([line1, line2, line3], 'CQUAD4')
        # line1 field 8 (cols 65-72) = '+' -> stripped
        self.assertEqual(fields[8].strip(), '')
        # line2: 8 data fields in cols 9-72, last field (cols 65-72) = '+' -> stripped
        self.assertEqual(fields[16].strip(), '')
        # line3: first continuation field
        self.assertEqual(fields[17].strip(), '12.0')

    def test_named_continuation_marker_stripped(self):
        """A named continuation marker like '+ABC' in cols 65-72 is stripped.
        Tolerances: the marker field is blank.
        """
        line1 = 'GRID           1       0     0.0     0.0     0.0       0        +G1'
        line2 = '+G1      100'
        fields = to_fields([line1, line2], 'GRID')
        # field 8 had '+G1' -> stripped
        self.assertEqual(fields[8].strip(), '')
        # continuation data
        self.assertEqual(fields[9].strip(), '100')

    def test_positive_number_in_last_field_not_stripped(self):
        """A positive number like '+1.5' in cols 65-72 must NOT be stripped.
        Tolerances: the value is preserved exactly.
        """
        # 72 chars with '+1.5' in field 9 (cols 65-72)
        line = 'CARD    1       2       3.0     4.0     5.0     6.0     7.0     +1.5    '
        self.assertEqual(len(line), 72)
        fields = to_fields([line], 'CARD')
        self.assertEqual(fields[8].strip(), '+1.5')

    def test_positive_exponent_in_last_field_not_stripped(self):
        """A positive number with exponent like '+3E5' in cols 65-72 must NOT be stripped.
        Tolerances: the value is preserved exactly.
        """
        line = 'CARD    1       2       3.0     4.0     5.0     6.0     7.0     +3E5    '
        self.assertEqual(len(line), 72)
        fields = to_fields([line], 'CARD')
        self.assertEqual(fields[8].strip(), '+3E5')

    def test_positive_decimal_in_last_field_not_stripped(self):
        """A value like '+.5' in cols 65-72 must NOT be stripped.
        Tolerances: the value is preserved exactly.
        """
        line = 'CARD    1       2       3.0     4.0     5.0     6.0     7.0     +.5     '
        self.assertEqual(len(line), 72)
        fields = to_fields([line], 'CARD')
        self.assertEqual(fields[8].strip(), '+.5')

    def test_star_continuation_marker_stripped(self):
        """A '*' continuation marker in cols 65-72 is stripped (large-to-small transition).
        Tolerances: the marker field is blank.
        """
        line1 = 'CARD           1       2     3.0     4.0     5.0     6.0       *'
        line2 = '*        100'
        fields = to_fields([line1, line2], 'CARD')
        self.assertEqual(fields[8].strip(), '')


def _strip_fields(fields: list[str]) -> list[str]:
    """strips each field and drops trailing blanks"""
    out = [field.strip() for field in fields]
    while out and out[-1] == '':
        out.pop()
    return out


class TestNastranFreeFieldDifferences(unittest.TestCase):
    """
    Where NX Nastran 2412 is more lax than pyNastran's free-field reader.

    Every case was run through NX Nastran 2412 (SOL 101, ECHO=SORT; decks from
    claude_code/nastran_freefield/run_freefield_cases.py, 2026-12-09) and the
    expected fields below are the ones the sorted bulk data echo printed.
    """

    def test_overlong_free_field_lines_raise(self):
        """
        Lines NX accepts by wrapping, which pyNastran rejects.

        NX wraps an overlong free-field line onto continuation lines: fields
        10+ go to field 2 of the next line, and an inline '+A,+A' marker pair
        in fields 10/11 is dropped. No FATAL or WARNING was issued for any of
        these. pyNastran used to keep fields 1-9 and silently drop the rest;
        it now raises CardParseSyntaxError.

        Tests (exact string match, no numeric tolerance):
         - the one-line form raises CardParseSyntaxError
         - the same card written with explicit continuation lines reads to
           the fields NX echoed for the one-line form
         - lax mode (wrap_free_field_lines) reads the one-line form to the
           same NX fields
        """
        cases = [
            # (name, one-line form, explicit-continuation form, NX echo fields)
            ('SPC1 12 fields (QRG 9-4 example)',
             'SPC1,1,123456,109,110,111,112,113,114,115,116,117',
             ['SPC1,1,123456,109,110,111,112,113,114', ',115,116,117'],
             ['SPC1', '1', '123456', '109', '110', '111', '112', '113', '114',
              '115', '116', '117']),
            ('SPC1 with inline +LINE2,+LINE2 (QRG 9-4 example)',
             'SPC1,1,123456,109,110,111,112,113,114,+LINE2,+LINE2,115,116,117',
             ['SPC1,1,123456,109,110,111,112,113,114,+LINE2', '+LINE2,115,116,117'],
             ['SPC1', '1', '123456', '109', '110', '111', '112', '113', '114',
              '115', '116', '117']),
            ('SPC1 data in field 10',
             'SPC1,1,123456,109,110,111,112,113,114,115',
             ['SPC1,1,123456,109,110,111,112,113,114', ',115'],
             ['SPC1', '1', '123456', '109', '110', '111', '112', '113', '114',
              '115']),
            ('RVDOF1 data in field 10 (pattern from models/superelements/resvec23.bdf)',
             'RVDOF1,3,109,110,111,112,113,114,115,116',
             ['RVDOF1,3,109,110,111,112,113,114,115', ',116'],
             ['RVDOF1', '3', '109', '110', '111', '112', '113', '114', '115',
              '116']),
            ('CORD2C 12 fields',
             'CORD2C,7,0,0.,0.,0.,0.,0.,1.,0.,1.,0.',
             ['CORD2C,7,0,0.,0.,0.,0.,0.,1.', ',0.,1.,0.'],
             ['CORD2C', '7', '0', '0.', '0.', '0.', '0.', '0.', '1.',
              '0.', '1.', '0.']),
            ('DMI column 11 fields',
             'DMI,ZRO,1,1,1.,1.,1.,1.,1.,2.,3.',
             ['DMI,ZRO,1,1,1.,1.,1.,1.,1.', ',2.,3.'],
             ['DMI', 'ZRO', '1', '1', '1.', '1.', '1.', '1.', '1.',
              '2.', '3.']),
            ('DMIG column 12 fields',
             'DMIG,CC,1,1,,2,3,4.0,,3,1,7.0',
             ['DMIG,CC,1,1,,2,3,4.0', ',3,1,7.0'],
             ['DMIG', 'CC', '1', '1', '', '2', '3', '4.0', '',
              '3', '1', '7.0']),
            ('GRID* large field 6 fields',
             'GRID*,500,,1.,2.,3.',
             ['GRID*,500,,1.,2.', '*,3.'],
             ['GRID*', '500', '', '1.', '2.', '3.']),
        ]
        for name, one_line, split_lines, nastran_fields in cases:
            card_name = nastran_fields[0]
            with self.subTest(name):
                with self.assertRaises(CardParseSyntaxError):
                    to_fields([one_line], card_name)
                fields = to_fields(split_lines, card_name)
                self.assertEqual(_strip_fields(fields), nastran_fields)
                lax_fields = to_fields(wrap_free_field_lines([one_line]), card_name)
                self.assertEqual(_strip_fields(lax_fields), nastran_fields)

        # end to end: read_bdf raises too; the lax reader wraps like NX
        bdf = 'BEGIN BULK\nSPC1,1,123456,109,110,111,112,113,114,115,116,117\nENDDATA\n'
        with self.assertRaises(CardParseSyntaxError):
            read_bdf(StringIO(bdf), xref=False, debug=None)
        model = BDF(debug=None)
        model.is_strict_card_parser = False
        model.read_bdf(StringIO(bdf), xref=False)
        self.assertEqual(sorted(model.spcs[1][0].nodes), list(range(109, 118)))

    def test_free_field_cases_that_match_nastran(self):
        """
        Free-field edge cases where pyNastran and NX Nastran 2412 agree.

        Both reject:
         - GRID with 11 fields: NX wraps it, then UFM 313 (illegal number of words)
         - GRID with data in field 10: NX wraps it, then UFM 313
         - small-field GRID ending in a '*A' marker: NX reads the line as
           large field, UWM 4557 + UFM 307 (illegal name 'GRID,500');
           pyNastran also switches to large field on any '*' and raises
         - GRID with '+X' in field 9 (SEID): UFM 300 (data error)
        Both accept:
         - '+01' in field 10 of a one-line GRID (dropped as a marker)

        Tests: read_bdf raises (any exception) or reads the GRID with
        xyz == [1., 2., 3.] (exact).
        """
        reject = [
            ('GRID 11 fields', 'GRID,500,,1.0,2.0,3.0,,,,999,888'),
            ('GRID data in field 10', 'GRID,500,,1.0,2.0,3.0,,,,5'),
            ('GRID *A marker in field 10', 'GRID,500,,1.,2.,3.,,,,*A'),
            ('GRID +X in field 9', 'GRID,500,,1.,2.,3.,,,+X'),
        ]
        for name, line in reject:
            with self.subTest(name):
                bdf = f'BEGIN BULK\n{line}\nENDDATA\n'
                # the error type differs per case (CardParseSyntaxError,
                # AssertionError, SyntaxError); any rejection matches Nastran
                with self.assertRaises(Exception):
                    read_bdf(StringIO(bdf), xref=False, debug=None)

        bdf = 'BEGIN BULK\nGRID,500,,1.,2.,3.,,,,+01\nENDDATA\n'
        model = read_bdf(StringIO(bdf), xref=False, debug=None)
        self.assertEqual(model.nodes[500].xyz.tolist(), [1., 2., 3.])

    def test_to_fields_and_wipe_equivalence(self):
        """Verifies to_fields_and_wipe matches wipe_empty_fields_str(to_fields(...)) on valid and invalid cards."""
        from pyNastran.bdf.bdf_interface.utils import to_fields, to_fields_and_wipe
        from pyNastran.bdf.cards.utils import wipe_empty_fields_str

        cases = [
            ('GRID', ['GRID           1             1.0     2.0     3.0']),
            ('GRID', ['GRID           1       0     1.0     2.0     3.0       0     123       5']),
            ('GRID', ['GRID           1             1.0     2.0     3.0                        +CONT']),
            ('GRID', ['GRID           1             1.0     2.0     3.0                +1.5']),
            ('GRID', ['GRID           1             1.0     2.0     3.0                +ABC']),
            ('CQUAD4', ['CQUAD4         1       1       1       2       3       4']),
            ('CHEXA', [
                'CHEXA          1       1       1       2       3       4       5       6',
                '               7       8',
            ]),
            ('CHEXA', [
                'CHEXA          1       1       1       2       3       4       5       6+C1',
                '+C1            7       8       9      10      11      12      13      14+C2',
                '+C2           15      16      17      18      19      20',
            ]),
            ('GRID', ['GRID*                  1                       0             1.0',
                      '*                    2.0             3.0']),
            ('GRID', ['GRID,1,,1.0,2.0,3.0']),
            ('EIGRL', ['EIGRL          1                             10',
                       '        MAXSET=7']),
        ]
        for card_name, lines in cases:
            with self.subTest(card_name=card_name, lines=lines):
                expected = wipe_empty_fields_str(to_fields(lines, card_name))
                actual = to_fields_and_wipe(lines, card_name)
                self.assertEqual(actual, expected)

        # Invalid cards must still raise CardParseSyntaxError
        for card_name, lines in [
            ('GRID', ['GRID    =1']),
            ('CHEXA', [
                'CHEXA          1       1       1       2       3       4       5       6',
                '              =7       8',
            ]),
            ('SPC1', ['SPC1,1,123456,109,110,111,112,113,114,115,116,117']),
        ]:
            with self.subTest(invalid=lines):
                with self.assertRaises(CardParseSyntaxError):
                    to_fields_and_wipe(lines, card_name)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
