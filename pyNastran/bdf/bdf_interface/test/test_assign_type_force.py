"""tests assign_type_force.py functions"""
import unittest
import warnings
from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
from pyNastran.bdf.bdf_interface.assign_type_force import (
    force_integer,
    _force_integer,
    force_double,
    force_integer_or_blank,
    force_double_or_blank,
    force_double_or_string,
    lax_double_or_blank,
    parse_components,
    parse_components_or_blank,
)


class _FieldOnlyCard:
    """Minimal duck-typed card without a .card attribute to exercise the AttributeError fallback."""
    def __init__(self, fields):
        self._fields = list(fields)

    def field(self, i):
        if 0 <= i < len(self._fields):
            return self._fields[i]
        return None

    def __repr__(self):
        return repr(self._fields)


class TestAssignTypeForce(unittest.TestCase):
    """Comprehensive tests for assign_type_force.py."""

    def test_force_integer_helper(self):
        """Tests _force_integer string parsing."""
        self.assertEqual(_force_integer('7.'), 7)
        self.assertEqual(_force_integer('7.0'), 7)
        self.assertEqual(_force_integer('7.000'), 7)
        self.assertEqual(_force_integer('-3.0'), -3)
        self.assertEqual(_force_integer('0.'), 0)

        with self.assertRaises(ValueError):
            _force_integer('1.5')
        with self.assertRaises(ValueError):
            _force_integer('-2.01')
        with self.assertRaises(ValueError):
            _force_integer('1.2.3')
        with self.assertRaises(ValueError):
            _force_integer('123')
        with self.assertRaises(ValueError):
            _force_integer('1.a')
        with self.assertRaises(ValueError):
            _force_integer('a.0')

    def test_force_integer(self):
        """Tests force_integer across string, int, float, blank, out-of-range, and fallback paths."""
        # int passthrough (has_none=False preserves native int)
        self.assertEqual(force_integer(BDFCard([42], has_none=False), 0, 'f'), 42)
        self.assertEqual(force_integer(BDFCard(['-5'], has_none=False), 0, 'f'), -5)

        # string float with zero decimal part
        self.assertEqual(force_integer(BDFCard(['7.'], has_none=False), 0, 'f'), 7)
        self.assertEqual(force_integer(BDFCard(['7.00'], has_none=False), 0, 'f'), 7)

        # string float with non-zero decimal or multiple dots -> SyntaxError
        with self.assertRaises(SyntaxError):
            force_integer(BDFCard(['7.5'], has_none=False), 0, 'f')
        with self.assertRaises(SyntaxError):
            force_integer(BDFCard(['1.2.3'], has_none=False), 0, 'f')

        # native float emits UserWarning and truncates to int
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            self.assertEqual(force_integer(BDFCard([3.0], has_none=False), 0, 'f'), 3)
        self.assertEqual(len(caught), 1)
        self.assertIn('must be an integer', str(caught[0].message))

        # empty string (has_none=False), None, out-of-range, invalid type -> SyntaxError
        with self.assertRaises(SyntaxError):
            force_integer(BDFCard([''], has_none=False), 0, 'f')
        with self.assertRaises(SyntaxError):
            force_integer(BDFCard([None]), 0, 'f')
        with self.assertRaises(SyntaxError):
            force_integer(BDFCard([1], has_none=False), 5, 'f')
        with self.assertRaises(SyntaxError):
            force_integer(BDFCard([object()], has_none=False), 0, 'f')

        # duck-typed card fallback (AttributeError -> card.field)
        self.assertEqual(force_integer(_FieldOnlyCard(['12']), 0, 'f'), 12)
        with self.assertRaises(SyntaxError):
            force_integer(_FieldOnlyCard(['12']), 3, 'f')

    def test_force_double(self):
        """Tests force_double across string, float, int, Nastran notation, blank, and fallback paths."""
        # float passthrough (has_none=False preserves native float)
        self.assertEqual(force_double(BDFCard([2.5], has_none=False), 0, 'f'), 2.5)

        # string floats and Nastran shorthand
        self.assertEqual(force_double(BDFCard(['3.14'], has_none=False), 0, 'f'), 3.14)
        self.assertEqual(force_double(BDFCard(['1-9'], has_none=False), 0, 'f'), 1e-9)
        self.assertEqual(force_double(BDFCard(['1.D+3'], has_none=False), 0, 'f'), 1e3)
        self.assertEqual(force_double(BDFCard(['4'], has_none=False), 0, 'f'), 4.0)

        # native integer emits UserWarning and coerces to float
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            val = force_double(BDFCard([5], has_none=False), 0, 'f', end='\nextra')
        self.assertEqual(val, 5.0)
        self.assertIsInstance(val, float)
        self.assertEqual(len(caught), 1)
        self.assertIn('extra', str(caught[0].message))

        # empty string (has_none=False), invalid string, None, out-of-range -> SyntaxError
        with self.assertRaises(SyntaxError) as ctx:
            force_double(BDFCard([''], has_none=False), 0, 'f', end='\ncontext')
        self.assertIn('context', str(ctx.exception))

        with self.assertRaises(SyntaxError):
            force_double(BDFCard(['abc'], has_none=False), 0, 'f')
        with self.assertRaises(SyntaxError):
            force_double(BDFCard([None]), 0, 'f')
        with self.assertRaises(SyntaxError):
            force_double(BDFCard([1.0], has_none=False), 4, 'f')

        # duck-typed card fallback
        self.assertEqual(force_double(_FieldOnlyCard(['1.5']), 0, 'f'), 1.5)
        with self.assertRaises(SyntaxError):
            force_double(_FieldOnlyCard(['1.5']), 2, 'f')

    def test_force_integer_or_blank(self):
        """Tests force_integer_or_blank including Nastran float strings, blanks, and fallbacks."""
        # native int passthrough
        self.assertEqual(force_integer_or_blank(BDFCard([42], has_none=False), 0, 'f'), 42)
        self.assertEqual(force_integer_or_blank(BDFCard(['-7'], has_none=False), 0, 'f'), -7)

        # string float and Nastran shorthand with decimal
        self.assertEqual(force_integer_or_blank(BDFCard(['3.0'], has_none=False), 0, 'f'), 3)
        self.assertEqual(force_integer_or_blank(BDFCard(['1.5+2'], has_none=False), 0, 'f'), 150)
        self.assertEqual(force_integer_or_blank(BDFCard(['2.D+1'], has_none=False), 0, 'f'), 20)

        # invalid string with decimal -> SyntaxError
        with self.assertRaises(SyntaxError):
            force_integer_or_blank(BDFCard(['1.abc'], has_none=False), 0, 'f')

        # empty string, whitespace-only string, None, out-of-range (pos & neg) -> default
        self.assertEqual(force_integer_or_blank(BDFCard([''], has_none=False), 0, 'f', default=9), 9)
        self.assertEqual(force_integer_or_blank(BDFCard(['   '], has_none=False), 0, 'f', default=8), 8)
        self.assertEqual(force_integer_or_blank(BDFCard([None]), 0, 'f', default=7), 7)
        self.assertEqual(force_integer_or_blank(BDFCard([1], has_none=False), 5, 'f', default=6), 6)
        self.assertEqual(force_integer_or_blank(BDFCard([1], has_none=False), -10, 'f', default=5), 5)

        # native non-int (e.g., raw float with has_none=False) -> SyntaxError
        with self.assertRaises(SyntaxError):
            force_integer_or_blank(BDFCard([3.5], has_none=False), 0, 'f')

        # duck-typed card fallback
        self.assertEqual(force_integer_or_blank(_FieldOnlyCard(['11']), 0, 'f'), 11)
        self.assertEqual(force_integer_or_blank(_FieldOnlyCard(['11']), 3, 'f', default=99), 99)

    def test_force_double_or_blank(self):
        """Tests force_double_or_blank including warnings, Nastran notation, blanks, and fallbacks."""
        # native float passthrough
        self.assertEqual(force_double_or_blank(BDFCard([3.14], has_none=False), 0, 'f'), 3.14)

        # native integer emits warning and coerces to float
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            val = force_double_or_blank(BDFCard([5], has_none=False), 0, 'f')
        self.assertEqual(val, 5.0)
        self.assertIsInstance(val, float)
        self.assertEqual(len(caught), 1)

        # string integer emits warning and coerces to float
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            val = force_double_or_blank(BDFCard(['10'], has_none=False), 0, 'f')
        self.assertEqual(val, 10.0)
        self.assertEqual(len(caught), 1)

        # Nastran notation with and without decimal, plus '.' -> 0.0
        self.assertEqual(force_double_or_blank(BDFCard(['1.-3'], has_none=False), 0, 'f'), 1e-3)
        self.assertEqual(force_double_or_blank(BDFCard(['1-3'], has_none=False), 0, 'f'), 1e-3)
        self.assertEqual(force_double_or_blank(BDFCard([' . '], has_none=False), 0, 'f'), 0.0)

        # invalid strings (with and without decimal) -> SyntaxError
        with self.assertRaises(SyntaxError):
            force_double_or_blank(BDFCard(['1.abc'], has_none=False), 0, 'f')
        with self.assertRaises(SyntaxError):
            force_double_or_blank(BDFCard(['abc'], has_none=False), 0, 'f')

        # empty string, whitespace string, None, out-of-range (pos & neg), other object -> default
        self.assertEqual(force_double_or_blank(BDFCard([''], has_none=False), 0, 'f', default=2.0), 2.0)
        self.assertEqual(force_double_or_blank(BDFCard(['   '], has_none=False), 0, 'f', default=3.0), 3.0)
        self.assertEqual(force_double_or_blank(BDFCard([None]), 0, 'f', default=4.0), 4.0)
        self.assertEqual(force_double_or_blank(BDFCard([1.0], has_none=False), 5, 'f', default=5.0), 5.0)
        self.assertEqual(force_double_or_blank(BDFCard([1.0], has_none=False), -10, 'f', default=6.0), 6.0)
        self.assertEqual(force_double_or_blank(BDFCard([object()], has_none=False), 0, 'f', default=7.0), 7.0)

        # duck-typed card fallback
        self.assertEqual(force_double_or_blank(_FieldOnlyCard(['2.5']), 0, 'f'), 2.5)
        self.assertEqual(force_double_or_blank(_FieldOnlyCard(['2.5']), 2, 'f', default=8.0), 8.0)

    def test_force_double_or_string(self):
        """Tests force_double_or_string across floats, strings, ints, blanks, spaces, and fallbacks."""
        # native float passthrough
        self.assertEqual(force_double_or_string(BDFCard([1.25], has_none=False), 0, 'f'), 1.25)

        # native integer emits warning and coerces to float
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            val = force_double_or_string(BDFCard([7], has_none=False), 0, 'f')
        self.assertEqual(val, 7.0)
        self.assertIsInstance(val, float)
        self.assertEqual(len(caught), 1)

        # plain string fast path and non-alpha prefix string fallback (line 247)
        self.assertEqual(force_double_or_string(BDFCard(['cat'], has_none=False), 0, 'f'), 'CAT')
        self.assertEqual(force_double_or_string(BDFCard(['_abc'], has_none=False), 0, 'f'), '_ABC')

        # embedded space in Nastran float strips spaces and updates card.card[ifield]
        card = BDFCard(['-9. 31-4'], has_none=False)
        self.assertEqual(force_double_or_string(card, 0, 'f'), -9.31e-4)
        self.assertEqual(card.card[0], '-9.31-4')

        # whitespace-only string warns and raises RuntimeError
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            with self.assertRaises(RuntimeError):
                force_double_or_string(BDFCard(['   '], has_none=False), 0, 'f')
        self.assertEqual(len(caught), 1)

        # empty string, None, out-of-range, invalid strings with space/digit/dash -> SyntaxError
        with self.assertRaises(SyntaxError):
            force_double_or_string(BDFCard([''], has_none=False), 0, 'f')
        with self.assertRaises(SyntaxError):
            force_double_or_string(BDFCard([None]), 0, 'f')
        with self.assertRaises(SyntaxError):
            force_double_or_string(BDFCard([1.0], has_none=False), 5, 'f')
        with self.assertRaises(SyntaxError) as ctx:
            force_double_or_string(BDFCard(['1ABC'], has_none=False), 0, 'f', end='\nendmsg')
        self.assertIn('endmsg', str(ctx.exception))
        with self.assertRaises(SyntaxError):
            force_double_or_string(BDFCard(['VON MISES'], has_none=False), 0, 'f')

        # duck-typed card fallback
        self.assertEqual(force_double_or_string(_FieldOnlyCard(['mat1']), 0, 'f'), 'MAT1')
        self.assertEqual(force_double_or_string(_FieldOnlyCard(['2.5']), 0, 'f'), 2.5)

    def test_lax_double_or_blank(self):
        """Tests lax_double_or_blank coercions, defaults, and errors."""
        val = lax_double_or_blank(BDFCard([5], has_none=False), 0, 'f')
        self.assertEqual(val, 5.0)
        self.assertIsInstance(val, float)

        val2 = lax_double_or_blank(BDFCard(['12'], has_none=False), 0, 'f')
        self.assertEqual(val2, 12.0)
        self.assertIsInstance(val2, float)

        self.assertEqual(lax_double_or_blank(BDFCard(['2.5'], has_none=False), 0, 'f'), 2.5)
        self.assertEqual(lax_double_or_blank(BDFCard([None]), 0, 'f', default=9.0), 9.0)
        self.assertEqual(lax_double_or_blank(BDFCard([1.0]), 5, 'f', default=3.0), 3.0)

        with self.assertRaises(SyntaxError):
            lax_double_or_blank(BDFCard(['abc']), 0, 'f')

    def test_parse_components(self):
        """Tests parse_components including out-of-range, empty string, and duck-typed fallback."""
        self.assertEqual(parse_components(BDFCard(['123'], has_none=False), 0, 'c'), '123')
        self.assertEqual(parse_components(BDFCard(['1 2 3'], has_none=False), 0, 'c'), '123')
        self.assertEqual(parse_components(BDFCard(['3 2 1'], has_none=False), 0, 'c'), '123')
        self.assertEqual(parse_components(BDFCard([654], has_none=False), 0, 'c'), '456')

        # out-of-range, empty string, None, whitespace-only -> SyntaxError
        with self.assertRaises(SyntaxError):
            parse_components(BDFCard(['1'], has_none=False), 5, 'c')
        with self.assertRaises(SyntaxError):
            parse_components(BDFCard([''], has_none=False), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components(BDFCard([None]), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components(BDFCard(['   '], has_none=False), 0, 'c')

        # duck-typed card fallback
        self.assertEqual(parse_components(_FieldOnlyCard(['135']), 0, 'c'), '135')
        with self.assertRaises(SyntaxError):
            parse_components(_FieldOnlyCard(['135']), 2, 'c')

        # 0 mixed with positive, invalid component digit, duplicate component -> SyntaxError
        with self.assertRaises(SyntaxError):
            parse_components(BDFCard(['012'], has_none=False), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components(BDFCard(['7'], has_none=False), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components(BDFCard(['112'], has_none=False), 0, 'c')

    def test_parse_components_or_blank(self):
        """Tests parse_components_or_blank across all valid, blank, default, and error cases."""
        # valid fast-path strings
        self.assertEqual(parse_components_or_blank(BDFCard(['0'], has_none=False), 0, 'c'), '0')
        self.assertEqual(parse_components_or_blank(BDFCard(['1'], has_none=False), 0, 'c'), '1')
        self.assertEqual(parse_components_or_blank(BDFCard(['123456'], has_none=False), 0, 'c'), '123456')

        # embedded whitespace and unsorted components
        self.assertEqual(parse_components_or_blank(BDFCard(['1 2 3'], has_none=False), 0, 'c'), '123')
        self.assertEqual(parse_components_or_blank(BDFCard(['321'], has_none=False), 0, 'c'), '123')
        self.assertEqual(parse_components_or_blank(BDFCard(['6 4 2'], has_none=False), 0, 'c'), '246')

        # blanks and out-of-range return default
        self.assertEqual(parse_components_or_blank(BDFCard([None]), 0, 'c'), '0')
        self.assertEqual(parse_components_or_blank(BDFCard([None]), 0, 'c', default=''), '')
        self.assertEqual(parse_components_or_blank(BDFCard([''], has_none=False), 0, 'c', default='123'), '123')
        self.assertEqual(parse_components_or_blank(BDFCard(['   '], has_none=False), 0, 'c', default='456'), '456')
        self.assertEqual(parse_components_or_blank(BDFCard(['1'], has_none=False), 5, 'c', default='0'), '0')
        self.assertEqual(parse_components_or_blank(BDFCard(['1'], has_none=False), -10, 'c', default='0'), '0')

        # duck-typed card fallback
        self.assertEqual(parse_components_or_blank(_FieldOnlyCard(['246']), 0, 'c'), '246')
        self.assertEqual(parse_components_or_blank(_FieldOnlyCard(['246']), 2, 'c', default='0'), '0')

        # decimal -> SyntaxError
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['1.0'], has_none=False), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['.'], has_none=False), 0, 'c')

        # non-integer string -> SyntaxError
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['abc'], has_none=False), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['1b'], has_none=False), 0, 'c')

        # 0 mixed with positive components -> SyntaxError
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['01'], has_none=False), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['102'], has_none=False), 0, 'c')

        # invalid component digit (>6 or negative) -> SyntaxError
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['7'], has_none=False), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['-1'], has_none=False), 0, 'c')

        # duplicate components -> SyntaxError
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['112'], has_none=False), 0, 'c')
        with self.assertRaises(SyntaxError):
            parse_components_or_blank(BDFCard(['4524'], has_none=False), 0, 'c')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
