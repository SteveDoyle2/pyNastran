"""tests the Qt/vtk-free calculator evaluator"""
import unittest

import numpy as np

from pyNastran.gui.menus.calculator.calculator_utils import (
    parse_expression, get_input_names, evaluate_tree, combine_locations,
    check_variable_name, finalize_result, VariableResolver,
    suggest_variable_name, filter_settings, settings_to_str, ResultAlias)


def _base_variables(name: str):
    """r1/r2 nodal (3 nodes), r3 elemental (2 elements), x nodal"""
    base = {
        'r1': (np.array([1., 2., 3.]), 'node'),
        'r2': (np.array([4., 5., 6.]), 'node'),
        'r3': (np.array([10., 20.]), 'centroid'),
        'x': (np.array([0., 0.5, 1.]), 'node'),
    }
    return base[name]


class TestCalculatorUtils(unittest.TestCase):
    def test_parse_evaluate(self):
        """
        Tests parse_expression/get_input_names/evaluate_tree:
         - functions, constants and local assignments aren't inputs
         - multi-line expressions evaluate the last line (atol=1e-14)
         - unsafe/invalid code (attributes, strings, subscripts, imports,
           lambdas, unknown functions, keyword args, a trailing assignment,
           empty, syntax errors) raises ValueError
        """
        tree = parse_expression('a = r1 ** 2\nb = a + r2\nsqrt(b) * pi + a')
        self.assertEqual(get_input_names(tree), ['r1', 'r2'])
        r1 = np.array([1., 2.])
        r2 = np.array([3., 5.])
        value = evaluate_tree(tree, {'r1': r1, 'r2': r2})
        np.testing.assert_allclose(value, np.sqrt(r1**2 + r2) * np.pi + r1**2, atol=1e-14)

        tree = parse_expression('where((r1 > 1) & (r1 < 3), r1, -1)')
        np.testing.assert_array_equal(evaluate_tree(tree, {'r1': np.array([1., 2., 3.])}),
                                      [-1., 2., -1.])

        bad_expressions = [
            '', '   ', 'r1.__class__', "'abc'", 'r1[0]', 'import os',
            'lambda: 1', 'open("x")', '__import__("os")', 'sqrt(r1, out=r1)',
            'a = 1', 'r1 +', '[i for i in r1]', 'np.sqrt(r1)', 'r1 if r1 else 2',
            'x = 1\nx', 'r1 = 2\nr1', 'sqrt = 2\nsqrt',
        ]
        for expression in bad_expressions:
            with self.assertRaises(ValueError, msg=expression):
                parse_expression(expression)

        with self.assertRaisesRegex(ValueError, r'use & for element-wise and'):
            parse_expression('(r1 > 0) && (r2 > 0)')
        with self.assertRaisesRegex(ValueError, r'use \| for element-wise or'):
            parse_expression('(r1 > 0) || (r2 > 0)')
        with self.assertRaisesRegex(ValueError, r'use != for not equal'):
            parse_expression('r1 ~= 0')
        with self.assertRaisesRegex(ValueError, r'use & / \| with parentheses'):
            parse_expression('(r1 > 0) and (r2 > 0)')
        with self.assertRaisesRegex(ValueError, r'use ~ for element-wise not'):
            parse_expression('not (r1 > 0)')

    def test_names_locations(self):
        """
        Tests check_variable_name, combine_locations and finalize_result:
         - reserved names (results, model variables, functions, constants,
           keywords, underscores) are rejected
         - mixing nodal/elemental inputs raises; scalars go anywhere
         - scalars are broadcast; bools -> int32; complex/wrong size raises
        """
        check_variable_name('vm')
        check_variable_name('stress_ratio2')
        for bad in ('r1', 'r12', 'x', 'eid', 'sqrt', 'pi', 'for', '_a', '1a', 'a b', ''):
            with self.assertRaises(ValueError, msg=bad):
                check_variable_name(bad)

        self.assertEqual(combine_locations({'a': 'node', 'b': None}), 'node')
        self.assertEqual(combine_locations({'a': 'centroid'}), 'centroid')
        self.assertIsNone(combine_locations({}))
        with self.assertRaises(ValueError):
            combine_locations({'a': 'node', 'b': 'centroid'})

        array, location = finalize_result(2.5, None, 3, 2, default_location='centroid')
        np.testing.assert_array_equal(array, [2.5, 2.5])
        self.assertEqual(location, 'centroid')
        array, location = finalize_result(np.array([True, False, True]), 'node', 3, 2)
        self.assertEqual(array.dtype, np.int32)
        with self.assertRaises(ValueError):
            finalize_result(np.array([1j, 2., 3.]), 'node', 3, 2)
        with self.assertRaises(ValueError):
            finalize_result(np.ones(4), 'node', 3, 2)

    def test_aliases(self):
        """
        Tests suggest_variable_name/filter_settings/settings_to_str:
         - labels become lowercase identifiers ('Max Principal' -> max_principal)
         - reserved/invalid names get a res_ prefix; taken names get _2, _3
         - filter_settings keeps only the options a result has
         - ResultAlias prints as r<icase> [settings]
        """
        self.assertEqual(suggest_variable_name('oxx', set()), 'oxx')
        self.assertEqual(suggest_variable_name('Max Principal', set()), 'max_principal')
        self.assertEqual(suggest_variable_name('von Mises (psi)', set()), 'von_mises_psi')
        self.assertEqual(suggest_variable_name('x', set()), 'res_x')
        self.assertEqual(suggest_variable_name('1st mode', set()), 'res_1st_mode')
        self.assertEqual(suggest_variable_name('!!', set()), 'res')
        self.assertEqual(suggest_variable_name('oxx', {'oxx', 'oxx_2'}), 'oxx_3')
        for label in ('for', 'sqrt', 'r12', 'Element ID'):
            check_variable_name(suggest_variable_name(label, set()))

        class FakePlate:
            def has_derivation_transform(self, i, resname):
                return True, {'derivation': ['Absolute Max', 'Max', 'Min']}
            def has_coord_transform(self, i, resname):
                return True, ['Material']
            def has_nodal_combine_transform(self, i, resname):
                return True, ['Centroid', 'Mean']
            def has_methods_table(self, i, resname):
                return True

        class FakeScalar:
            def has_coord_transform(self, i, resname):
                raise NotImplementedError()

        settings = {'min_max_method': 'Max', 'transform': 'Global',
                    'nodal_combine': 'Mean', 'methods_keys': [1], 'is_checked_disp': True}
        self.assertEqual(filter_settings(FakePlate(), 0, 'a', settings),
                         {'min_max_method': 'Max', 'nodal_combine': 'Mean', 'methods_keys': [1]})
        self.assertEqual(filter_settings(FakeScalar(), 0, 'a', settings), {})
        self.assertEqual(settings_to_str({}), '')
        self.assertEqual(settings_to_str({'methods_keys': [0, 1], 'min_max_method': 'Max'}),
                         'Max, methods=[0, 1]')
        self.assertEqual(str(ResultAlias(3)), 'r3')
        self.assertEqual(str(ResultAlias(3, {'nodal_combine': 'Centroid'})), 'r3 [Centroid]')

    def test_variable_resolver(self):
        """
        Tests VariableResolver with user variables:
         - variables use results, model variables and other variables
           (any definition order; atol=1e-14)
         - the location propagates through variables
         - undefined names, circular definitions and nodal/elemental mixes
           through a variable raise ValueError
        """
        user_variables = {
            'mag': 'sqrt(r1**2 + r2**2)',
            'scaled': 'mag * k',
            'k': '2.0',
            'elem': 'r3 / 10',
        }
        resolver = VariableResolver(_base_variables, user_variables)
        value, location = resolver.evaluate('scaled + x')
        expected = 2. * np.sqrt(np.array([1., 2., 3.])**2 + np.array([4., 5., 6.])**2) + [0., 0.5, 1.]
        np.testing.assert_allclose(value, expected, atol=1e-14)
        self.assertEqual(location, 'node')

        value, location = resolver.resolve('k')
        self.assertEqual(value, 2.0)
        self.assertIsNone(location)

        value, location = resolver.evaluate('elem * k')
        np.testing.assert_allclose(value, [2., 4.], atol=1e-14)
        self.assertEqual(location, 'centroid')

        with self.assertRaises(ValueError):
            resolver.evaluate('mag + elem')
        with self.assertRaises(ValueError):
            resolver.evaluate('missing + 1')

        cyclic = {'a': 'b + 1', 'b': 'c * 2', 'c': 'a'}
        resolver = VariableResolver(_base_variables, cyclic)
        with self.assertRaisesRegex(ValueError, 'circular'):
            resolver.evaluate('a')

        # wrong number of arguments (TypeError) -> ValueError
        resolver = VariableResolver(_base_variables, {})
        with self.assertRaises(ValueError):
            resolver.evaluate('hypot(r1)')

        # operator hints on evaluation errors (^ -> bitwise xor, ** -> exponent, etc.)
        with self.assertRaisesRegex(ValueError, r'\^ = bitwise xor.*\*\* = exponent'):
            resolver.evaluate('sqrt(r1^2 + log10(r2))')
        with self.assertRaisesRegex(ValueError, r'& = bitwise/boolean and.*parenthesize'):
            resolver.evaluate('r1 > 0 & r2 < 5')
        with self.assertRaisesRegex(ValueError, r'chained comparisons'):
            resolver.evaluate('0 < r1 < 5')
        with self.assertRaisesRegex(ValueError, r'~ = bitwise/boolean not'):
            resolver.evaluate('~r1')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
