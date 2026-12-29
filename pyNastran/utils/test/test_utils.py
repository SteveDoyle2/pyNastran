# -*- coding: utf-8 -*-

import io
import logging
import os
import sys
import unittest

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.utils import (
    is_binary_file, object_methods, object_attributes, object_stats,
    print_bad_path, int_version, set_log_level, temporary_log_level)
from pyNastran.utils.dev import list_print
from pyNastran.utils.mathematics import (
    get_abs_max, get_max_index, get_min_index, get_abs_index,
    is_list_ranged, gauss, grms,
    list_print, print_annotated_matrix, print_matrix,
)
from pyNastran.utils.dev import get_files_of_type
from pyNastran.utils.numpy_utils import index_of
from pyNastran.bdf.cards.aero.dynamic_loads import von_karman_psd, dryden_psd


PKG_PATH = pyNastran.__path__[0]

class A1:
    def __init__(self):
        self.a = 5
        self._a = self.a**2

    def getA(self):
        return self.a

    def _getA(self):
        return self.a


class B1(A1):
    c = 7
    def __init__(self, b):
        A1.__init__(self)
        self.b = b
        self._b = b**2

    def getB(self):
        return self.b

    def _getB(self):
        return self.b


class TestUtils(unittest.TestCase):
    def test_annotated_matrix(self):
        A = np.arange(12).reshape(3, 4)
        B = A.astype('float64')
        msg = print_annotated_matrix(A)
        msg = print_annotated_matrix(B)
        msg = print_matrix(A)
        msg = print_matrix(B)
        msg = list_print(B.ravel().tolist())

    def test_int_version(self):
        """tests int_version"""
        assert int_version('numpy', '1.20.0rc1') == [1, 20, 0], int_version('numpy', '1.20.0rc1')
        assert int_version('scipy', '1.6.0rc2') == [1, 6, 0], int_version('scipy', '1.6.0rc2')
        assert int_version('scipy', '2.0.0rc1') == [2, 0, 0], int_version('scipy', '2.0.0rc1')
        assert int_version('matplotlib', '3.3.3') == [3, 3, 3], int_version('matplotlib', '3.3.3')
        assert int_version('matplotlib', '3.5.0b1'), int_version('matplotlib', '3.5.0')
        assert int_version('matplotlib', '3.9.1.post1'), int_version('matplotlib', '3.9.1')
        assert int_version('pyNastran', '1.4.0+dev.8913610a0') == [1, 4, 0], int_version('pyNastran', '1.4.0+dev.8913610a0')

    def test_object_stats(self):
        """tests object_stats"""
        b = B1(42)
        out = object_stats(b, mode='public', keys_to_skip=None, filter_properties=False)
        assert len(out) > 0, out
        str(out)

    def test_list_print_numpy_scalars(self):
        """numpy scalars (np.int64 isn't an int) format like python ones; exact strings"""
        stdout = sys.stdout
        sys.stdout = captured = io.StringIO()
        try:
            msg_np = list_print([np.int64(3), np.int32(4), np.float32(1.5),
                                 np.float64(2.5), np.complex64(1+2j)])
        finally:
            sys.stdout = stdout
        msg_py = list_print([3, 4, 1.5, 2.5, 1+2j])
        assert msg_np == msg_py, (msg_np, msg_py)
        assert captured.getvalue() == '', captured.getvalue()  # no 'not supported' print

    def test_gauss(self):
        """tests ``gauss``"""
        gauss(1)
        gauss(2)
        gauss(3)
        gauss(4)
        gauss(5)
        with self.assertRaises(NotImplementedError):
            gauss(6)

    def test_print_bad_path(self):
        """tests ``print_bad_path``"""
        # passed: C:\work
        with open('junk_good.txt', 'w'):
            pass
        bad = print_bad_path('junk_bad.txt')
        good = print_bad_path('junk_good.txt')
        assert bad.count('failed') == 1, bad
        assert good.count('failed') == 0, good
        os.remove('junk_good.txt')

    def test_get_files_of_type(self):
        """tests the get_files_of_type function"""
        model_path = os.path.join('some_incorrect_path')
        files = get_files_of_type(
            model_path, extension='.op2', max_size_mb=1.0,
            limit_file='no_dig.txt')
        assert len(files) == 0, files

        model_path = os.path.join(PKG_PATH, '..', 'models')
        op2_files = get_files_of_type(
            model_path, extension='.op2', max_size_mb=1.0,
            limit_file='no_dig.txt')
        assert len(op2_files) > 0, op2_files
        #assert len(op2_files) == 98, len(op2_files)

    def test_is_list_ranged(self):
        """tests the is_list_ranged function"""
        self.assertTrue(is_list_ranged(0.0, [0.5], 1.0))
        self.assertTrue(is_list_ranged(0.0, [0.5, 0.6], 1.0))
        self.assertTrue(is_list_ranged(0.0, [0.0, 1.0, 0.5], 1.0))
        self.assertTrue(is_list_ranged(0.0, [1.0], 1.0))
        self.assertFalse(is_list_ranged(0.0, [1.1], 1.0))
        self.assertFalse(is_list_ranged(0.0, [0.5, 1.1], 1.0))

    def test_get_maxminabs_index(self):
        """
        Gets the maximum values of a 2D array along an axis
        """
        data = np.array([
            [4.0, 2.2, 3.0, 5.0, 2.2],  # subcase 1
            [4.1, 2.1, 3.1, 5.1, 2.1],
        ], dtype='float64')
        min_values, min_index = get_min_index(data, axis=1)
        max_values, max_index = get_max_index(data, axis=1)
        abs_values, abs_index = get_abs_index(data, axis=1)

        #print(min_index, min_values)
        #print(max_index, max_values)
        assert np.array_equal(min_index, [0, 1, 0, 0, 1]), min_index
        assert np.array_equal(max_index, [1, 0, 1, 1, 0]), max_index
        assert np.array_equal(abs_index, [1, 0, 1, 1, 0]), abs_index

        assert np.array_equal(min_values, [4.0, 2.1, 3.0, 5.0, 2.1]), min_values
        assert np.array_equal(max_values, [4.1, 2.2, 3.1, 5.1, 2.2]), max_values
        assert np.array_equal(abs_values, [4.1, 2.2, 3.1, 5.1, 2.2]), abs_values

        min_values = np.array([-1.1, -1.0, -1., 0.0, 4.1])
        max_values = np.array([-1.0, +0.9, 1.1, 0.2, 4.2])
        abs_values = np.array([-1.1, -1.0, 1.1, 0.2, 4.2])
        abs_max = get_abs_max(min_values, max_values)
        assert np.allclose(abs_max, abs_values), abs_max - abs_values

    def test_is_binary(self):
        """tests if a file is binary"""
        bdf_filename = os.path.join(PKG_PATH, '..', 'models', 'solid_bending', 'solid_bending.bdf')
        op2_filename = os.path.join(PKG_PATH, '..', 'models', 'solid_bending', 'solid_bending.op2')
        self.assertTrue(is_binary_file(op2_filename))
        self.assertFalse(is_binary_file(bdf_filename))

    def _test_list_print(self):  # pragma: no cover
        #self.b = B(7)
        """tests the list_print method, which is a nice way to write a 2d array"""
        self.assertEqual(list_print(None), 'None')
        #self.assertRaises(TypeError, lambda: list_print(None))

        for ai, bi in [([], '[]'), (np.array([]), '[]'), (tuple(), '[]')]:
            self.assertEqual(list_print(ai), bi)
        expected_array_str = (
            '[[1         ,2         ,3         ],\n'
            ' [4         ,5         ,6         ],\n'
            ' [7         ,8         ,9         ]]'
        )
        #self.assertEqual(
        #    list_print(np.array([(1, 2, 3), (4, 5, 6), (7, 8, 9)]), float_fmt='%-10g'),
        #    expected_array_str)
        #self.assertEqual(
        #    list_print(np.array([(1., 2, 3.), (4., 5., 6), (7., 8, 9)]), float_fmt='%-10g'),
        #    expected_array_str)

        expected_array_str = (
            '[[1.1       ,2.234     ,3.00001   ],\n'
            ' [4.001     ,5         ,6.2       ]]'
        )
        #self.assertEqual(
        #    list_print(np.array([(1.1, 2.234, 3.00001), (4.001, 5.0000005, 6.2)]), float_fmt='%-10g'),
        #    expected_array_str)

        self.assertEqual(list_print(['a', None, 11, '']), '[a, None, 11, ]')
        self.assertEqual(list_print(('a', None, 11, '')), '[a, None, 11, ]')

    def test_object_methods_introspection(self):
        """object methods determines the public/private methods of a class"""
        b = B1(7)
        b._getB()
        b.getB()
        b._getA()
        b.getA()
        methods = object_methods(b)
        self.assertEqual(methods, ['getA', 'getB'])

        methods = object_methods(b, "private")
        self.assertEqual(methods, ['_getA', '_getB'])

        methods = object_methods(b, "both")
        self.assertEqual(methods, ['_getA', '_getB', 'getA', 'getB'])

        methods = object_methods(b, "all")
        self.assertEqual(methods, ['__init__', '_getA', '_getB', 'getA',
                                   'getB'])

    def test_object_attributes_introspection(self):
        """object methods determines the public/private attributes of a class"""
        b = B1(7)
        attributes = object_attributes(b)
        self.assertEqual(attributes, ['a', 'b', 'c'])

        attributes = object_attributes(b, "private")
        self.assertEqual(attributes, ['_a', '_b'])

        attributes = object_attributes(b, "both")
        self.assertEqual(attributes, ['_a', '_b', 'a', 'b', 'c'])

    def test_object_attributes_introspection_2(self):
        """object methods determines the public/private attributes of a class"""
        b = B1(7)
        attributes = object_attributes(b, "all")
        version_info = sys.version_info
        expected = [
            #'__class__', '__delattr__', '__dict__',
            #'__doc__', '__eq__', '__format__', '__ge__', '__getattribute__',
            #'__gt__', '__hash__', '__le__', '__lt__', '__module__',
            #'__ne__', '__new__', '__reduce__', '__reduce_ex__', '__repr__',
            #'__setattr__', '__sizeof__', '__str__', '__subclasshook__',
            #'__weakref__', '__dir__', '__init_subclass__',
            '_a', '_b', 'a', 'b', 'c',
        ]
        #if version_info[1] == 11:
            #expected.append('__getstate__')

        #print('\nactual   = %s' % ','.join(list(sorted(attributes))))
        #print('expected = %s' % ','.join(list(sorted(expected))))
        #extra = set(attributes) - set(expected)
        #missing = set(expected) - set(attributes)
        #sorted_attributes = list(sorted(expected))
        #msg = f'attributes={sorted_attributes} extra={extra} missing={missing}'
        #self.assertEqual(list(sorted(attributes)), list(sorted(expected)), msg)

        missing = set(expected) - set(attributes)
        sorted_attributes = list(sorted(expected))
        msg = f'attributes={sorted_attributes} missing={missing}'
        assert len(missing) == 0, msg


class TestGrms(unittest.TestCase):
    """Tests for grms, von_karman_psd, and dryden_psd."""

    def test_grms_flat_psd(self):
        """Flat PSD from 10-1000 Hz: integral = PSD*(1000-10), GRMS = sqrt(990)."""
        freq = np.logspace(1, 3, 200)
        psd = np.ones_like(freq)
        result = grms(freq, psd)
        expected = np.sqrt(990.0)
        np.testing.assert_allclose(result, expected, rtol=1e-10)

    def test_grms_power_law_slope(self):
        """PSD = f^2 from 1-10 Hz: integral = (10^3 - 1)/3 = 333."""
        freq = np.logspace(0, 1, 100)
        psd = freq**2
        result = grms(freq, psd)
        expected = np.sqrt(333.0)
        np.testing.assert_allclose(result, expected, rtol=1e-10)

    def test_grms_negative_slope(self):
        """PSD = 1/f^2 from 1-100 Hz: integral = 1 - 0.01 = 0.99."""
        freq = np.logspace(0, 2, 200)
        psd = 1.0 / freq**2
        result = grms(freq, psd)
        expected = np.sqrt(0.99)
        np.testing.assert_allclose(result, expected, rtol=1e-10)

    def test_grms_slope_minus_one(self):
        """PSD = 1/f (m=-1 special case): integral = ln(100)."""
        freq = np.logspace(0, 2, 200)
        psd = 1.0 / freq
        result = grms(freq, psd)
        expected = np.sqrt(np.log(100.0))
        np.testing.assert_allclose(result, expected, rtol=1e-10)

    def test_grms_2d_input(self):
        """2D PSD array: each row integrated independently."""
        freq = np.logspace(0, 2, 100)
        psd_row1 = np.ones_like(freq)  # integral = 99
        psd_row2 = 2.0 * np.ones_like(freq)  # integral = 198
        psd = np.vstack([psd_row1, psd_row2])
        result = grms(freq, psd)
        np.testing.assert_allclose(result[0], np.sqrt(99.0), rtol=1e-10)
        np.testing.assert_allclose(result[1], np.sqrt(198.0), rtol=1e-10)

    def test_von_karman_psd_positive(self):
        """Von Karman PSD should be positive for all positive omega."""
        omega = np.logspace(-2, 3, 500)
        psd = von_karman_psd(omega, sigma=10.0, L=2500.0, V=800.0)
        assert np.all(psd > 0)

    def test_von_karman_psd_integrates_to_sigma_squared(self):
        """Integral of Von Karman PSD over all omega should equal sigma^2.

        Tolerance: rtol=0.01 because we truncate the integral at finite bounds.
        """
        sigma = 10.0
        L = 2500.0
        V = 800.0
        omega = np.logspace(-4, 4, 5000)
        psd = von_karman_psd(omega, sigma, L, V)
        rms = grms(omega, psd)
        np.testing.assert_allclose(rms**2, sigma**2, rtol=0.01)

    def test_dryden_psd_positive(self):
        """Dryden PSD should be positive for all positive omega."""
        omega = np.logspace(-2, 3, 500)
        psd = dryden_psd(omega, sigma=10.0, L=2500.0, V=800.0)
        assert np.all(psd > 0)

    def test_dryden_psd_integrates_to_sigma_squared(self):
        """Integral of Dryden PSD over all omega should equal sigma^2."""
        sigma = 10.0
        L = 2500.0
        V = 800.0
        omega = np.logspace(-4, 4, 5000)
        psd = dryden_psd(omega, sigma, L, V)
        rms = grms(omega, psd)
        np.testing.assert_allclose(rms**2, sigma**2, rtol=0.01)


class TestIndexOf(unittest.TestCase):
    def test_index_of(self):
        """
        index_of on sorted, unsorted, and empty ids

        Tests (exact; integer indices):
         - ids[index] == values for unsorted ids (where searchsorted is wrong)
         - empty values -> empty index
         - a missing value raises KeyError with the id name
        """
        ids = np.array([30, 10, 20, 5])
        values = np.array([20, 5, 30, 20])
        index = index_of(ids, values, name='element')
        assert np.array_equal(ids[index], values), index
        assert np.array_equal(index, [2, 3, 0, 2]), index

        sorted_ids = np.sort(ids)
        assert np.array_equal(index_of(sorted_ids, values), np.searchsorted(sorted_ids, values))
        assert len(index_of(ids, np.array([], dtype='int32'))) == 0

        with self.assertRaisesRegex(KeyError, r'element ids=\[7, 99\]'):
            index_of(ids, np.array([10, 99, 7]), name='element')
        with self.assertRaises(KeyError):
            index_of(np.array([], dtype='int32'), np.array([1]))


class TestTemporaryLogLevel(unittest.TestCase):
    def test_set_log_level(self):
        log = SimpleLogger(level='debug')
        set_log_level(log, 'ERROR')
        self.assertEqual(log.level, 'error')
        set_log_level(log, 'info')
        self.assertEqual(log.level, 'info')

        class LegacyLogger:
            def __init__(self, level: str) -> None:
                self.level = level

        legacy = LegacyLogger('debug')
        set_log_level(legacy, 'WARNING')
        self.assertEqual(legacy.level, 'warning')

        std_log = logging.getLogger('pyNastran.test.set_log_level')
        set_log_level(std_log, 'error')
        self.assertEqual(std_log.level, logging.ERROR)
        set_log_level(std_log, logging.DEBUG)
        self.assertEqual(std_log.level, logging.DEBUG)

    def test_simple_logger(self):
        log = SimpleLogger(level='debug')
        with temporary_log_level(log, 'ERROR'):
            self.assertEqual(log.level, 'error')
        self.assertEqual(log.level, 'debug')

    def test_cpylog_16_style_logger(self):
        class LegacyLogger:
            def __init__(self, level: str) -> None:
                self.level = level

        log = LegacyLogger('info')
        with temporary_log_level(log, 'ERROR'):
            self.assertEqual(log.level, 'error')
        self.assertEqual(log.level, 'info')

    def test_stdlib_logging_logger(self):
        for initial_level in (logging.NOTSET, logging.INFO):
            log = logging.getLogger(f'pyNastran.test.temp_level.{initial_level}')
            log.setLevel(initial_level)
            with temporary_log_level(log, 'ERROR'):
                self.assertEqual(log.level, logging.ERROR)
                log.warning('should not raise TypeError')
            self.assertEqual(log.level, initial_level)

    def test_restores_on_exception(self):
        log = SimpleLogger(level='info')
        with self.assertRaises(RuntimeError):
            with temporary_log_level(log, 'ERROR'):
                self.assertEqual(log.level, 'error')
                raise RuntimeError('boom')
        self.assertEqual(log.level, 'info')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
