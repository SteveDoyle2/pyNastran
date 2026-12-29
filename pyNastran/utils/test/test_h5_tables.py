"""tests for the h5py-style PyTables wrapper (pyNastran.utils.h5_tables)"""
import os
import unittest
from pathlib import Path

import numpy as np

try:
    from pyNastran.utils import h5_tables
    IS_TABLES = True
except ModuleNotFoundError:  # pragma: no cover
    IS_TABLES = False

DIRNAME = Path(os.path.dirname(__file__))


@unittest.skipIf(not IS_TABLES, 'No tables')
class TestH5Tables(unittest.TestCase):
    def test_h5_tables_round_trip(self):
        """
        Write/read round trip with the h5py-style API.

        Tests (exact equality):
         - nested groups, sorted keys, ``in``, get(), group['x'] = data
         - int/float/bool scalars, str/bytes -> bytes, empty arrays
         - list of str -> bytes array; unicode/mixed/object data -> TypeError
         - attributes (str, int, list of str), no PyTables system attributes
         - dataset slicing and in-place writes (load_as_h5)
        """
        h5_filename = DIRNAME / 'tmp_h5_tables.h5'
        with h5_tables.File(h5_filename, 'w') as h5_file:
            h5_file.attrs['format'] = 'pynastran'
            group = h5_file.create_group('Subcase=1/displacements')
            group.attrs['type'] = 'RealDisplacementArray'
            group.attrs['names'] = ['a', 'bb']
            group.create_dataset('nid', data=np.array([3, 1, 2]))
            group.create_dataset('is_real', data=True)
            group.create_dataset('dt', data=1.5)
            group['subtitle'] = 'SUBTITLE'
            group.create_dataset('label', data=b'LABEL')
            group.create_dataset('void_bytes', data=np.void(b'VOID'))
            group.create_dataset('empty', data=np.zeros((0, 3)))
            group.create_dataset('tables', data=['STRESS', 'FORCE'])
            data = group.create_dataset('data', data=np.zeros((2, 3)))
            data[1, :] = [1., 2., 3.]
            for bad_data in [np.array(['a']), ['a', 1], np.array([None])]:
                with self.assertRaises(TypeError):
                    group.create_dataset('bad', data=bad_data)
            with self.assertRaises(ValueError):
                h5_file.create_group('Subcase=1')

        with h5_tables.File(h5_filename, 'r') as h5_file:
            assert h5_file.attrs['format'] == 'pynastran'
            assert list(h5_file.attrs.keys()) == ['format'], h5_file.attrs.keys()
            assert 'Subcase=1/displacements' in h5_file
            assert h5_file.get('missing') is None
            group = h5_file['Subcase=1']['displacements']
            assert isinstance(group, h5_tables.Group)
            assert group.name == '/Subcase=1/displacements', group.name
            assert group.keys() == sorted(group.keys())
            assert group.attrs['type'] == 'RealDisplacementArray'
            assert group.attrs['names'].tolist() == [b'a', b'bb']

            nid = group['nid']
            assert isinstance(nid, h5_tables.Dataset)
            assert nid.shape == (3,) and len(nid) == 3
            assert np.array_equal(np.asarray(nid), [3, 1, 2])
            assert group['is_real'][()] is np.True_
            assert group['dt'][()] == 1.5
            assert group['subtitle'][()] == b'SUBTITLE'
            assert group['label'][()] == b'LABEL'
            assert group['void_bytes'][()] == b'VOID'
            assert group['empty'].shape == (0, 3)
            assert group['tables'][()].tolist() == [b'STRESS', b'FORCE']
            assert np.array_equal(group['data'][1, :], [1., 2., 3.])
            assert np.array_equal(group['data'][:], [[0., 0., 0.], [1., 2., 3.]])
        os.remove(h5_filename)

    def test_h5_tables_read_h5py_file(self):
        """
        Reads a file in the old h5py layout (deprecated h5py read fallback).

        Tests (exact equality):
         - h5py variable-length strings (scalar and list) read through h5py,
           with one DeprecationWarning per file
         - h5py int8 FALSE/TRUE enum bools read back as bools
         - numeric datasets still read through PyTables
        """
        try:
            import h5py
        except ModuleNotFoundError:  # pragma: no cover
            raise unittest.SkipTest('No h5py')
        h5_filename = DIRNAME / 'tmp_h5_tables_h5py.h5'
        with h5py.File(h5_filename, 'w') as h5_file:
            group = h5_file.create_group('Subcase=1')
            group.attrs['type'] = 'dict'
            group.create_dataset('subtitle', data='SUBTITLE')
            group.create_dataset('tables', data=['STRESS', 'FORCE'])
            group.create_dataset('is_real', data=True)
            group.create_dataset('nid', data=np.array([1, 2]))

        with self.assertWarns(DeprecationWarning):
            with h5_tables.File(h5_filename, 'r') as h5_file:
                group = h5_file['Subcase=1']
                assert group.attrs['type'] == 'dict'
                assert group['subtitle'][()] == b'SUBTITLE'
                assert group['subtitle'].shape == ()
                assert np.asarray(group['tables']).tolist() == [b'STRESS', b'FORCE']
                assert group['tables'].shape == (2,)
                assert group['is_real'][()] is np.True_
                assert np.array_equal(group['nid'][:], [1, 2])
        os.remove(h5_filename)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
