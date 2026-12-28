"""
Tests ``op2_table_sizes.get_op2_table_sizes``: the record-marker scan of an
OP2 (no data read).

What is tested (exact)
----------------------
- 32-bit OP2s (static, modal, flutter) and a 64-bit OP2 (OP2FMT64): the
  table names, in order, are pyNastran's ``read_op2`` table_names; every
  table has bytes and the bytes sum to at most the file size
- the word size (4 / 8) and little endian
- table kinds: OUGV1 is a result, GEOM1S geometry
- a text file is rejected (ValueError)
"""
import os
import tempfile
import unittest

import pyNastran
from pyNastran.op2.op2 import read_op2
from pyNastran.op2.op2_interface.op2_table_sizes import get_op2_table_sizes

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


class TestOp2TableSizes(unittest.TestCase):
    def test_table_sizes(self) -> None:
        """table names/order vs read_op2, sizes, word size, kinds"""
        cases = [
            (os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2'), 4),
            (os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.op2'), 4),
            (os.path.join(MODEL_PATH, 'aero', '2_mode_flutter', '0012_flutter.op2'), 4),
            (os.path.join(MODEL_PATH, 'op2fmt64', 'freq_elements_op2fmt64.op2'), 8),
        ]
        for op2_filename, expected_size in cases:
            if not os.path.exists(op2_filename):  # pragma: no cover
                continue
            model = read_op2(op2_filename, debug=None, mode='nx')
            names = [name.decode('latin1').strip() for name in model.table_names]
            tables, size, endian = get_op2_table_sizes(op2_filename)
            assert [table['table'] for table in tables] == names, (op2_filename, tables, names)
            assert (size, endian) == (expected_size, '<'), (op2_filename, size, endian)
            assert all(table['nbytes'] > 0 for table in tables), op2_filename
            assert sum(table['nbytes'] for table in tables) <= os.path.getsize(op2_filename)

        tables, _size, _endian = get_op2_table_sizes(cases[0][0])
        kinds = {table['table']: table['kind'] for table in tables}
        assert kinds['OUGV1'] == 'result' and kinds['GEOM1S'] == 'geometry', kinds

        with tempfile.TemporaryDirectory() as dirname:
            text_filename = os.path.join(dirname, 'tmp_not_op2.op2')
            with open(text_filename, 'w') as text_file:
                text_file.write('$ not an op2\n')
            with self.assertRaises(ValueError):
                get_op2_table_sizes(text_filename)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
