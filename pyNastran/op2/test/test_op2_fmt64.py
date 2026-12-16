"""
64-bit OP2 (NX PARAM,OP2FMT,64) vs 32-bit OP2 of the same deck.

Reference files (models/op2fmt64, NX 2412): ``<name>.bdf`` has PARAM,OP2FMT,64;
``<name>_op2fmt64.op2`` is its OP2 and ``<name>.op2`` is the same deck run
without the PARAM (32-bit).
"""
import unittest
from pathlib import Path

import numpy as np

from cpylog import get_logger
import pyNastran
from pyNastran.op2.op2 import OP2

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models' / 'op2fmt64'

CASES = [
    'static_elements_nx',        # real element stress/strain/force, GPFORCE
    'modes_complex_elements',    # complex eigenvectors/element tables, CLAMA
    'freq_elements',             # complex element tables, complex GPFORCE
    'time_elements',             # transient; GPFORCE with CONM2 inertia rows
    'time_thermal_elements',     # thermal scalar tables, element flux strings
    'modal_random_elements_nx',  # random PSD/RMS element tables (plates, solids, composites)
    'beam_meffmass',             # MEFFMASS matrices (tout=1 in a 64-bit file)
]
TOL = 1e-5


def _read(op2_filename: Path) -> OP2:
    log = get_logger(level='error')
    model = OP2(debug=None, log=log)
    model.read_op2(op2_filename, build_dataframe=False)
    return model


def _is_double(array: np.ndarray) -> bool:
    return array.dtype.itemsize >= (16 if array.dtype.kind == 'c' else 8)


def _error(a32: np.ndarray, a64: np.ndarray) -> float:
    """max |a64 - a32| / max |a32|; denormals (blank-field integer markers) count as 0"""
    a32 = np.where(np.abs(a32) < 1e-30, 0, a32)
    a64 = np.where(np.abs(a64) < 1e-30, 0, a64)
    scale = float(np.nanmax(np.abs(a32))) if a32.size else 0.0
    return float(np.nanmax(np.abs(a64 - a32))) / (scale or 1.0) if a32.size else 0.0


class TestOP2Fmt64(unittest.TestCase):
    def test_op2fmt64_vs_32bit(self):
        """
        Every result of the 32-bit OP2 is read from the 64-bit OP2 with the
        same shape, a double-precision dtype (float64/complex128: data,
        eigenvalue/cycle arrays, matrices) and values within 1e-5 of the
        32-bit table's max |value| (the float32 rounding of the 32-bit file).
        Denormals (blank-field integer markers, e.g. margins of safety) count
        as 0; modal *HH matrices are compared in magnitude (mode-shape signs).
        """
        for name in CASES:
            op2_filename32 = MODEL_PATH / f'{name}.op2'
            op2_filename64 = MODEL_PATH / f'{name}_op2fmt64.op2'
            if not op2_filename32.exists():
                continue
            if not op2_filename64.exists():
                continue
            m32 = _read(op2_filename32)
            m64 = _read(op2_filename64)
            nchecked = 0
            for table_type in m32.get_table_types():
                res32 = m32.get_result(table_type)
                if not isinstance(res32, dict):
                    continue
                res64 = m64.get_result(table_type)
                for key, obj32 in res32.items():
                    msg = f'{name}: {table_type} {key}'
                    self.assertIn(key, res64, msg=msg)
                    obj64 = res64[key]
                    for attr in ('data', 'eigenvalues', 'cycles'):
                        a32 = getattr(obj32, attr, None)
                        if not isinstance(a32, np.ndarray) or a32.dtype.kind not in 'fc':
                            continue
                        a64 = getattr(obj64, attr)
                        self.assertEqual(a32.shape, a64.shape, msg=f'{msg} {attr}')
                        self.assertTrue(_is_double(a64), msg=f'{msg} {attr} {a64.dtype}')
                        self.assertLess(_error(a32, a64), TOL, msg=f'{msg} {attr}')
                        nchecked += 1
            for mname, mat32 in m32.matrices.items():
                mat64 = m64.matrices[mname]
                d32, d64 = mat32.data, mat64.data
                if hasattr(d32, 'toarray'):  # scipy sparse
                    d32, d64 = d32.toarray(), d64.toarray()
                if mname.endswith('HH'):
                    # modal matrices (BHH, KHH): the mode-shape signs can flip
                    # between the two NX runs, which flips off-diagonal terms
                    d32, d64 = np.abs(d32), np.abs(d64)
                self.assertTrue(_is_double(d64), msg=f'{name}: {mname} {d64.dtype}')
                self.assertLess(_error(d32, d64), TOL, msg=f'{name}: {mname}')
                nchecked += 1
            self.assertGreater(nchecked, 0, msg=name)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
