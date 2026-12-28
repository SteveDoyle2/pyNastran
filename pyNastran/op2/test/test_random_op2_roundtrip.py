"""Unit tests for random OP2 reader/writer round-trip fixes (32-bit and 64-bit)."""
import os
import tempfile
import unittest
import numpy as np

from pyNastran.op2.op2 import OP2, read_op2
from pyNastran.op2.op2_interface.sort_bits import SortBits
from pyNastran.op2.tables.oes_stressStrain.random.oes_beams import (
    RandomBeamStressArray, RandomBeamStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_bend import (
    RandomBendStressArray, RandomBendStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_composite_plates import (
    RandomCompositePlateStressArray, RandomCompositePlateStrainArray,
    RandomCompositePlateStressVMArray, RandomCompositePlateStrainVMArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_shear import (
    RandomShearStressArray, RandomShearStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_solids import (
    RandomSolidStressArray, RandomSolidStrainArray)


def _make_dc(tname: str, tcode: int, etype: int, ename: str, num_wide: int,
             xvals: np.ndarray, is_strain: bool, acode: int = 5, size: int = 8) -> dict:
    xname = 'time' if acode == 6 else 'freq'
    return {
        '_encoding': 'utf8',
        'size': size,
        'is_msc': False,
        'table_name': tname,
        'approach_code': acode * 10 + 1,
        'device_code': 1,
        'analysis_code': acode,
        'table_code': tcode,
        'tCode': 4000 + tcode,
        'sort_code': 4,
        'sort_method': 1,
        'sort_bits': SortBits.add_from_sort_code(4, True),
        'element_type': etype,
        'element_name': ename,
        'format_code': 1,
        'num_wide': num_wide,
        's_code': 11 if is_strain else 1,
        'stress_bits': [0, 1, 0, 1, 1] if is_strain else [0, 0, 0, 0, 1],
        'load_set': 1,
        'thermal': 0,
        'thermal_bits': [0, 0, 0, 0, 0],
        'data_names': [xname],
        'name': xname,
        'nonlinear_factor': float(xvals[0]),
        xname: float(xvals[0]),
        '_times_dtype': 'float64' if size == 8 else 'float32',
        'isubcase': 1,
        'title': 'RANDOM TEST',
        'subtitle': '',
        'label': '',
    }


class TestRandomOp2Roundtrip(unittest.TestCase):
    def _roundtrip(self, size: int) -> None:
        idtype = np.int64 if size == 8 else np.int32
        fdtype = np.float64 if size == 8 else np.float32
        freqs = np.array([10.0, 20.0], dtype=fdtype)
        lags = np.array([0.0, 0.01], dtype=fdtype)
        zero_f = np.array([0.0], dtype=fdtype)

        op2 = OP2(mode='nx', debug=False)

        # 1. CHEXA SORT1 CRM (OESCRM1 / OSTRCRM1, num_wide=67)
        for is_strain, cls, tname, attr in (
            (False, RandomSolidStressArray, 'OESCRM1', 'chexa_stress'),
            (True, RandomSolidStrainArray, 'OSTRCRM1', 'chexa_strain'),
        ):
            dc = _make_dc(tname, 505, 67, 'CHEXA', 67, freqs, is_strain, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            obj.freqs = obj._times = freqs
            obj.ntimes = freqs.size
            obj.nelements = 1
            obj.ntotal = 9
            obj.element_node = np.array([[6, 0]] + [[6, i] for i in range(1, 9)], dtype=idtype)
            obj.element_cid = np.array([[6, 0]], dtype=idtype)
            obj.data = np.arange(1, 2 * 9 * 6 + 1, dtype=fdtype).reshape(2, 9, 6)
            obj.is_built = True
            getattr(op2.op2_results.crm, attr)[1] = obj

        # 2. CBEAM SORT1 CRM & ATO (OESCRM1/OESATO1/OSTRCRM1/OSTRATO1)
        for stat, tname_s, tname_e, tc, xvals, ac in (
            ('crm', 'OESCRM1', 'OSTRCRM1', 505, freqs, 5),
            ('ato', 'OESATO1', 'OSTRATO1', 4005, lags, 6),
        ):
            for is_strain, cls, tname, attr in (
                (False, RandomBeamStressArray, tname_s, 'cbeam_stress'),
                (True, RandomBeamStrainArray, tname_e, 'cbeam_strain'),
            ):
                dc = _make_dc(tname, tc, 2, 'CBEAM', 67, xvals, is_strain, acode=ac, size=size)
                obj = cls(dc, True, 1, float(xvals[0]))
                obj.apply_data_code()
                if ac == 6:
                    obj.times = obj.dts = xvals
                else:
                    obj.freqs = xvals
                obj._times = xvals
                obj.ntimes = xvals.size
                obj.nelements = 1
                obj.ntotal = 11
                obj.element_node = np.column_stack([np.full(11, 3, dtype=idtype), np.arange(1, 12, dtype=idtype)])
                obj.xxb = np.linspace(0.0, 1.0, 11, dtype=fdtype)
                obj.data = np.arange(1, 2 * 11 * 4 + 1, dtype=fdtype).reshape(2, 11, 4)
                obj.is_built = True
                getattr(getattr(op2.op2_results, stat), attr)[1] = obj

        # 3. PCOMP 7-word (CQUAD4=95, CQUADR=232) & 8-word VM (CQUAD4=95)
        for etype, ename, attr_base in ((95, 'QUAD4LC', 'cquad4_composite'), (232, 'QUADRLC', 'cquadr_composite')):
            for is_strain, cls, tname in (
                (False, RandomCompositePlateStressArray, 'OESPSD1'),
                (True, RandomCompositePlateStrainArray, 'OSTRPSD1'),
            ):
                dc = _make_dc(tname, 605, etype, ename, 7, freqs, is_strain, size=size)
                obj = cls(dc, True, 1, float(freqs[0]))
                obj.apply_data_code()
                obj.freqs = obj._times = freqs
                obj.ntimes = freqs.size
                obj.nelements = 2
                obj.ntotal = 4
                obj.element_layer = np.array([[1, 1], [1, 2], [2, 1], [2, 2]], dtype=idtype)
                obj.data = np.arange(1, 2 * 4 * 5 + 1, dtype=fdtype).reshape(2, 4, 5)
                obj.is_built = True
                sliced = obj.slice_by_element_id(np.array([2]))
                self.assertEqual(sliced.data.shape, (2, 2, 5))
                getattr(op2.op2_results.psd, f'{attr_base}_{"strain" if is_strain else "stress"}')[1] = obj

        for is_strain, cls, tname in (
            (False, RandomCompositePlateStressVMArray, 'OESXRMS1'),
            (True, RandomCompositePlateStrainVMArray, 'OSTRRMS1'),
        ):
            dc = _make_dc(tname, 805, 95, 'QUAD4LC', 8, zero_f, is_strain, size=size)
            obj = cls(dc, True, 1, float(zero_f[0]))
            obj.apply_data_code()
            obj.freqs = obj._times = zero_f
            obj.ntimes = 1
            obj.nelements = 1
            obj.ntotal = 2
            obj.element_layer = np.array([[1, 1], [1, 2]], dtype=idtype)
            obj.data = np.arange(1, 1 * 2 * 6 + 1, dtype=fdtype).reshape(1, 2, 6)
            obj.is_built = True
            getattr(op2.op2_results.rms, f'cquad4_composite_{"strain" if is_strain else "stress"}')[1] = obj

        # 4. CSHEAR & CBEND
        for is_strain, cls, tname in (
            (False, RandomShearStressArray, 'OESPSD1'),
            (True, RandomShearStrainArray, 'OSTRPSD1'),
        ):
            dc = _make_dc(tname, 605, 4, 'CSHEAR', 3, freqs, is_strain, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            obj.freqs = obj._times = freqs
            obj.ntimes = freqs.size
            obj.nelements = 2
            obj.ntotal = 2
            obj.element = np.array([5, 6], dtype=idtype)
            obj.data = np.arange(1, 2 * 2 * 2 + 1, dtype=fdtype).reshape(2, 2, 2)
            obj.is_built = True
            getattr(op2.op2_results.psd, f'cshear_{"strain" if is_strain else "stress"}')[1] = obj

        for is_strain, cls, tname in (
            (False, RandomBendStressArray, 'OESPSD1'),
            (True, RandomBendStrainArray, 'OSTRPSD1'),
        ):
            dc = _make_dc(tname, 605, 69, 'CBEND', 13, freqs, is_strain, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            obj.freqs = obj._times = freqs
            obj.ntimes = freqs.size
            obj.nelements = 1
            obj.ntotal = 2
            obj.element_node = np.array([[10, 1], [10, 2]], dtype=idtype)
            obj.angle = np.array([0.0, 90.0], dtype=fdtype)
            obj.data = np.arange(1, 2 * 2 * 4 + 1, dtype=fdtype).reshape(2, 2, 4)
            obj.is_built = True
            getattr(op2.op2_results.psd, f'cbend_{"strain" if is_strain else "stress"}')[1] = obj

        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, f'random_{size}.op2')
            op2.write_op2(path, post=-1, nastran_format='nx', size=size)
            rt = read_op2(path, load_geometry=False, debug=False)

        def _get(grp, attr):
            d = getattr(grp, attr)
            self.assertGreaterEqual(len(d), 1, f'Missing {attr}')
            return next(iter(d.values()))

        # Verify all round-tripped arrays match
        np.testing.assert_allclose(_get(rt.op2_results.crm, 'chexa_stress').data, op2.op2_results.crm.chexa_stress[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.crm, 'chexa_strain').data, op2.op2_results.crm.chexa_strain[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.crm, 'cbeam_stress').data, op2.op2_results.crm.cbeam_stress[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.crm, 'cbeam_strain').data, op2.op2_results.crm.cbeam_strain[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.ato, 'cbeam_stress').data, op2.op2_results.ato.cbeam_stress[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.ato, 'cbeam_strain').data, op2.op2_results.ato.cbeam_strain[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.psd, 'cquad4_composite_stress').data, op2.op2_results.psd.cquad4_composite_stress[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.psd, 'cquadr_composite_stress').data, op2.op2_results.psd.cquadr_composite_stress[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.rms, 'cquad4_composite_stress').data, op2.op2_results.rms.cquad4_composite_stress[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.rms, 'cquad4_composite_strain').data, op2.op2_results.rms.cquad4_composite_strain[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.psd, 'cshear_stress').data, op2.op2_results.psd.cshear_stress[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.psd, 'cshear_strain').data, op2.op2_results.psd.cshear_strain[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.psd, 'cbend_stress').data, op2.op2_results.psd.cbend_stress[1].data)
        np.testing.assert_allclose(_get(rt.op2_results.psd, 'cbend_strain').data, op2.op2_results.psd.cbend_strain[1].data)

    def test_random_op2_roundtrip_32bit(self):
        self._roundtrip(4)

    def test_random_op2_roundtrip_64bit(self):
        self._roundtrip(8)


if __name__ == '__main__':
    unittest.main()
