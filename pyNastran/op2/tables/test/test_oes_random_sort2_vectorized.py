"""Unit tests for vectorized SORT2 OP2 readers for Random OES and related utils_*.py fixes."""
from __future__ import annotations
import os
import struct
import tempfile
import unittest
from types import SimpleNamespace
import numpy as np

from pyNastran.op2.op2 import OP2, read_op2
from pyNastran.op2.op2_interface.sort_bits import SortBits
from pyNastran.op2.tables.oes_stressStrain.random.oes_rods import (
    RandomRodStressArray, RandomRodStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_shear import (
    RandomShearStressArray, RandomShearStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_bars import (
    RandomBarStressArray, RandomBarStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_beams import (
    RandomBeamStressArray, RandomBeamStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_bend import (
    RandomBendStressArray, RandomBendStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_composite_plates import (
    RandomCompositePlateStressArray, RandomCompositePlateStrainArray,
    RandomCompositePlateStressVMArray, RandomCompositePlateStrainVMArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_plates import (
    RandomPlateStressArray, RandomPlateStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_plates_vm import (
    RandomPlateVMStressArray, RandomPlateVMStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_solids import (
    RandomSolidStressArray, RandomSolidStrainArray)
from pyNastran.op2.tables.oes_stressStrain.random.oes_solids_vm import (
    RandomSolidVMStressArray)
from pyNastran.op2.tables.oes_stressStrain.random.random_writer import solid_values
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bend import ComplexBendStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_composite_plates_strength_ratio import (
    RealCompositePlateStressStrengthRatioArray)
from pyNastran.op2.tables.oes_stressStrain.utils_cbend import oes_cbend_69
from pyNastran.op2.tables.oes_stressStrain.utils_composite_plates import (
    oes_shells_composite_oesrt)


def _make_random_dc(tname: str, tcode: int, etype: int, ename: str, num_wide: int,
                    xvals: np.ndarray, is_strain: bool, sort_method: int = 2,
                    acode: int = 5, size: int = 4, finalized: bool = True) -> dict:
    xname = 'time' if acode == 6 else 'freq'
    # A finalized SORT2 random table is stored as SORT1 (sort_code=4, is_table_1=True)
    # while keeping sort_method=2 and table_name='...2' so RandomSort2Mixin writes it as SORT2.
    if finalized:
        sort_code = 4
        is_table_1 = True
    else:
        sort_code = 6 if sort_method == 2 else 4
        is_table_1 = (sort_method == 1)
    return {
        '_encoding': 'utf8',
        'size': size,
        'is_msc': False,
        'table_name': tname,
        'approach_code': acode * 10 + 1,
        'device_code': 1,
        'analysis_code': acode,
        'table_code': tcode,
        'tCode': (6000 if sort_method == 2 else 4000) + tcode,
        'sort_code': sort_code,
        'sort_method': sort_method,
        'sort_bits': SortBits.add_from_sort_code(sort_code, is_table_1),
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
        'title': 'RANDOM SORT2 TEST',
        'subtitle': '',
        'label': '',
    }


def _set_times(obj, xvals: np.ndarray, acode: int) -> None:
    if acode == 6:
        obj.times = obj.dts = xvals
    else:
        obj.freqs = xvals
    obj._times = xvals
    obj.ntimes = xvals.size


class TestOesRandomSort2Vectorized(unittest.TestCase):
    """Tests SORT2 vectorized read/write roundtrips for Random OES and related fixes."""

    def _roundtrip_random_sort2(self, size: int) -> None:
        idtype = np.int64 if size == 8 else np.int32
        fdtype = np.float64 if size == 8 else np.float32
        freqs = np.array([10.0, 20.0, 30.0], dtype=fdtype)
        nfreq = freqs.size

        op2 = OP2(mode='nx', debug=False)

        # 1. CROD (num_wide=3) - OESPSD2 / OSTRPSD2
        for is_strain, cls, tname, attr in (
            (False, RandomRodStressArray, 'OESPSD2', 'crod_stress'),
            (True, RandomRodStrainArray, 'OSTRPSD2', 'crod_strain'),
        ):
            dc = _make_random_dc(tname, 605, 1, 'CROD', 3, freqs, is_strain, sort_method=2, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            _set_times(obj, freqs, 5)
            obj.nelements = 2
            obj.ntotal = 2
            obj.element = np.array([101, 102], dtype=idtype)
            obj.data = np.arange(1, nfreq * 2 * 2 + 1, dtype=fdtype).reshape(nfreq, 2, 2)
            obj.is_built = True
            getattr(op2.op2_results.psd, attr)[1] = obj

        # 2. CSHEAR (num_wide=3) - OESPSD2 / OSTRPSD2
        for is_strain, cls, tname, attr in (
            (False, RandomShearStressArray, 'OESPSD2', 'cshear_stress'),
            (True, RandomShearStrainArray, 'OSTRPSD2', 'cshear_strain'),
        ):
            dc = _make_random_dc(tname, 605, 4, 'CSHEAR', 3, freqs, is_strain, sort_method=2, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            _set_times(obj, freqs, 5)
            obj.nelements = 2
            obj.ntotal = 2
            obj.element = np.array([201, 202], dtype=idtype)
            obj.data = np.arange(1, nfreq * 2 * 2 + 1, dtype=fdtype).reshape(nfreq, 2, 2)
            obj.is_built = True
            getattr(op2.op2_results.psd, attr)[1] = obj

        # 3. CBAR (num_wide=10) - OESPSD2 / OSTRPSD2
        for is_strain, cls, tname, attr in (
            (False, RandomBarStressArray, 'OESPSD2', 'cbar_stress'),
            (True, RandomBarStrainArray, 'OSTRPSD2', 'cbar_strain'),
        ):
            dc = _make_random_dc(tname, 605, 34, 'CBAR', 10, freqs, is_strain, sort_method=2, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            _set_times(obj, freqs, 5)
            obj.nelements = 2
            obj.ntotal = 2
            obj.element = np.array([301, 302], dtype=idtype)
            obj.data = np.arange(1, nfreq * 2 * 9 + 1, dtype=fdtype).reshape(nfreq, 2, 9)
            obj.is_built = True
            getattr(op2.op2_results.psd, attr)[1] = obj

        # 4. CBEAM (num_wide=67) - OESCRM2 / OSTRCRM2
        for is_strain, cls, tname, attr in (
            (False, RandomBeamStressArray, 'OESCRM2', 'cbeam_stress'),
            (True, RandomBeamStrainArray, 'OSTRCRM2', 'cbeam_strain'),
        ):
            dc = _make_random_dc(tname, 505, 2, 'CBEAM', 67, freqs, is_strain, sort_method=2, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            _set_times(obj, freqs, 5)
            obj.nelements = 2
            obj.ntotal = 22
            eids = np.repeat(np.array([401, 402], dtype=idtype), 11)
            nids = np.tile(np.arange(1, 12, dtype=idtype), 2)
            obj.element_node = np.column_stack([eids, nids])
            obj.xxb = np.tile(np.linspace(0.0, 1.0, 11, dtype=fdtype), 2)
            obj.data = np.arange(1, nfreq * 22 * 4 + 1, dtype=fdtype).reshape(nfreq, 22, 4)
            obj.is_built = True
            getattr(op2.op2_results.crm, attr)[1] = obj

        # 5. CBEND (num_wide=13) - OESPSD2 / OSTRPSD2
        for is_strain, cls, tname, attr in (
            (False, RandomBendStressArray, 'OESPSD2', 'cbend_stress'),
            (True, RandomBendStrainArray, 'OSTRPSD2', 'cbend_strain'),
        ):
            dc = _make_random_dc(tname, 605, 69, 'CBEND', 13, freqs, is_strain, sort_method=2, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            _set_times(obj, freqs, 5)
            obj.nelements = 2
            obj.ntotal = 4
            obj.element_node = np.array([[501, 1], [501, 2], [502, 3], [502, 4]], dtype=idtype)
            obj.angle = np.array([0.0, 90.0, 45.0, 135.0], dtype=fdtype)
            obj.data = np.arange(1, nfreq * 4 * 4 + 1, dtype=fdtype).reshape(nfreq, 4, 4)
            obj.is_built = True
            getattr(op2.op2_results.psd, attr)[1] = obj

        # 6. Composite CQUAD4-95 (num_wide=7) - OESPSD2 / OSTRPSD2
        for is_strain, cls, tname, attr in (
            (False, RandomCompositePlateStressArray, 'OESPSD2', 'cquad4_composite_stress'),
            (True, RandomCompositePlateStrainArray, 'OSTRPSD2', 'cquad4_composite_strain'),
        ):
            dc = _make_random_dc(tname, 605, 95, 'QUAD4LC', 7, freqs, is_strain, sort_method=2, size=size)
            obj = cls(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            _set_times(obj, freqs, 5)
            obj.nelements = 2
            obj.ntotal = 4
            obj.element_layer = np.array([[601, 1], [601, 2], [602, 1], [602, 2]], dtype=idtype)
            obj.data = np.arange(1, nfreq * 4 * 5 + 1, dtype=fdtype).reshape(nfreq, 4, 5)
            obj.is_built = True
            getattr(op2.op2_results.psd, attr)[1] = obj

        # 7. Plates: CQUAD4-33 (num_wide=9), CTRIA3-74 (num_wide=9), CQUAD4-144 (num_wide=47)
        for etype, ename, attr in ((33, 'CQUAD4', 'cquad4_stress'), (74, 'CTRIA3', 'ctria3_stress')):
            dc = _make_random_dc('OESPSD2', 605, etype, ename, 9, freqs, False, sort_method=2, size=size)
            obj = RandomPlateStressArray(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            _set_times(obj, freqs, 5)
            obj.nelements = 2
            obj.ntotal = 4
            obj.element_node = np.array([[701, 0], [701, 0], [702, 0], [702, 0]], dtype=idtype)
            obj.fiber_distance = np.array([-0.5, 0.5, -0.25, 0.25], dtype=fdtype)
            obj.data = np.arange(1, nfreq * 4 * 3 + 1, dtype=fdtype).reshape(nfreq, 4, 3)
            obj.is_built = True
            getattr(op2.op2_results.psd, attr)[1] = obj

        dc = _make_random_dc('OESCRM2', 505, 144, 'CQUAD4', 47, freqs, False, sort_method=2, size=size)
        obj_q144 = RandomPlateStressArray(dc, True, 1, float(freqs[0]))
        obj_q144.apply_data_code()
        _set_times(obj_q144, freqs, 5)
        obj_q144.nelements = 2
        obj_q144.ntotal = 20
        nids_1 = np.repeat(np.array([0, 11, 12, 13, 14], dtype=idtype), 2)
        nids_2 = np.repeat(np.array([0, 21, 22, 23, 24], dtype=idtype), 2)
        obj_q144.element_node = np.column_stack([
            np.repeat(np.array([801, 802], dtype=idtype), 10),
            np.concatenate([nids_1, nids_2]),
        ])
        obj_q144.fiber_distance = np.tile(np.array([-0.5, 0.5], dtype=fdtype), 10)
        obj_q144.data = np.arange(1, nfreq * 20 * 3 + 1, dtype=fdtype).reshape(nfreq, 20, 3)
        obj_q144.is_built = True
        op2.op2_results.crm.cquad4_stress[1] = obj_q144

        # 8. Solids: CHEXA-67 (num_wide=67) and CPYRAM-255 (num_wide=46)
        for etype, ename, nnodes, nw, attr in (
            (67, 'CHEXA', 8, 67, 'chexa_stress'),
            (255, 'CPYRAM', 5, 46, 'cpyram_stress'),
        ):
            npoint = nnodes + 1
            dc = _make_random_dc('OESPSD2', 605, etype, ename, nw, freqs, False, sort_method=2, size=size)
            obj = RandomSolidStressArray(dc, True, 1, float(freqs[0]))
            obj.apply_data_code()
            _set_times(obj, freqs, 5)
            obj.nelements = 2
            obj.ntotal = 2 * npoint
            en_rows = []
            for eid_i, base_nid in ((901, 10), (902, 20)):
                en_rows.append([eid_i, 0])
                for j in range(1, nnodes + 1):
                    en_rows.append([eid_i, base_nid + j])
            obj.element_node = np.array(en_rows, dtype=idtype)
            obj.element_cid = np.array([[901, 0], [902, 5]], dtype=idtype)
            obj.data = np.arange(1, nfreq * 2 * npoint * 6 + 1, dtype=fdtype).reshape(nfreq, 2 * npoint, 6)
            obj.is_built = True
            getattr(op2.op2_results.psd, attr)[1] = obj

        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, f'random_sort2_{size}.op2')
            op2.write_op2(path, post=-1, nastran_format='nx', size=size)
            rt = read_op2(path, load_geometry=False, debug=False)

        def _get(grp, attr):
            d = getattr(grp, attr)
            self.assertGreaterEqual(len(d), 1, f'Missing {attr}')
            return next(iter(d.values()))

        checks = [
            ('psd', 'crod_stress'), ('psd', 'crod_strain'),
            ('psd', 'cshear_stress'), ('psd', 'cshear_strain'),
            ('psd', 'cbar_stress'), ('psd', 'cbar_strain'),
            ('crm', 'cbeam_stress'), ('crm', 'cbeam_strain'),
            ('psd', 'cbend_stress'), ('psd', 'cbend_strain'),
            ('psd', 'cquad4_composite_stress'), ('psd', 'cquad4_composite_strain'),
            ('psd', 'cquad4_stress'), ('psd', 'ctria3_stress'),
            ('crm', 'cquad4_stress'),
            ('psd', 'chexa_stress'), ('psd', 'cpyram_stress'),
        ]
        for grp_name, attr in checks:
            orig = getattr(getattr(op2.op2_results, grp_name), attr)[1]
            got = _get(getattr(rt.op2_results, grp_name), attr)
            self.assertTrue(got.is_sort1, f'{grp_name}.{attr} should finalize to SORT1')
            np.testing.assert_allclose(got._times, orig._times, err_msg=f'{grp_name}.{attr} _times')
            np.testing.assert_allclose(got.data, orig.data, err_msg=f'{grp_name}.{attr} data')
            if hasattr(orig, 'element'):
                np.testing.assert_array_equal(got.element, orig.element, err_msg=f'{grp_name}.{attr} element')
            if hasattr(orig, 'element_node'):
                np.testing.assert_array_equal(got.element_node, orig.element_node, err_msg=f'{grp_name}.{attr} element_node')
            if hasattr(orig, 'element_layer'):
                np.testing.assert_array_equal(got.element_layer, orig.element_layer, err_msg=f'{grp_name}.{attr} element_layer')
            if hasattr(orig, 'element_cid'):
                np.testing.assert_array_equal(got.element_cid, orig.element_cid, err_msg=f'{grp_name}.{attr} element_cid')
            if hasattr(orig, 'fiber_distance'):
                np.testing.assert_allclose(got.fiber_distance, orig.fiber_distance, err_msg=f'{grp_name}.{attr} fiber_distance')
            if hasattr(orig, 'angle'):
                np.testing.assert_allclose(got.angle, orig.angle, err_msg=f'{grp_name}.{attr} angle')
            if hasattr(orig, 'xxb'):
                np.testing.assert_allclose(got.xxb, orig.xxb, err_msg=f'{grp_name}.{attr} xxb')

    def test_random_sort2_roundtrip_32bit(self):
        self._roundtrip_random_sort2(4)

    def test_random_sort2_roundtrip_64bit(self):
        self._roundtrip_random_sort2(8)

    def test_rms_vm_sort1_roundtrip_32_and_64bit(self):
        """RMS/NO VM tables stay SORT1; verify 32-bit and 64-bit roundtrip."""
        for size in (4, 8):
            idtype = np.int64 if size == 8 else np.int32
            fdtype = np.float64 if size == 8 else np.float32
            zero_f = np.array([0.0], dtype=fdtype)
            op2 = OP2(mode='nx', debug=False)

            # Plate VM CQUAD4-33 (num_wide=11) & CTRIA3-74 (num_wide=11)
            for etype, ename, attr in ((33, 'CQUAD4', 'cquad4_stress'), (74, 'CTRIA3', 'ctria3_stress')):
                dc = _make_random_dc('OESXRMS1', 805, etype, ename, 11, zero_f, False, sort_method=1, size=size)
                obj = RandomPlateVMStressArray(dc, True, 1, 0.0)
                obj.apply_data_code()
                _set_times(obj, zero_f, 5)
                obj.nelements = 2
                obj.ntotal = 4
                obj.element_node = np.array([[10, 0], [10, 0], [11, 0], [11, 0]], dtype=idtype)
                obj.fiber_distance = np.array([-0.5, 0.5, -0.5, 0.5], dtype=fdtype)
                obj.data = np.arange(1, 1 * 4 * 4 + 1, dtype=fdtype).reshape(1, 4, 4)
                obj.is_built = True
                getattr(op2.op2_results.rms, attr)[1] = obj

            # Solid VM CHEXA-67 (num_wide=76)
            dc = _make_random_dc('OESXRMS1', 805, 67, 'CHEXA', 76, zero_f, False, sort_method=1, size=size)
            obj_s = RandomSolidVMStressArray(dc, True, 1, 0.0)
            obj_s.apply_data_code()
            _set_times(obj_s, zero_f, 5)
            obj_s.nelements = 1
            obj_s.ntotal = 9
            obj_s.element_node = np.array([[50, 0]] + [[50, i] for i in range(1, 9)], dtype=idtype)
            obj_s.element_cid = np.array([[50, 0]], dtype=idtype)
            obj_s.data = np.arange(1, 1 * 9 * 7 + 1, dtype=fdtype).reshape(1, 9, 7)
            obj_s.is_built = True
            op2.op2_results.rms.chexa_stress[1] = obj_s

            with tempfile.TemporaryDirectory() as tmpdir:
                path = os.path.join(tmpdir, f'rms_vm_{size}.op2')
                op2.write_op2(path, post=-1, nastran_format='nx', size=size)
                rt = read_op2(path, load_geometry=False, debug=False)

            for attr in ('cquad4_stress', 'ctria3_stress', 'chexa_stress'):
                orig = getattr(op2.op2_results.rms, attr)[1]
                got = next(iter(getattr(rt.op2_results.rms, attr).values()))
                self.assertTrue(got.is_sort1)
                np.testing.assert_allclose(got.data, orig.data)

    def test_random_plate_vm_add_sort2(self):
        """Verify RandomPlateVMArray.add_sort2 no longer fails assert self.is_sort1."""
        dc = _make_random_dc('OESPSD2', 605, 33, 'CQUAD4', 11, np.array([1.0, 2.0]), False,
                             sort_method=2, size=4, finalized=False)
        obj = RandomPlateVMStressArray(dc, is_sort1=False, isubcase=1, dt=10)
        obj.apply_data_code()
        obj._ntotals = [4, 4]  # 2 elements, 2 times * 2 fibers
        obj.nelements = 4
        obj.ntimes = 2
        obj.ntotal = 4
        obj.build()
        self.assertEqual(obj.data.shape, (2, 4, 4))
        for ielem, eid in enumerate([10, 20]):
            obj.itime = ielem
            obj._reset_indices()
            for it, t in enumerate([1.0, 2.0]):
                base = float(eid * 10 + it)
                obj.add_sort2(t, eid, 0,
                              -0.5, base + 1, base + 2, base + 3, base + 4,
                              0.5, base + 5, base + 6, base + 7, base + 8)
        np.testing.assert_allclose(obj._times, [1.0, 2.0])
        np.testing.assert_array_equal(obj.element_node[:, 0], [10, 10, 20, 20])
        np.testing.assert_allclose(obj.fiber_distance, [-0.5, 0.5, -0.5, 0.5])
        np.testing.assert_allclose(obj.data[1, 2, :], [202.0, 203.0, 204.0, 205.0])
        np.testing.assert_allclose(obj.data[1, 3, :], [206.0, 207.0, 208.0, 209.0])

    def test_complex_bend_sort2_vectorized_split_buffers(self):
        """Verify ComplexBendArray SORT2 vectorized reader across split buffers."""
        dc = {
            'table_name': 'OES2',
            'element_type': 69,
            'element_name': 'CBEND',
            'num_wide': 21,
            'analysis_code': 5,
            'analysis_method': 'freq',
            'sort_code': 3,
            'sort_method': 2,
            'sort_bits': SortBits.add_from_sort_code(3, is_table_1=False),
            'format_code': 2,
            'table_code': 5,
            'tCode': 1005,
            'device_code': 2,
            'approach_code': 52,
            'isubcase': 1,
            'thermal': 0,
            's_code': 0,
            'stress_bits': [0, 0, 0, 0, 0],
            'thermal_bits': [0, 0, 0, 0, 0],
            'nonlinear_factor': 6901,
            'data_names': ['element_id'],
            'element_id': 6901,
            'name': 'element_id',
            'title': 'TEST',
            'subtitle': 'DEFAULT',
            'label': 'SUBCASE 1',
            'size': 4,
            'is_msc': False,
            'load_as_h5': False,
            'h5_file': None,
            '_times_dtype': 'float32',
        }
        obj = ComplexBendStressArray(dc, is_sort1=False, isubcase=1, dt=6901)
        obj.apply_data_code()
        obj.ntimes = 2        # 2 elements
        obj.nelements = 2 * 3 # 2 elements * 3 freqs
        obj.ntotal = 3
        obj.build()
        self.assertEqual(obj.data.shape, (3, 4, 5))

        def _pack_rows(freqs_list, nids_pair, base_val):
            buf = bytearray()
            for f in freqs_list:
                buf += struct.pack('<f', f)
                for j, nid in enumerate(nids_pair):
                    v = base_val + f + j * 10.0
                    buf += struct.pack('<i9f', nid, 15.0 * (j + 1),
                                       v + 1, v + 2, v + 3, v + 4,
                                       v + 5, v + 6, v + 7, v + 8)
            return bytes(buf)

        op2 = SimpleNamespace(
            size=4,
            factor=1,
            is_stress=True,
            num_wide=21,
            sort_method=2,
            _analysis_code_fmt=b'f',
            idtype8=np.dtype('<i4'),
            fdtype8=np.dtype('<f4'),
            use_vector=True,
            obj=obj,
            _results=SimpleNamespace(is_not_saved=lambda name: False,
                                     _found_result=lambda name: None),
            get_result=lambda name: {},
            _create_oes_object4=lambda *args, **kwargs: (False, True),
            op2_results=SimpleNamespace(stress=SimpleNamespace(cbend_stress={})),
        )

        # Element 0 split across 2 buffers: [10.0, 20.0] then [30.0]
        obj.itime = 0
        obj._reset_indices()
        c1 = _pack_rows([10.0, 20.0], (101, 102), 0.0)
        c2 = _pack_rows([30.0], (101, 102), 0.0)
        oes_cbend_69(op2, c1, len(c1), 6901, False, 1, 'stress.', '')
        oes_cbend_69(op2, c2, len(c2), 6901, False, 1, 'stress.', '')

        # Element 1 in 1 buffer: [10.0, 20.0, 30.0]
        obj.itime = 1
        obj._reset_indices()
        c3 = _pack_rows([10.0, 20.0, 30.0], (201, 202), 100.0)
        oes_cbend_69(op2, c3, len(c3), 6902, False, 1, 'stress.', '')

        np.testing.assert_allclose(obj._times, [10.0, 20.0, 30.0])
        np.testing.assert_array_equal(obj.element_node, [[6901, 101], [6901, 102], [6902, 201], [6902, 202]])
        # Check freq=30.0 (itime=2), elem 6901 end 2 (row=1): v = 0 + 30 + 10 = 40
        self.assertAlmostEqual(obj.data[2, 1, 0].real, 30.0)
        self.assertAlmostEqual(obj.data[2, 1, 1], complex(41.0, 45.0))
        # Check freq=20.0 (itime=1), elem 6902 end 1 (row=2): v = 100 + 20 = 120
        self.assertAlmostEqual(obj.data[1, 2, 0].real, 15.0)
        self.assertAlmostEqual(obj.data[1, 2, 4], complex(124.0, 128.0))

    def test_oesrt_64bit_vectorized_nx_and_msc(self):
        """Verify 64-bit vectorized RealCompositePlateStrengthRatioArray for NX (interlaced) & MSC."""
        for is_interlaced, ft_bytes in (
            (True, b'TSAI    -WU     '),   # NX 64-bit interlaced
            (False, b'TSAI-WU         '),  # MSC 64-bit non-interlaced
        ):
            dc = {
                'table_name': 'OESRT',
                'element_type': 95,
                'element_name': 'QUAD4LC',
                'num_wide': 9,
                'analysis_code': 1,
                'analysis_method': 'lsdvmn',
                'sort_code': 0,
                'sort_method': 1,
                'sort_bits': SortBits.add_from_sort_code(0, is_table_1=True),
                'format_code': 1,
                'table_code': 5,
                'tCode': 5,
                'device_code': 1,
                'approach_code': 11,
                'isubcase': 1,
                'thermal': 0,
                's_code': 0,
                'stress_bits': [0, 0, 0, 0, 0],
                'thermal_bits': [0, 0, 0, 0, 0],
                'nonlinear_factor': np.nan,
                'data_names': [],
                'name': '',
                'title': 'TEST',
                'subtitle': '',
                'label': '',
                'size': 8,
                'is_msc': not is_interlaced,
                'load_as_h5': False,
                'h5_file': None,
                '_times_dtype': 'float64',
            }
            obj = RealCompositePlateStressStrengthRatioArray(dc, is_sort1=True, isubcase=1, dt=None)
            obj.apply_data_code()
            obj.ntimes = 1
            obj.nelements = 2
            obj.ntotal = 2
            obj.build()

            # Row 0: eid=10, ft='TSAI-WU', ply=1, sr_ply=1.5, fi=blank->nan, sr_bond=2.5, min_sr=1.5, flag='***'
            row0 = struct.pack('<q16sqd8sdd8s', 10, ft_bytes, 1, 1.5, b'        ', 2.5, 1.5, b'***     ')
            # Row 1: eid=-1 (continues eid=10), ft='        ', ply=2, sr_ply=3.5, fi=0.25, sr_bond=4.5, min_sr=1.5, flag=''
            row1 = struct.pack('<q16sqdddd8s', -1, b' ' * 16, 2, 3.5, 0.25, 4.5, 1.5, b'        ')
            data = row0 + row1

            op2 = SimpleNamespace(
                size=8,
                factor=2,
                is_interlaced=is_interlaced,
                is_debug_file=False,
                num_wide=9,
                element_type=95,
                element_name='QUAD4LC',
                idtype8=np.dtype('<i8'),
                fdtype8=np.dtype('<f8'),
                use_vector=True,
                obj=obj,
                _create_oes_object4=lambda *args, **kwargs: (False, True),
            )

            n, nelems, ntotal = oes_shells_composite_oesrt(
                op2, 'strength_ratio.cquad4_composite_stress', {},
                0, 1, RealCompositePlateStressStrengthRatioArray,
                data, len(data), None,
            )
            self.assertEqual(n, len(data))
            self.assertEqual(nelems, 2)
            self.assertEqual(ntotal, 72)
            np.testing.assert_array_equal(obj.element_layer, [[10, 1], [10, 2]])
            self.assertEqual(obj.failure_theory_flag[0, 0], 'TSAI-WU')
            self.assertEqual(obj.failure_theory_flag[0, 1], '***')
            self.assertEqual(obj.failure_theory_flag[1, 0], '')
            self.assertEqual(obj.failure_theory_flag[1, 1], '')
            self.assertAlmostEqual(obj.data[0, 0, 0], 1.5)
            self.assertTrue(np.isnan(obj.data[0, 0, 1]))
            self.assertAlmostEqual(obj.data[0, 0, 2], 2.5)
            np.testing.assert_allclose(obj.data[0, 1, :], [3.5, 0.25, 4.5])

    def test_solid_values_vectorized_cid_lookup(self):
        """Verify solid_values cid lookup for aligned, permuted, and missing element_cid."""
        obj = SimpleNamespace(
            nnodes_per_element=4,  # CTETRA (5 points)
            element_node=np.array(
                [[10, 0], [10, 1], [10, 2], [10, 3], [10, 4],
                 [20, 0], [20, 5], [20, 6], [20, 7], [20, 8]],
                dtype=np.int32,
            ),
            element_cid=np.array([[10, 3], [20, 7]], dtype=np.int32),
            data=np.ones((1, 10, 6), dtype=np.float32),
        )
        # Aligned
        eids, vals = solid_values(obj, size=4)
        np.testing.assert_array_equal(eids, [10, 20])
        cids_out = vals[0, :, 0].view('<i4')
        np.testing.assert_array_equal(cids_out, [3, 7])

        # Permuted order in element_cid
        obj.element_cid = np.array([[20, 7], [10, 3]], dtype=np.int32)
        eids2, vals2 = solid_values(obj, size=4)
        np.testing.assert_array_equal(eids2, [10, 20])
        np.testing.assert_array_equal(vals2[0, :, 0].view('<i4'), [3, 7])

        # Missing eid raises KeyError
        obj.element_cid = np.array([[10, 3]], dtype=np.int32)
        with self.assertRaises(KeyError):
            solid_values(obj, size=4)

    def test_random_composite_vm_8word_roundtrip_32_and_64bit(self):
        """Tests 8-word NX random composite von Mises OP2 write/read (SORT1 & SORT2, 32/64-bit)."""
        rng = np.random.default_rng(77)
        freqs = np.array([10.0, 20.0, 30.0], dtype=np.float32)
        elayer = np.array([[10, 1], [10, 2], [20, 1], [20, 2]], dtype=np.int32)
        stress_data = rng.uniform(0.1, 10.0, size=(3, 4, 6)).astype(np.float32)
        strain_data = rng.uniform(1e-4, 1e-2, size=(3, 4, 6)).astype(np.float32)

        with tempfile.TemporaryDirectory() as tmpdir:
            for sort_method in (1, 2):
                for size in (4, 8):
                    with self.subTest(sort_method=sort_method, size=size):
                        model = OP2(debug=False, mode='nx')
                        if sort_method == 1:
                            st_tname, sn_tname, tcode, slot_name = 'OESXRMS1', 'OSTRRMS1', 805, 'rms'
                        else:
                            st_tname, sn_tname, tcode, slot_name = 'OESPSD2', 'OSTRPSD2', 605, 'psd'
                        dc_s = _make_random_dc(st_tname, tcode, 95, 'QUAD4LC', 8, freqs,
                                               is_strain=False, sort_method=sort_method, size=size)
                        obj_s = RandomCompositePlateStressVMArray(dc_s, is_sort1=True, isubcase=1, dt=freqs[0])
                        obj_s.apply_data_code()
                        obj_s.element_layer = elayer.copy()
                        obj_s.data = stress_data.astype(np.float64 if size == 8 else np.float32)
                        obj_s.nelements = 2
                        obj_s.ntotal = 4
                        _set_times(obj_s, freqs.astype(np.float64 if size == 8 else np.float32), 5)
                        obj_s.is_built = True

                        # Verify slice_by_element_id
                        sliced = obj_s.slice_by_element_id(np.array([20]))
                        np.testing.assert_array_equal(sliced.element_layer, [[20, 1], [20, 2]])
                        np.testing.assert_allclose(sliced.data, obj_s.data[:, 2:, :])

                        dc_e = _make_random_dc(sn_tname, tcode, 95, 'QUAD4LC', 8, freqs,
                                               is_strain=True, sort_method=sort_method, size=size)
                        obj_e = RandomCompositePlateStrainVMArray(dc_e, is_sort1=True, isubcase=1, dt=freqs[0])
                        obj_e.apply_data_code()
                        obj_e.element_layer = elayer.copy()
                        obj_e.data = strain_data.astype(np.float64 if size == 8 else np.float32)
                        obj_e.nelements = 2
                        obj_e.ntotal = 4
                        _set_times(obj_e, freqs.astype(np.float64 if size == 8 else np.float32), 5)
                        obj_e.is_built = True

                        getattr(model.op2_results, slot_name).cquad4_composite_stress[1] = obj_s
                        getattr(model.op2_results, slot_name).cquad4_composite_strain[1] = obj_e

                        op2_path = os.path.join(tmpdir, f'comp_vm_s{sort_method}_{size}.op2')
                        model.write_op2(op2_path, post=-1, endian=b'<', size=size)

                        r_vec = OP2(debug=False, mode='nx')
                        r_vec.use_vector = True
                        r_vec.read_op2(op2_path)

                        r_scl = OP2(debug=False, mode='nx')
                        r_scl.use_vector = False
                        r_scl.read_op2(op2_path)

                        for attr, exp_data in [
                            ('cquad4_composite_stress', stress_data),
                            ('cquad4_composite_strain', strain_data),
                        ]:
                            ov = getattr(getattr(r_vec.op2_results, slot_name), attr)[1]
                            os_ = getattr(getattr(r_scl.op2_results, slot_name), attr)[1]
                            np.testing.assert_array_equal(ov.element_layer, elayer)
                            np.testing.assert_array_equal(os_.element_layer, elayer)
                            np.testing.assert_allclose(ov.data, exp_data, rtol=1e-6)
                            np.testing.assert_allclose(os_.data, exp_data, rtol=1e-6)
                            np.testing.assert_array_equal(ov.data, os_.data)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
