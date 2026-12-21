"""Unit tests for vectorized SORT2 OP2 readers (OES, OEF, and SORT2 helpers)."""
from __future__ import annotations
import unittest
from types import SimpleNamespace
import numpy as np

from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_interface.nx_tables import NX_RESULT_TABLES
from pyNastran.op2.op2_interface.op2_codes import SORT2_TABLES_BYTES
from pyNastran.op2.result_objects.op2_objects import SORT2_TABLE_NAME_MAP
from pyNastran.op2.tables.utils import set_sort2_times

from pyNastran.op2.tables.oes_stressStrain.real.oes_rods import RealRodStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_rods import ComplexRodStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_shear import RealShearStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_shear import ComplexShearStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_springs import RealSpringStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_springs import ComplexSpringStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_bars import RealBarStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bars import ComplexBarStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_bush import RealBushStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bush import ComplexCBushStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_beams import RealBeamStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_beams import ComplexBeamStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_plates_vm import ComplexPlateVMStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_composite_plates import RealCompositePlateStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_composite_plates import ComplexLayeredCompositeStressVMArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import RealSolidStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_solids_vm import ComplexSolidStressVMArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_solids import ComplexSolidStressArray

from pyNastran.op2.tables.oef_forces.oef_complex_force_objects import (
    ComplexRodForceArray,
    ComplexViscForceArray,
    ComplexCShearForceArray,
    ComplexSpringForceArray,
    ComplexPlateForceArray,
    ComplexCBeamForceArray,
    ComplexCBendForceArray,
)


def _make_sort2_data_code(table_name: str, element_type: int, element_name: str,
                          num_wide: int, is_complex: bool = False) -> dict:
    from pyNastran.op2.op2_interface.sort_bits import SortBits
    sort_code = 3 if is_complex else 2
    return {
        'table_name': table_name,
        'element_type': element_type,
        'element_name': element_name,
        'num_wide': num_wide,
        'analysis_code': 5 if is_complex else 6,
        'analysis_method': 'freq' if is_complex else 'time',
        'sort_code': sort_code,
        'sort_method': 2,
        'sort_bits': SortBits.add_from_sort_code(sort_code, is_table_1=False),
        'format_code': 2 if is_complex else 1,
        'table_code': 5,
        'tCode': 1005,
        'device_code': 2,
        'approach_code': 52 if is_complex else 62,
        'isubcase': 1,
        'thermal': 0,
        's_code': 0,
        'stress_bits': [0, 0, 0, 0, 0],
        'thermal_bits': [0, 0, 0, 0, 0],
        'nonlinear_factor': 10,
        'data_names': ['element_id'],
        'element_id': 10,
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


class TestSort2Vectorized(unittest.TestCase):
    """Tests SORT2 table registration, build() sizing, add_sort2, and set_sort2_times."""

    def test_oesvm2c_ostrvm2c_registration(self):
        for tbl in (b'OESVM2C', b'OSTRVM2C'):
            self.assertIn(tbl, NX_RESULT_TABLES)
            self.assertIn(tbl, SORT2_TABLES_BYTES)
        self.assertEqual(SORT2_TABLE_NAME_MAP['OESVM2C'], 'OESVM1C')
        self.assertEqual(SORT2_TABLE_NAME_MAP['OSTRVM2C'], 'OSTRVM1C')

        op2 = OP2(debug=False)
        table_mapper = op2._get_table_mapper()
        self.assertIn(b'OESVM2C', table_mapper)
        self.assertIn(b'OSTRVM2C', table_mapper)

    def test_set_sort2_times_split_buffers_float_and_int(self):
        # Float times split across two chunks
        op2 = SimpleNamespace(
            _analysis_code_fmt=b'f',
            idtype8=np.dtype('<i4'),
            fdtype8=np.dtype('<f4'),
        )
        obj = SimpleNamespace(itime=0, _times=np.zeros(5, dtype=np.float32))
        chunk1 = np.array([[0.1, 1.0, 2.0], [0.2, 3.0, 4.0]], dtype='<f4').tobytes()
        chunk2 = np.array([[0.3, 5.0, 6.0], [0.4, 7.0, 8.0], [0.5, 9.0, 10.0]], dtype='<f4').tobytes()
        set_sort2_times(op2, obj, chunk1, 2, 3, 0, 2)
        set_sort2_times(op2, obj, chunk2, 3, 3, 2, 5)
        np.testing.assert_allclose(obj._times, [0.1, 0.2, 0.3, 0.4, 0.5])

        # Subsequent elements (itime > 0) must not overwrite _times
        obj.itime = 1
        chunk_other = np.array([[9.9, 0.0, 0.0]], dtype='<f4').tobytes()
        set_sort2_times(op2, obj, chunk_other, 1, 3, 0, 1)
        np.testing.assert_allclose(obj._times, [0.1, 0.2, 0.3, 0.4, 0.5])

        # Integer times (modes)
        op2. _analysis_code_fmt = b'i'
        obj_i = SimpleNamespace(itime=0, _times=np.zeros(3, dtype=np.int32))
        chunk_i = np.array([[1, 0], [2, 0], [3, 0]], dtype='<i4').tobytes()
        set_sort2_times(op2, obj_i, chunk_i, 3, 2, 0, 3)
        np.testing.assert_array_equal(obj_i._times, [1, 2, 3])

    def test_real_and_complex_oes_sort2_build_and_add(self):
        # 1. RealSpringStressArray add_sort2 writes to self.itime (not self.ielement)
        dc = _make_sort2_data_code('OES2', 11, 'CELAS1', 2, is_complex=False)
        obj = RealSpringStressArray(dc, is_sort1=False, isubcase=1, dt=10)
        obj.apply_data_code()
        obj.ntimes = 3      # 3 elements in SORT2 pass 1
        obj.ntotal = 4      # 4 time steps
        obj.nelements = 12
        obj.build()
        self.assertEqual(obj.data.shape, (4, 3, 1))
        for ielem, eid in enumerate([30, 31, 32]):
            obj.itime = ielem
            obj._reset_indices()
            for it, t in enumerate([0.0, 0.1, 0.2, 0.3]):
                obj.add_sort2(t, eid, float(eid * 10 + it))
        np.testing.assert_array_equal(obj.element, [30, 31, 32])
        self.assertAlmostEqual(obj.data[2, 1, 0], 312.0)

        # 2. RealRodStressArray & ComplexRodStressArray
        for cls, is_cplx, ncomp in [
            (RealRodStressArray, False, 4),
            (ComplexRodStressArray, True, 2),
            (RealShearStressArray, False, 3),
            (ComplexShearStressArray, True, 2),
            (ComplexSpringStressArray, True, 1),
            (ComplexBarStressArray, True, 9),
            (ComplexCBushStressArray, True, 6),
        ]:
            dc = _make_sort2_data_code('OES2', 1, 'CROD', 5, is_complex=is_cplx)
            o = cls(dc, is_sort1=False, isubcase=1, dt=10)
            o.apply_data_code()
            o.ntimes = 2      # 2 elements
            o.ntotal = 5      # 5 times
            o.nelements = 10  # 2 * 5
            o.build()
            self.assertEqual(o.data.shape, (5, 2, ncomp), cls.__name__)
            self.assertEqual(o.element.shape, (2,), cls.__name__)
            self.assertEqual(o._times.shape, (5,), cls.__name__)

        # 3. ComplexSolidStressVMArray & ComplexSolidStressArray (CHEXA: 9 nodes)
        for cls, ncomp in [(ComplexSolidStressVMArray, 7), (ComplexSolidStressArray, 6)]:
            dc = _make_sort2_data_code('OESVM2', 67, 'CHEXA', 130, is_complex=True)
            o = cls(dc, is_sort1=False, isubcase=1, dt=1)
            o.apply_data_code()
            o.ntimes = 2      # 2 elements
            o.nelements = 12  # 2 elements * 6 freqs
            o.ntotal = 6 * 9
            o.build()
            self.assertEqual(o.data.shape, (6, 18, ncomp), cls.__name__)
            self.assertEqual(o.element_node.shape, (18, 2), cls.__name__)
            self.assertEqual(o.element_cid.shape, (2, 2), cls.__name__)

        # 4. RealBeamStressArray & ComplexBeamStressArray (11 stations/elem)
        for cls, is_cplx, ncomp in [
            (RealBeamStressArray, False, 8),
            (ComplexBeamStressArray, True, 4),
        ]:
            dc = _make_sort2_data_code('OES2', 2, 'CBEAM', 111, is_complex=is_cplx)
            o = cls(dc, is_sort1=False, isubcase=1, dt=12)
            o.apply_data_code()
            o.ntimes = 2       # 2 elements
            o.ntotal = 6 * 11  # 6 times * 11 stations
            o.nelements = 2 * 6 * 11
            o.build()
            self.assertEqual(o.data.shape, (6, 22, ncomp), cls.__name__)
            self.assertEqual(o.element_node.shape, (22, 2), cls.__name__)

        # 5. RealCompositePlateStressArray add_sort2 & ComplexLayeredCompositeStressVMArray
        dc = _make_sort2_data_code('OES2C', 95, 'CQUAD4', 11, is_complex=False)
        oc = RealCompositePlateStressArray(dc, is_sort1=False, isubcase=1, dt=16)
        oc.apply_data_code()
        oc.ntimes = 4   # 4 (eid, ply) pairs
        oc.ntotal = 5   # 5 time steps
        oc.nelements = 20
        oc.build()
        self.assertEqual(oc.data.shape, (5, 4, 9))
        oc.itime = 2
        oc._reset_indices()
        for it in range(5):
            oc.add_sort2(float(it), 16, 3, float(it), 0, 0, 0, 0, 0, 0, 0, 0)
        np.testing.assert_allclose(oc.data[:, 2, 0], [0, 1, 2, 3, 4])

        dc_vm = _make_sort2_data_code('OESVM2C', 95, 'CQUAD4', 13, is_complex=True)
        oc_vm = ComplexLayeredCompositeStressVMArray(dc_vm, is_sort1=False, isubcase=1, dt=16)
        oc_vm.apply_data_code()
        oc_vm.ntimes = 4
        oc_vm.ntotal = 6
        oc_vm.nelements = 24
        oc_vm.build()
        self.assertEqual(oc_vm.data.shape, (6, 4, 6))
        self.assertEqual(oc_vm.element_layer.shape, (4, 2))

    def test_complex_oef_sort2_build_and_finalize(self):
        for cls, etype, ename, nw, ncomp in [
            (ComplexRodForceArray, 1, 'CROD', 5, 2),
            (ComplexViscForceArray, 24, 'CVISC', 5, 2),
            (ComplexCShearForceArray, 4, 'CSHEAR', 33, 16),
            (ComplexPlateForceArray, 74, 'CTRIA3', 17, 8),
        ]:
            dc = _make_sort2_data_code('OEF2', etype, ename, nw, is_complex=True)
            o = cls(dc, is_sort1=False, isubcase=1, dt=1)
            o.apply_data_code()
            o.ntimes = 8      # 8 elements
            o.ntotal = 6      # 6 freqs
            o.nelements = 48
            o.build()
            self.assertEqual(o.data.shape, (6, 8, ncomp), cls.__name__)
            self.assertEqual(o.element.shape, (8,), cls.__name__)

        # ComplexCBeamForceArray (11 stations/elem)
        dc = _make_sort2_data_code('OEF2', 2, 'CBEAM', 177, is_complex=True)
        ob = ComplexCBeamForceArray(dc, is_sort1=False, isubcase=1, dt=12)
        ob.apply_data_code()
        ob.ntimes = 2
        ob.ntotal = 6 * 11
        ob.nelements = 2 * 6
        ob.build()
        self.assertEqual(ob.data.shape, (6, 22, 8))
        self.assertEqual(ob.element_node.shape, (22, 2))

        # ComplexCBendForceArray build + finalize
        dc = _make_sort2_data_code('OEF2', 69, 'CBEND', 27, is_complex=True)
        obend = ComplexCBendForceArray(dc, is_sort1=False, isubcase=1, dt=70)
        obend.apply_data_code()
        obend.ntimes = 3
        obend.ntotal = 6
        obend.nelements = 18
        obend.build()
        self.assertEqual(obend.data.shape, (6, 3, 12))
        self.assertEqual(obend.element_node.shape, (3, 3))
        obend.finalize()
        self.assertTrue(obend.is_sort1)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
