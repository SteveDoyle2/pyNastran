"""Self-contained (no external OP2 files) unit tests for OP2 parsing bug fixes.

Every test constructs minimal in-memory OP2 binary records (via struct.pack /
BytesIO) matching Nastran OP2 formats verified against NX Nastran 2412.
"""
from __future__ import annotations

import io
import struct
import unittest
from unittest.mock import MagicMock

import numpy as np
from cpylog import SimpleLogger
try:
    import scipy
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False

import pyNastran
from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_geom import OP2Geom
IS_DEV = pyNastran.DEV
if IS_DEV:  # pragma: no cover
    from pyNastran.op2.dev.op2_directory import _BinaryScanner
from pyNastran.op2.op2_interface.op2_dispatch import dispatch_unregistered_block
from pyNastran.op2.op2_interface.read_matrix import _cast_matrix_mat
from pyNastran.op2.op2_interface.read_optimization import read_hisadd, _read_r1tabrg
from pyNastran.op2.op2_interface.gpdt import read_bgpdt, _get_gpdt_nnodes2
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bush1d import ComplexCBush1DStressArray
from pyNastran.op2.tables.oes_stressStrain.utils_cbush1d import oes_cbush1d, oes_cbush1d_complex_9
from pyNastran.op2.tables.oes_stressStrain.utils_cbush import oes_cbush_complex_13
from pyNastran.op2.tables.oes_stressStrain.utils_plate import oes_ctria3_74
from pyNastran.op2.tables.oes_stressStrain.oes_hyperelastic import HyperelasticQuadStrainArray
from pyNastran.op2.tables.oef_forces.utils_cbend import oef_cbend_imag_27
from pyNastran.op2.tables.oqg_constraintForces.obg import OBG
from pyNastran.op2.tables.contact.ougstrs import OUGSTRS
from pyNastran.op2.tables.oug.otemp import OTEMP
from pyNastran.op2.tables.ogpwg import OGPWG


def _fortran_rec(payload: bytes, endian: str = '<') -> bytes:
    """Wrap payload in 32-bit Fortran unformatted record markers."""
    n = len(payload)
    return struct.pack(f'{endian}i', n) + payload + struct.pack(f'{endian}i', n)


def _marker_rec(val: int, endian: str = '<', size: int = 4) -> bytes:
    """Write a single OP2 Fortran marker record."""
    if size == 4:
        return struct.pack(f'{endian}3i', 4, val, 4)
    return struct.pack(f'{endian}iqi', 8, val, 8)


def _op2_record(payload: bytes, endian: str = '<', size: int = 4) -> bytes:
    """Write an OP2 data record: [nwords marker] + [nbytes, payload, nbytes]."""
    assert len(payload) % size == 0
    nwords = len(payload) // size
    return _marker_rec(nwords, endian=endian, size=size) + _fortran_rec(payload, endian=endian)


def _markers(vals: list[int], endian: str = '<', size: int = 4) -> bytes:
    return b''.join(_marker_rec(v, endian=endian, size=size) for v in vals)


def _make_op2(size: int = 4, endian: bytes = b'<', mode: str = 'msc') -> OP2:
    op2 = OP2(debug=False, log=SimpleLogger(level='error'), mode=mode)
    op2.encoding = 'latin1'
    op2._endian = endian
    op2._uendian = endian.decode('ascii')
    op2._set_structs(size)
    op2.is_debug_file = False
    op2.binary_debug = None
    op2._results._found_result = lambda name: None
    op2._results.is_saved = lambda name: True
    op2._results.is_not_saved = lambda name: False
    op2.op2_reader.size = size
    op2.op2_reader.factor = size // 4
    return op2


def _make_op2_geom(size: int = 4, endian: bytes = b'<', mode: str = 'msc') -> OP2Geom:
    op2 = OP2Geom(debug=False, log=SimpleLogger(level='error'), mode=mode)
    op2.encoding = 'latin1'
    op2._endian = endian
    op2._uendian = endian.decode('ascii')
    op2._set_structs(size)
    op2.is_debug_file = False
    op2.binary_debug = None
    op2._results._found_result = lambda name: None
    op2._results.is_saved = lambda name: True
    op2._results.is_not_saved = lambda name: False
    op2.op2_reader.size = size
    op2.op2_reader.factor = size // 4
    return op2


class TestCoreOP2ReaderFixes(unittest.TestCase):
    """Tests for core op2_reader / op2_common / op2_scalar / op2_dispatch / op2_directory fixes."""

    def test_get_subtable_name4_returns_bytes(self) -> None:
        op2 = _make_op2(size=4)
        name = op2.op2_reader.get_subtable_name4(op2, b'OUGV1   ', 8)
        self.assertIsInstance(name, bytes)
        self.assertEqual(name, b'OUGV1   ')

    def test_read_results_table8_no_double_reshape(self) -> None:
        op2 = _make_op2(size=8, mode='nx')
        raw16 = b'OUGV    1       '
        buf = io.BytesIO(
            _op2_record(raw16, size=8) +
            _markers([-1], size=8) + _op2_record(struct.pack('<7q', 102, 0, 0, 0, 0, 0, 0), size=8) +
            _markers([-2, 1, 0], size=8) + _op2_record(raw16, size=8) +
            _markers([-3, 1, 0], size=8)
        )
        op2.f = buf
        op2.n = 0
        op2.op2_reader._read_subtables = lambda: None
        op2.op2_reader.read_results_table8()
        self.assertEqual(len(op2.subtable_name), 8)
        self.assertEqual(op2.subtable_name, b'OUGV1   ')

    def test_read_long_block_single_data_then_12byte_marker(self) -> None:
        op2 = _make_op2(size=4)
        payload = struct.pack('<6i', 1, 2, 3, 4, 5, 6)
        trailer12 = struct.pack('<3i', 99, 100, 101)
        records = iter([(payload, len(payload)), (trailer12, len(trailer12))])
        markers = iter([3, -5])
        op2.op2_reader._read_record_ndata = lambda: next(records)
        op2.op2_reader.get_marker1 = lambda rewind=True, macro_rewind=False: next(markers)
        data, ndatas = op2.op2_reader.read_long_block(expected_marker=-5)
        self.assertEqual(ndatas, len(payload))
        self.assertEqual(data, payload)

    def test_read_xcasecc_consumes_all_4_markers_32bit(self) -> None:
        op2 = _make_op2(size=4)
        op2.table_name = b'XCASECC'
        op2.read_mode = 1
        rec1 = struct.pack('<7i', 101, 0, 0, 0, 0, 0, 0)
        rec2 = b'XCASECC '
        rec3 = struct.pack('<4i', 1, 2, 3, 4)
        # Note: read_xcasecc reads table_name via _read_table_name, then [-1], rec1, [-2, 1, 0], rec2, ...
        stream = (
            _op2_record(b'XCASECC ') +
            _markers([-1]) + _op2_record(rec1) +
            _markers([-2, 1, 0]) + _op2_record(rec2) +
            _markers([-3, 1, 0]) + _op2_record(rec3) +
            _markers([-4, 1, 0, 0]) +
            b'NEXT'
        )
        op2.f = io.BytesIO(stream)
        op2.n = 0
        op2.op2_reader.read_xcasecc()
        self.assertEqual(op2.f.read(4), b'NEXT')

    @unittest.skipIf(not IS_DEV, 'requires pyNastran.op2.dev.op2_directory')
    def test_op2_directory_empty_subtable(self) -> None:
        rec1 = struct.pack('<4i', 10, 20, 30, 40)
        rec3 = struct.pack('<3i', 50, 60, 70)
        stream = (
            _op2_record(rec1) +
            _markers([-3, 1, 0]) +
            _markers([-4, 1, 0]) +
            _op2_record(rec3) +
            _markers([-5, 1, 0, 0])
        )
        reader = _BinaryScanner(io.BytesIO(stream), '<', 4)
        headers = reader.read_table_record_headers()
        self.assertEqual(len(headers), 2)
        self.assertEqual(headers[0][0], (10, 20, 30))
        self.assertEqual(headers[1][0], (50, 60, 70))

    def test_dispatch_unregistered_block_rejects_sort2_accepts_sort1_complex(self) -> None:
        def _build_ident_stream(tcode: int) -> bytes:
            ident = np.zeros(146, dtype='<i4')
            ident[0] = 10  # approach_code
            ident[1] = tcode
            rec0 = b'MYOUG   '
            rec1 = ident.tobytes()
            rec2 = struct.pack('<8i', 11, 1, 0, 0, 0, 0, 0, 0)
            return (
                _op2_record(b'MYOUG   ') +
                _markers([-1]) + _op2_record(struct.pack('<7i', 101, 0, 0, 0, 0, 0, 0)) +
                _markers([-2, 1, 0]) + _op2_record(rec0) +
                _markers([-3, 1, 0]) + _op2_record(rec1) +
                _markers([-4, 1, 0]) + _op2_record(rec2) +
                _markers([-5, 1, 0, 0])
            )

        # SORT2 Real (sort_code=2 -> tcode=2001) must NOT auto-dispatch to SORT1
        op2_sort2 = _make_op2(size=4)
        op2_sort2.f = io.BytesIO(_build_ident_stream(2001))
        op2_sort2.n = 0
        op2_sort2.table_mapper = {}
        self.assertFalse(dispatch_unregistered_block(op2_sort2.op2_reader, b'MYOUG2'))

        # SORT1 Complex (sort_code=1 -> tcode=1001) MUST auto-dispatch
        op2_sort1c = _make_op2(size=4)
        op2_sort1c.f = io.BytesIO(_build_ident_stream(1001))
        op2_sort1c.n = 0
        op2_sort1c.table_mapper = {}
        op2_sort1c.op2_reader.read_results_table = MagicMock()
        self.assertTrue(dispatch_unregistered_block(op2_sort1c.op2_reader, b'MYOUG1C'))
        self.assertIn(b'MYOUG1C', op2_sort1c.table_mapper)

    def test_set_approach_code_subtable_name_and_is_curvature(self) -> None:
        op2 = _make_op2(size=4)
        op2.is_table_1 = True
        op2.table_name = b'OES1X'
        op2.subtable_name = b'OES1X   '
        op2.data_code = {}
        op2._set_approach_code(11, 5, 0, 1)
        self.assertEqual(op2.data_code['subtable_name'], 'OES1X   ')

        # Without subtable_name attribute, must not raise AttributeError
        del op2.subtable_name
        op2.data_code = {}
        op2._set_approach_code(11, 5, 0, 1)
        self.assertNotIn('subtable_name', op2.data_code)

        # s_code == 26 (Material Coord Strain Curvature Max Shear): stress_bits=[1,1,0,1,0]
        op2.s_code = 26
        op2.stress_bits = [1, 1, 0, 1, 0]
        self.assertTrue(op2.is_curvature)

    def test_set_transient_times_and_pvto_endian_and_table_passer(self) -> None:
        op2 = _make_op2(size=4, endian=b'>')
        op2.set_transient_times({1: [0.3, 0.1, 0.2], 2: [10.0, 5.0]})
        np.testing.assert_allclose(op2.expected_times[1], [0.1, 0.2, 0.3])
        np.testing.assert_allclose(op2.expected_times[2], [5.0, 10.0])

        # Big-endian float PARAM (flag=2) in _read_pvto_4_helper
        param_data = struct.pack('>8sif', b'WTMASS  ', 2, 0.00259)
        op2._read_pvto_4_helper(param_data, len(param_data))
        self.assertAlmostEqual(op2.params['WTMASS'].values[0], 0.00259, places=6)

        # _table_passer on custom unregistered table must not raise KeyError
        op2.table_name = b'CUSTOM99'
        op2.isubtable = -3
        self.assertEqual(op2._table_passer(b'', 16), 16)

        # is_valid_subcase filters SORT1 modes/times via expected_times
        op2.is_all_subcases = True
        op2.read_mode = 2
        op2.isubcase = 1
        op2.sort_method = 1
        op2.nonlinear_factor = 0.2
        self.assertTrue(op2.op2_reader.is_valid_subcase())
        op2.nonlinear_factor = 0.5
        self.assertFalse(op2.op2_reader.is_valid_subcase())
        op2.nonlinear_factor = np.nan  # static / LAMA not filtered
        self.assertTrue(op2.op2_reader.is_valid_subcase())

    def test_resolve_expected_times_closest_and_deduplication(self) -> None:
        op2 = _make_op2(size=4)
        # User requests 3 times; 0.08 and 0.11 both map to closest 0.1 -> 2 points kept
        op2.set_transient_times({1: [0.08, 0.11, 0.29]})

        class _DummyResult:
            def __init__(self):
                self.ntimes = 4
                self._ntotals = [10, 10, 10, 10]
                self.ntotal = 10
                self._nnodes = 40
                self.nelements = 40
                self.data_names = ['time']
                self.times = [0.0, 0.1, 0.2, 0.3]

        obj = _DummyResult()
        slot_key = (b'OUGV1', 1, 1)
        op2._expected_times_seen = {
            slot_key: {id(obj): (obj, [(0, 0.0), (1, 0.1), (2, 0.2), (3, 0.3)])}
        }
        op2._resolve_expected_times()

        self.assertEqual(obj.ntimes, 2)
        self.assertEqual(obj._ntotals, [10, 10])
        self.assertEqual(obj._nnodes, 20)
        self.assertEqual(obj.nelements, 20)
        self.assertEqual(obj.times, [0.1, 0.3])

        op2.read_mode = 2
        op2.table_name = b'OUGV1'
        op2.table_code = 1
        op2.isubcase = 1
        op2.sort_method = 1
        op2.is_all_subcases = True
        for t, expected in [(0.0, False), (0.1, True), (0.2, False), (0.3, True)]:
            op2.nonlinear_factor = t
            self.assertEqual(op2.op2_reader.is_valid_subcase(), expected)

    def test_op2_get_key_order_and_is_op2_case_equal(self) -> None:
        op2 = _make_op2(size=4)
        op2.subcase_key = {1: [(1, 1, 1, 0, '', '')]}
        # get_key_order previously raised UnboundLocalError on `ogs` for 6-tuple keys
        keys = op2.get_key_order()
        self.assertIsInstance(keys, list)

        class FakeArray:
            def __eq__(self, other):
                return True
            def __ne__(self, other):
                raise ValueError('shape mismatch')

        res = op2._is_op2_case_equal(
            'displacements', 1, FakeArray(), FakeArray(),
            warned_classes=[], stop_on_failure=False)
        self.assertFalse(res)


class TestResultTableFixes(unittest.TestCase):
    """Tests for OES, OEF, OBG, OUGSTRS, OTEMP, OUG, OGPWG fixes."""

    def test_cbush1d_complex_vectorized_and_nonvectorized(self) -> None:
        # Verified NX Nastran 2412 SOL 108 CBUSH1D layout:
        # [eid_device, fer, uer, aor, aer, fei, uei, aoi, aei]
        fer, uer, aor, aer = 100.2006, 0.00998058, 100.2006, 0.00998058
        fei, uei, aoi, aei = -0.01240336, -0.000628339, -0.01240336, -0.000628339
        rec = struct.pack('<i8f', 203, fer, uer, aor, aer, fei, uei, aoi, aei)

        data_code = {
            'table_name': 'OESVM1', 'result_name': 'cbush1d_stress_strain',
            'analysis_code': 5, 'device_code': 3, 'table_code': 5,
            'format_code': 2, 'sort_code': 1, 'sort_bits': [0, 0, 1],
            'sort_method': 1, 'num_wide': 9, 'element_type': 40,
            'element_name': 'CBUSH1D', 's_code': 0, 'stress_bits': [0, 0, 0, 0, 0],
            'nonlinear_factor': 10.0, 'data_names': ['freq'],
            'title': '', 'subtitle': '', 'label': '', 'is_msc': False, 'size': 4,
            '_times_dtype': 'float32',
        }
        obj = ComplexCBush1DStressArray(data_code, is_sort1=True, isubcase=1, dt=10.0)
        obj.ntimes = 1
        obj.nelements = 1
        obj.ntotal = 1
        obj.build()
        self.assertEqual(obj.data.shape, (1, 1, 4))

        op2 = _make_op2(size=4)
        op2.read_mode = 2
        op2.use_vector = True
        op2.sort_method = 1
        op2.num_wide = 9
        op2.format_code = 2
        op2.element_type = 40
        op2.element_name = 'CBUSH1D'
        op2.s_code = 0
        op2.stress_bits = [0, 0, 0, 0, 0]
        op2.nonlinear_factor = 10.0
        op2._analysis_code_fmt = b'i'
        op2.obj = obj
        op2._create_oes_object4 = lambda *a, **kw: (False, True)
        op2._results.is_not_saved = lambda name: False

        n, nelements, ntotal = oes_cbush1d(
            op2, rec, len(rec), 10.0, is_magnitude_phase=False,
            result_type=1, prefix='stress.', postfix='')
        self.assertEqual(n, 36)
        self.assertEqual(nelements, 1)
        np.testing.assert_allclose(
            obj.data[0, 0],
            [complex(fer, fei), complex(uer, uei), complex(aor, aoi), complex(aer, aei)],
            rtol=1e-6,
        )

        # Non-vectorized path must advance n += ntotal for each element
        rec2 = rec + struct.pack('<i8f', 213, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0)
        seen = []
        mock_obj = MagicMock()
        mock_obj.add_new_eid = lambda etype, dt, eid, fe, ue, ao, ae: seen.append((eid, fe, ue, ao, ae))
        n_nonvec = oes_cbush1d_complex_9(op2, rec2, mock_obj, 2, 36, False)
        self.assertEqual(n_nonvec, 72)
        self.assertEqual([s[0] for s in seen], [20, 21])
        self.assertAlmostEqual(seen[1][1], complex(1.0, 5.0))

    def test_oes_ctria3_74_64bit_returns_full_ndata(self) -> None:
        op2 = _make_op2(size=8)
        op2.read_mode = 2
        op2.use_vector = True
        op2.sort_method = 1
        op2.num_wide = 17
        op2.format_code = 1
        op2.analysis_code = 1
        op2.tCode = 5
        op2.sort_code = 0
        op2.sort_bits = [0, 0, 0]
        op2.table_name = b'OES1X'
        op2.element_type = 74
        op2.element_name = 'CTRIA3'
        op2.s_code = 0
        op2.stress_bits = [0, 0, 0, 0, 0]
        op2.nonlinear_factor = np.nan
        op2._create_oes_object4 = lambda *a, **kw: (False, True)
        op2._results.is_not_saved = lambda name: False

        obj = MagicMock()
        obj.itotal = 0
        obj.itime = 0
        obj._times = np.zeros(1, dtype='float64')
        obj.element_node = np.zeros((2, 2), dtype='int64')
        obj.data = np.zeros((1, 2, 8), dtype='float64')
        op2.obj = obj

        # 1 element * 17 words * 8 bytes = 136 bytes
        rec = struct.pack('<q16d', 101, *([1.0] * 16))
        n, nelements, ntotal = oes_ctria3_74(
            op2, rec, len(rec), np.nan, False, 0, 'stress.', '')
        self.assertEqual(ntotal, 136)
        self.assertEqual(n, 136)

    def test_oes_cbush_complex_13_returns_total_bytes(self) -> None:
        op2 = _make_op2(size=4)
        op2.sort_method = 1
        op2.nonlinear_factor = 10.0
        op2._analysis_code_fmt = b'i'
        rec = struct.pack('<i12f', 11, *([1.0] * 12)) + struct.pack('<i12f', 21, *([2.0] * 12))
        obj = MagicMock()
        n = oes_cbush_complex_13(op2, rec, obj, 2, 52, False)
        self.assertEqual(n, 104)

    def test_hyperelastic_quad_strain_build(self) -> None:
        data_code = {
            'table_name': 'OSTR1', 'result_name': 'cquad4_strain',
            'analysis_code': 1, 'device_code': 1, 'table_code': 5,
            'format_code': 1, 'sort_code': 0, 'sort_bits': [0, 0, 0],
            'sort_method': 1, 'num_wide': 7, 'element_type': 139,
            'element_name': 'QUAD4FD', 's_code': 10, 'stress_bits': [0, 1, 0, 1, 0],
            'nonlinear_factor': np.nan, 'data_names': [],
            'title': '', 'subtitle': '', 'label': '', 'is_msc': True, 'size': 4,
            '_times_dtype': 'float32',
        }
        obj = HyperelasticQuadStrainArray(data_code, is_sort1=True, isubcase=1, dt=None)
        obj.ntimes = 1
        obj.nelements = 1
        obj.ntotal = 5
        obj.build()
        self.assertEqual(obj.data.shape, (1, 5, 6))

    def test_oef_cbend_imag_27_64bit_slice(self) -> None:
        op2 = _make_op2(size=8)
        op2.sort_method = 1
        op2.nonlinear_factor = 10.0
        op2._analysis_code_fmt = b'i'
        rec = struct.pack('<q q12d q12d', 11, 1, *([1.0] * 12), 2, *([2.0] * 12))
        obj = MagicMock()
        n = oef_cbend_imag_27(op2, rec, obj, 1, 216, False)
        self.assertEqual(n, 216)

    def test_obg_read_4_uses_op2_attributes(self) -> None:
        op2 = _make_op2(size=4)
        op2.read_mode = 2
        op2.use_vector = True
        op2.num_wide = 5
        op2.nonlinear_factor = np.nan
        op2.data_code = {}
        op2._create_table_vector = lambda *a, **kw: False
        op2.get_result = lambda name: {}
        op2._results.is_saved = lambda name: True
        op2._results.is_not_saved = lambda name: False
        obj = MagicMock()
        obj.itime = 0
        obj.itotal = 0
        obj._times = np.zeros(1, dtype='float32')
        obj.node_gridtype = np.zeros((1, 2), dtype='int32')
        obj.data = np.zeros((1, 1, 4), dtype='float32')
        op2.obj = obj

        obg = OBG(op2)
        rec = struct.pack('<i4f', 101, 1.5, 2.5, 3.5, 4.5)
        n = obg.read_4(rec, len(rec))
        self.assertEqual(n, 20)
        self.assertEqual(obj.node_gridtype[0, 0], 10)
        np.testing.assert_allclose(obj.data[0, 0], [1.5, 2.5, 3.5, 4.5])

    def test_ougstrs_ntotal_32_and_times_from_op2(self) -> None:
        op2 = _make_op2(size=4)
        op2.read_mode = 2
        op2.num_wide = 8
        op2.format_code = 1
        op2.analysis_code = 10
        op2.table_code = 1
        op2.tCode = 1
        op2.sort_code = 0
        op2.table_name = b'OUGSTRS'
        op2.nonlinear_factor = 0.25
        op2.data_code = {}
        op2.sort_bits = [0, 0, 0]
        op2.sort_method = 1
        op2._results.is_saved = lambda name: True
        op2._results.is_not_saved = lambda name: False

        captured_nnodes = []
        obj = MagicMock()
        obj.itime = 0
        obj.nonlinear_factor = 1.0  # stale final timestep from read_mode=1
        obj._times = np.zeros(2, dtype='float32')
        obj.node_gridtype = np.zeros((8, 2), dtype='int32')
        obj.data = np.zeros((2, 8, 6), dtype='float32')
        op2.obj = obj

        def _fake_create(result_name, nnodes, slot, cls, is_cid=False):
            captured_nnodes.append(nnodes)
            return False
        op2._create_table_vector = _fake_create

        rec = b''.join(struct.pack('<2i6f', (i + 1) * 10 + 1, 1, 1., 2., 3., 4., 5., 6.) for i in range(8))
        ougstrs = OUGSTRS(op2)
        ougstrs.read_4(rec, len(rec))
        self.assertEqual(captured_nnodes, [8])
        self.assertAlmostEqual(obj._times[0], 0.25)

    def test_otemp_64bit_and_times(self) -> None:
        op2 = _make_op2(size=8)
        op2.read_mode = 2
        op2.nonlinear_factor = 2.5
        op2.data_code = {}
        op2._create_table_vector = lambda *a, **kw: False
        op2.get_result = lambda name: {}
        op2._results.is_saved = lambda name: True
        op2._results.is_not_saved = lambda name: False
        obj = MagicMock()
        obj.itime = 0
        obj._times = np.zeros(1, dtype='float64')
        obj.node_gridtype = np.zeros((2, 2), dtype='int64')
        obj.data = np.zeros((1, 2, 1), dtype='float64')
        op2.obj = obj

        rec = struct.pack('<qd qd', 101, 300.0, 201, 350.0)
        otemp = OTEMP(op2)
        n = otemp._read_otemp1_4(rec, len(rec))
        self.assertEqual(n, 32)
        self.assertAlmostEqual(obj._times[0], 2.5)
        np.testing.assert_array_equal(obj.node_gridtype[:, 0], [10, 20])
        np.testing.assert_allclose(obj.data[0, :, 0], [300.0, 350.0])

    def test_ogpwg_big_endian(self) -> None:
        op2 = _make_op2(size=4, endian=b'>')
        op2.read_mode = 2
        op2.approach_code = 1
        op2.table_code = 13
        op2.superelement_adaptivity_index = ''
        op2.title = 'T'
        op2.subtitle = 'S'
        op2.label = 'L'
        op2.reference_point = 0
        op2.isubcase = 1
        mo = [0.0] * 36
        mo[0] = 42.0
        s = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
        mxyz = [42.0, 1.0, 2.0, 3.0] * 3
        is_mat = [0.0] * 9
        iq = [10.0, 20.0, 30.0]
        q = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
        rec = struct.pack('>36f9f12f9f3f9f', *(mo + s + mxyz + is_mat + iq + q))
        ogpwg = OGPWG(op2)
        n = ogpwg._read_ogpwg_4(rec, len(rec))
        self.assertEqual(n, len(rec))
        gpw = next(iter(op2.grid_point_weight.values()))
        self.assertAlmostEqual(gpw.MO[0, 0], 42.0)


class TestMatrixOptGpdtFixes(unittest.TestCase):
    """Tests for read_matrix, read_optimization, and gpdt fixes."""

    @unittest.skipUnless(IS_SCIPY, 'requires scipy')
    def test_cast_matrix_mat_dense_fallback_no_nameerror(self) -> None:
        log = SimpleLogger(level='error')
        # Out-of-bounds Fortran row index (10 > mrows=2) forces coo ValueError -> dense fallback
        mat = _cast_matrix_mat(
            GCi=np.array([10, 10, 10, 10]),
            GCj=np.array([1, 2, 1, 2]),
            mrows=2, ncols=2,
            reals=np.array([1.0, 2.0, 3.0, 4.0], dtype='float32'),
            tout=1, dtype='float32', log=log)
        self.assertEqual(mat.shape, (2, 2))
        np.testing.assert_allclose(mat, [[1.0, 2.0], [3.0, 4.0]])

    def test_read_hisadd_64bit(self) -> None:
        op2 = _make_op2(size=8)
        op2.table_name = b'HISADD'
        op2.op2_results.responses.convergence_data = None
        op2._results.is_saved = lambda name: True

        rec3 = struct.pack('<3q3dq 2d', 1, 2, 2, 10.0, 9.5, 0.01, 1, 0.125, 0.25)
        stream = (
            _op2_record(b'HISADD          ', size=8) +
            _markers([-1], size=8) + _op2_record(struct.pack('<7q', 102, 303, 0, 0, 0, 0, 0), size=8) +
            _markers([-2, 1, 0], size=8) + _op2_record(b'HISADD          ', size=8) +
            _markers([-3, 1, 0], size=8) + _op2_record(rec3, size=8) +
            _markers([-4, 1, 0, 0], size=8)
        )
        op2.read_mode = 1
        op2.f = io.BytesIO(stream)
        op2.n = 0
        read_hisadd(op2.op2_reader)
        conv = op2.op2_results.responses.convergence_data
        self.assertEqual(conv.n, 1)

        op2.read_mode = 2
        op2.f = io.BytesIO(stream)
        op2.n = 0
        read_hisadd(op2.op2_reader)
        np.testing.assert_allclose(conv.desvar_values[0], [0.125, 0.25])

    def test_r1tabrg_type23_fractional_mass_not_confused_with_flutter(self) -> None:
        op2 = _make_op2(size=4)
        op2.read_mode = 1
        op2.op2_results.responses.flutter_response = MagicMock()
        op2.op2_results.responses.fractional_mass_response = None
        rec = struct.pack('<3i8s10i', 1, 1, 23, b'FMASS   ', *([0] * 10))
        _read_r1tabrg(op2.op2_reader, rec, len(rec))
        self.assertIsNotNone(op2.op2_results.responses.fractional_mass_response)

    def test_gpdt_nnodes2_64bit_fallback(self) -> None:
        # 2 nodes * 14 4-byte words * 4 = 112 bytes; nnodes_nbytes=99 triggers AssertionError fallback
        nnodes, numwide = _get_gpdt_nnodes2(
            ndata=112, header_ints=[102, 99, 28, 0, 0, 0, 0], size=8)
        self.assertEqual(numwide, 14)
        self.assertEqual(nnodes, 2)

    def test_bgpdt_64bit_numwide18_preserves_nid_ps_arrays(self) -> None:
        op2 = _make_op2(size=8)
        op2.read_mode = 2
        op2.table_name = b'BGPDT'
        # 2 nodes, 9 8-byte words each (numwide=18 in 4-byte words)
        rec = (
            struct.pack('<6q3d', 0, 1, 10, 61, 0, 0, 1.0, 2.0, 3.0) +
            struct.pack('<6q3d', 0, 7, 20, 61, 123, 0, 4.0, 5.0, 6.0)
        )
        stream = (
            _op2_record(b'BGPD    T       ', size=8) +
            _markers([-1], size=8) + _op2_record(struct.pack('<7q', 102, 2, 0, 0, 0, 0, 0), size=8) +
            _markers([-2, 1, 0], size=8) + _op2_record(b'BGPD    T       ', size=8) +
            _markers([-3, 1, 0], size=8) + _op2_record(rec, size=8) +
            _markers([-4, 1, 0, 0], size=8)
        )
        op2.f = io.BytesIO(stream)
        op2.n = 0
        read_bgpdt(op2.op2_reader)
        bgpdt = op2.op2_results.bgpdt
        self.assertIsInstance(bgpdt.nid, np.ndarray)
        self.assertIsInstance(bgpdt.ps, np.ndarray)
        np.testing.assert_array_equal(bgpdt.nid, [10, 20])
        np.testing.assert_array_equal(bgpdt.ps, [0, 123])


class TestGeometryTableFixes(unittest.TestCase):
    """Tests for GEOM2, GEOM4, EPT, MPT, DYNAMICS, EDOM fixes."""

    def test_dvprel1_adds_new_card_and_python_ints(self) -> None:
        op2 = _make_op2_geom(size=4)
        rec = struct.pack('<i8s2i3f8sif i',
                          10, b'PSHELL  ', 100, 0, -1e35, 1e20, 0.0, b'T       ', 1, 1.0, -1)
        n = op2.reader_edom.read_dvprel1(rec, 0)
        self.assertEqual(n, len(rec))
        self.assertIn(10, op2.dvprels)
        self.assertEqual(op2.card_count['DVPREL1'], 1)
        self.assertIsInstance(op2.dvprels[10].dvids[0], int)
        self.assertNotIsInstance(op2.dvprels[10].dvids[0], np.integer)

    def test_pbush1d_shocka_does_not_clobber_spring_idt(self) -> None:
        op2 = _make_op2_geom(size=4)
        vals = [
            20,
            1e4, 5.0, 0.01, 0.0, 1.0, 1.0,
            1,
            100.0, 100.0, 1.0, 1.0,
            301, 301, 0, 0,
            1, 302, 302, 302, 302,
            0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0,
            0, 0,
            0.0, 0.0,
        ]
        rec = struct.pack('<i 6f i 4f 24i 2f', *vals)
        n = op2.reader_ept.read_pbush1d(rec, 0)
        self.assertEqual(n, len(rec))
        prop = op2.properties[20]
        self.assertEqual(prop.shock_idts, 301)
        self.assertEqual(prop.spring_idt, 302)

    def test_pdamp5_added_once(self) -> None:
        op2 = _make_op2_geom(size=4)
        calls = []
        orig = op2._add_methods.add_property_object
        def _spy(prop, allow_overwrites=False):
            calls.append(prop.pid)
            return orig(prop, allow_overwrites=allow_overwrites)
        op2._add_methods.add_property_object = _spy

        rec = struct.pack('<2if', 30, 4, 2.5)
        n = op2.reader_ept.read_pdamp5(rec, 0)
        self.assertEqual(n, 12)
        self.assertEqual(calls, [30])
        self.assertIn(30, op2.properties)

    def test_rbe1_preserves_alpha(self) -> None:
        op2 = _make_op2_geom(size=4)
        # RBE1: eid, nwe, eltype(1..4), (gn, cn), (-2,-2), (gm, cm), (-3,-3), (alpha_f, 0), (-4,-4), (lmid, ndof), (-1,-1)
        rec = struct.pack(
            '<3i 2i 2i 2i 2i fi 2i 2i 2i',
            201, 18, 1,
            9, 123456, -2, -2,
            12, 123456, -3, -3,
            1.25e-5, 0, -4, -4,
            1, 6, -1, -1,
        )
        n = op2.reader_geom2.read_crbe1(rec, 0)
        self.assertEqual(n, len(rec))
        self.assertAlmostEqual(op2.rigid_elements[201].alpha, 1.25e-5, places=8)

    def test_crbar_clears_cmb_zero(self) -> None:
        op2 = _make_op2_geom(size=4)
        # 10 words: eid, ga, gb, lagrange_id, ndof_lagrange, cna, cnb, cma, cmb, alpha
        rec = struct.pack('<9if', 50, 1, 2, 0, 0, 123, 456, 0, 0, 0.0)
        n = op2.reader_geom2.read_crbar(rec, 0)
        self.assertEqual(n, len(rec))
        rbar = op2.rigid_elements[50]
        self.assertNotEqual(rbar.cmb, '0')

    def test_matt9_224_preserves_all_21_g_tables(self) -> None:
        op2 = _make_op2_geom(size=4)
        g_tables = list(range(101, 122))  # 21 distinct table IDs
        rec = struct.pack('<i 21i 34i', 7, *g_tables, *([0] * 34))
        n, mats = op2.reader_mpt._read_matt9_224(None, rec, 0)
        self.assertEqual(n, 224)
        self.assertEqual(len(mats), 1)
        mat = mats[0]
        self.assertEqual(mat.g34_table, 113)
        self.assertEqual(mat.g66_table, 121)

    def test_matpor_advances_n_for_multiple_cards(self) -> None:
        op2 = _make_op2_geom(size=4)
        card1 = struct.pack('<2i 2f 4i 3f 5i', 1, 1, 1.2, 343.0, 0, 0, 0, 0, 1000.0, 0.9, 1.1, 0, 0, 0, 0, 0)
        card2 = struct.pack('<2i 2f 4i 3f 5i', 2, 1, 1.3, 340.0, 0, 0, 0, 0, 2000.0, 0.8, 1.2, 0, 0, 0, 0, 0)
        n = op2.reader_mpt.read_matpor(card1 + card2, 0)
        self.assertEqual(n, len(card1) + len(card2))
        self.assertIn(1, op2.materials)
        self.assertIn(2, op2.materials)

    def test_spcoff1_thru_multiple_cards_slices_4(self) -> None:
        op2 = _make_op2_geom(size=4)
        # Two THRU cards: (comp=123, thru_flag=1, n1=1, n2=3), (comp=456, thru_flag=1, n1=10, n2=12)
        op2.reader_geom4._add_spcoff1_card(np.array([123, 1, 1, 3, 456, 1, 10, 12], dtype='int32'))
        self.assertEqual(op2.card_count['SPCOFF1'], 2)
        cards = [c for lst in op2.spcoffs.values() for c in lst] if isinstance(op2.spcoffs, dict) else op2.spcoffs
        self.assertEqual([c.components for c in cards], ['123', '456'])

    def test_rotorg_64bit_respects_n_and_idtype8(self) -> None:
        op2 = _make_op2_geom(size=8)
        captured = []
        orig = op2.add_rotorg
        def _spy(sid, pids, comment=''):
            captured.append((sid, pids))
            return orig(sid, pids, comment=comment)
        op2.add_rotorg = _spy
        prefix = b'\x00' * 24
        rec = prefix + struct.pack('<5q', 10, 1, 2, 3, -1)
        n = op2.reader_dynamic.read_rotorg(rec, 24)
        self.assertEqual(n, len(rec))
        self.assertEqual(op2.card_count['ROTORG'], 1)
        self.assertEqual(captured, [(10, [1, 2, 3])])

    def test_cquad8_and_ctria6_not_double_added(self) -> None:
        op2 = _make_op2_geom(size=4)
        added_eids = []
        orig = op2._add_methods.add_element_object
        def _spy(elem, allow_overwrites=False):
            added_eids.append(elem.eid)
            return orig(elem, allow_overwrites=allow_overwrites)
        op2._add_methods.add_element_object = _spy

        # CTRIA6 56-byte record: 8i 5f i
        rec_t6 = struct.pack('<8i 5f i', 102, 10, 1, 2, 3, 4, 5, 6, 0.0, 0.0, -1.0, -1.0, -1.0, 0)
        op2.reader_geom2.read_ctria6(rec_t6, 0)
        # CQUAD8 72-byte record with flag=-1: 10i 5f 3i
        rec_q8 = struct.pack('<10i 5f 3i', 101, 10, 1, 2, 3, 4, 5, 6, 7, 8, -1.0, -1.0, -1.0, -1.0, 0.0, 0, 0, -1)
        op2.reader_geom2.read_cquad8(rec_q8, 0)
        self.assertEqual(added_eids, [102, 101])

    def test_read_tstep_checks_word2_for_sentinel(self) -> None:
        op2 = _make_op2_geom(size=4)
        # sid=1, ntimes=10, dt=0.01, no=1, then (-1, -1, -1) sentinel
        rec = struct.pack('<iifi 3i', 1, 10, 0.01, 1, -1, -1, -1)
        n = op2.reader_dynamic.read_tstep(rec, 0)
        self.assertEqual(n, len(rec))
        self.assertIn(1, op2.tsteps)
        self.assertEqual(op2.tsteps[1].N, [10])
        self.assertAlmostEqual(op2.tsteps[1].DT[0], 0.01, places=6)

    def test_read_matrix_matpool_parses_each_record_once(self) -> None:
        from unittest.mock import patch
        from pyNastran.op2.op2_interface.read_matrix_matpool import read_matrix_matpool

        op2 = _make_op2(size=4)
        op2.read_mode = 1
        op2.table_name = b'MUG1'
        r1 = struct.pack('<4i', 1, 2, 3, 4)
        r2 = struct.pack('<4i', 5, 6, 7, 8)
        op2.op2_reader.read_markers = MagicMock()
        op2.op2_reader.read_3_markers = MagicMock()
        op2.op2_reader._read_table_name = MagicMock(return_value=b'MUG1')
        op2.op2_reader._read_record = MagicMock(side_effect=[b'\x00' * 28, b'MUG1    ', r1])
        op2.op2_reader.read_long_block = MagicMock(side_effect=[(r2, len(r2)), (b'', 0)])

        calls = []
        with patch('pyNastran.op2.op2_interface.read_matrix_matpool.read_matpool_result',
                   side_effect=lambda *a: calls.append(a[1])):
            read_matrix_matpool(op2.op2_reader)
        # r1 and r2 must each be parsed exactly once (not twice for r2)
        self.assertEqual(calls, [(1, 2, 3), (5, 6, 7)])

    def test_read_gpdt_decrements_isubtable_before_read_3_markers(self) -> None:
        from pyNastran.op2.op2_interface.gpdt import read_gpdt
        op2 = _make_op2(size=4)
        op2.read_mode = 1
        op2.table_name = b'GPDT'
        # Two body records under -3 and -4, then -5 and 0 (EOT)
        rec = struct.pack('<7i', 1, 0, 0, 0, 0, 0, 0)
        stream = (
            _op2_record(b'GPDT    ') +
            _markers([-1]) + _op2_record(struct.pack('<7i', 102, 1, 0, 0, 0, 0, 0)) +
            _markers([-2, 1, 0]) + _op2_record(b'GPDT    ') +
            _markers([-3, 1, 0]) + _op2_record(rec) +
            _markers([-4, 1, 0]) + _op2_record(rec) +
            _markers([-5, 1, 0, 0])
        )
        op2.f = io.BytesIO(stream)
        op2.n = 0
        read_gpdt(op2.op2_reader)
        self.assertEqual(op2.f.read(), b'')

    def test_oug_sort2_modal_header_sets_eign_and_calls_self_update_mode_cycle(self) -> None:
        op2 = _make_op2(size=4)
        op2.table_name = b'OUGV2'
        op2.is_table_1 = False
        op2.data_code = {}
        # 146-word IDENT record: approach=21 (analysis_code=2), tcode=2001, word5=nid_device=101, word6=eign=100.0, word7=0
        ident = bytearray(b'\x00' * 200 + b' ' * 384)
        struct.pack_into('<4i', ident, 0, 21, 2001, 0, 1)
        struct.pack_into('<ifi', ident, 4 * 4, 101, 100.0, 0)
        struct.pack_into('<i', ident, 9 * 4, 8)  # num_wide
        op2._op2_readers.reader_oug._read_oug2_3(bytes(ident), len(ident))
        self.assertAlmostEqual(op2.eign, 100.0, places=5)
        self.assertAlmostEqual(op2.mode_cycle, np.sqrt(100.0) / (2.0 * np.pi), places=5)

    def test_read_ovg_4_velocity_points(self) -> None:
        from pyNastran.op2.op2_interface.op2_reader import read_ovg
        op2 = _make_op2(size=4)
        op2.read_mode = 2
        op2.table_name = b'OVG'
        # Table 3: (acode=60, tcode=2002, method=3(PK), subcase=1, point_device=10,
        #           mach=0.5, rho=1.0, kfreq=0.0, fcode=1, numwide=4, imode=1) + spaces
        t3 = bytearray(b' ' * (146 * 4))
        struct.pack_into('<5i 3f 3i', t3, 0, 60, 2002, 3, 1, 10, 0.5, 1.0, 0.0, 1, 4, 1)
        # Table 4: 4 velocity points (16 floats -> nvalues == 4)
        t4 = struct.pack('<16f',
                         100.0, 0.0, -0.01, 10.0,
                         200.0, 0.0, -0.02, 11.0,
                         300.0, 0.0, -0.03, 12.0,
                         400.0, 0.0, -0.04, 13.0)
        stream = (
            _op2_record(b'OVG     ') +
            _markers([-1]) + _op2_record(struct.pack('<7i', 102, 0, 0, 0, 0, 0, 0)) +
            _markers([-2, 1, 0]) + _op2_record(b'OVGX    ') +
            _markers([-3, 1, 0]) + _op2_record(bytes(t3)) +
            _markers([-4, 1, 0]) + _op2_record(t4) +
            _markers([-5, 1, 0, 0])
        )
        op2.f = io.BytesIO(stream)
        op2.n = 0
        read_ovg(op2.op2_reader)
        self.assertIn(1, op2.op2_results.vg_vf_response)


if __name__ == '__main__':
    unittest.main()
