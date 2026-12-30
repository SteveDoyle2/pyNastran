"""Unit tests for vectorized REAL OES stress/strain OP2 readers and writers (SORT1 & SORT2, 32-bit & 64-bit)."""
from __future__ import annotations
import io
import os
import tempfile
import unittest
from struct import Struct, pack

import numpy as np

from pyNastran.op2.op2 import OP2, read_op2
from pyNastran.op2.op2_interface.sort_bits import SortBits
from pyNastran.op2.op2_interface.write_utils import (
    TrashWriter, FDTYPE8, strings_as_float64,
)
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    oes_real_data_code,
    set_transient_case,
    set_element_case,
)
from pyNastran.op2.tables.oes_stressStrain.real.oes_bars import RealBarStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_beams import RealBeamStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_springs import (
    RealSpringStressArray, RealSpringStrainArray,
)
from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import (
    RealSolidStressArray, RealSolidStrainArray,
)
from pyNastran.op2.tables.oes_stressStrain.real.oes_solids_nx import (
    RealSolidStressArrayNx, RealSolidStrainArrayNx,
)
from pyNastran.op2.tables.oes_stressStrain.oes_nonlinear_bush import RealNonlinearBushArray
from pyNastran.op2.tables.oes_stressStrain.oes_nonlinear_rod import RealNonlinearRodArray
from pyNastran.op2.tables.oes_stressStrain.oes_nonlinear import (
    RealNonlinearPlateArray, RealNonlinearSolidArray,
)
from pyNastran.op2.tables.oes_stressStrain.real.oes_gap import NonlinearGapStressArray


def _make_transient_dc(table_name: str, element_name: str, element_type: int,
                       num_wide: int, is_sort1: bool, is_stress: bool = True,
                       analysis_code: int = 6) -> dict:
    base_table = 'OES1X' if is_stress else 'OSTR1X'
    dc = oes_real_data_code(base_table, element_name, num_wide,
                            is_sort1=is_sort1, is_msc=False)
    dc['table_name'] = table_name
    dc['element_type'] = element_type
    dc['table_code'] = 5 if is_stress else 21
    dc['s_code'] = 0 if is_stress else 10
    dc['stress_bits'] = [0, 0, 0, 0, 0] if is_stress else [0, 1, 0, 1, 0]
    dc['analysis_code'] = analysis_code
    dc['approach_code'] = analysis_code * 10 + 1
    dc['data_names'] = ['dt'] if analysis_code == 6 else ['lftsfq']
    dc['name'] = 'dt' if analysis_code == 6 else 'lftsfq'
    dc['nonlinear_factor'] = 0.0
    dc['sort_method'] = 1 if is_sort1 else 2
    dc['sort_code'] = 0 if is_sort1 else 2
    dc['sort_bits'] = SortBits.add_from_sort_code(dc['sort_code'], is_table_1=is_sort1)
    dc['tCode'] = dc['table_code'] if is_sort1 else (1000 * dc['sort_code'] + dc['table_code'])
    dc['load_set'] = 0
    dc['title'] = 'TEST'
    dc['subtitle'] = 'DEFAULT'
    dc['label'] = 'SUBCASE 1'
    return dc


def _build_direct_array(cls, dc: dict, times: np.ndarray, **attrs):
    obj = cls(dc, is_sort1=True, isubcase=1, dt=times[0])
    obj.apply_data_code()
    obj.ntimes = len(times)
    obj._times = times.copy()
    if dc['analysis_code'] == 6:
        obj.dts = times.copy()
    elif dc['analysis_code'] == 10:
        obj.lftsfqs = times.copy()
    for key, val in attrs.items():
        setattr(obj, key, val)
    obj.is_built = True
    return obj


def _write_and_read_sort2_raw(obj, element_ids: np.ndarray, sort2_data: np.ndarray,
                              size: int) -> OP2:
    """Writes a synthetic SORT2 table using OES_Object._write_sort2 and reads it back."""
    date = (1, 1, 2025)
    with tempfile.TemporaryDirectory() as tmpdir:
        op2_path = os.path.join(tmpdir, f'synth_sort2_{size}.op2')
        with open(op2_path, 'wb') as op2_file:
            from pyNastran.op2.writer.op2_writer import write_op2_header
            from pyNastran.op2.op2_interface.write_utils import pack_markers
            op2_ascii = TrashWriter()
            write_op2_header(OP2(debug=False, mode='nx'), op2_file, op2_ascii, Struct('<3i'), size=size)
            itable = obj._write_sort2(
                op2_file, op2_ascii, -1, True, date,
                element_ids, sort2_data.copy(), size=size)
            # Close table and EOF
            op2_file.write(pack_markers([itable, 1, 0, 0, 0], size))
        return read_op2(op2_path, debug=False)


class TestOESRealVectorized(unittest.TestCase):
    """Tests vectorized real OES read & write for SORT1 and SORT2 (32-bit & 64-bit)."""

    def test_real_bar_sort1_and_sort2_32_64_and_big_endian(self):
        rng = np.random.default_rng(1)
        times = np.array([0.0, 0.2, 0.5], dtype='float32')
        eids = np.array([10, 20, 30], dtype='int32')
        data = rng.standard_normal((len(times), len(eids), 15)).astype('float32')

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx')
                    model.op2_results.stress.cbar_stress[1] = RealBarStressArray.add_transient_case(
                        'OES1X', 'CBAR', eids, data, isubcase=1, times=times,
                        is_sort1=is_sort1, is_msc=False)
                    with tempfile.TemporaryDirectory() as tmpdir:
                        op2_path = os.path.join(tmpdir, f'cbar_{is_sort1}_{size}.op2')
                        model.write_op2(op2_path, nastran_format='nx', size=size)
                        reread = read_op2(op2_path, debug=False)
                        res = reread.op2_results.stress.cbar_stress[1]
                        self.assertEqual(res.data_code['sort_method'], 1 if is_sort1 else 2)
                        np.testing.assert_array_equal(res.element, eids)
                        np.testing.assert_allclose(res._times, times, rtol=1e-5)
                        np.testing.assert_allclose(res.data, data, rtol=1e-5, atol=1e-6)

        # Verify big-endian bytes in RealBarArray.write_op2 SORT1
        bar = RealBarStressArray.add_transient_case(
            'OES1X', 'CBAR', eids, data[:1], isubcase=1, times=times[:1],
            is_sort1=True, is_msc=False)
        buf = io.BytesIO()
        bar.write_op2(buf, TrashWriter(), -3, True, (1, 1, 2025), endian=b'>', size=4)
        raw = buf.getvalue()
        # Last record payload sits right before the 4-byte footer
        nbytes_rec = len(eids) * 16 * 4
        payload = raw[-(nbytes_rec + 4):-4]
        ints_be = np.frombuffer(payload, dtype='>i4').reshape(len(eids), 16)
        floats_be = np.frombuffer(payload, dtype='>f4').reshape(len(eids), 16)
        np.testing.assert_array_equal(ints_be[:, 0], eids * 10 + bar.device_code)
        np.testing.assert_allclose(floats_be[:, 1:], data[0], rtol=1e-6)

    def test_real_beam_mixed_stations_sort1_and_sort2_32_64(self):
        """CBEAM with mixed station counts (2, 5, and 11 stations) in SORT1 & SORT2, 32- & 64-bit."""
        rng = np.random.default_rng(2)
        times = np.array([0.0, 0.1, 0.3], dtype='float32')
        # Elem 101: 2 stations; Elem 102: 5 stations; Elem 103: 11 stations
        en_rows = [
            [101, 1], [101, 2],
            [102, 2], [102, 0], [102, 0], [102, 0], [102, 3],
            [103, 3], [103, 0], [103, 0], [103, 0], [103, 0], [103, 0],
            [103, 0], [103, 0], [103, 0], [103, 0], [103, 4],
        ]
        xxb = np.array([
            0.0, 1.0,
            0.0, 0.25, 0.5, 0.75, 1.0,
            0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0,
        ], dtype='float32')
        element_node = np.array(en_rows, dtype='int32')
        # Ensure col 0 (sxc) is non-zero so RealBeamArray.finalize() keeps all stations
        data = rng.standard_normal((len(times), len(xxb), 8)).astype('float32')
        data[:, :, 0] = np.abs(data[:, :, 0]) + 1.0

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx')
                    model.op2_results.stress.cbeam_stress[1] = RealBeamStressArray.add_transient_case(
                        'OES1X', 'CBEAM', element_node, xxb, data,
                        isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)
                    with tempfile.TemporaryDirectory() as tmpdir:
                        op2_path = os.path.join(tmpdir, f'cbeam_{is_sort1}_{size}.op2')
                        model.write_op2(op2_path, nastran_format='nx', size=size)
                        reread = read_op2(op2_path, debug=False)
                        res = reread.op2_results.stress.cbeam_stress[1]
                        self.assertEqual(res.data_code['sort_method'], 1 if is_sort1 else 2)
                        np.testing.assert_array_equal(res.element_node, element_node)
                        np.testing.assert_allclose(res.xxb, xxb, rtol=1e-5)
                        np.testing.assert_allclose(res._times, times, rtol=1e-5)
                        np.testing.assert_allclose(res.data, data, rtol=1e-5, atol=1e-6)

    def test_real_solid_nx_sort1_and_sort2_32_64(self):
        """RealSolidStressArrayNx / RealSolidStrainArrayNx (302-CTETRA, 300-CHEXA) SORT1 & SORT2."""
        rng = np.random.default_rng(3)
        times = np.array([0.0, 0.5, 1.0], dtype='float32')

        cases = [
            (RealSolidStressArrayNx, 'OES1X', 'CTETRA', 302, 4, 35, 'stress.ctetra_stress', True),
            (RealSolidStrainArrayNx, 'OSTR1X', 'CHEXA', 300, 8, 67, 'strain.chexa_strain', False),
        ]
        for cls, tbl, ename, etype, nnodes, num_wide, attr, is_stress in cases:
            eids = np.array([501, 502, 503], dtype='int32')
            cids = np.array([0, 10, 20], dtype='int32')
            # Deliberately reverse element_cid order to exercise searchsorted mapping
            element_cid = np.column_stack([eids[::-1], cids[::-1]]).astype('int32')
            en_list = []
            for ie, eid in enumerate(eids):
                for j in range(nnodes):
                    en_list.append([eid, 1000 + ie * 10 + j + 1])
            element_node = np.array(en_list, dtype='int32')
            data = rng.standard_normal((len(times), len(eids) * nnodes, 7)).astype('float32')

            for is_sort1 in (True, False):
                for size in (4, 8):
                    with self.subTest(cls=cls.__name__, is_sort1=is_sort1, size=size):
                        dc = _make_transient_dc(tbl, ename, etype, num_wide,
                                                is_sort1=is_sort1, is_stress=is_stress)
                        obj = _build_direct_array(
                            cls, dc, times,
                            element_node=element_node.copy(),
                            element_cid=element_cid.copy(),
                            data=data.copy(),
                            nelements=len(eids),
                            nnodes=nnodes,
                            ntotal=len(eids) * nnodes,
                        )
                        model = OP2(debug=False, mode='nx')
                        model.get_result(attr)[1] = obj
                        with tempfile.TemporaryDirectory() as tmpdir:
                            op2_path = os.path.join(tmpdir, f'solid_nx_{etype}_{is_sort1}_{size}.op2')
                            model.write_op2(op2_path, nastran_format='nx', size=size)
                            reread = read_op2(op2_path, debug=False)
                            res = reread.get_result(attr)[1]
                            self.assertEqual(res.data_code['sort_method'], 1 if is_sort1 else 2)
                            np.testing.assert_array_equal(res.element_node, element_node)
                            np.testing.assert_array_equal(res.element_cid[:, 0], eids)
                            np.testing.assert_array_equal(res.element_cid[:, 1], cids)
                            np.testing.assert_allclose(res._times, times, rtol=1e-5)
                            np.testing.assert_allclose(res.data, data, rtol=1e-5, atol=1e-6)

    def test_real_nonlinear_bush_sort1_and_sort2_32_64(self):
        rng = np.random.default_rng(4)
        times = np.array([0.1, 0.5, 1.0], dtype='float32')
        eids = np.array([61, 62, 63], dtype='int32')
        data = rng.standard_normal((len(times), len(eids), 18)).astype('float32')

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    tbl = 'OESNL1X' if is_sort1 else 'OESNL2'
                    dc = _make_transient_dc(tbl, 'CBUSHNL', 226, 19,
                                            is_sort1=is_sort1, is_stress=True, analysis_code=6)
                    obj = _build_direct_array(
                        RealNonlinearBushArray, dc, times,
                        element=eids.copy(), data=data.copy(),
                        nelements=len(eids), ntotal=len(eids),
                    )
                    with tempfile.TemporaryDirectory() as tmpdir:
                        op2_path = os.path.join(tmpdir, f'nlbush_{is_sort1}_{size}.op2')
                        if is_sort1:
                            model = OP2(debug=False, mode='nx')
                            model.get_result('nonlinear.cbush_force_stress_strain')[1] = obj
                            model.write_op2(op2_path, nastran_format='nx', size=size)
                        else:
                            from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter
                            with OP2StreamWriter(op2_path, nastran_format='nx', size=size) as writer:
                                with writer.open_table(obj.op2_table_name) as t:
                                    t.write_result(obj)
                        reread = read_op2(op2_path, debug=False)
                        res = reread.get_result('nonlinear.cbush_force_stress_strain')[1]
                        self.assertEqual(res.data_code['sort_method'], 1 if is_sort1 else 2)
                        np.testing.assert_array_equal(res.element, eids)
                        np.testing.assert_allclose(res._times, times, rtol=1e-5)
                        np.testing.assert_allclose(res.data, data, rtol=1e-5, atol=1e-6)

    def test_real_nonlinear_rod_sort1_and_sort2_32_64(self):
        rng = np.random.default_rng(5)
        times = np.array([0.25, 0.5, 1.0], dtype='float32')
        eids = np.array([81, 82, 83], dtype='int32')
        data = rng.standard_normal((len(times), len(eids), 6)).astype('float32')

        for etype, ename, attr in [
            (89, 'RODNL', 'nonlinear.crod_stress'),
            (92, 'CONRODNL', 'nonlinear.conrod_stress'),
        ]:
            for is_sort1 in (True, False):
                for size in (4, 8):
                    with self.subTest(etype=etype, is_sort1=is_sort1, size=size):
                        tbl = 'OESNL1X' if is_sort1 else 'OESNL2'
                        dc = _make_transient_dc(tbl, ename, etype, 7,
                                                is_sort1=is_sort1, is_stress=True, analysis_code=6)
                        obj = _build_direct_array(
                            RealNonlinearRodArray, dc, times,
                            element=eids.copy(), data=data.copy(),
                            nelements=len(eids), ntotal=len(eids),
                        )
                        with tempfile.TemporaryDirectory() as tmpdir:
                            op2_path = os.path.join(tmpdir, f'nlrod_{etype}_{is_sort1}_{size}.op2')
                            if is_sort1:
                                model = OP2(debug=False, mode='nx')
                                model.get_result(attr)[1] = obj
                                model.write_op2(op2_path, nastran_format='nx', size=size)
                            else:
                                from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter
                                with OP2StreamWriter(op2_path, nastran_format='nx', size=size) as writer:
                                    with writer.open_table(obj.op2_table_name) as t:
                                        t.write_result(obj)
                            reread = read_op2(op2_path, debug=False)
                            res = reread.get_result(attr)[1]
                            self.assertEqual(res.data_code['sort_method'], 1 if is_sort1 else 2)
                            np.testing.assert_array_equal(res.element, eids)
                            np.testing.assert_allclose(res._times, times, rtol=1e-5)
                            np.testing.assert_allclose(res.data, data, rtol=1e-5, atol=1e-6)

    def test_nonlinear_plate_25_sort1_and_sort2_vectorized_read(self):
        """Tests RealNonlinearPlateArray num_wide=25 SORT1 (with NaNs) and SORT2 (32- & 64-bit)."""
        rng = np.random.default_rng(6)
        times = np.array([0.1, 0.2, 0.4], dtype='float32')
        eids = np.array([721, 722], dtype='int32')
        raw_layers = rng.standard_normal((len(times), len(eids), 2, 12)).astype('float32')
        # Inject NaNs into fd (0), sz (3), ez (10) to verify NaN -> 0.0 conversion
        raw_layers[0, 0, 0, 0] = np.nan
        raw_layers[1, 1, 1, 3] = np.nan
        raw_layers[2, 0, 1, 10] = np.nan
        expected = raw_layers.reshape(len(times), len(eids) * 2, 12).copy()
        for col in (0, 3, 10):
            expected[:, :, col] = np.where(np.isnan(expected[:, :, col]), 0.0, expected[:, :, col])

        for size in (4, 8):
            fdtype = np.dtype('<f4' if size == 4 else '<f8')
            idtype = np.dtype('<i4' if size == 4 else '<i8')
            with self.subTest(mode='SORT1', size=size):
                # Write a synthetic SORT1 OP2 table for CQUAD4-90 num_wide=25
                dc = _make_transient_dc('OESNL1X', 'QUAD4NL', 90, 25, is_sort1=True, analysis_code=6)
                obj = _build_direct_array(RealNonlinearPlateArray, dc, times,
                                          element=eids, nelements=len(eids))
                date = (1, 1, 2025)
                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'nlplate25_s1_{size}.op2')
                    with open(op2_path, 'wb') as op2_file:
                        from pyNastran.op2.writer.op2_writer import write_op2_header
                        from pyNastran.op2.op2_interface.write_utils import (
                            pack_markers, pack_table4_header,
                        )
                        op2_ascii = TrashWriter()
                        write_op2_header(OP2(debug=False, mode='nx'), op2_file, op2_ascii, Struct('<3i'), size=size)
                        obj._write_table_header(op2_file, op2_ascii, date, size=size)
                        itable = -3
                        ntotal = len(eids) * 25
                        rec = np.empty((len(eids), 25), dtype=fdtype)
                        rec[:, 0] = np.ascontiguousarray(eids * 10 + obj.device_code, dtype=idtype).view(fdtype)
                        for itime in range(len(times)):
                            obj._write_table_3(op2_file, op2_ascii, itime == 0, itable, itime, size=size)
                            itable -= 1
                            op2_file.write(pack_table4_header(itable, ntotal, size))
                            rec[:, 1:] = raw_layers[itime].reshape(len(eids), 24)
                            op2_file.write(rec.tobytes())
                            itable -= 1
                            op2_file.write(pack('<i', size * ntotal))
                        op2_file.write(pack_markers([itable, 1, 0, 0, 0], size))
                    reread = read_op2(op2_path, debug=False)
                    res = reread.get_result('nonlinear.cquad4_stress')[1]
                    np.testing.assert_array_equal(res.element, eids)
                    np.testing.assert_allclose(res._times, times, rtol=1e-5)
                    np.testing.assert_allclose(res.data, expected, rtol=1e-5, atol=1e-6)

            with self.subTest(mode='SORT2', size=size):
                dc = _make_transient_dc('OESNL2', 'QUAD4NL', 90, 25, is_sort1=False, analysis_code=6)
                obj = _build_direct_array(RealNonlinearPlateArray, dc, times,
                                          element=eids, nelements=len(eids))
                sort2_data = np.zeros((len(times), len(eids), 25), dtype=fdtype)
                sort2_data[:, :, 1:] = raw_layers.reshape(len(times), len(eids), 24)
                reread = _write_and_read_sort2_raw(obj, eids, sort2_data, size=size)
                res = reread.get_result('nonlinear.cquad4_stress')[1]
                self.assertEqual(res.data_code['sort_method'], 2)
                np.testing.assert_array_equal(res.element, eids)
                np.testing.assert_allclose(res._times, times, rtol=1e-5)
                np.testing.assert_allclose(res.data, expected, rtol=1e-5, atol=1e-6)

    def test_nonlinear_plate_13_sort2_vectorized_read(self):
        rng = np.random.default_rng(7)
        times = np.array([0.1, 0.3, 0.6], dtype='float32')
        eids = np.array([801, 802, 803], dtype='int32')
        raw = rng.standard_normal((len(times), len(eids), 12)).astype('float32')
        expected = raw.copy()
        expected[:, :, 0] = 0.0  # num_wide=13 sets col 0 (fd) to 0.0

        for size in (4, 8):
            fdtype = np.dtype('<f4' if size == 4 else '<f8')
            with self.subTest(size=size):
                dc = _make_transient_dc('OESNL2', 'TRIA3NL', 88, 13, is_sort1=False, analysis_code=6)
                obj = _build_direct_array(RealNonlinearPlateArray, dc, times,
                                          element=eids, nelements=len(eids))
                sort2_data = np.zeros((len(times), len(eids), 13), dtype=fdtype)
                sort2_data[:, :, 1:] = raw
                reread = _write_and_read_sort2_raw(obj, eids, sort2_data, size=size)
                res = reread.get_result('nonlinear.ctria3_stress')[1]
                self.assertEqual(res.data_code['sort_method'], 2)
                np.testing.assert_array_equal(res.element, eids)
                np.testing.assert_allclose(res._times, times, rtol=1e-5)
                np.testing.assert_allclose(res.data, expected, rtol=1e-5, atol=1e-6)

    def test_nonlinear_solid_sort2_vectorized_read(self):
        rng = np.random.default_rng(8)
        times = np.array([0.2, 0.6, 1.0], dtype='float32')
        eids = np.array([901, 902], dtype='int32')
        nnodes = 5  # 85-TETRANL -> num_wide = 2 + 16*5 = 82
        num_wide = 2 + 16 * nnodes
        grids = np.array([[0, 1, 2, 3, 4], [0, 5, 6, 7, 8]], dtype='int32')
        data = rng.standard_normal((len(times), len(eids), nnodes, 15)).astype('float32')

        for size in (4, 8):
            fdtype = np.dtype('<f4' if size == 4 else '<f8')
            idtype = np.dtype('<i4' if size == 4 else '<i8')
            with self.subTest(size=size):
                dc = _make_transient_dc('OESNL2', 'TETRANL', 85, num_wide, is_sort1=False, analysis_code=6)
                obj = _build_direct_array(RealNonlinearSolidArray, dc, times, nelements=len(eids))
                sort2_data = np.zeros((len(times), len(eids), num_wide), dtype=fdtype)
                cen_arr = np.full(len(eids), b'GRID', dtype='|S4')
                cen_f = cen_arr.view(fdtype) if size == 4 else strings_as_float64(cen_arr, 4)[:, 0]
                sort2_data[:, :, 1] = cen_f[np.newaxis, :]
                node_blk = np.zeros((len(times), len(eids), nnodes, 16), dtype=fdtype)
                node_blk[:, :, :, 0] = np.ascontiguousarray(grids, dtype=idtype).view(fdtype)[np.newaxis, :, :]
                node_blk[:, :, :, 1:] = data
                sort2_data[:, :, 2:] = node_blk.reshape(len(times), len(eids), 16 * nnodes)

                reread = _write_and_read_sort2_raw(obj, eids, sort2_data, size=size)
                res = reread.get_result('nonlinear.ctetra_stress_strain')[1]
                self.assertEqual(res.data_code['sort_method'], 2)
                expected_en = np.column_stack([np.repeat(eids, nnodes), grids.ravel()])
                np.testing.assert_array_equal(res.element_node, expected_en)
                np.testing.assert_allclose(res._times, times, rtol=1e-5)
                np.testing.assert_allclose(
                    res.data, data.reshape(len(times), len(eids) * nnodes, 15),
                    rtol=1e-5, atol=1e-6)

    def test_nonlinear_gap_sort2_vectorized_read(self):
        rng = np.random.default_rng(9)
        times = np.array([0.1, 0.5, 1.0], dtype='float32')
        eids = np.array([401, 402, 403], dtype='int32')
        forms = ['OPEN', 'SLIDE', 'STICK']
        data = rng.standard_normal((len(times), len(eids), 8)).astype('float32')

        for size in (4, 8):
            fdtype = np.dtype('<f4' if size == 4 else '<f8')
            with self.subTest(size=size):
                dc = _make_transient_dc('OESNL2', 'GAPNL', 86, 11, is_sort1=False, analysis_code=6)
                obj = _build_direct_array(NonlinearGapStressArray, dc, times, nelements=len(eids))
                sort2_data = np.zeros((len(times), len(eids), 11), dtype=fdtype)
                sort2_data[:, :, 1:9] = data
                form_arr = np.array([f.ljust(8).encode('ascii') for f in forms], dtype='|S8')
                if size == 4:
                    form_f = np.frombuffer(form_arr.tobytes(), dtype=fdtype).reshape(len(eids), 2)
                else:
                    form_f = strings_as_float64(form_arr, 8)
                sort2_data[:, :, 9:11] = form_f[np.newaxis, :, :]

                reread = _write_and_read_sort2_raw(obj, eids, sort2_data, size=size)
                res = reread.get_result('nonlinear.cgap_stress')[1]
                self.assertEqual(res.data_code['sort_method'], 2)
                np.testing.assert_array_equal(res.element, eids)
                np.testing.assert_array_equal(res.form, np.array(forms))
                np.testing.assert_allclose(res._times, times, rtol=1e-5)
                np.testing.assert_allclose(res.data, data, rtol=1e-5, atol=1e-6)

    def test_sort2_whitelists_celas4_and_cpyram(self):
        """Verifies etype 14 (CELAS4) and 255 (CPYRAM) are read in OES2 and OSTR2."""
        rng = np.random.default_rng(10)
        times = np.array([0.0, 0.25, 0.5], dtype='float32')
        eids = np.array([141, 142], dtype='int32')
        sdata = rng.standard_normal((len(times), len(eids), 1)).astype('float32')

        # CPYRAM-255: 6 nodes (centroid + 5 corners), num_wide = 4 + 21*6 = 130
        peids = np.array([2551, 2552], dtype='int32')
        pcid = np.array([[2551, 0], [2552, 0]], dtype='int32')
        pen = np.array([
            [2551, 0], [2551, 1], [2551, 2], [2551, 3], [2551, 4], [2551, 5],
            [2552, 0], [2552, 1], [2552, 2], [2552, 3], [2552, 4], [2552, 5],
        ], dtype='int32')
        pdata = rng.standard_normal((len(times), 12, 10)).astype('float32')
        # Keep o1 >= o2 >= o3 for exact principal roundtrip
        pvals = np.sort(pdata[:, :, 6:9], axis=2)[:, :, ::-1]
        pdata[:, :, 6:9] = pvals

        for size in (4, 8):
            with self.subTest(size=size):
                model = OP2(debug=False, mode='nx')
                model.op2_results.stress.celas4_stress[1] = RealSpringStressArray.add_transient_case(
                    'OES1X', 'CELAS4', eids, sdata, isubcase=1, times=times,
                    is_sort1=False, is_msc=False)
                celas4_strain = RealSpringStrainArray.add_transient_case(
                    'OSTR1X', 'CELAS4', eids, sdata, isubcase=1, times=times,
                    is_sort1=False, is_msc=False)
                celas4_strain.s_code = 10
                celas4_strain.table_code = 21
                celas4_strain.data_code['s_code'] = 10
                celas4_strain.data_code['table_code'] = 21
                model.op2_results.strain.celas4_strain[1] = celas4_strain

                dc_ps = _make_transient_dc('OES1X', 'CPYRAM', 255, 130, is_sort1=False, is_stress=True)
                ps = _build_direct_array(
                    RealSolidStressArray, dc_ps, times,
                    element_node=pen.copy(), element_cid=pcid.copy(),
                    data=pdata.copy(), nelements=2, nnodes=6, ntotal=12,
                )
                dc_pe = _make_transient_dc('OSTR1X', 'CPYRAM', 255, 130, is_sort1=False, is_stress=False)
                pe = _build_direct_array(
                    RealSolidStrainArray, dc_pe, times,
                    element_node=pen.copy(), element_cid=pcid.copy(),
                    data=pdata.copy(), nelements=2, nnodes=6, ntotal=12,
                )
                model.op2_results.stress.cpyram_stress[1] = ps
                model.op2_results.strain.cpyram_strain[1] = pe

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'whitelist_14_255_{size}.op2')
                    model.write_op2(op2_path, nastran_format='nx', size=size)
                    reread = read_op2(op2_path, debug=False)
                    for attr, exp_data in [
                        ('stress.celas4_stress', sdata),
                        ('strain.celas4_strain', sdata),
                        ('stress.cpyram_stress', pdata),
                        ('strain.cpyram_strain', pdata),
                    ]:
                        res = reread.get_result(attr)[1]
                        self.assertEqual(res.data_code['sort_method'], 2, attr)
                        np.testing.assert_allclose(res.data, exp_data, rtol=1e-5, atol=1e-6, err_msg=attr)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
