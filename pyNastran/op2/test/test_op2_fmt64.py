"""
64-bit OP2 (NX PARAM,OP2FMT,64) vs 32-bit OP2 of the same deck.

Tracked models are written with pyNastran's ``write_op2`` in both 32-bit
(size=4) and 64-bit (size=8) formats and compared; tables without a writer
fall back to optional local NX reference files in ``models/op2fmt64``.
"""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from cpylog import get_logger
import pyNastran
from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_interface.sort_bits import SortBits
from pyNastran.op2.tables.oes_stressStrain.random.oes_solids_vm import (
    RandomSolidVMStressArray)

PKG_PATH = Path(pyNastran.__path__[0])
MODELS_DIR = PKG_PATH / '..' / 'models'
MODEL_PATH = MODELS_DIR / 'op2fmt64'

TRACKED_CASES = [
    'elements/static_elements.op2',
    'elements/modes_complex_elements.op2',
    'elements/freq_elements2.op2',
    'elements/time_elements.op2',
    'elements/time_thermal_elements.op2',
    'elements/time_thermal_elements_sort2_nx.op2',
    'elements/modal_random_elements_nx.op2',
    'nx/composite_solids/test.op2',
    'aero/2_mode_flutter/0012_flutter.op2',
    'bwb/bwb_saero_trim.op2',
    'nx/acoustic/acoustic_capsule_femao108.op2',
    'sol_101_elements/mode_solid_shell_bar.op2',
]
TOL = 1e-5


def _write_32_and_64(src_relpath: str, tmpdir: Path) -> tuple[Path, Path]:
    """Reads a tracked OP2 and writes NX 32-bit and 64-bit copies via write_op2."""
    log = get_logger(level='error')
    model = OP2(debug=None, log=log)
    model.read_op2(MODELS_DIR / src_relpath, build_dataframe=False)
    model.set_as_nx()
    stem = Path(src_relpath).stem
    f32 = tmpdir / f'{stem}_32.op2'
    f64 = tmpdir / f'{stem}_64.op2'
    model.write_op2(f32, size=4)
    model.write_op2(f64, size=8)
    return f32, f64


def _read(op2_filename: Path) -> OP2:
    log = get_logger(level='error')
    model = OP2(debug=None, log=log)
    model.stop_on_op2_missed_table = True
    model.read_op2(op2_filename, build_dataframe=False)
    return model


def _is_double(array: np.ndarray) -> bool:
    return array.dtype.itemsize >= (16 if array.dtype.kind == 'c' else 8)


def _error(a32: np.ndarray, a64: np.ndarray) -> float:
    """
    max |a64 - a32| / max |a32|; denormals (blank-field integer markers) count as 0

    NaNs (e.g., the _times of a static table) must be in the same places.
    """
    is_nan32 = np.isnan(a32)
    if not np.array_equal(is_nan32, np.isnan(a64)):
        return np.inf
    if is_nan32.all():
        return 0.0
    a32 = np.where(np.abs(a32) < 1e-30, 0, a32)
    a64 = np.where(np.abs(a64) < 1e-30, 0, a64)
    scale = float(np.nanmax(np.abs(a32))) if a32.size else 0.0
    return float(np.nanmax(np.abs(a64 - a32))) / (scale or 1.0) if a32.size else 0.0


class TestOP2Fmt64(unittest.TestCase):
    def test_op2fmt64_vs_32bit(self):
        """
        Every result of the 32-bit OP2 is read from the 64-bit OP2 with the
        same shape, a double-precision dtype (float64/complex128: data,
        eigenvalue/cycle arrays) and values within 1e-5 of the 32-bit table's
        max |value|.
        """
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir_path = Path(tmpdir)
            for rel in TRACKED_CASES:
                name = Path(rel).stem
                with self.subTest(name=name):
                    op2_filename32, op2_filename64 = _write_32_and_64(rel, tmpdir_path)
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
                            for attr in ('data', 'eigenvalues', 'cycles', '_times', 'freqs'):
                                a32 = getattr(obj32, attr, None)
                                if not isinstance(a32, np.ndarray) or a32.dtype.kind not in 'fc':
                                    continue
                                a64 = getattr(obj64, attr)
                                self.assertEqual(a32.shape, a64.shape, msg=f'{msg} {attr}')
                                self.assertTrue(_is_double(a64), msg=f'{msg} {attr} {a64.dtype}')
                                self.assertLess(_error(a32, a64), TOL, msg=f'{msg} {attr}')
                                nchecked += 1
                    self.assertGreater(nchecked, 0, msg=name)

    def test_output2_kdict_op2fmt64(self):
        """
        NX 2412 DMAP ``OUTPUT2 KELM,KDICT`` (SEMG) with PARAM,OP2FMT,64:
        3x3 CQUAD4 plate + 3x3 plate of CTRIA3 (18 trias, half of them with
        a 45-degree element frame), output2_kelm_kdict_op2fmt64.op2.

        NX writes an 'XXXX    XXXX    ' label (read as MSC: non-interlaced)
        but interlaced table names ('KDIC    T       '), and the KDICT
        records in 8-byte words. Checked (exact unless noted): KDICT element
        types, ids, form 4, SILs; transforms orthonormal (1e-6: NX stores
        them rounded) and the identity / 45-degree rotation; KELM float64,
        one column per element.
        """
        op2_filename = MODEL_PATH / 'output2_kelm_kdict_op2fmt64.op2'
        if not op2_filename.exists():
            self.skipTest(f'{op2_filename.name} not found')
        model = _read(op2_filename)
        kdict = model.matdicts['KDICT']
        self.assertEqual(kdict.element_types, [33, 74])
        self.assertEqual(kdict.forms, [4, 4])
        self.assertEqual(kdict.eids[0].tolist(), list(range(1, 10)))
        self.assertEqual(kdict.eids[1].tolist(), list(range(1001, 1019)))
        self.assertEqual(kdict.sils[0][0].tolist(), [1, 7, 31, 25])
        self.assertEqual(kdict.sils[1][1].tolist(), [97, 127, 121])
        for xforms in kdict.xforms:
            for xform in xforms:
                self.assertLess(np.abs(xform @ xform.T - np.eye(3)).max(), 1e-6)
        self.assertTrue(np.array_equal(kdict.xforms[1][0], np.eye(3)))
        c45 = np.sqrt(0.5)
        self.assertLess(np.abs(kdict.xforms[1][1] - [[c45, -c45, 0.], [c45, c45, 0.],
                                                     [0., 0., 1.]]).max(), 1e-6)
        kelm = model.matrices['KELM']
        self.assertEqual(kelm.data.shape, (300, 27))
        self.assertEqual(kelm.data.dtype, np.float64)
        kes = kdict.get_element_matrices(kelm)
        self.assertEqual(kes[1].shape, (24, 24))
        self.assertEqual(kes[1001].shape, (18, 18))

    def test_code_information_current_table_only(self):
        """
        code_information prints only the current table's time/mode values:
        a 'cycle' left over from an earlier table (a modal OEF/OES) used to be
        printed next to an eigenvector table's mode / eign.
        """
        with tempfile.TemporaryDirectory() as tmpdir:
            _, op2_filename64 = _write_32_and_64(
                'sol_101_elements/mode_solid_shell_bar.op2', Path(tmpdir))
            model = _read(op2_filename64)
            eigenvectors = next(iter(model.eigenvectors.values()))
            eigenvectors.cycle = 999.25   # stale value of a previous table
            msg = eigenvectors.code_information()
            self.assertNotIn('999.25', msg)
            self.assertIn('mode_cycle    = ', msg)
            cycle = np.sqrt(np.abs(eigenvectors.eign)) / (2.0 * np.pi)
            self.assertLess(abs(eigenvectors.mode_cycle - cycle), 1e-12 * cycle)
            np.testing.assert_allclose(
                eigenvectors.mode_cycles,
                np.sqrt(np.abs(eigenvectors.eigns)) / (2.0 * np.pi), rtol=1e-12)

    def test_flutter_ovg_op2fmt64(self):
        """
        SOL 145 PK V-g/V-f table (OVG) from a 64-bit OP2 vs 32-bit OP2:
        same subcases, method and result shape; float64 results within 1e-6.
        """
        with tempfile.TemporaryDirectory() as tmpdir:
            f32, f64 = _write_32_and_64(
                'aero/bah_plane/bah_plane3_nx.op2', Path(tmpdir))
            resp64 = _read(f64).op2_results.vg_vf_response
            resp32 = _read(f32).op2_results.vg_vf_response
            self.assertGreater(len(resp32), 0)
            self.assertEqual(sorted(resp32), sorted(resp64))
            for subcase, r32 in resp32.items():
                r64 = resp64[subcase]
                self.assertEqual(r32.method, r64.method)
                self.assertEqual(r32.subtitle, r64.subtitle)
                self.assertEqual(r32.results.shape, r64.results.shape)
                self.assertEqual(r64.results.dtype, np.float64)
                self.assertLess(_error(r32.results, r64.results), 1e-6, msg=str(subcase))
                self.assertEqual(r64.names[r64.ivelocity], 'velocity')
                self.assertEqual(r64.names[r64.idamping], 'damping')
                self.assertEqual(r64.names[r64.ifreq], 'freq')

    def test_trim_op2fmt64(self):
        """
        SOL 144 trim tables (OAEROTV, OAEROF, OAEROP, OAEROSCD, OAERCSHM,
        OAEROHMD) from a 64-bit OP2 vs 32-bit OP2.
        """
        with tempfile.TemporaryDirectory() as tmpdir:
            f32, f64 = _write_32_and_64('bwb/bwb_saero_trim.op2', Path(tmpdir))
            trim64 = _read(f64).op2_results.trim
            trim32 = _read(f32).op2_results.trim
            names = ('variables', 'aero_force', 'aero_pressure', 'derivatives',
                     'control_surface_position_hinge_moment', 'hinge_moment_derivatives')
            not_compared = {('derivatives', 'bref'), ('derivatives', 'sref')}
            for name in names:
                res32 = getattr(trim32, name)
                res64 = getattr(trim64, name)
                self.assertGreater(len(res32), 0, msg=name)
                self.assertEqual(sorted(map(str, res32)), sorted(map(str, res64)), msg=name)
                for key, obj32 in res32.items():
                    obj64 = res64[key]
                    for attr, value32 in vars(obj32).items():
                        if (name, attr) in not_compared:
                            continue
                        msg = f'{name} {key} {attr}'
                        value64 = getattr(obj64, attr)
                        if isinstance(value32, np.ndarray) and value32.dtype.kind == 'f':
                            self.assertEqual(value64.dtype, np.float64, msg=msg)
                            self.assertLess(_error(value32, value64), 1e-6, msg=msg)
                        elif isinstance(value32, np.ndarray):
                            np.testing.assert_array_equal(value32, value64, err_msg=msg)
                        elif isinstance(value32, (str, int)):
                            self.assertEqual(value32, value64, msg=msg)


    def test_geometry_tables_op2fmt64(self):
        """
        Non-result tables of a 64-bit OP2 vs the 32-bit run of the same deck:

         - EQEXIN (gpdt_cantilever): nid/dof/doftype identical (they were
           2x long with interleaved zeros)
         - GPDT (gpdt_cantilever): xyz is the float coordinate (the 32- and
           64-bit reads stored the integer bit pattern), equal to the GRID
           x = 0, 1, ..., 10 (exact), float64 in 64-bit; nid_cp_cd_ps identical
         - BGPDT (bgpdt_sol401, double-precision xyz record): cd and xyz (n, 3)
           identical (the 32-bit read had 5 xyz columns; the 64-bit read
           overwrote cd with the last node's value)
         - FRL (random_solid_vm): _frequencies float64 within 1e-5
           (the 64-bit read was 2x long and garbage)
        """
        for filename in ('gpdt_cantilever.op2', 'gpdt_cantilever_op2fmt64.op2',
                         'bgpdt_sol401.op2', 'bgpdt_sol401_op2fmt64.op2'):
            if not (MODEL_PATH / filename).exists():
                self.skipTest(f'{filename} not found')
        m32 = _read(MODEL_PATH / 'gpdt_cantilever.op2')
        m64 = _read(MODEL_PATH / 'gpdt_cantilever_op2fmt64.op2')
        eqexin32 = m32.op2_results.eqexin
        eqexin64 = m64.op2_results.eqexin
        for attr in ('nid', 'dof', 'doftype'):
            np.testing.assert_array_equal(getattr(eqexin32, attr), getattr(eqexin64, attr),
                                          err_msg=attr)
        self.assertEqual(eqexin64.nid.tolist(), list(range(1, 12)))
        gpdt32 = m32.op2_results.gpdt
        gpdt64 = m64.op2_results.gpdt
        np.testing.assert_array_equal(gpdt32.nid_cp_cd_ps, gpdt64.nid_cp_cd_ps)
        self.assertEqual(gpdt32.xyz.dtype.kind, 'f')
        self.assertEqual(gpdt64.xyz.dtype, np.float64)
        np.testing.assert_array_equal(gpdt32.xyz[:, 0], np.arange(11.))
        np.testing.assert_array_equal(gpdt64.xyz[:, 0], np.arange(11.))

        m32 = _read(MODEL_PATH / 'bgpdt_sol401.op2')
        m64 = _read(MODEL_PATH / 'bgpdt_sol401_op2fmt64.op2')
        bgpdt32 = m32.op2_results.bgpdt
        bgpdt64 = m64.op2_results.bgpdt
        self.assertEqual(bgpdt32.xyz.shape, (9, 3))
        np.testing.assert_array_equal(bgpdt32.nid_cp_cd_ps, bgpdt64.nid_cp_cd_ps)
        np.testing.assert_array_equal(bgpdt32.xyz, bgpdt64.xyz)

        for filename in ('random_solid_vm.op2', 'random_solid_vm_op2fmt64.op2'):
            if not (MODEL_PATH / filename).exists():
                return
        freqs32 = _read(MODEL_PATH / 'random_solid_vm.op2')._frequencies
        freqs64 = _read(MODEL_PATH / 'random_solid_vm_op2fmt64.op2')._frequencies
        self.assertEqual(freqs64.dtype, np.float64)
        self.assertEqual(freqs32.shape, freqs64.shape)
        self.assertLess(_error(freqs32, freqs64), TOL)

    def test_acoustic_op2fmt64(self):
        """
        NX acoustic tables from a 64-bit OP2 vs the 32-bit run:

         - acoustic_panel_contributions (OUGPC, SOL 111): panel names (2 CHAR4
           words; an 8-byte word each in 64-bit) and ids identical; data
           complex128 within 1e-5. The reader used to assert a 32-bit file.
         - acoustic_femao (FEMAO velocity/intensity/power, OEFMXORD, OACPERF):
           freqs/data/max_frequency/memory float64/complex128 within 1e-5
           (they were cast to float32/complex64)
        """
        for name in ('acoustic_panel_contributions', 'acoustic_femao'):
            for filename in (f'{name}.op2', f'{name}_op2fmt64.op2'):
                if not (MODEL_PATH / filename).exists():
                    self.skipTest(f'{filename} not found')
        a32 = _read(MODEL_PATH / 'acoustic_panel_contributions.op2').op2_results.acoustic
        a64 = _read(MODEL_PATH / 'acoustic_panel_contributions_op2fmt64.op2').op2_results.acoustic
        self.assertGreater(len(a32.panel_contributions), 0)
        for key, obj32 in a32.panel_contributions.items():
            obj64 = a64.panel_contributions[key]
            self.assertEqual(obj32.ids.dtype.kind, 'S')
            np.testing.assert_array_equal(obj32.ids, obj64.ids)
            np.testing.assert_array_equal(obj32.responses, obj64.responses)
            self.assertEqual(obj64.data.dtype, np.complex128)
            self.assertLess(_error(obj32.data, obj64.data), TOL)
            self.assertEqual(obj64.freqs.dtype, np.float64)

        a32 = _read(MODEL_PATH / 'acoustic_femao.op2').op2_results.acoustic
        a64 = _read(MODEL_PATH / 'acoustic_femao_op2fmt64.op2').op2_results.acoustic
        for obj32, obj64 in ((a32.femao_max_frequency, a64.femao_max_frequency),
                             (a32.femao_performance, a64.femao_performance)):
            for attr, value32 in vars(obj32).items():
                if isinstance(value32, np.ndarray) and value32.dtype.kind == 'f':
                    value64 = getattr(obj64, attr)
                    self.assertEqual(value64.dtype, np.float64, msg=attr)
                    if attr != 'memory':  # run-dependent
                        self.assertLess(_error(value32, value64), TOL, msg=attr)

    def test_scalar_readers_op2fmt64(self):
        """
        The non-vectorized (use_vector=False) readers of a 64-bit OP2 vs the
        vectorized 32-bit read; data within 1e-5 of the 32-bit max |value|:

         - static_elements: CBAR force (OEF CBAR-100)
         - freq_elements2: CVISC complex force, complex solid von Mises stress
         - synthetic random solid VM: RMS/NO (oes_csolid_random3; also element_cid)
        """
        cases = {
            'elements/static_elements.op2': ['force.cbar_force'],
            'elements/freq_elements2.op2': ['force.cvisc_force', 'modal_contribution.chexa_stress'],
        }
        log = get_logger(level='error')
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir_path = Path(tmpdir)
            for rel, table_types in cases.items():
                name = Path(rel).stem
                f32, f64 = _write_32_and_64(rel, tmpdir_path)
                m32 = _read(f32)
                m64 = OP2(debug=None, log=log)
                m64.use_vector = False
                m64.stop_on_op2_missed_table = True
                m64.read_op2(f64, build_dataframe=False)
                for table_type in table_types:
                    res32 = m32.get_result(table_type)
                    res64 = m64.get_result(table_type)
                    self.assertGreater(len(res32), 0, msg=f'{name}: {table_type}')
                    for key, obj32 in res32.items():
                        obj64 = res64[key]
                        msg = f'{name}: {table_type} {key}'
                        self.assertEqual(obj32.data.shape, obj64.data.shape, msg=msg)
                        self.assertTrue(_is_double(obj64.data), msg=msg)
                        self.assertLess(_error(obj32.data, obj64.data), TOL, msg=msg)
                        if hasattr(obj32, 'element_cid'):
                            np.testing.assert_array_equal(obj32.element_cid, obj64.element_cid,
                                                          err_msg=msg)

            # Synthetic random solid VM (OESXRMS1 / OESXNO1 CPENTA-68)
            files = {}
            for size in (4, 8):
                idtype = np.int64 if size == 8 else np.int32
                fdtype = np.float64 if size == 8 else np.float32
                op2_w = OP2(mode='nx', debug=None, log=log)
                for tname, tc, attr in (('OESXRMS1', 805, 'rms'), ('OESXNO1', 905, 'no')):
                    dc = {
                        '_encoding': 'utf8', 'size': size, 'is_msc': False,
                        'table_name': tname, 'approach_code': 51, 'isubcase': 1,
                        'table_code': tc, 'tCode': 4000 + tc,
                        'sort_code': 4, 'sort_method': 1,
                        'device_code': 1, 'analysis_code': 5,
                        'sort_bits': SortBits.add_from_sort_code(4, True),
                        'element_type': 68, 'element_name': 'CPENTA',
                        'load_set': 0, 'format_code': 2, 'num_wide': 60, 's_code': 1,
                        'stress_bits': [0, 0, 0, 0, 1],
                        'thermal': 0, 'thermal_bits': [0, 0, 0, 0, 0],
                        'nonlinear_factor': fdtype(0.0), 'name': 'freq', 'freq': 0.0,
                        'data_names': ['freq'],
                        '_times_dtype': 'float64' if size == 8 else 'float32',
                        'title': 'RANDOM SOLID VM', 'subtitle': '', 'label': 'RANDOM  10',
                    }
                    obj = RandomSolidVMStressArray(dc, True, 1, 0.0)
                    obj.apply_data_code()
                    obj._times = np.array([0.0], dtype=fdtype)
                    obj.ntimes = 1
                    obj.nelements = 1
                    obj.ntotal = 7
                    obj.element_cid = np.array([[3, 0]], dtype=idtype)
                    obj.element_node = np.array(
                        [[3, 0], [3, 1], [3, 2], [3, 3], [3, 4], [3, 5], [3, 6]],
                        dtype=idtype)
                    obj.data = np.arange(1, 50, dtype=fdtype).reshape(1, 7, 7)
                    obj.is_built = True
                    getattr(op2_w.op2_results, attr).cpenta_stress[(1, 5, 1, 0, 0, '', '')] = obj
                out = tmpdir_path / f'random_vm_{size}.op2'
                op2_w.write_op2(out, size=size)
                files[size] = out
            m32 = _read(files[4])
            m64 = OP2(debug=None, log=log)
            m64.use_vector = False
            m64.stop_on_op2_missed_table = True
            m64.read_op2(files[8], build_dataframe=False)
            for table_type in ('rms.cpenta_stress', 'no.cpenta_stress'):
                obj32 = next(iter(m32.get_result(table_type).values()))
                obj64 = next(iter(m64.get_result(table_type).values()))
                self.assertEqual(obj32.data.shape, obj64.data.shape)
                self.assertTrue(_is_double(obj64.data))
                self.assertLess(_error(obj32.data, obj64.data), TOL)
                np.testing.assert_array_equal(obj32.element_cid, obj64.element_cid)

    def test_psdf_op2fmt64(self):
        """
        PSDF table (XYPRINT,ACCE,PSDF in SOL 111; random_solid_vm) from a
        64-bit OP2: same keys as the 32-bit run; (freq, psd) float64 within
        1e-5. The table 3 words were decoded as 4-byte words, so the reader
        raised NotImplementedError (stress_strain_flag=4).
        """
        for filename in ('random_solid_vm.op2', 'random_solid_vm_op2fmt64.op2'):
            if not (MODEL_PATH / filename).exists():
                self.skipTest(f'{filename} not found')
        psd32 = _read(MODEL_PATH / 'random_solid_vm.op2').op2_results.psds.accelerations
        psd64 = _read(MODEL_PATH / 'random_solid_vm_op2fmt64.op2').op2_results.psds.accelerations
        self.assertGreater(len(psd32), 0)
        self.assertEqual(sorted(psd32), sorted(psd64))
        for key, value32 in psd32.items():
            value64 = psd64[key]
            self.assertEqual(value64.dtype, np.float64)
            self.assertEqual(value32.shape, value64.shape)
            self.assertLess(_error(value32, value64), TOL, msg=str(key))

    def test_trim_hinge_moment_crefc_op2fmt64(self):
        """
        OAEROHMD header words 15/16 (cref/sref) may be arbitrary integers (> 1)
        in 64-bit NX OP2s. The reader used to assert 0/1 flags and failed.
        """
        log = get_logger(level='error')
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir_path = Path(tmpdir)
            model = OP2(debug=None, log=log)
            model.read_op2(MODELS_DIR / 'bwb/bwb_saero_trim.op2', build_dataframe=False)
            model.set_as_nx()
            for obj in model.op2_results.trim.hinge_moment_derivatives.values():
                obj.cref = 12
                obj.sref = 1950
            f32 = tmpdir_path / 'hmd_32.op2'
            f64 = tmpdir_path / 'hmd_64.op2'
            model.write_op2(f32, size=4)
            model.write_op2(f64, size=8)
            hmd32 = _read(f32).op2_results.trim.hinge_moment_derivatives
            hmd64 = _read(f64).op2_results.trim.hinge_moment_derivatives
            self.assertGreater(len(hmd32), 0)
            self.assertEqual(sorted(map(str, hmd32)), sorted(map(str, hmd64)))
            for key, obj32 in hmd32.items():
                obj64 = hmd64[key]
                self.assertEqual((obj64.cref, obj64.sref), (12, 1950), msg=obj64.cs_name)
                for attr, value32 in vars(obj32).items():
                    if isinstance(value32, np.ndarray) and value32.dtype.kind == 'f':
                        value64 = getattr(obj64, attr)
                        self.assertEqual(value64.dtype, np.float64, msg=attr)
                        self.assertLess(_error(value32, value64), 1e-6, msg=attr)

    def test_stream_writer_matpool_32_and_64(self):
        """OP2StreamWriter.write(DMIG) round-trips symmetric (form=6) and rectangular (form=9) DMIGs in 32- and 64-bit OP2."""
        from pyNastran.bdf.cards.dmig import DMIG
        from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter

        log = get_logger(level='error')
        # Symmetric 3x3 KAAX (lower triangle entries)
        gcj_k = np.array([[10, 1], [10, 1], [10, 1], [10, 2], [10, 2], [20, 3]], dtype=np.int64)
        gci_k = np.array([[10, 1], [10, 2], [20, 3], [10, 2], [20, 3], [20, 3]], dtype=np.int64)
        val_k = np.array([100.0, -15.5, 2.25, 200.0, -8.75, 300.0], dtype=np.float64)
        dmig_k = DMIG(
            name='KAAX', ifo=6, tin=2, tout=2, polar=0, ncols=0,
            GCj=gcj_k, GCi=gci_k, Real=val_k, Complex=None, finalize=True,
        )

        # Rectangular 3x2 PAX (form=9)
        gcj_p = np.array([[1, 0], [1, 0], [2, 0]], dtype=np.int64)
        gci_p = np.array([[10, 1], [20, 3], [10, 2]], dtype=np.int64)
        val_p = np.array([5.5, -3.25, 9.0], dtype=np.float64)
        dmig_p = DMIG(
            name='PAX', ifo=9, tin=2, tout=2, polar=0, ncols=2,
            GCj=gcj_p, GCi=gci_p, Real=val_p, Complex=None, finalize=True,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir_path = Path(tmpdir)
            for size in (4, 8):
                op2_path = tmpdir_path / f'matpool_{size}.op2'
                with OP2StreamWriter(op2_path, post=-1, nastran_format='nx',
                                     size=size, log=log) as writer:
                    writer.write(dmig_k)
                    writer.write(dmig_p)

                m = OP2(debug=None, log=log)
                m.read_op2(op2_path, build_dataframe=False)
                self.assertIn('KAAX', m.matrices)
                self.assertIn('PAX', m.matrices)

                k_dense = m.matrices['KAAX'].data.toarray()
                expected_k = np.array([
                    [100.0, -15.5, 2.25],
                    [-15.5, 200.0, -8.75],
                    [2.25, -8.75, 300.0],
                ], dtype=np.float64)
                np.testing.assert_allclose(k_dense, expected_k, rtol=1e-14, atol=1e-14)

                p_dense = m.matrices['PAX'].data.toarray()
                # Row encounter order in gci_p is (10, 1), (20, 3), (10, 2)
                expected_p = np.array([
                    [5.5, 0.0],
                    [-3.25, 0.0],
                    [0.0, 9.0],
                ], dtype=np.float64)
                np.testing.assert_allclose(p_dense, expected_p, rtol=1e-14, atol=1e-14)

if __name__ == '__main__':  # pragma: no cover
    unittest.main()
