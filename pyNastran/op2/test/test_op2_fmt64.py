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
    'composite_solids',          # NX composite solid stress/strain (CHEXA, center)
    'thermal_sort2_nx',          # SORT2 thermal temperatures/flux (grid type word)
    'thermal_transient',         # thermal transient times
    'contact_sol402',            # SOL 402 contact tractions; ODPBC1 (64-bit only) skipped
    'hyperelastic_quad',         # hyperelastic CQUAD4 stress (SOL 401)
    'acoustic_femao',            # FEMAO acoustic velocity/intensity/power
    'acoustic_panel_contributions',  # OUGPC panel names (2 CHAR4 words)
    'random_solid_vm',           # random solid von Mises (OESXRMS1/OESXNO1), FRL
]
TOL = 1e-5
# axisymmetric models with repeated modes (only the *HH diagonals are compared)
REPEATED_MODES = {'acoustic_panel_contributions'}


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
        eigenvalue/cycle arrays, matrices) and values within 1e-5 of the
        32-bit table's max |value| (the float32 rounding of the 32-bit file).
        Denormals (blank-field integer markers, e.g. margins of safety) count
        as 0; modal *HH matrices are compared in magnitude (mode-shape signs).
        """
        npairs = 0
        for name in CASES:
            op2_filename32 = MODEL_PATH / f'{name}.op2'
            op2_filename64 = MODEL_PATH / f'{name}_op2fmt64.op2'
            if not op2_filename32.exists():
                continue
            if not op2_filename64.exists():
                continue
            npairs += 1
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
            for mname, mat32 in m32.matrices.items():
                mat64 = m64.matrices[mname]
                d32, d64 = mat32.data, mat64.data
                if hasattr(d32, 'toarray'):  # scipy sparse
                    d32, d64 = d32.toarray(), d64.toarray()
                if mname.endswith('HH'):
                    # modal matrices (BHH, KHH): the mode-shape signs can flip
                    # between the two NX runs, which flips off-diagonal terms
                    d32, d64 = np.abs(d32), np.abs(d64)
                    if name in REPEATED_MODES:
                        # repeated modes: the two runs return a different basis
                        # of the repeated eigenspace, which mixes off-diagonal terms
                        d32, d64 = np.diag(d32), np.diag(d64)
                self.assertTrue(_is_double(d64), msg=f'{name}: {mname} {d64.dtype}')
                self.assertLess(_error(d32, d64), TOL, msg=f'{name}: {mname}')
                nchecked += 1
            self.assertGreater(nchecked, 0, msg=name)
        if npairs == 0:
            self.skipTest('no 32/64-bit pairs found')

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
        printed next to an eigenvector table's mode / eign (the cycle of the
        last mode of the previous table next to mode 1). beam_meffmass
        eigenvectors (64-bit): mode_cycle == sqrt(eign) / 2 pi (1e-12) and a
        stale 'cycle' attribute is not printed.
        """
        op2_filename = MODEL_PATH / 'beam_meffmass_op2fmt64.op2'
        if not op2_filename.exists():
            self.skipTest(f'{op2_filename.name} not found')
        model = _read(op2_filename)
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
        SOL 145 PK V-g/V-f table (OVG) from a 64-bit OP2
        (flutter_pk_op2fmt64.op2) vs the 32-bit run of the same deck
        (flutter_pk.op2): same subcases, method and result shape; float64
        results within 1e-6 of the 32-bit max |value| (float32 rounding,
        measured 2.4e-8). The OVG reader used to assert a 32-bit file.
        """
        for filename in ('flutter_pk_op2fmt64.op2', 'flutter_pk.op2'):
            if not (MODEL_PATH / filename).exists():
                self.skipTest(f'{filename} not found')
        resp64 = _read(MODEL_PATH / 'flutter_pk_op2fmt64.op2').op2_results.vg_vf_response
        resp32 = _read(MODEL_PATH / 'flutter_pk.op2').op2_results.vg_vf_response
        self.assertGreater(len(resp32), 0)
        self.assertEqual(sorted(resp32), sorted(resp64))
        for subcase, r32 in resp32.items():
            r64 = resp64[subcase]
            self.assertEqual(r32.method, r64.method)
            self.assertEqual(r32.subtitle, r64.subtitle)
            self.assertEqual(r32.results.shape, r64.results.shape)
            self.assertEqual(r64.results.dtype, np.float64)
            self.assertLess(_error(r32.results, r64.results), 1e-6, msg=str(subcase))
            # from_nx keeps a 9-column layout for PK too; the column indices
            # must point at it (they used to be the 7-column PK f06 ones)
            self.assertEqual(r64.names[r64.ivelocity], 'velocity')
            self.assertEqual(r64.names[r64.idamping], 'damping')
            self.assertEqual(r64.names[r64.ifreq], 'freq')
            np.testing.assert_array_equal(
                r64.results[0, :, r64.ivelocity], np.arange(20., 161., 10.))

    def test_trim_op2fmt64(self):
        """
        SOL 144 trim tables (OAEROTV, OAEROF, OAEROP, OAEROSCD, OAERCSHM,
        OAEROHMD) from a 64-bit OP2 (trim_aero_op2fmt64.op2, 4 subcases, two
        control surfaces) vs the 32-bit run of the same deck (trim_aero.op2):
        same keys, names, labels and configuration strings; float64 data within
        1e-6 of the 32-bit table's max |value| (float32 rounding, measured
        4.4e-8). These readers used to assert a 32-bit file.

        Words 14/15 of the OAEROSCD header (``bref``/``sref``, which NX writes
        as undocumented integers) differ between the 32- and 64-bit runs and
        are not compared.
        """
        for filename in ('trim_aero_op2fmt64.op2', 'trim_aero.op2'):
            if not (MODEL_PATH / filename).exists():
                self.skipTest(f'{filename} not found')
        trim64 = _read(MODEL_PATH / 'trim_aero_op2fmt64.op2').op2_results.trim
        trim32 = _read(MODEL_PATH / 'trim_aero.op2').op2_results.trim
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

         - hyperelastic_quad: hyperelastic CQUAD4 stress (4s element type)
         - static_elements_nx: CBAR force (OEF CBAR-100)
         - freq_elements: CVISC complex force, complex solid von Mises stress
         - random_solid_vm: random solid von Mises RMS/NO (oes_csolid_random3;
           also element_cid, which the scalar reader didn't fill)

        These used to fail with ``unpack requires a buffer of N bytes``.
        """
        cases = {
            'hyperelastic_quad': ['stress.hyperelastic_cquad4_stress'],
            'static_elements_nx': ['force.cbar_force'],
            'freq_elements': ['force.cvisc_force', 'modal_contribution.chexa_stress'],
            'random_solid_vm': ['rms.chexa_stress', 'no.chexa_stress',
                                'rms.cpenta_stress', 'no.cpenta_stress',
                                'rms.ctetra_stress', 'no.ctetra_stress'],
        }
        log = get_logger(level='error')
        nchecked = 0
        for name, table_types in cases.items():
            op2_filename32 = MODEL_PATH / f'{name}.op2'
            op2_filename64 = MODEL_PATH / f'{name}_op2fmt64.op2'
            if not (op2_filename32.exists() and op2_filename64.exists()):
                continue
            m32 = _read(op2_filename32)
            m64 = OP2(debug=None, log=log)
            m64.use_vector = False
            m64.stop_on_op2_missed_table = True
            m64.read_op2(op2_filename64, build_dataframe=False)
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
                    nchecked += 1
        if nchecked == 0:
            self.skipTest('no 32/64-bit pairs found')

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
        OAEROHMD header words 15/16 (trim_aero_crefc: AESURF FLAP CREFC=12.7,
        CREFS=1950.6; FLAP2 CREFC=1.5, CREFS=0.5).  NX 2412 writes integers,
        not the real CREFC/CREFS:

         - 64-bit: int(CREFC), int(CREFS) -> FLAP (12, 1950), FLAP2 (1, 0)
         - 32-bit: 1 if 1 <= value < 2 else 0 -> FLAP (0, 0), FLAP2 (1, 0)

        The reader used to assert 0/1 flags and failed on the 64-bit file.
        The hinge moment derivatives agree within 1e-6 (float32 rounding).
        """
        for filename in ('trim_aero_crefc.op2', 'trim_aero_crefc_op2fmt64.op2'):
            if not (MODEL_PATH / filename).exists():
                self.skipTest(f'{filename} not found')
        hmd32 = _read(MODEL_PATH / 'trim_aero_crefc.op2').op2_results.trim.hinge_moment_derivatives
        hmd64 = _read(MODEL_PATH / 'trim_aero_crefc_op2fmt64.op2').op2_results.trim.hinge_moment_derivatives
        expected = {
            'FLAP': ((0, 0), (12, 1950)),
            'FLAP2': ((1, 0), (1, 0)),
        }
        self.assertEqual(sorted(map(str, hmd32)), sorted(map(str, hmd64)))
        for key, obj32 in hmd32.items():
            obj64 = hmd64[key]
            cref_sref32, cref_sref64 = expected[obj32.cs_name]
            self.assertEqual((obj32.cref, obj32.sref), cref_sref32, msg=obj32.cs_name)
            self.assertEqual((obj64.cref, obj64.sref), cref_sref64, msg=obj64.cs_name)
            for attr, value32 in vars(obj32).items():
                if isinstance(value32, np.ndarray) and value32.dtype.kind == 'f':
                    value64 = getattr(obj64, attr)
                    self.assertEqual(value64.dtype, np.float64, msg=attr)
                    self.assertLess(_error(value32, value64), 1e-6, msg=attr)

if __name__ == '__main__':  # pragma: no cover
    unittest.main()
