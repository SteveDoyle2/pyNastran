"""tests the NX acoustic OP2 tables against the f06 values of the same run"""
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.op2.op2 import read_op2
from pyNastran.op2.op2_geom import read_op2_geom
from pyNastran.op2.test.test_op2 import run_op2

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models' / 'nx' / 'acoustic'

# every acoustic run (PARAM,POST,-1) from make_acoustic_capsule.py /
# make_acoustic_examples.py
NAMES = [f'acoustic_capsule_{name}' for name in
         ['outputs108', 'femao108', 'random111', 'modes']]
NAMES += ['acoustic_duct_loads108', 'acoustic_box_aml_iplane108',
          'acoustic_box_aml_femao108']

# the f06 prints 7 significant digits
RTOL = 1e-6
ATOL = 1e-30


def _get(results: dict, isubcase: int, sort_method: int):
    """gets the result for a subcase / SORT1 (1) or SORT2 (2)"""
    objs = [obj for key, obj in results.items()
            if key[0] == isubcase and key[2] == sort_method]
    assert len(objs) == 1, list(results.keys())
    return objs[0]


class TestAcousticOP2(unittest.TestCase):
    """
    The capsule decks (models/nx/acoustic/make_acoustic_capsule.py) and
    the duct/box decks (make_acoustic_examples.py) were run once with NX
    2412; Nastran is not run here.

    Tolerances: rtol=1e-6 against the 7 digit f06 values (the f06 is
    rounded from the same float32 data the OP2 holds).
    """
    def test_acoustic_capsule_outputs108(self):
        """
        SOL 108; SUBCASE 1 = force on the cap, SUBCASE 2 = ACPOLE1 monopole

        Tests (f06 page):
         - OACINT1/OACINT2 grid 1 @ 100 Hz (SORT1 and SORT2 agree)
         - OACVELO1 grid 1 @ 100 Hz
         - OACPWRI2 (GROUP 2) / OACPWRT2 (GROUP 1) / OACTRLS2 @ 100 Hz
         - OUGPC1/2 TOTAL (abs and normalized), pressure at grid 53
         - OUGGC1 TOTAL + pole grid 1033 @ 100 Hz (TOPG=2 -> NaN for missing grids)
         - OERP panels, OERPEL1 CTRIA3 1001
        """
        log = SimpleLogger(level='warning')
        op2_filename = MODEL_PATH / 'acoustic_capsule_outputs108.op2'
        model = read_op2(op2_filename, log=log)
        acoustic = model.op2_results.acoustic

        intensity1 = _get(acoustic.intensity, 1, 1)
        intensity2 = _get(acoustic.intensity, 1, 2)
        assert intensity1.table_name == 'OACINT1', intensity1.table_name
        assert np.array_equal(intensity1.freqs, [100., 200., 300., 400., 500.])
        assert intensity1.ids[0] == 1, intensity1.ids
        expected = np.array([-1.759044E-13, 7.286065E-14, 1.064509E-12]) + \
            1j * np.array([-2.021229E-11, 8.371861E-12, 3.610640E-10])
        assert np.allclose(intensity1.data[0, 0, :], expected, rtol=RTOL, atol=ATOL)
        # SORT2 has the same grids (in the same order) and values
        assert np.array_equal(intensity1.ids, intensity2.ids)
        assert np.allclose(intensity1.data, intensity2.data, rtol=1e-6, atol=0.)

        velocity = _get(acoustic.velocity, 1, 1)
        expected = np.array([9.230361E-10, -3.823138E-10, -2.222681E-08]) + \
            1j * np.array([5.583136E-08, -2.312516E-08, -9.972036E-07])
        assert np.allclose(velocity.data[0, 0, :], expected, rtol=RTOL, atol=ATOL)

        incident = _get(acoustic.incident_power, 2, 2)
        transmitted = _get(acoustic.transmitted_power, 2, 2)
        loss = _get(acoustic.transmission_loss, 2, 2)
        assert incident.ids.tolist() == [2] and transmitted.ids.tolist() == [1]
        assert np.allclose(incident.data[0, 0, 0], 1.528601E-05 + 2.437303E-05j, rtol=RTOL)
        assert np.allclose(transmitted.data[0, 0, 0], -1.185080E-07 - 5.671695E-04j, rtol=RTOL)
        assert np.allclose(loss.data[:, 0, 0],
                           [21.10547, 21.24562, 17.19604, 25.03236, 22.58762], rtol=RTOL)

        panel1 = _get(acoustic.panel_contributions, 1, 1)
        panel2 = _get(acoustic.panel_contributions, 1, 2)
        assert panel1.responses.tolist() == [[350, -1], [350, -2]], panel1.responses
        assert panel1.ids.tolist() == [b'TOTAL', b'ENDS', b'CYL'], panel1.ids
        assert np.allclose(panel1.data[0, :, 0],
                           [5.710317E-04-1.339565E-05j, 1.748028E-03-6.543123E-05j,
                            -8.827511E-03-2.880367E-04j, -3.267628E-03+6.183213E-05j,
                            -4.263148E-03+1.598484E-04j], rtol=RTOL)
        assert np.allclose(panel1.data[1, :, 0], 1.0, rtol=RTOL)  # normalized TOTAL
        i1 = [panel1.ids.tolist().index(name) for name in panel2.ids.tolist()]
        assert np.allclose(panel1.data[:, :, i1], panel2.data, rtol=1e-6)

        grid = _get(acoustic.grid_contributions, 1, 1)
        assert grid.ids[0] == 0  # TOTAL
        igrid = grid.ids.tolist().index(1033)
        assert np.allclose(grid.data[0, 0, 0], 5.710317E-04-1.339565E-05j, rtol=RTOL)
        assert np.allclose(grid.data[0, 0, igrid], 1.031883E-03-2.276845E-05j, rtol=RTOL)
        assert np.isnan(grid.data).any(), 'TOPG=2 should leave NaN for the unlisted grids'

        erp = _get(acoustic.erp, 1, 1)
        assert erp.ids.tolist() == [b'ENDS', b'CYL', b'TOTAL'], erp.ids
        assert erp.headers == ['erp', 'fraction', 'area', 'density']
        # the panel areas don't depend on frequency
        assert np.allclose(erp.data[:, :, 2], [0.5217092, 0.7739715, 1.295681], rtol=RTOL)
        assert np.allclose(erp.data[:, 2, 1], 1.0)  # TOTAL fraction
        erp_element = _get(acoustic.erp_element, 1, 1)
        assert erp_element.element_type == 74  # CTRIA3
        assert erp_element.ids[0] == 1001
        assert np.allclose(erp_element.data[0, 0, :], [4.806190E-16, 2.003672E-14], rtol=RTOL)

    def test_acoustic_capsule_femao108(self):
        """
        SOL 108 FEMAO (NASTRAN FEMAO=YES), ACPOLE1 monopole

        Tests:
         - OACPWR2 GROUP 1 @ 100/500 Hz vs the f06
         - OACCQ: 64 faces per DATCOD 0/2/3 (64 CTRIA3 on the wall)
         - OEFMXORD: 88 CTETRA; per frequency the order % of elements sums
           to 100 (f06 lists % of volume, so only the sum is checked)
         - OACPERF: 5 frequencies
        """
        log = SimpleLogger(level='warning')
        model = read_op2(MODEL_PATH / 'acoustic_capsule_femao108.op2', log=log)
        acoustic = model.op2_results.acoustic

        power = _get(acoustic.power, 2, 2)
        assert power.ids.tolist() == [1, 2], power.ids
        assert np.allclose(power.data[[0, 4], 0, 0],
                           [4.327102E-08-8.762722E-05j, -1.451061E-04+1.781263E-03j], rtol=RTOL)

        quality = acoustic.coupling_quality
        types, counts = np.unique(quality.face_type, return_counts=True)
        assert types.tolist() == [0, 2, 3] and counts.tolist() == [64, 64, 64], quality

        max_freq = acoustic.femao_max_frequency
        assert len(max_freq.element) == 88
        assert max_freq.element_order.shape == (5, 88)
        assert max_freq.element_order.min() >= 1
        assert np.allclose(max_freq.order_percent.sum(axis=0), 100., atol=1e-3)
        # the elements at the order with the most elements at 500 Hz (order 4)
        assert np.isclose(max_freq.order_percent[3, 4], 81.818, atol=1e-3)

        performance = acoustic.femao_performance
        assert np.array_equal(performance.freqs, [100., 200., 300., 400., 500.])

    def test_acoustic_capsule_random111(self):
        """
        SOL 111 random (RANDPS) with METHOD(STRUCTURE) + METHOD(FLUID)

        Tests:
         - OAPPSD2 GROUP 1 @ 100 Hz (complex PSD, f06 REAL/IMAGINARY)
         - OUGMC1: fluid modes (MCODE 11/12) -> acoustic.fluid_modal_contributions,
           structural (1/2) -> modal_contribution.displacements; 100 Hz
           values and modal frequencies vs the f06
         - OPRRMS1 -> rms.pressures (37 fluid grids)
         - ERP panels vs the f06
        """
        log = SimpleLogger(level='warning')
        model = read_op2(MODEL_PATH / 'acoustic_capsule_random111.op2', log=log)
        acoustic = model.op2_results.acoustic

        psd = _get(acoustic.power_psd, 1, 2)
        assert psd.random_id == 20
        assert np.allclose(psd.data[0, :, 0], [-3.764867E-13+8.740042E-12j,
                                               -2.968721E-13-7.468435E-11j], rtol=RTOL)

        fluid = _get(acoustic.fluid_modal_contributions, 1, 1)
        assert fluid.responses.tolist() == [[350, 11], [350, 12]], fluid.responses
        ids = fluid.ids.tolist()
        for mode, mode_freq, value in [(0, None, 6.089872E-04-1.455567E-05j),
                                       (1, 1.487154E-06, 4.067782E-04-8.164712E-06j),
                                       (5, 5.955429E+02, -4.946928E-14+1.501693E-15j),
                                       (2, 2.756583E+02, 2.022090E-04-6.390957E-06j)]:
            imode = ids.index(mode)
            assert np.allclose(fluid.data[0, 0, imode], value, rtol=RTOL), mode
            if mode_freq is not None:
                assert np.isclose(fluid.id_freqs[imode], mode_freq, rtol=RTOL), mode
        imode = ids.index(1)
        assert np.isclose(fluid.data[1, 0, imode], 6.678975E-01+2.556674E-03j, rtol=RTOL)
        structure = _get(model.op2_results.modal_contribution.displacements, 1, 1)
        assert structure.responses.tolist() == [[350, 1], [350, 2]], structure.responses

        rms = list(model.op2_results.rms.pressures.values())[0]
        assert rms.data.shape == (1, 37, 6), rms.data.shape

        erp = _get(acoustic.erp, 1, 1)
        assert np.allclose(erp.data[0, 0, :],
                           [1.884113E-12, 9.800172E-01, 5.217092E-01, 3.611425E-12], rtol=RTOL)

    def test_acoustic_duct_loads108(self):
        """
        SOL 108 duct + coupled plate (models/nx/acoustic/make_acoustic_examples.py);
        mixed CHEXA/CPENTA fluid, CQUAD4/CTRIA3 plate panels.
        SUBCASE 1 = force on the plate, 2 = ACPRESS, 3 = ACPNVEL,
        4 = ACPOLE1 + ACPOLE2.

        Tests (tolerance):
         - OACINT1 grid 1 @ 100-400 Hz vs the f06 (rtol=1e-6)
         - SORT1 == SORT2 for OACVELO (SUBCASE 2) / OACINT (SUBCASE 3) (rtol=1e-6)
         - ACPRESS: p = 1+0.5j at the 16 '7 THRU 115 BY 7' grids (atol=1e-6)
         - OACTRLS2 vs the f06 (rtol=1e-6) and
           TL = 10*log10(|Re(W_incident) / Re(W_transmitted)|) (atol=1e-3 dB)
         - OUGPC1/2 vs the f06 (rtol=1e-6); NX prints TOTAL = LEFT here
           (the panels share a grid line), so the sum is not checked
         - OUGGC1/2: sum of the grid contributions = TOTAL (rtol=1e-5)
         - OERP: panel areas 0.06/0.03/0.09 m^2, fractions sum to 1,
           TOTAL = LEFT + RIGHT (rtol=1e-5)
         - OERPEL1: one subtable per element type -> element_types
           (7 CQUAD4, 4 CTRIA3)
        """
        log = SimpleLogger(level='warning')
        model = read_op2(MODEL_PATH / 'acoustic_duct_loads108.op2', log=log)
        acoustic = model.op2_results.acoustic
        table_names = {name.decode() for name in model.table_names}
        assert table_names >= {
            'OUGV2', 'OACVELO1', 'OACVELO2', 'OACINT1', 'OACINT2', 'OACPWRI2', 'OACPWRT2',
            'OACTRLS2', 'OUGV1', 'OUGF1', 'OUGPC1', 'OUGPC2', 'OUGGC1', 'OUGGC2',
            'OERP', 'OERPEL1'}, table_names

        intensity = _get(acoustic.intensity, 1, 1)
        assert np.array_equal(intensity.freqs, [100., 200., 300., 400.])
        assert intensity.ids[0] == 1
        expected = np.array([
            [1.039474E-08, -3.766298E-09, -2.326052E-09, 1.559292E-05, -4.571682E-06, -2.770044E-06],
            [1.832573E-07, -6.863844E-08, -4.704577E-08, -4.164749E-05, 2.855127E-05, 1.920388E-05],
            [3.373353E-06, -1.304189E-06, -1.146898E-06, -1.567904E-04, 6.435061E-05, 5.653367E-05],
            [6.744055E-06, -2.398249E-06, -3.995782E-06, 1.092928E-03, -1.844568E-04, -2.997902E-04]])
        expected = expected[:, :3] + 1j * expected[:, 3:]
        assert np.allclose(intensity.data[:, 0, :], expected, rtol=RTOL, atol=ATOL)
        for results, isubcase in [(acoustic.velocity, 2), (acoustic.intensity, 3)]:
            sort1 = _get(results, isubcase, 1)
            sort2 = _get(results, isubcase, 2)
            assert np.array_equal(sort1.ids, sort2.ids)
            assert np.allclose(sort1.data, sort2.data, rtol=1e-6, atol=0.)

        pressure = [obj for key, obj in acoustic.displacements.items()
                    if (key if isinstance(key, int) else key[0]) == 2][0]
        index = np.searchsorted(pressure.node_gridtype[:, 0], np.arange(7, 113, 7))
        assert np.allclose(pressure.data[:, index, 0], 1. + 0.5j, rtol=0., atol=1e-6)

        incident = _get(acoustic.incident_power, 4, 2)
        transmitted = _get(acoustic.transmitted_power, 4, 2)
        loss = _get(acoustic.transmission_loss, 4, 2)
        assert incident.ids.tolist() == [1] and transmitted.ids.tolist() == [2]
        assert np.allclose(loss.data[:, 0, 0], [146.8193, 150.3151, 148.8952, 142.6629], rtol=RTOL)
        ratio = np.abs(incident.data[:, 0, 0].real / transmitted.data[:, 0, 0].real)
        assert np.allclose(10. * np.log10(ratio), loss.data[:, 0, 0], rtol=0., atol=1e-3)

        panel1 = _get(acoustic.panel_contributions, 1, 1)
        panel2 = _get(acoustic.panel_contributions, 1, 2)
        assert panel1.ids.tolist() == [b'TOTAL', b'LEFT', b'RIGHT'], panel1.ids
        assert panel1.responses.tolist() == [[390, -1], [390, -2]], panel1.responses
        assert np.allclose(panel1.data[0, 0, :], [-1.043541E-01+1.225756E-04j,
                                                  -1.043541E-01+1.225756E-04j,
                                                  -4.663818E-02+5.487527E-05j], rtol=RTOL)
        assert np.allclose(panel1.data[1, :, 0], 1.0, rtol=RTOL)  # normalized TOTAL
        assert np.allclose(panel1.data[1, 0, 1], -1.018853E-01+1.196756E-04j, rtol=RTOL)
        i1 = [panel1.ids.tolist().index(name) for name in panel2.ids.tolist()]
        assert np.allclose(panel1.data[:, :, i1], panel2.data, rtol=1e-6)

        for isubcase, sort_method in [(1, 1), (4, 1), (4, 2)]:
            grid = _get(acoustic.grid_contributions, isubcase, sort_method)
            assert grid.ids[0] == 0  # TOTAL
            total = grid.data[0, :, 0]
            assert np.allclose(np.nansum(grid.data[0, :, 1:], axis=1), total, rtol=1e-5)

        erp = _get(acoustic.erp, 1, 1)
        assert erp.ids.tolist() == [b'LEFT', b'RIGHT', b'TOTAL'], erp.ids
        assert np.allclose(erp.data[:, :, 2], [0.06, 0.03, 0.09], rtol=1e-6)
        assert np.allclose(erp.data[:, :2, 1].sum(axis=1), 1.0, rtol=1e-5)
        assert np.allclose(erp.data[:, :2, 0].sum(axis=1), erp.data[:, 2, 0], rtol=1e-5)
        erp_element = _get(acoustic.erp_element, 1, 1)
        assert erp_element.element_type == 0  # mixed
        element_types = dict(zip(erp_element.ids.tolist(), erp_element.element_types.tolist()))
        assert element_types == {
            10001: 33, 10002: 33, 10003: 33, 10006: 33, 10009: 33, 10010: 33, 10011: 33,
            10004: 74, 10005: 74, 10007: 74, 10008: 74}, element_types

    def test_acoustic_box_aml108(self):
        """
        SOL 108 half box with an AML + rigid IPLANE + exterior MICPNTs
        (make_acoustic_examples.py); 2 hexas are split into 6 CPYRAM5.
        SUBCASE 1 = ACPOLE1 monopole, 2 = ACPOLE2 dipole; standard and FEMAO.

        Tests (tolerance):
         - standard: PRESSURE at the 81 grids (incl. 4 microphones),
           OACPWR2 AMLREG 1 per subcase
         - FEMAO: PRESSURE only at the 4 MICPNTs
         - microphone pressure, FEMAO (order 2) vs the standard (linear)
           run: rel diff < 0.4 (monopole) / 0.05 (dipole); the 4x4x2 mesh
           (dx=0.1 m) is ~0.35 off for the monopole at every frequency
           (not a wavelength effect; the check is that the MICPNT results
           line up, not mesh accuracy)
         - OEFMXORD: 42 elements (30 CHEXA + 12 CPYRAM; NX pads the
           QUALTYPE=3 record with (0, 0) pairs), all order 2 (100 % per the f06)
         - OACPERF: 3 frequencies
        """
        log = SimpleLogger(level='warning')
        standard = read_op2(MODEL_PATH / 'acoustic_box_aml_iplane108.op2', log=log)
        femao = read_op2(MODEL_PATH / 'acoustic_box_aml_femao108.op2', log=log)
        acoustic = standard.op2_results.acoustic
        acoustic_femao = femao.op2_results.acoustic
        mics = [900001, 900002, 900003, 900004]
        for isubcase, rtol in [(1, 0.4), (2, 0.05)]:
            p_std = [obj for key, obj in acoustic.displacements.items() if key[0] == isubcase][0]
            p_femao = [obj for key, obj in acoustic_femao.displacements.items()
                       if key[0] == isubcase][0]
            assert p_std.data.shape == (3, 81, 6), p_std.data.shape
            assert p_femao.node_gridtype[:, 0].tolist() == mics
            index = np.searchsorted(p_std.node_gridtype[:, 0], mics)
            p1 = p_std.data[:, index, 0]
            p2 = p_femao.data[:, :, 0]
            assert (np.abs(p1 - p2).max(axis=1) / np.abs(p2).max(axis=1)).max() < rtol
            for results in (acoustic.power, acoustic_femao.power):
                power = _get(results, isubcase, 2)
                assert power.ids.tolist() == [1] and power.data.shape == (3, 1, 1)

        max_freq = acoustic_femao.femao_max_frequency
        assert sorted(max_freq.element.tolist()) == list(range(1, 43))
        assert max_freq.element_order.shape == (3, 42)
        assert (max_freq.element_order == 2).all()
        assert np.allclose(max_freq.order_percent[1, :], 100.)
        assert np.array_equal(acoustic_femao.femao_performance.freqs, [100., 200., 300.])

    def test_acoustic_capsule_test_op2(self):
        """
        test_op2 on every acoustic OP2 (capsule + make_acoustic_examples.py):
        f06 writer, HDF5 export/import, pandas and the read/compare of the
        results
        """
        log = SimpleLogger(level='error')
        for name in NAMES:
            op2_filename = MODEL_PATH / f'{name}.op2'
            run_op2(op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
                    write_f06=True, write_op2=False, write_hdf5=True,
                    is_mag_phase=False, is_sort2=False, is_nx=True, delete_f06=True,
                    delete_hdf5=True, build_pandas=True, log=log)

    def test_acoustic_op2_writer(self):
        """
        read -> write_op2 -> read for every acoustic OP2 (PARAM,POST,-1)

        Tests:
         - every result (acoustic tables, LAMAS/LAMAF + OUGV1 eigenvectors,
           OPRRMS1, OUGV2 SORT2 next to OUGV1 SORT1)
           is written and read back
         - the data is equal (``__eq__``; float32 data is written as is)
         - SORT1/SORT2 acoustic tables stay in their original sort
        """
        log = SimpleLogger(level='error')
        with tempfile.TemporaryDirectory() as dirname:
            for name in NAMES:
                op2_filename = MODEL_PATH / f'{name}.op2'
                op2_filename_out = os.path.join(dirname, f'{name}.op2')
                model = read_op2(op2_filename, log=log, build_dataframe=False)
                model.write_op2(op2_filename_out, endian=b'<')
                model2 = read_op2(op2_filename_out, log=log, build_dataframe=False)

                results = _results_by_table(model)
                results2 = _results_by_table(model2)
                assert len(results) > 0, name
                assert set(results) == set(results2), (
                    name, set(results) ^ set(results2))
                for key, obj in results.items():
                    assert obj == results2[key], (name, key)
                    sort_method = getattr(obj, 'sort_method', None)
                    if key[0].startswith('acoustic.'):
                        assert sort_method == results2[key].sort_method, (name, key)

    def test_acoustic_op2_geom_writer(self):
        """
        read_op2_geom -> write_op2 -> read for every acoustic OP2
        (PARAM,POST,-1)

        Tests (exact; same raw_fields):
         - no card type is lost (card_count)
         - CAABSF with a blank G4 (triangular face; acoustic_duct_loads108)
         - TABRND1, RANDPS (acoustic_capsule_random111)
         - EIGRL (2 per deck; NX pads each entry with 14 blank words),
           FREQ1, RLOAD1, ACMODL, GROUP (ELEM rows)
        """
        log = SimpleLogger(level='error')
        with tempfile.TemporaryDirectory() as dirname:
            for name in NAMES:
                op2_filename = MODEL_PATH / f'{name}.op2'
                op2_filename_out = os.path.join(dirname, f'{name}.op2')
                # xref=False: the random111 OP2 has no PMIC property (pid=30)
                model = read_op2_geom(op2_filename, log=log, xref=False,
                                      build_dataframe=False)
                model.write_op2(op2_filename_out, endian=b'<')
                model2 = read_op2_geom(op2_filename_out, log=log, xref=False,
                                       build_dataframe=False)
                missing = set(model.card_count) - set(model2.card_count)
                assert not missing, (name, missing)
                for eid, elem in model.elements.items():
                    assert elem.type == model2.elements[eid].type, eid
                    assert elem.nodes == model2.elements[eid].nodes, (eid, elem.nodes)
                assert set(model.random_tables) == set(model2.random_tables)
                for tid, table in model.random_tables.items():
                    table2 = model2.random_tables[tid]
                    assert np.array_equal(table.x, table2.x), tid
                    assert np.array_equal(table.y, table2.y), tid
                    assert (table.xaxis, table.yaxis) == (table2.xaxis, table2.yaxis), tid
                for slot in ['methods', 'group']:
                    cards = getattr(model, slot)
                    cards2 = getattr(model2, slot)
                    assert set(cards) == set(cards2), (name, slot)
                    for key, card in cards.items():
                        assert card.raw_fields() == cards2[key].raw_fields(), (name, card)
                for slot in ['frequencies', 'dload_entries']:
                    fields = [card.raw_fields() for cards in getattr(model, slot).values()
                              for card in cards]
                    fields2 = [card.raw_fields() for cards in getattr(model2, slot).values()
                               for card in cards]
                    assert fields == fields2, (name, slot)
                if model.acmodl is not None:
                    assert model.acmodl.raw_fields() == model2.acmodl.raw_fields(), name

                if name.startswith('acoustic_duct_loads108'):
                    caabsfs = [elem for elem in model2.elements.values() if elem.type == 'CAABSF']
                    assert any(elem.nodes[3] is None for elem in caabsfs), 'no triangular CAABSF'
                elif name.startswith('acoustic_capsule_random111'):
                    assert len(model2.random_tables) > 0, name
                    assert len(model2.methods) == 2, name
                    assert {card.type for cards in model2.dload_entries.values()
                            for card in cards} == {'RLOAD1', 'RANDPS'}, name
                    assert len(model2.group) == 2, name
                    assert model2.acmodl is not None, name


def _results_by_table(model) -> dict[tuple[str, int, str], object]:
    """
    Keys the results by (result name, subcase, table name as read)

    The dict keys can't be compared directly: they can switch between
    (isubcase, ...) tuples and ints on re-read.
    """
    results = {}
    for table_type in model.get_table_types():
        res_dict = model.get_result(table_type)
        if not isinstance(res_dict, dict):
            continue
        for key, obj in res_dict.items():
            data_code = getattr(obj, 'data_code', {})
            table_name = data_code.get('table_name', getattr(obj, 'table_name', ''))
            if isinstance(table_name, bytes):
                table_name = table_name.decode('latin1')
            results[(table_type, getattr(obj, 'isubcase', key), table_name.strip())] = obj
    return results


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
