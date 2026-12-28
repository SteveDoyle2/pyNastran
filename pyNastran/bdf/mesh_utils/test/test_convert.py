import os
from pathlib import Path
import unittest

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.cards.elements.mass import CONM2

import pyNastran
from pyNastran.bdf.bdf import BDF, read_bdf, CaseControlDeck, PARAM
from pyNastran.bdf.mesh_utils.convert import convert, get_scale_factors, scale_by_terms
from pyNastran.bdf.mesh_utils.aero.export_caero_mesh import export_caero_mesh
from pyNastran.bdf.cards.aero.zaero_interface.nastran_to_zaero import nastran_to_zaero

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'


pkg_path = Path(pyNastran.__path__[0])

np.set_printoptions(edgeitems=3, infstr='inf',
                    linewidth=75, nanstr='nan', precision=3,
                    suppress=True, threshold=1000, formatter=None)

class TestConvert(unittest.TestCase):
    """various BDF conversion tests"""

    def test_convert_bar(self):
        """converts a bar model"""
        log = SimpleLogger(level=LOG_LEVEL)
        model_path = pkg_path / '..' / 'models' / 'beam_modes'
        bdf_filename = model_path / 'beam_modes.dat'
        bdf_filename_out = model_path / 'beam_modes_temp.bdf'
        bdf_filename_out2 = model_path / 'beam_modes_converted.bdf'
        model = read_bdf(bdf_filename, log=log, validate=False)
        #card_lines = ['EIGRL', 42, None, None, 20]
        #model.add_card(card_lines, 'EIGRL')
        #model.case_control_deck = CaseControlDeck(lines)
        model.write_bdf(bdf_filename_out)
        #units_from = ['in', 'lbm', 's']
        units_from = ['mm', 'Mg', 's']
        units_to = ['m', 'kg', 's']

        convert(model, units_to, units=units_from)
        model.write_bdf(bdf_filename_out2)
        os.remove(bdf_filename_out)
        os.remove(bdf_filename_out2)

        terms = ['F', 'P', 'V']
        scales = [1.1, 0.9, 0.8]
        scale_by_terms(bdf_filename, terms, scales, bdf_filename_out=bdf_filename_out, log=log)
        os.remove(bdf_filename_out)

    def test_convert_isat(self):
        """converts a isat model"""
        log = SimpleLogger(level=LOG_LEVEL)
        model_path = pkg_path / '..' / 'models' / 'iSat'
        bdf_filename = model_path / 'ISat_Dploy_Sm.dat'
        bdf_filename_out = model_path / 'isat.bdf'
        bdf_filename_out2 = model_path / 'isat_converted.bdf'
        model = read_bdf(bdf_filename, log=log, validate=False)
        #card_lines = ['EIGRL', 42, None, None, 20]
        #model.add_card(card_lines, 'EIGRL')
        #model.case_control_deck = CaseControlDeck(lines)
        model.write_bdf(bdf_filename_out)
        #units_from = ['in', 'lbm', 's']
        units_from = ['mm', 'Mg', 's']
        units_to = ['m', 'kg', 's']

        convert(model, units_to, units=units_from)
        model.write_bdf(bdf_filename_out2)
        os.remove(bdf_filename_out)
        os.remove(bdf_filename_out2)

    def test_convert_nastran_to_zaero(self):
        """converts a bwb model"""
        log = SimpleLogger(level=LOG_LEVEL)
        dirname = pkg_path / '..' / 'models' / 'bwb'
        bdf_filename = dirname / 'bwb_saero.bdf'
        zaero_filename = dirname / 'bwb_saero_zaero.inp'
        model = read_bdf(bdf_filename, log=log, validate=False)
        zaero_model = nastran_to_zaero(model, zaero_filename)
        zaero = zaero_model.zaero
        # print(zaero_model.get_bdf_stats())
        assert len(zaero_model.trims) > 0
        assert len(zaero.mkaeroz) > 0
        assert len(zaero.trimvar) > 0
        # assert len(zaero.trimlnk) > 0
        #model = read_bdf(zaero_filename, xref=False)
        #model.safe_cross_reference()

    def test_convert_bwb(self):
        """converts a bwb model"""
        log = SimpleLogger(level=LOG_LEVEL)
        dirname = pkg_path / '..' / 'models' / 'bwb'
        bdf_filename = dirname / 'bwb_saero.bdf'
        bdf_filename_out = dirname / 'bwb_modes.bdf'
        bdf_filename_out2 = dirname / 'bwb_modes_converted.bdf'
        model = read_bdf(bdf_filename, log=log, validate=False)
        model.sol = 103

        lines = [
            'ECHO = NONE',
            'SUBCASE 1',
            '    DISPLACEMENT(PLOT) = ALL',
            '    MPC = 1',
            '    SPC = 100',
            '    SUPORT1 = 1',
            '    METHOD = 42',
        ]
        card_lines = ['EIGRL', 42, None, None, 20]
        model.add_card(card_lines, 'EIGRL')
        model.case_control_deck = CaseControlDeck(lines, log=log)
        model.write_bdf(bdf_filename_out)
        units_from = ['in', 'lbm', 's']
        #units_from = ['mm', 'Mg', 's']
        units_to = ['m', 'kg', 's']

        convert(model, units_to, units=units_from)
        model.write_bdf(bdf_filename_out2)
        os.remove(bdf_filename_out)
        os.remove(bdf_filename_out2)

    def test_convert_sine(self):
        """converts a sine model"""
        log = SimpleLogger(level=LOG_LEVEL)
        model_path = pkg_path / '..' / 'models' / 'freq_sine'
        bdf_filename = model_path / 'good_sine.dat'
        bdf_filename_out = model_path / 'sine_modes.bdf'
        bdf_filename_out2 = model_path / 'sine_converted.bdf'
        model = read_bdf(bdf_filename, log=log, validate=False)
        model.sol = 103

        lines = [
            'ECHO = NONE',
            'SUBCASE 1',
            '    DISPLACEMENT(PLOT) = ALL',
            #'$    SPC = 100',
            '    METHOD = 42',
        ]
        card_lines = ['EIGRL', 42, None, None, 20]
        model.add_card(card_lines, 'EIGRL')
        model.case_control_deck = CaseControlDeck(lines, log=log)
        model.params['GRDPNT'] = PARAM('GRDPNT', 0)
        #del model.params['WTMASS']
        model.write_bdf(bdf_filename_out)
        #units_from = ['in', 'lbm', 's']

        units_from = ['mm', 'Mg', 's']
        units_to = ['m', 'kg', 's']

        convert(model, units_to, units=units_from)
        model.write_bdf(bdf_filename_out2)
        os.remove(bdf_filename_out)
        os.remove(bdf_filename_out2)

    def test_convert_null(self):
        """null conversions to verify any conversion is undone consistently"""
        log = SimpleLogger(level=LOG_LEVEL)
        pairs = [
            ['m', 'kg', 's'],
            ['mm', 'kg', 's'],
            ['mm', 'g', 's'],
            ['mm', 'Mg', 's'],
            ['ft', 'lbm', 's'],
            ['in', 'lbm', 's'],
            ['cm', 'kg', 's'],
        ]
        for pair in pairs:
            xyz_scale, mass_scale, time_scale, weight_scale, gravity_scale = get_scale_factors(
                pair, pair, log)
            assert xyz_scale == 1., xyz_scale
            assert mass_scale == 1., mass_scale
            assert time_scale == 1., time_scale
            assert weight_scale == 1., weight_scale
            assert gravity_scale == 1., gravity_scale

        invalid_pairs = [
            ['cm', 'ton', 's'],
        ]
        pair0 = ['m', 'kg', 's']
        for pair in invalid_pairs:
            with self.assertRaises(NotImplementedError):
                xyz_scale, mass_scale, time_scale, weight_scale, gravity_scale = get_scale_factors(
                    pair, pair0, log)
            with self.assertRaises(NotImplementedError):
                xyz_scale, mass_scale, time_scale, weight_scale, gravity_scale = get_scale_factors(
                    pair0, pair, log)

    def test_convert_units(self):
        """tests various conversions"""
        log = SimpleLogger(level=LOG_LEVEL)
        # from -> to
        xyz_scale, mass_scale, time_scale, weight_scale, gravity_scale = get_scale_factors(
            ['in', 'lbm', 's'], ['ft', 'lbm', 's'], log)
        assert xyz_scale == 1./12.
        assert mass_scale == 1.
        assert time_scale == 1.
        assert weight_scale == 1., weight_scale
        assert gravity_scale == 1./12., gravity_scale
        wtmass = 1. / (32.174 * 12.)
        wtmass_expected = 1. / 32.174
        assert np.allclose(wtmass/gravity_scale, wtmass_expected), 'wtmass=%s wtmass_expected=%s' % (wtmass, wtmass_expected)

        xyz_scale, mass_scale, time_scale, weight_scale, gravity_scale = get_scale_factors(
            ['mm', 'Mg', 's'], ['m', 'kg', 's'], log)
        assert xyz_scale == 1./1000.
        assert mass_scale == 1000.
        assert time_scale == 1.
        assert weight_scale == 1., weight_scale
        assert gravity_scale == 1.

        xyz_scale, mass_scale, time_scale, weight_scale, gravity_scale = get_scale_factors(
            ['ft', 'lbm', 's'], ['m', 'kg', 's'], log)
        assert xyz_scale == 0.3048
        assert mass_scale == 0.45359237, mass_scale
        assert time_scale == 1.
        assert np.allclose(weight_scale, 4.4482216526), weight_scale
        assert np.allclose(gravity_scale, 1/32.174), 'gravity_scale=%s 1/expected=%s' % (gravity_scale, 1/32.2)
        wtmass = 1. / 32.174
        wtmass_expected = 1.
        assert np.allclose(wtmass/gravity_scale, wtmass_expected), 'wtmass=%s wtmass_expected=%s' % (wtmass/gravity_scale, wtmass_expected)

        # both are consistent systems, so wtmass=1.0
        xyz_scale, mass_scale, time_scale, weight_scale, gravity_scale = get_scale_factors(
            ['in', 'slinch', 's'], ['in', 'slug', 's'], log)
        assert xyz_scale == 1.
        assert mass_scale == 12., mass_scale
        assert time_scale == 1.
        assert np.allclose(weight_scale, 1.), weight_scale
        assert gravity_scale == 1., gravity_scale
        wtmass = 1.
        wtmass_expected = 1.
        assert np.allclose(wtmass/gravity_scale, wtmass_expected), 'wtmass=%s wtmass_expected=%s' % (wtmass, wtmass_expected)

        # both are consistent systems, so wtmass=1.0
        xyz_scale, mass_scale, time_scale, weight_scale, gravity_scale = get_scale_factors(
            ['ft', 'lbm', 's'], ['ft', 'slug', 's'], log)
        assert xyz_scale == 1.
        assert np.allclose(mass_scale, 1. / 32.174), 'mass_scale=%s expected=%s' % (mass_scale, 1/32.174)
        assert time_scale == 1.
        assert np.allclose(weight_scale, 1.), 'weight_scale=%s expected=%s' % (weight_scale, 1.)
        assert gravity_scale == 1/32.174, 'gravity_scale=%s expected=%s' % (gravity_scale, 1./32.174)
        wtmass = 1. / 32.174
        wtmass_expected = 1.
        assert np.allclose(wtmass/gravity_scale, wtmass_expected), 'wtmass=%s wtmass_expected=%s' % (wtmass, wtmass_expected)

    def test_convert_01(self):
        """converts the CONM2s units"""
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        eid = 1000
        nid = 100
        cid = 0
        mass = 247200. # kg
        X = [30.16, 0., 3.55] # m
        I11 = 1.39e7 # kg-m^2
        I22 = 3.66e7
        I33 = 4.99e7
        I13 = I12 = I23 = 0.
        I = I11, I12, I22, I13, I23, I33
        elem = CONM2(eid, nid, mass, cid=cid, X=X, I=I, comment='')
        model.masses[eid] = elem

        units_to = ['in', 'lbm', 's']
        units_from = ['m', 'kg', 's']
        convert(model, units_to, units=units_from)
        #print(model.masses[eid].write_card_16())

    def test_convert_02(self):
        """converts a full model units"""
        log = SimpleLogger(level=LOG_LEVEL)
        dirname = pkg_path / '..' / 'models' / 'bwb'
        bdf_filename = os.path.abspath(dirname / 'bwb_saero.bdf')
        bdf_filename_out = os.path.abspath(dirname / 'bwb_saero.out')

        model = read_bdf(bdf_filename, log=log)
        units_to = ['m', 'kg', 's']
        units_from = ['in', 'lbm', 's']
        #units_to = units_from
        convert(model, units_to, units_from)
        model.write_bdf(bdf_filename_out)

        caero_bdf_filename = 'caero.bdf'
        export_caero_mesh(model, caero_bdf_filename=caero_bdf_filename)
        os.remove(bdf_filename_out)
        os.remove(caero_bdf_filename)

    def test_scale_trim_aunits(self):
        """tests scale_by_terms and convert with TRIM cards with/without PARAM,AUNITS"""
        log = SimpleLogger(level=LOG_LEVEL)
        import tempfile

        def _make_trim_model(aunits=None, urdd3=2.5):
            model = BDF(log=log)
            model.sol = 144
            model.add_grid(1, [0., 0., 0.])
            model.add_grid(2, [10., 0., 0.])
            model.add_conm2(1, 1, 100.0)
            model.add_aeros(cref=10.0, bref=100.0, sref=1000.0)
            model.add_aestat(1, 'ANGLEA')
            model.add_aestat(2, 'PITCH')
            model.add_aestat(3, 'ROLL')
            model.add_aestat(4, 'YAW')
            model.add_aestat(5, 'URDD3')
            model.add_aestat(6, 'URDD5')
            model.add_trim(
                sid=1, mach=0.8, q=2.0,
                labels=['PITCH', 'ROLL', 'YAW', 'URDD3', 'URDD5'],
                uxs=[0.05, 0.02, 0.01, urdd3, 0.1],
            )
            if aunits is not None:
                model.add_param('AUNITS', [aunits])
            model.add_param('WTMASS', [1.0 / 386.088])
            model.cross_reference()
            return model

        # 1. scale_by_terms (10% scale flutter model: L=0.1, V=1.0, P=1.0 -> T=0.1, accel_scale=10.0)
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_in = Path(tmpdir) / 'trim_aunits.bdf'
            # 1a. With PARAM,AUNITS
            aunits0 = 1.0 / 386.088
            model = _make_trim_model(aunits=aunits0, urdd3=2.5)
            model.write_bdf(bdf_in)
            scaled = scale_by_terms(
                str(bdf_in), terms=['L', 'V', 'P'], scales=[0.1, 1.0, 1.0],
                log=log, debug=False)
            trim = scaled.trims[1]
            ux_map = dict(zip(trim.labels, trim.uxs))
            assert np.isclose(trim.q, 2.0), trim.q
            assert np.isclose(ux_map['URDD3'], 2.5), ux_map
            assert np.isclose(scaled.params['AUNITS'].values[0], aunits0), scaled.params['AUNITS']
            # PITCH/ROLL/YAW are nondimensional (qc/2V, pb/2V, rb/2V) -> unchanged
            assert np.isclose(ux_map['PITCH'], 0.05), ux_map
            assert np.isclose(ux_map['ROLL'], 0.02), ux_map
            assert np.isclose(ux_map['YAW'], 0.01), ux_map
            # URDD5 is rotational accel (1/T^2 = 1/0.1^2 = 100)
            assert np.isclose(ux_map['URDD5'], 10.0), ux_map

            # 1b. Without PARAM,AUNITS (URDD3 in in/s^2 = 2.5 * 386.088)
            urdd3_in_s2 = 2.5 * 386.088
            model_no_aunits = _make_trim_model(aunits=None, urdd3=urdd3_in_s2)
            model_no_aunits.write_bdf(bdf_in)
            scaled_no_aunits = scale_by_terms(
                str(bdf_in), terms=['L', 'V', 'P'], scales=[0.1, 1.0, 1.0],
                log=log, debug=False)
            trim = scaled_no_aunits.trims[1]
            ux_map = dict(zip(trim.labels, trim.uxs))
            assert 'AUNITS' not in scaled_no_aunits.params
            assert np.isclose(ux_map['URDD3'], urdd3_in_s2), ux_map
            assert np.isclose(ux_map['PITCH'], 0.05), ux_map
            assert np.isclose(ux_map['URDD5'], 10.0), ux_map

        # 2. convert (unit conversion: in-lbm-s -> m-kg-s, xyz_scale=0.0254, time_scale=1.0)
        # 2a. With PARAM,AUNITS: URDD3 stays in Gs, AUNITS converts from 1/(in/s^2) to 1/(m/s^2)
        model_conv = _make_trim_model(aunits=1.0 / 386.088, urdd3=2.5)
        convert(model_conv, units_to=['m', 'kg', 's'], units=['in', 'lbm', 's'])
        trim = model_conv.trims[1]
        ux_map = dict(zip(trim.labels, trim.uxs))
        assert np.isclose(ux_map['URDD3'], 2.5), ux_map
        aunits_expected = (1.0 / 386.088) / 0.0254  # ~ 1 / 9.80665
        assert np.isclose(model_conv.params['AUNITS'].values[0], aunits_expected), model_conv.params['AUNITS']
        assert np.isclose(ux_map['PITCH'], 0.05), ux_map

        # 2b. Without PARAM,AUNITS: URDD3 converts from in/s^2 to m/s^2 (same Gs)
        urdd3_in_s2 = 2.5 * 386.088
        model_conv_no_aunits = _make_trim_model(aunits=None, urdd3=urdd3_in_s2)
        convert(model_conv_no_aunits, units_to=['m', 'kg', 's'], units=['in', 'lbm', 's'])
        trim = model_conv_no_aunits.trims[1]
        ux_map = dict(zip(trim.labels, trim.uxs))
        assert 'AUNITS' not in model_conv_no_aunits.params
        assert np.isclose(ux_map['URDD3'], urdd3_in_s2 * 0.0254), ux_map

        # 2c. With PARAM,AUNITS=1.0: treated same as absent, URDD3 converts from in/s^2 to m/s^2
        model_conv_aunits1 = _make_trim_model(aunits=1.0, urdd3=urdd3_in_s2)
        convert(model_conv_aunits1, units_to=['m', 'kg', 's'], units=['in', 'lbm', 's'])
        trim = model_conv_aunits1.trims[1]
        ux_map = dict(zip(trim.labels, trim.uxs))
        assert np.isclose(model_conv_aunits1.params['AUNITS'].values[0], 1.0)
        assert np.isclose(ux_map['URDD3'], urdd3_in_s2 * 0.0254), ux_map


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
