import unittest
import os
import tempfile
from copy import deepcopy
from pathlib import Path

import numpy as np
from cpylog import SimpleLogger
try:
    from cpylog import capture_log
except ImportError:
    # cpylog < 1.6.1; SimpleLogger has no _stream (it prints to stdout),
    # so capture through log_func, as cpylog.capture_log does
    def capture_log(level: str = 'info') -> tuple[SimpleLogger, list[str]]:
        """logger whose messages are appended to the returned list"""
        msgs: list[str] = []

        def _log_func(typ: str, filename: str, lineno: int, msg: str) -> None:
            msgs.append(msg)

        log = SimpleLogger(level=level, log_func=_log_func)
        return log, msgs

import pyNastran
#from pyNastran.bdf.bdf import BDF
#from pyNastran.op2.op2 import FatalError
#from pyNastran.op2.op2_interface.op2_common import get_scode_word
from pyNastran.op2.op2_geom import read_op2_geom, OP2Geom
from pyNastran.op2.op2 import OP2, read_op2
from pyNastran.op2.tables.lama_eigenvalues.lama_objects import RealEigenvalues
from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter
from pyNastran.op2.writer.contact_writer import CONTACT_MAP
from pyNastran.op2.writer.dit_writer import DIT_MAP
from pyNastran.op2.writer.dynamic_writer import DYNAMIC_MAP
from pyNastran.op2.writer.edom_writer import EDOM_MAP
from pyNastran.op2.writer.edt_writer import EDT_MAP
from pyNastran.op2.writer.ept_writer import EPT_MAP
from pyNastran.op2.writer.geom2_writer import GEOM2_MAP
from pyNastran.op2.writer.geom3_writer import LOAD_MAP
from pyNastran.op2.writer.geom4_writer import GEOM4_MAP
from pyNastran.op2.writer.mpt_writer import MATERIAL_MAP
from pyNastran.op2.writer.skipped_cards import SKIPPED_CARDS
from pyNastran.f06.errors import FatalError
from pyNastran.utils.scipy_sparse_utils import IS_SCIPY
if IS_SCIPY:
    import scipy.sparse

#from pyNastran.op2.test.test_op2 import run_op2
#from pyNastran.op2.writer.op2_writer import OP2Writer
try:
    import tables
    IS_PYTABLES = True
except ImportError:
    IS_PYTABLES = False

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'
PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = Path(os.path.abspath(PKG_PATH / '..' / 'models'))


def _cards_to_str(cards_dict: dict) -> str:
    """sorted, writeable string of a {key: card | list[card]} model dict"""
    lines = []
    for unused_key, cards in sorted(cards_dict.items()):
        if not isinstance(cards, list):
            cards = [cards]
        lines.extend(sorted(str(card) for card in cards))
    return ''.join(lines)


class TestOP2Writer(unittest.TestCase):
    def test_write_solid_bending1(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'solid_bending'
        op2_filename = folder / 'solid_bending.op2'
        op2_filename_debug = folder / 'solid_bending.debug.out'
        op2_filename_out = folder / 'solid_bending_out.op2'
        op2_filename_debug_out = folder / 'solid_bending_out.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            include_results='displacements', log=log)

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        assert op2 == op2b

        # Test writing to an open binary file handle
        with open(op2_filename_out, 'wb') as f_out:
            op2.write_op2(f_out)

    def test_casecc_get_str(self):
        """tests case_writer _get_str helper"""
        from pyNastran.bdf.subcase import Subcase
        from pyNastran.op2.writer.case_writer import _get_str
        subcase = Subcase()
        subcase.params['TITLE'] = ('TEST STATIC RUN', None, 'STRING')
        val = _get_str('TITLE', subcase, nbytes=128)
        self.assertEqual(len(val), 128)
        self.assertTrue(val.startswith(b'TEST STATIC RUN'))
        empty_val = _get_str('NONEXISTENT', subcase, nbytes=8)
        self.assertEqual(empty_val, b' ' * 8)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_static_solid_shell_bar_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2'

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)

        h5_filename = MODEL_PATH / 'sol_101_elements' / 'model_static_solid_shell_bar.h5'
        op2.write_h5(h5_filename, include_geometry=True)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_platepy_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'plate_py' / 'plate_py.op2'

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)

        h5_filename = MODEL_PATH / 'plate_py' / 'model_plate_py.h5'
        op2.write_h5(h5_filename, include_geometry=True)
        # modelv = read_bdf_vectorized(bdf_filename, validate=True, xref=True, punch=False, log=log)
        # modelv.write_h5(h5_filename)
        # modelv2 = BDFv(log=log)
        # op2b = OP2(debug=True, log=log, mode=None)
        # op2b.read_h5(h5_filename)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_buckling_solid_shell_bar_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'buckling_solid_shell_bar.op2'

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)
        #print(op2.get_op2_stats

        h5_filename = MODEL_PATH / 'sol_101_elements' / 'model_buckling_solid_shell_bar.h5'
        op2.write_h5(h5_filename, include_geometry=True)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_transient_solid_shell_bar_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'transient_solid_shell_bar.op2'

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)

        h5_filename = MODEL_PATH / 'sol_101_elements' / 'model_transient_solid_shell_bar.h5'
        op2.write_h5(h5_filename, include_geometry=True)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_static_elements_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'static_elements.op2'
        h5_filename = MODEL_PATH / 'elements' / 'static_elements.h5'
        h5_model = OP2(debug=True, log=log, mode=None)
        h5_model.read_h5(h5_filename)

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)
        # print(op2.get_op2_stats())

        h5_filename_out = MODEL_PATH / 'elements' / 'model_static_elements.h5'
        op2.write_h5(h5_filename_out, include_geometry=True)

        # h5_model2 = OP2(debug=True, log=log, mode=None)
        # h5_model2.read_h5(h5_filename_out)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_modes_elements_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'modes_elements.op2'
        h5_filename = MODEL_PATH / 'elements' / 'modes_elements.h5'
        h5_model = OP2(debug=True, log=log, mode=None)
        h5_model.read_h5(h5_filename)

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)
        # print(op2.get_op2_stats())

        h5_filename_out = MODEL_PATH / 'elements' / 'model_modes_elements.h5'
        # op2.op2_results.stress.cbar_stress = {}
        # op2.op2_results.strain.cbar_strain = {}
        op2.write_h5(h5_filename_out, include_geometry=True)

        # h5_model2 = OP2(debug=True, log=log, mode=None)
        # h5_model2.read_h5(h5_filename_out)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_freq_elements2_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'freq_elements2.op2'

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)
        # print(op2.get_op2_stats())

        h5_filename_out = MODEL_PATH / 'elements' / 'model_freq_elements2.h5'
        op2.write_h5(h5_filename_out, include_geometry=True)

        h5_model2 = OP2(debug=True, log=log, mode=None)
        h5_model2.read_h5(h5_filename_out)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_time_elements_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'time_elements.op2'
        h5_filename = MODEL_PATH / 'elements' / 'time_elements.h5'
        h5_model = OP2(debug=True, log=log, mode=None)
        h5_model.read_h5(h5_filename)

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)
        # print(op2.get_op2_stats())

        h5_filename_out = MODEL_PATH / 'elements' / 'model_time_elements.h5'
        op2.write_h5(h5_filename_out, include_geometry=True)

        # h5_model2 = OP2(debug=True, log=log, mode=None)
        # h5_model2.read_h5(h5_filename_out)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_time_thermal_elements_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.op2'

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)
        # print(op2.get_op2_stats())

        h5_filename_out = MODEL_PATH / 'elements' / 'model_time_thermal_elements.h5'
        op2.write_h5(h5_filename_out, include_geometry=True)

        # h5_model2 = OP2(debug=True, log=log, mode=None)
        # h5_model2.read_h5(h5_filename_out)

    @unittest.skipIf(not IS_PYTABLES, 'no hdf5')
    def test_modes_complex_elements_h5_op2(self):
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.op2'
        h5_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.h5'

        h5_results = OP2(debug=True, log=log, mode=None)
        h5_results.read_h5(h5_filename)

        op2 = OP2(debug=True, log=log, mode=None)
        op2.read_op2(op2_filename)
        # print(op2.get_op2_stats())

        h5_filename_out = MODEL_PATH / 'elements' / 'model_modes_complex_elements.h5'
        op2.write_h5(h5_filename_out, include_geometry=True)

        h5_model2 = OP2(debug=True, log=log, mode=None)
        h5_model2.read_h5(h5_filename_out)

    def test_write_solid_bending2(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'solid_bending'
        op2_filename = folder / 'solid_bending.op2'
        op2_filename_debug = folder / 'solid_bending.debug.out'
        op2_filename_out = folder / 'solid_bending_out.op2'
        op2_filename_debug_out = folder / 'solid_bending_out.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        op2 = OP2(debug=True, log=log, debug_file=op2_filename_debug, mode=None)
        op2.read_op2(op2_filename)

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        assert op2 == op2b
        os.remove(op2_filename_debug_out)

    def test_write_materials(self):
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        model = OP2Geom(log=log)
        folder = MODEL_PATH / 'solid_bending'
        op2_filename = folder / 'solid_bending.op2'
        model = read_op2_geom(
            op2_filename, # debug_file=op2_filename_debug,
            include_results='displacements', log=log)

        op2_flags = {
            'MAT10': {'include_alpha': True},  # default False
            'RBAR': {'include_tref': True},
        }
        mid = 10
        bulk = 11.
        rho = 12.
        c = 13.
        model.add_mat10(mid, bulk, rho, c, ge=14.0)
        model.add_matt9(1, 2)
        eid = 5
        ga = 1
        gb = 2
        cna = '3'
        cnb = '4'
        cma = ''
        cmb = ''
        model.add_rbar(eid, [ga, gb], cna, cnb, cma, cmb, alpha=2.0)
        cma = '1'
        cmb = '2'
        model.add_rrod(eid+1, [ga, gb], cna, cnb, cma, cmb)

        op2_filename_out = folder / 'materials.op2'
        model.write_op2(op2_filename_out, op2_flags=op2_flags,
                        nastran_format='msc')

        new_model = read_op2_geom(op2_filename_out, validate=False, log=log)
        op2_filename_out.unlink()

    def test_write_dynamic_edom_cards(self):
        """
        Round trips the DYNAMIC and EDOM cards through write_op2/read_op2_geom.

        Tests
        -----
        - every card is written and read back
        - str(card) matches before/after (8-field BDF format)

        Tolerances
        ----------
        Exact string match; the values are chosen to be exact in float32.
        Fields with no OP2 slot (see skipped_cards.PARTIALLY_WRITTEN_CARDS)
        are left at their defaults.
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'solid_bending'
        model = read_op2_geom(folder / 'solid_bending.op2',
                              include_results='displacements', log=log)
        # DYNAMIC
        model.add_darea(10, [1, 2], [3, 4], [1.5, 2.5])
        model.add_dload(5, 1.5, [1.5, 2.5], [10, 11])
        model.add_tload1(10, 10, 3, delay=0.5, Type='LOAD')
        model.add_tload1(11, 10, 3, delay=7, Type='DISP')
        model.add_tload2(12, 10, delay=2, Type='VELO', T1=0.25, T2=1.5,
                         frequency=3.5, phase=4.5, c=5.5, b=6.5)
        model.add_rload2(13, 10, delay=0.5, dphase=2, tb=3, tp=1.5, Type='LOAD')
        model.add_acsrce(14, 10, 1.25, 3.5, delay=0.5, dphase=2, power=3)
        model.add_randt1(15, 5, 0.5, 1.5)
        model.add_eigb(20, 'INV', 0.5, 1.5, 2, 3, 4, 'MAX', None, None)
        model.add_eigc(21, 'HESS', 1e-6, 10)
        model.add_eigc(22, 'INV', 0.125, 4, norm='MAX',
                       alphaAjs=[0.5], omegaAjs=[1.5], alphaBjs=[2.5], omegaBjs=[3.5],
                       LJs=[1.25], NEJs=[3], NDJs=[2])
        model.add_eigp(23, 1.5, 2.5, 3, 4.5, 5.5, 6)
        model.add_eigr(24, 'AHOU', 1.5, 100., 5, 10, norm='MASS')
        model.add_freq(30, [1.5, 2.5])
        model.add_freq2(31, 1.5, 10., 5)
        model.add_freq3(32, 1.5, 10., 'LOG', 4, 1.5)
        model.add_freq4(33, 1.5, 10., 0.125, 3)
        model.add_freq5(34, [0.5, 1.5], 1.5, 10.)
        model.add_tf(40, 1, 2, 1.5, 2.5, 3.5, [3, 4], [1, 2],
                     [[1.5, 2.5, 3.5], [4.5, 5.5, 6.5]])
        model.add_tic(41, [1, 2], [1, 3], u0=[1.5, 2.5], v0=[3.5, 4.5])
        model.add_tstep(42, [10, 20], [0.125, 0.25], [1, 2])
        model.add_tstep(43, [5], [0.5], [1])
        model.add_epoint([100001, 100002])
        model.add_rcross(44, 'DISP', 1, 2, 'STRESS', 3, 4, 5)
        model.add_acplnw(45, 'REAL', 1.5, 2.5, 3, 1, [0.5, 1.5, 2.5], 2, [1., 0., 0.])

        # EDOM
        model.add_dconadd(50, [10, 20])
        model.add_dlink(51, 3, [4, 5], [1.5, 2.5], c0=0.5, cmult=2.5)
        model.add_dvtrel1(52, 'LBL', 9, state='FROZEN', dsv_flag=0, dvid1=10)
        model.add_dmncon(53, 'SYMP', xyz=[0.5, 1.5, 2.5], normal=[1., 0., 0.])
        model.add_dmncon(54, 'SYMC', xyz=[0., 0., 0.], normal=[1., 0., 0.],
                         m=[0., 1., 0.], nsections=4)
        model.add_dmncon(55, 'MAXS', size=2.5)
        model.add_dmncon(56, 'CHBC', off_flag=-1.)
        model.add_doptprm({'DESMAX': 30, 'DELP': 0.5, 'DOBJ2': 0.25, 'DX2': 0.5})

        cards = {
            'darea': model.dareas, 'dload': model.dloads, 'dload_entries': model.dload_entries,
            'methods': model.methods, 'cmethods': model.cMethods,
            'frequencies': model.frequencies, 'tf': model.transfer_functions,
            'tic': model.tics, 'tstep': model.tsteps, 'epoint': model.epoints,
            'rcross': model.rcrosses, 'acplnw': model.acplnw,
            'dlink': model.dlinks, 'dvtrel': model.dvtrels, 'dmncon': model.dmncon,
        }
        expected = {name: _cards_to_str(cards_dict) for name, cards_dict in cards.items()}
        dconadd_expected = str(model.dconstrs[50][0])
        doptprm_expected = model.doptprm.params

        with tempfile.TemporaryDirectory() as dirname:
            op2_filename_out = Path(dirname) / 'dynamic_edom.op2'
            model.write_op2(op2_filename_out, nastran_format='nx')
            model2 = read_op2_geom(op2_filename_out, xref=False, log=log)

        cards2 = {
            'darea': model2.dareas, 'dload': model2.dloads, 'dload_entries': model2.dload_entries,
            'methods': model2.methods, 'cmethods': model2.cMethods,
            'frequencies': model2.frequencies, 'tf': model2.transfer_functions,
            'tic': model2.tics, 'tstep': model2.tsteps, 'epoint': model2.epoints,
            'rcross': model2.rcrosses, 'acplnw': model2.acplnw,
            'dlink': model2.dlinks, 'dvtrel': model2.dvtrels, 'dmncon': model2.dmncon,
        }
        for name, cards_dict in cards2.items():
            actual = _cards_to_str(cards_dict)
            assert actual == expected[name], f'{name}:\nexpected:\n{expected[name]}\nactual:\n{actual}'
        assert str(model2.dconstrs[50][0]) == dconadd_expected, str(model2.dconstrs[50][0])
        for key, value in doptprm_expected.items():
            assert model2.doptprm.params[key] == value, (key, model2.doptprm.params)

    def test_write_mpt_dit_dynamic_64bit(self):
        """
        Round trips the MPT, DIT and DYNAMIC cards at size=4 and size=8
        (NX PARAM,OP2FMT,64 layout).

        Tests
        -----
        - every card is written and read back at both sizes
        - str(card) at size=8 matches size=4 (8-field BDF format)
        - str(card) matches the input for the cards whose blank fields have
          no defaults that the writer fills in (e.g., NLPARM EPSU)
        - TABLED1/TABLEM1/TABLED4 keep their first point and TABLED2/TABLEM2
          their first 2 points (old reader/writer bugs)

        Tolerances
        ----------
        Exact string match; the values are chosen to be exact in float32.
        NLPARM/TSTEPNL floats: rtol=1e-7 (defaults such as FSTRESS=0.2
        aren't exact in float32).
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        # a 32-bit MSC OP2; 64-bit writing is NX only
        model = read_op2_geom(MODEL_PATH / 'aero' / 'bah_plane' / 'bah_plane.op2',
                              xref=False, log=log)
        model.set_as_nx()
        # MPT
        model.add_mat2(20, 1., 2., 3., 4., 5., 6., rho=0.5, a1=1., a2=2., a3=3.,
                       tref=1., ge=0.5, St=1., Sc=2., Ss=3., mcsid=0)
        model.add_mat3(21, 1., 2., 3., 0.25, 0.25, 0.25, rho=1., gzx=4.,
                       ax=1., ath=2., az=3., tref=4., ge=0.5)
        model.add_mat4(22, 1.5, cp=2.5, rho=3.5, H=4.5, mu=5.5, hgen=6.5,
                       ref_enthalpy=7.5, tch=8.5, tdelta=9.5, qlat=10.5)
        model.add_mat5(23, kxx=1., kxy=2., kxz=3., kyy=4., kyz=5., kzz=6., cp=7., rho=8., hgen=9.)
        model.add_mat8(24, 1e7, 2e6, 0.25, 3e6, 4e6, 5e6, rho=0.5, a1=1., a2=2., tref=3.,
                       Xt=1., Xc=2., Yt=3., Yc=4., S=5., ge=0.5, F12=0.25, strn=0.)
        model.add_mat9(25, G11=1., G22=2., G33=3., rho=0.5)
        model.add_mat10(26, 11., 12., 13., ge=14.0)
        model.add_mat11(27, 1., 2., 3., 0.25, 0.25, 0.25, 4., 5., 6., rho=0.5,
                        a1=1., a2=2., a3=3., tref=4., ge=0.5)
        model.add_mats1(1, 'PLASTIC', 1.5, 1, 1, 2.5, 3.5)
        model.add_matt1(1, e_table=1, g_table=2)
        model.add_matt2(20, g11_table=1, rho_table=2)
        model.add_matt3(21, ex_table=1, eth_table=2, ez_table=3,
                        nuth_table=5, nuxz_table=6, rho_table=7,
                        gzx_table=8, ax_table=9, ath_table=10, az_table=11,
                        ge_table=12, nuxth_table=4)
        model.add_matt4(22, k_table=1, cp_table=2, h_table=3, mu_table=4, hgen_table=5)
        model.add_matt5(23, 1, 2, 3, 4, 5, 6, 7, 8)
        model.add_matt8(24, e1_table=1, xt_table=2)
        model.add_matt9(25, g11_table=2)
        model.add_nlparm(100, ninc=5)
        model.add_tstepnl(101, 10, 0.5, 1)
        model.add_radm(300, 0.5, [0.25, 0.75])
        model.add_radm(301, 0.25, [0.5, 1.0])
        # DIT
        x = [0., 1., 2.]
        y = [0., 10., 20.]
        model.add_tabled1(1, x, y)
        model.add_tabled2(2, 0.5, x, y)
        model.add_tabled3(3, 0.5, 1.5, x, y)
        model.add_tabled4(4, 0.5, 1.5, 0., 10., [1., 2., 3.])
        model.add_tablem1(5, x, y)
        model.add_tablem2(6, 0.5, x, y)
        model.add_tablem3(7, 0.5, 1.5, x, y)
        model.add_tablem4(8, 0.5, 1.5, 0., 10., [1., 2., 3.])
        model.add_tabdmp1(9, [0., 100.], [0.25, 0.5])
        model.add_tabrnd1(10, [1., 100.], [0.25, 0.5])
        model.add_tabrndg(11, 1, 1.5, 2.5)
        model.add_tables1(12, [0., 1.], [0., 100.])
        model.add_tablest(13, [0., 100.], [12, 12])
        model.add_gust(400, 401, 1.5, 0.5, 100.)
        # DYNAMIC
        model.add_darea(10, [1, 2], [3, 4], [1.5, 2.5])
        model.add_delay(16, [1], [1], [0.25])
        model.add_dphase(17, [1], [1], [0.5])
        model.add_dload(5, 1.5, [1.5, 2.5], [10, 11])
        model.add_tload1(10, 10, 3, delay=0.5, Type='LOAD')
        model.add_tload1(11, 10, 3, delay=7, Type='DISP', us0=0.5, vs0=1.5)
        model.add_tload2(12, 10, delay=2, Type='VELO', T1=0.25, T2=1.5,
                         frequency=3.5, phase=4.5, c=5.5, b=6.5)
        model.add_rload1(18, 10, delay=0.5, dphase=2, tc=3, td=1.5, Type='LOAD')
        model.add_rload2(13, 10, delay=0.5, dphase=2, tb=3, tp=1.5, Type='LOAD')
        model.add_randps(19, 1, 1, 1.5, 2.5, 10)
        model.add_acsrce(14, 10, 1.25, 3.5, delay=0.5, dphase=2, power=3)
        model.add_randt1(15, 5, 0.5, 1.5)
        model.add_eigb(20, 'INV', 0.5, 1.5, 2, 3, 4, 'MAX', None, None)
        model.add_eigc(21, 'HESS', 1e-6, 10)
        model.add_eigc(22, 'INV', 0.125, 4, norm='MAX',
                       alphaAjs=[0.5], omegaAjs=[1.5], alphaBjs=[2.5], omegaBjs=[3.5],
                       LJs=[1.25], NEJs=[3], NDJs=[2])
        model.add_eigp(23, 1.5, 2.5, 3, 4.5, 5.5, 6)
        model.add_eigr(24, 'AHOU', 1.5, 100., 5, 10, norm='MASS')
        model.add_eigrl(25, v1=1., v2=100., nd=10, maxset=7, shfscl=0.5, norm='MASS')
        model.add_freq(30, [1.5, 2.5])
        model.add_freq1(35, 1.5, 0.5, 10)
        model.add_freq2(31, 1.5, 10., 5)
        model.add_freq3(32, 1.5, 10., 'LOG', 4, 1.5)
        model.add_freq4(33, 1.5, 10., 0.125, 3)
        model.add_freq5(34, [0.5, 1.5], 1.5, 10.)
        model.add_tf(40, 1, 2, 1.5, 2.5, 3.5, [3, 4], [1, 2],
                     [[1.5, 2.5, 3.5], [4.5, 5.5, 6.5]])
        model.add_tic(41, [1, 2], [1, 3], u0=[1.5, 2.5], v0=[3.5, 4.5])
        model.add_tstep(42, [10, 20], [0.125, 0.25], [1, 2])
        model.add_epoint([100001, 100002])
        model.add_rcross(44, 'DISP', 1, 2, 'STRESS', 3, 4, 5)
        model.add_acplnw(45, 'REAL', 1.5, 2.5, 3, 1, [0.5, 1.5, 2.5], 2, [1., 0., 0.])

        def get_cards(modeli: OP2Geom) -> dict[str, str]:
            cards = {
                'materials': modeli.materials, 'thermal_materials': modeli.thermal_materials,
                'MATS1': modeli.MATS1, 'MATT1': modeli.MATT1, 'MATT2': modeli.MATT2,
                'MATT3': modeli.MATT3,
                'MATT4': modeli.MATT4, 'MATT5': modeli.MATT5, 'MATT8': modeli.MATT8,
                'MATT9': modeli.MATT9, 'nlparms': modeli.nlparms,
                'tstepnls': modeli.tstepnls, 'bcs': modeli.bcs,
                'tables': modeli.tables, 'tables_d': modeli.tables_d,
                'tables_m': modeli.tables_m, 'tables_sdamping': modeli.tables_sdamping,
                'random_tables': modeli.random_tables, 'gusts': modeli.gusts,
                'darea': modeli.dareas, 'delays': modeli.delays, 'dphases': modeli.dphases,
                'dload': modeli.dloads, 'dload_entries': modeli.dload_entries,
                'methods': modeli.methods, 'cmethods': modeli.cMethods,
                'frequencies': modeli.frequencies, 'tf': modeli.transfer_functions,
                'tic': modeli.tics, 'tstep': modeli.tsteps, 'epoint': modeli.epoints,
                'rcross': modeli.rcrosses, 'acplnw': modeli.acplnw,
            }
            return {name: _cards_to_str(cards_dict) for name, cards_dict in cards.items()}

        expected = get_cards(model)
        # only GEOM1, MPT, DIT and DYNAMIC are written
        skips = ['GEOM2', 'GEOM3', 'GEOM4', 'EPT', 'EDT', 'EDOM']
        op2_flags = {'MAT10': {'include_alpha': True}}
        actuals = {}
        with tempfile.TemporaryDirectory() as dirname:
            for size in [4, 8]:
                op2_filename_out = Path(dirname) / f'mpt_dit_dynamic_{size}.op2'
                try:
                    model.write_op2(op2_filename_out, size=size, skips=skips,
                                    op2_flags=op2_flags, nastran_format='nx')
                except AssertionError as error:
                    # no result tables are written; the file is complete
                    assert str(error) == '([], 0)', str(error)
                model2 = read_op2_geom(op2_filename_out, xref=False, log=log)
                actuals[size] = get_cards(model2)
                nlparm_fields = model2.nlparms[100].raw_fields()
                tstepnl_fields = model2.tstepnls[101].raw_fields()
                # the NLPARM/TSTEPNL defaults (e.g., FSTRESS=0.2) aren't exact in float32
                for card, fields in [(model.nlparms[100], nlparm_fields),
                                     (model.tstepnls[101], tstepnl_fields)]:
                    for value_a, value_b in zip(card.raw_fields(), fields):
                        if isinstance(value_a, float) and isinstance(value_b, float):
                            assert np.isclose(value_a, value_b, rtol=1e-7), (size, card.raw_fields(), fields)

        for name, actual8 in actuals[8].items():
            if name in {'nlparms', 'tstepnls'}:
                continue
            assert actual8 == actuals[4][name], f'{name}:\nsize=4:\n{actuals[4][name]}\nsize=8:\n{actual8}'

        # the writer fills in blank NLPARM/TSTEPNL/EIGRL/MAT10 defaults
        for name in ['MATS1', 'MATT1', 'MATT2', 'MATT3', 'MATT4', 'MATT5', 'MATT8', 'MATT9',
                     'thermal_materials', 'bcs', 'tables', 'tables_d', 'tables_m',
                     'tables_sdamping', 'random_tables', 'gusts', 'darea', 'delays',
                     'dphases', 'dload', 'dload_entries', 'cmethods', 'frequencies',
                     'tf', 'tic', 'tstep', 'epoint', 'rcross', 'acplnw']:
            actual = actuals[8][name]
            assert actual == expected[name], f'{name}:\nexpected:\n{expected[name]}\nactual:\n{actual}'

    def test_skipped_cards(self):
        """
        Checks that the cards listed in skipped_cards.SKIPPED_CARDS have no writer.

        Tests
        -----
        - no skipped card is in the writer map for its table
        - every table in SKIPPED_CARDS is a known table
        """
        writer_maps = {
            'GEOM2': GEOM2_MAP, 'GEOM3': LOAD_MAP, 'GEOM4': GEOM4_MAP,
            'EPT': EPT_MAP, 'MPT': MATERIAL_MAP, 'DIT': DIT_MAP,
            'DYNAMIC': DYNAMIC_MAP, 'EDT': EDT_MAP, 'EDOM': EDOM_MAP, 'CONTACT': CONTACT_MAP,
        }
        assert set(SKIPPED_CARDS) == set(writer_maps), sorted(set(SKIPPED_CARDS) ^ set(writer_maps))
        for table, skipped in SKIPPED_CARDS.items():
            written = set(skipped) & set(writer_maps[table])
            assert not written, f'{table}: {sorted(written)} have a writer; remove them from SKIPPED_CARDS'

    def _test_write_solid_shell_bar_static_basic(self):  # pragma: no cover
        """tests basic op2 writing"""
        # log = SimpleLogger(level='warning', encoding='utf-8')
        log = SimpleLogger(level='info', encoding='utf-8')
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'static_solid_shell_bar.op2'
        op2_filename_debug = folder / 'static_solid_shell_bar.debug.out'

        exclude_results = [
            #'bgpdt', 'eqexin',
            #'displacements', 'spc_forces', 'mpc_forces', 'load_vectors',
            #'grid_point_forces',
            #'*crod_force',
            #'*cbar_force', '*cbeam_force',
            #'*ctria3_force', # problematic
            #'*cquad4_force', # problematic
            #'stress*', 'strain*',
        ]
        log = SimpleLogger(level='debug', encoding='utf-8')
        model = OP2(log=log, debug_file=op2_filename_debug)
        model.include_exclude_results(exclude_results=exclude_results)
        model.read_op2(op2_filename)
        # model = read_op2(op2_filename, # debug_file=op2_filename_debug,
        #                  exclude_results=exclude_results,
        #                  log=log)
        # print(model.get_op2_stats())

        op2_filename_out = folder / 'static_solid_shell_bar_out.op2'
        model.write_op2(op2_filename_out) #, is_mag_phase=False)

        op2_filename_debug_out = folder / 'static_solid_shell_bar_out.debug.out'
        op2b = OP2(debug_file=op2_filename_debug_out)
        op2b.read_op2(op2_filename_out)
        assert model == op2b
        os.remove(op2_filename_debug_out)

    def test_write_solid_shell_bar_static1(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'static_solid_shell_bar.op2'
        op2_filename_debug = folder / 'static_solid_shell_bar.debug.out'
        op2_filename_out = folder / 'static_solid_shell_bar_out.op2'
        op2_filename_debug_out = folder / 'static_solid_shell_bar_out.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug, log=log)

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        # unused_op2b = read_op2(op2_filename_out, debug_file=op2_filename_debug_out)
        unused_op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        os.remove(op2_filename_debug_out)

    def test_write_solid_shell_bar_static2(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'static_solid_shell_bar.op2'
        op2_filename_debug = folder / 'static_solid_shell_bar.debug.out'
        op2_filename_out = folder / 'static_solid_shell_bar_out.op2'
        op2_filename_debug_out = folder / 'static_solid_shell_bar_out.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug, log=log)

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_write_solid_shell_bar_static_64bit(self):
        """64-bit (size=8) OP2 writing of results (read_op2: no geometry).

        Tested:
         - the file is 64-bit (first marker is [8, 3, 8])
         - all 30 result tables (displacement, SPC/MPC/load, grid point forces,
           rod/bar/beam/plate/bilinear-quad forces, solid/rod/bar/beam/plate/
           composite stress & strain) read back as float64
         - ids, element names, title/subtitle/label: exact
         - data: exact (float32 -> float64) except the solid principal
           stresses/strains, which the writer/reader recompute in float64;
           atol = 1e-6 * max(abs(data))
         - float64 data isn't downcast: float64 displacements (that float32
           can't hold) are exact at size=8 and float32 at size=4
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2'
        op2 = read_op2(op2_filename, log=log)
        with tempfile.TemporaryDirectory() as dirname:
            op2_filename_out = Path(dirname) / 'static_solid_shell_bar_64.op2'
            op2.write_op2(op2_filename_out, size=8)
            with open(op2_filename_out, 'rb') as op2_file:
                assert np.frombuffer(op2_file.read(16), dtype='<i4')[[0, 1, 3]].tolist() == [8, 3, 8]
            op2b = read_op2(op2_filename_out, log=log)

        nresults = 0
        for table_type in op2.get_table_types():
            results_a = op2.get_result(table_type)
            if table_type == 'params' or not isinstance(results_a, dict) or not results_a:
                # PARAMs aren't results
                continue
            results_b = op2b.get_result(table_type)
            for key, res_a in results_a.items():
                res_b = results_b[key]
                assert res_b.data.dtype == np.float64, (table_type, res_b.data.dtype)
                is_solid = res_a.class_name.startswith(('RealSolidStress', 'RealSolidStrain'))
                atol = 1e-6 * np.abs(res_a.data).max() if is_solid else 0.
                np.testing.assert_allclose(res_b.data, res_a.data, rtol=0., atol=atol,
                                           err_msg=table_type)
                for name in ('element_node', 'element_layer', 'element',
                             'node_gridtype', 'node_element', 'element_names'):
                    if hasattr(res_a, name):
                        np.testing.assert_array_equal(getattr(res_a, name), getattr(res_b, name),
                                                      err_msg=f'{table_type}.{name}')
                assert (res_a.title, res_a.subtitle, res_a.label) == (
                    res_b.title, res_b.subtitle, res_b.label), table_type
                nresults += 1
        assert nresults == 30, nresults

        # mixed precision: float64 displacements, float32 stresses
        disp = op2.displacements[1]
        disp.data = disp.data.astype('float64') * (1. + 1e-12)
        with tempfile.TemporaryDirectory() as dirname:
            for size, dtype in [(4, np.float32), (8, np.float64)]:
                op2_filename_out = Path(dirname) / f'static_solid_shell_bar_{size}.op2'
                op2.write_op2(op2_filename_out, size=size)
                op2c = read_op2(op2_filename_out, log=log)
                disp_c = op2c.displacements[1].data
                assert disp_c.dtype == dtype, (size, disp_c.dtype)
                np.testing.assert_array_equal(disp_c, disp.data.astype(dtype), err_msg=f'size={size}')

    def test_write_examples_64bit(self):
        """64-bit (size=8) OP2 writing of geometry, PARAMs and results.

        Each NX example is read with read_op2_geom, written at size=8,
        and read back.

        Tested:
         - the file is 64-bit (first marker is [8, 3, 8])
         - every geometry card: same raw fields (ints/strings exact,
           floats to rtol=1e-5; see test_geom_op2fmt64._fields_equal)
         - PARAMs: same values
         - results: assert_op2_equal (float32 -> float64 is exact)

        Models: the NX solid_shell_bar examples (static/freq/transient) and
        the NX element examples (statics, modes, complex frequency,
        transient, thermal SORT2, grid point forces), plus one example per
        64-bit writer/reader fix (see the comments in ``filenames``).

        Not compared: DTI (EXTSEOUT TUG1/TES1 data blocks aren't written)
        and op2.matrices (not written).
        """
        filenames = [
            MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2',
            MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar_xyz.op2',
            MODEL_PATH / 'sol_101_elements' / 'freq_solid_shell_bar.op2',
            MODEL_PATH / 'sol_101_elements' / 'transient_solid_shell_bar.op2',
            MODEL_PATH / 'elements' / 'static_elements.op2',
            MODEL_PATH / 'elements' / 'modes_elements.op2',
            MODEL_PATH / 'elements' / 'freq_elements2.op2',
            MODEL_PATH / 'elements' / 'loadstep_elements.op2',
            MODEL_PATH / 'elements' / 'time_mass_gpforce_nx.op2',
            MODEL_PATH / 'elements' / 'time_thermal_elements_sort2_nx.op2',
            # geometry: AECOMPL
            MODEL_PATH / 'aero' / 'freedlm' / 'freedlm.op2',
            # geometry: FEEDGE (not written; skipped in the compare)
            MODEL_PATH / 'other' / 'cc508a.op2',
            # geometry: MATT11
            MODEL_PATH / 'other' / 'dmg401ns.op2',
            # geometry: POINT, SEBULK, SEMPLN
            MODEL_PATH / 'other' / 'see101nd.op2',
            # geometry: SESET, SEELT; GRID ids > 2^31 (64-bit only)
            MODEL_PATH / 'other' / 'sdr11se_s2dclg.op2',
            # 2-float PARAMs (ZUZRC*); no result tables (EXTSEOUT)
            MODEL_PATH / 'other' / 'extse04c_cnv2_0.op2',
            # matrices only (not written)
            MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar_kelm.op2',
            # Campbell data (not written)
            MODEL_PATH / 'nx' / 'rotor' / 'rotor049.op2',
            # composite solid stress (64-bit reader)
            MODEL_PATH / 'nx' / 'composite_solids' / 'test_nx_corner.op2',
            # SORT2 static solid stress/strain (OES2/OSTR2)
            MODEL_PATH / 'other' / 'cqrcc128a.op2',
            # CTRIAX6 complex stress
            MODEL_PATH / 'other' / 'dbxdra2.op2',
            # CPLSTN3/4/6/8 stress/strain; PPLANE
            MODEL_PATH / 'other' / 'conedg01e.op2',
            # CBEND force/stress, CTRIAX6 real stress, failure indices, SPCOFF1,
            # ADAPTIVITY INDEX subtitle
            MODEL_PATH / 'other' / 'cqra00366.op2',
            # failure indices (CQUAD8/CQUADR/CTRIA6/CTRIAR); SORT2 OEF2
            MODEL_PATH / 'other' / 'trncomp12.op2',
            # CBEND strain; 'XXXXXXXX' revision on an NX model
            MODEL_PATH / 'other' / 'randvar2.op2',
            # SORT2 transient solid stress (OES2) next to SORT1 (OES1)
            MODEL_PATH / 'other' / 'tr1091x.op2',
            # random CBEAM stress
            MODEL_PATH / 'bugs' / 'random_cbeam_example' / 'cbeam_example.op2',
            # complex strain energy; SORT2 random force (OEFPSD2/OEFCRM2)
            MODEL_PATH / 'random' / 'rms_tri_oesrmx1.op2',
            # NX peak tables (OUGPK1/OEFPK1); SORT2 PSD (OUGPSD2/OEFPSD2)
            MODEL_PATH / 'satk' / 'pn_mwe_s-response_dynamics_1-random_base_excitation_1.op2',
        ]
        self._check_write_64bit(filenames, skip_cards={'DTI', 'FEEDGE'})

    def _check_write_64bit(self, filenames: list[Path],
                           skip_cards: set[str] | None=None) -> None:
        """writes each OP2 at size=8, reads it back and compares (see test_write_examples_64bit)
        
        Tested: geometry raw_fields and PARAMs (exact), every keyed result
        is present after the round trip, and assert_op2_equal
        """
        from pyNastran.op2.tables.geom.test.test_geom_op2fmt64 import (
            _get_cards, _fields_equal, _sort_key)
        skip_cards = set() if skip_cards is None else skip_cards
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        with tempfile.TemporaryDirectory() as dirname:
            for op2_filename in filenames:
                with self.subTest(op2_filename.name):
                    model = OP2Geom(debug=False, log=log)
                    model.stop_on_op2_missed_table = True
                    model.read_op2(op2_filename, build_dataframe=False)
                    assert model.is_nx, op2_filename
                    op2_filename_out = Path(dirname) / op2_filename.name
                    model.write_op2(op2_filename_out, size=8)
                    with open(op2_filename_out, 'rb') as op2_file:
                        markers = np.frombuffer(op2_file.read(16), dtype='<i4')[[0, 1, 3]]
                    assert markers.tolist() == [8, 3, 8], markers
                    model2 = OP2Geom(debug=False, log=log)
                    model2.stop_on_op2_missed_table = True
                    model2.read_op2(op2_filename_out, build_dataframe=False)

                    cards = _get_cards(model)
                    cards2 = _get_cards(model2)
                    assert len(cards) > 0, op2_filename
                    for card_type, objs in cards.items():
                        if card_type in skip_cards:
                            continue
                        objs2 = cards2.get(card_type, [])
                        assert len(objs) == len(objs2), (card_type, len(objs), len(objs2))
                        for obj, obj2 in zip(sorted(objs, key=_sort_key),
                                             sorted(objs2, key=_sort_key)):
                            assert _fields_equal(obj.raw_fields(), obj2.raw_fields()), (
                                obj.raw_fields(), obj2.raw_fields())

                    assert list(model.params) == list(model2.params)
                    for name, param in model.params.items():
                        assert param.values == model2.params[name].values, name
                    # every keyed result (e.g., force.cbeam_force[key]) is written;
                    # assert_op2_equal doesn't catch a dropped result
                    # (matrices and CDDATA are not written; they're indented/cddata lines)
                    results = [line for line in model.get_op2_stats(short=True).splitlines()
                               if '[' in line and not line.startswith((' ', 'cddata'))]
                    results2 = model2.get_op2_stats(short=True).splitlines()
                    missing = [line for line in results if line not in results2]
                    assert len(missing) == 0, missing
                    model.assert_op2_equal(model2, skip_results=['params'],
                                           stop_on_failure=True, debug=False)

    def test_write_plotel3_plotel4(self):
        """PLOTEL3/PLOTEL4 OP2 writing (GEOM2) at size=4 and 8.

        Tested: the PLOTEL/PLOTEL3/PLOTEL4 node ids are the same after a
        write/read round trip (exact).
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2'
        model = read_op2_geom(op2_filename, xref=False, log=log)
        nids = sorted(model.nodes)[:4]
        model.add_plotel(900001, nids[:2])
        model.add_plotel3(900002, nids[:3])
        model.add_plotel4(900003, nids)
        with tempfile.TemporaryDirectory() as dirname:
            for size in (4, 8):
                op2_filename_out = Path(dirname) / f'plotel_{size}.op2'
                model.write_op2(op2_filename_out, size=size)
                model2 = read_op2_geom(op2_filename_out, xref=False, log=log)
                for eid, plotel in model.plotels.items():
                    plotel2 = model2.plotels[eid]
                    assert plotel.type == plotel2.type, (size, plotel.type, plotel2.type)
                    assert plotel.node_ids == plotel2.node_ids, (size, plotel, plotel2)

    def test_write_modal(self):
        """
        tests basic op2 writing
         - this test has issues with grid_point_forces and cquad4_force
         - FEMAP does not...
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        # log = SimpleLogger(level='debug', encoding='utf-8')
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'mode_solid_shell_bar.op2'
        op2_filename_debug = folder / 'mode_solid_shell_bar.debug.out'
        op2_filename_out = folder / 'mode_solid_shell_bar_out.op2'
        op2_filename_debug_out = folder / 'mode_solid_shell_bar_out.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        exclude_results = []
        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            exclude_results=exclude_results,
                            log=log, )
        # print(op2.get_op2_stats())

        op2.write_op2(op2_filename_out) #is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_write_real_eigenvalues_lama(self):
        """
        Tests that the real eigenvalue table (LAMA) survives an op2 round trip.

        Previously, OP2.write_op2 skipped LAMA ('skipping table=LAMA'), so a
        re-written SOL 103 op2 had no eigenvalues.

        Tests
        -----
         - beam_modes_m1.op2 (MSC) and modes_elements.op2 (NX):
           the eigenvalue object read from the op2 has a bytes
           table_name (b'LAMA') and no isubcase
         - a second, synthetic eigenvalue table with a different title
           and isubcase=2 (multiple LAMA tables)
         - the 'skipping table=LAMA' warning is not logged

        Tolerances
        ----------
         - exact (np.array_equal): mode, extraction_order, eigenvalues,
           radians, cycles, generalized_mass, generalized_stiffness;
           everything is float32 on both sides
        """
        names = ['mode', 'extraction_order', 'eigenvalues', 'radians',
                 'cycles', 'generalized_mass', 'generalized_stiffness']
        op2_filenames = [
            MODEL_PATH / 'beam_modes' / 'beam_modes_m1.op2',
            MODEL_PATH / 'elements' / 'modes_elements.op2',  # NX
        ]
        with tempfile.TemporaryDirectory() as tmp_dir:
            for op2_filename in op2_filenames:
                log, msgs = capture_log(level='warning')
                op2 = read_op2(op2_filename, log=log,
                               include_results=['eigenvectors', 'eigenvalues'])
                assert len(op2.eigenvalues) == 1, op2.eigenvalues
                title, eig = next(iter(op2.eigenvalues.items()))
                assert isinstance(eig, RealEigenvalues), eig
                assert eig.table_name == b'LAMA', eig.table_name

                # a second LAMA table with a set subcase id
                eig2 = deepcopy(eig)
                eig2.title = 'SECOND TITLE'
                eig2.isubcase = 2
                eig2.eigenvalues *= 2.
                op2.eigenvalues[eig2.title] = eig2

                op2_filename_out = Path(tmp_dir) / f'tmp_{op2_filename.stem}_lama.op2'
                op2.write_op2(op2_filename_out)
                assert not any('skipping table=LAMA' in msg for msg in msgs), msgs

                op2b = read_op2(op2_filename_out, log=log)
                assert set(op2b.eigenvalues) == {title, eig2.title}, list(op2b.eigenvalues)
                for key, eig_expected in op2.eigenvalues.items():
                    eig_actual = op2b.eigenvalues[key]
                    assert isinstance(eig_actual, RealEigenvalues), eig_actual
                    for name in names:
                        expected = getattr(eig_expected, name)
                        actual = getattr(eig_actual, name)
                        assert np.array_equal(expected, actual), (
                            f'{op2_filename.name} {key!r} {name}:\n'
                            f'expected={expected}\nactual={actual}')
                assert len(op2b.eigenvectors) == len(op2.eigenvectors)

    def test_write_transient(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'transient_solid_shell_bar.op2'
        op2_filename_debug = folder / 'transient_solid_shell_bar.debug.out'
        op2_filename_out = folder / 'transient_solid_shell_bar_out.op2'
        op2_filename_debug_out = folder / 'transient_solid_shell_bar_out.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        exclude_results = []
        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug, log=log,
                            exclude_results=exclude_results)

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_write_solid_shell_bar_freq(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'freq_solid_shell_bar.op2'
        op2_filename_debug = folder / 'freq_solid_shell_bar.debug.out'
        op2_filename_out = folder / 'freq_solid_shell_bar_out.op2'
        op2_filename_debug_out = folder / 'freq_solid_shell_bar_out.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug, log=log)

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_write_elements_freq1(self):
        """tests op2 writing of a model with no result tables (geometry/PARAMs only)"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'elements'
        op2_filename = folder / 'freq_elements.op2'

        op2 = read_op2_geom(op2_filename, log=log)
        with tempfile.TemporaryDirectory() as dirname:
            op2_filename_out = Path(dirname) / 'freq_elements_out.op2'
            op2.write_op2(op2_filename_out)
            op2b = read_op2_geom(op2_filename_out, log=log)
        assert sorted(op2b.elements) == sorted(op2.elements)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)

    def test_write_elements_freq2(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'elements'
        op2_filename = folder / 'freq_elements2.op2'
        op2_filename_debug = folder / 'freq_elements2.debug.out'
        op2_filename_out = folder / 'freq_elements_out2.op2'
        op2_filename_debug_out = folder / 'freq_elements_out2.debug.out'

        exclude_results = []
        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            exclude_results=exclude_results, log=log)
        #print(op2.get_op2_stats())
        #from pyNastran.utils import object_stats
        #op2.op2_results.modal_contribution.celas1_stress = {}
        #op2.op2_results.modal_contribution.celas2_stress = {}
        #op2.op2_results.modal_contribution.celas3_stress = {}

        #op2.op2_results.modal_contribution.ctube_stress = {}
        #op2.op2_results.modal_contribution.crod_stress = {}
        #op2.op2_results.modal_contribution.conrod_stress = {}

        #op2.op2_results.modal_contribution.ctria3_stress = {}
        #op2.op2_results.modal_contribution.cquad4_stress = {}
        #op2.op2_results.modal_contribution.ctria6_stress = {}
        #op2.op2_results.modal_contribution.cquad8_stress = {}
        op2.op2_results.modal_contribution.ctriar_composite_stress = {}
        op2.op2_results.modal_contribution.cquadr_composite_stress = {}
        op2.op2_results.modal_contribution.cquad4_composite_stress = {}
        op2.op2_results.modal_contribution.ctria3_composite_stress = {}

        # ------------------------------------------------
        #op2.op2_results.modal_contribution.celas1_strain = {}
        #op2.op2_results.modal_contribution.celas2_strain = {}
        #op2.op2_results.modal_contribution.celas3_strain = {}

        #op2.op2_results.modal_contribution.ctube_strain = {}
        #op2.op2_results.modal_contribution.crod_strain = {}
        #op2.op2_results.modal_contribution.conrod_strain = {}

        #op2.op2_results.modal_contribution.ctria3_strain = {}
        #op2.op2_results.modal_contribution.cquad4_strain = {}
        #op2.op2_results.modal_contribution.ctria6_strain = {}
        #op2.op2_results.modal_contribution.cquad8_strain = {}
        op2.op2_results.modal_contribution.ctriar_composite_strain = {}
        op2.op2_results.modal_contribution.cquadr_composite_strain = {}
        op2.op2_results.modal_contribution.cquad4_composite_strain = {}
        op2.op2_results.modal_contribution.ctria3_composite_strain = {}
        #print(object_stats(op2.op2_results.modal_contribution))
        #aa

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        unused_op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        #op2.assert_op2_equal(op2b,
                             #skip_results=['params', ],
                             #stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_write_elements_freq_random(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'elements'
        op2_filename = folder / 'freq_random_elements.op2'
        op2_filename_debug = folder / 'freq_random_elements.debug.out'
        op2_filename_out = folder / 'freq_random_elements_out.op2'
        op2_filename_debug_out = folder / 'freq_random_elements_out.debug.out'

        exclude_results = [
            'force.ctria6_force', 'force.ctriar_force', 'force.cshear_force',
            'force.cvisc_force', 'stress.cshear_stress', '*strain_energy',
        ]
        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            exclude_results=exclude_results,
                            xref=False, log=log)
        op2.safe_cross_reference()

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out,
                             xref=False, log=log)
        op2b.safe_cross_reference()

        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_write_random_stress_strain(self):
        """Random (PSD/CRM/RMS/NO) tables round trip through write_op2.

        Tested (exact: same float32 words read back):
         - centroidal and center+corner plates (CQUAD4/CTRIA3, CQUAD8/CTRIA6)
           stress/strain PSD/CRM, von Mises RMS/NO (OESXRMS1/OESXNO1)
         - CBAR and CROD random stress/strain (CROD OESPSD1: random flag of SORT1 PSD)
         - SORT2 random forces/OPG/OQG tables (written as SORT1) keep all frequencies
        Strain energy is excluded (not a random table).
        """
        log = SimpleLogger(level='warning', encoding='utf-8')
        op2_filenames = [
            MODEL_PATH / 'elements' / 'modal_random_elements_nx.op2',
            MODEL_PATH / 'random' / 'rms_tri_oesrmx1.op2',
            MODEL_PATH / 'random' / 'random_test_bar_plus_tri.op2',
            MODEL_PATH / 'random' / 'random_bar_rod_nx.op2',  # NX 2412 SORT1 CROD/CBAR
        ]
        class_names = set()
        with tempfile.TemporaryDirectory() as dirname:
            for op2_filename in op2_filenames:
                op2 = read_op2(op2_filename, log=log, build_dataframe=False,
                               exclude_results=['*strain_energy'])
                op2_filename_out = Path(dirname) / 'random_out.op2'
                op2.write_op2(op2_filename_out)
                op2b = read_op2(op2_filename_out, log=log, build_dataframe=False)
                ncompare = 0
                for stat in ('psd', 'crm', 'rms', 'no'):
                    group_a = getattr(op2.op2_results, stat)
                    group_b = getattr(op2b.op2_results, stat)
                    for name, results_a in vars(group_a).items():
                        if not isinstance(results_a, dict) or not results_a:
                            continue
                        # the NX file has tuple keys; the rewritten file has subcase keys
                        results_b = {(key[0] if isinstance(key, tuple) else key): res
                                     for key, res in getattr(group_b, name).items()}
                        for key, res_a in results_a.items():
                            isubcase = key[0] if isinstance(key, tuple) else key
                            msg = f'{op2_filename.name} {stat}.{name} {isubcase}'
                            self.assertIn(isubcase, results_b, msg)
                            res_b = results_b[isubcase]
                            np.testing.assert_array_equal(res_a.data, res_b.data, err_msg=msg)
                            np.testing.assert_array_equal(res_a._times, res_b._times, err_msg=msg)
                            for ids in ('element_node', 'element', 'node_gridtype'):
                                if hasattr(res_a, ids):
                                    np.testing.assert_array_equal(
                                        getattr(res_a, ids), getattr(res_b, ids), err_msg=msg)
                                    break
                            class_names.add(res_a.class_name)
                            ncompare += 1
                assert ncompare > 0, op2_filename
        for class_name in ['RandomPlateStressArray', 'RandomPlateStrainArray',
                           'RandomPlateVMStressArray', 'RandomBarStressArray',
                           'RandomBarStrainArray', 'RandomRodStressArray',
                           'RandomRodStrainArray', 'RealPlateForceArray']:
            self.assertIn(class_name, class_names)

    def test_write_elements_modes_complex(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'elements'
        op2_filename = folder / 'modes_complex_elements.op2'
        op2_filename_debug = folder / 'modes_complex_elements.debug.out'
        op2_filename_out = folder / 'modes_complex_elements_out.op2'
        op2_filename_debug_out = folder / 'modes_complex_elements_out.debug.out'

        exclude_results = [
            'force.ctria6_force', 'force.ctriar_force', 'force.cshear_force',
            'force.cvisc_force', 'stress.cshear_stress',
        ]
        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            exclude_results=exclude_results, log=log)

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_write_elements_time_elements(self):
        """tests basic op2 writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'elements'
        op2_filename = folder / 'time_elements.op2'
        op2_filename_debug = folder / 'time_elements.debug.out'
        op2_filename_out = folder / 'time_elements_out.op2'
        op2_filename_debug_out = folder / 'time_elements_out.debug.out'
        #model = os.path.splitext(op2_filename)[0]

        exclude_results = [
            # 'force.cshear_force',
            'force.cvisc_force',
            'grid_point_forces', '*strain_energy',
        ]
        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            exclude_results=exclude_results, log=log)

        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_thermal_time_elements(self):
        """tests basic op2 thermal writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'elements'
        op2_filename = folder / 'time_thermal_elements.op2'
        op2_filename_debug = folder / 'time_thermal_elements.debug.out'
        op2_filename_out = folder / 'time_thermal_elements_out.op2'
        op2_filename_debug_out = folder / 'time_thermal_elements.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        exclude_results = [
            'thermal_load.chbdye_thermal_load',
            'thermal_load.chexa_thermal_load',
        ]
        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            exclude_results=exclude_results, log=log)
        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    def test_thermal_2(self):
        """tests basic op2 thermal writing"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'other'
        op2_filename = folder / 'hd15306.op2'
        op2_filename_debug = folder / 'hd15306.debug.out'
        op2_filename_out = folder / 'hd15306_out.op2'
        op2_filename_debug_out = folder / 'hd15306_out.debug.out'
        #debug_file = 'solid_bending.debug.out'
        #model = os.path.splitext(op2_filename)[0]
        #debug_file = model + '.debug.out'

        exclude_results = [
            'thermal_load.chbdyg_thermal_load',
            'thermal_load.crod_thermal_load',
            'thermal_load.cquad4_thermal_load',
        ]
        op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            exclude_results=exclude_results, debug=True, log=log)
        str(op2.get_op2_stats(short=True))
        op2.write_op2(op2_filename_out) #, is_mag_phase=False)
        op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out, log=log)
        op2.assert_op2_equal(op2b,
                             skip_results=['params', ],
                             stop_on_failure=True, debug=False)
        os.remove(op2_filename_debug_out)

    # def test_thermal_3(self):
    #     """tests basic op2 thermal writing"""
    #     folder = MODEL_PATH / 'other'
    #     op2_filename = folder / 'ofprand1.op2'
    #     op2_filename_debug = folder / 'ofprand1.debug.out'
    #     op2_filename_out = folder / 'ofprand1_out.op2'
    #     op2_filename_debug_out = folder / 'ofprand1.debug.out'
    #     debug_file = 'solid_bending.debug.out'
    #     model = os.path.splitext(op2_filename)[0]
    #     debug_file = model + '.debug.out'

        #exclude_results = [
            #'thermal_load.chbdyg_thermal_load',
            #'thermal_load.crod_thermal_load',
            #'thermal_load.cquad4_thermal_load',
            #'thermal_load.chbdye_thermal_load',
            #'thermal_load.chexa_thermal_load',
        #]
        #op2 = read_op2_geom(op2_filename, debug_file=op2_filename_debug,
                            #exclude_results=exclude_results,
                            ##include_results='eigenvectors',
                            ##include_results=['crod_stress', 'cbar_stress'],
                            ##include_results=['crod_force', 'cbar_force'],
                            ##include_results='force',
                            ##include_results='stress',
                            #)
        #print(op2.get_op2_stats(short=True))
        #op2.write_op2(op2_filename_out, is_mag_phase=False)
        #op2b = read_op2_geom(op2_filename_out, debug_file=op2_filename_debug_out)
        ##op2b = read_op2(op2_filename_out, debug_file=op2_filename_debug_out)
        #op2.assert_op2_equal(op2b,
                             #skip_results=['params', ],
                             #stop_on_failure=True, debug=False)

class TestOP2StreamWriter(unittest.TestCase):
    def test_stream_writer_round_trip(self):
        """
        Streams static (with geometry) and modal results one subcase at a
        time with OP2StreamWriter, then reads the file back.

        Tests:
         - every result table round-trips (same subcases, allclose
           rtol=1e-6, atol=1e-2; float32 storage, CHEXA stress at ~1e3)
         - LAMA eigenvalues round-trip and are written before the eigenvectors
         - geometry (GRID ids, element ids) round-trips
         - an open file handle is written to but not closed
         - writing after close and geometry after results raise
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        folder = MODEL_PATH / 'sol_101_elements'
        with tempfile.TemporaryDirectory() as tmp_dir:
            for name, include_geometry in [('static_solid_shell_bar', True),
                                           ('mode_solid_shell_bar', False)]:
                src = read_op2_geom(folder / f'{name}.op2', log=log)
                op2_filename_out = Path(tmp_dir) / f'{name}_stream.op2'
                if include_geometry:
                    static_src = src

                # group the results by subcase, as a generator would produce them
                subcase_results = {}
                for title, eigenvalue in src.eigenvalues.items():
                    subcase_results.setdefault(1, []).append(eigenvalue)
                table_types = [table_type for table_type in src.get_table_types()
                               if not table_type.startswith(('responses.', 'trim.'))
                               and table_type not in {'params', 'grid_point_weight',
                                                      'eigenvalues', 'eigenvalues_fluid',
                                                      'gpdt', 'bgpdt', 'eqexin', 'psds',
                                                      'monitor1', 'monitor3', 'cstm'}]
                for table_type in table_types:
                    res_dict = src.get_result(table_type)
                    for isubcase, res in res_dict.items():
                        if hasattr(res, 'table_name_str'):
                            subcase_results.setdefault(isubcase, []).append(res)

                with OP2StreamWriter(op2_filename_out, nastran_format=src._nastran_format,
                                     log=log) as writer:
                    if include_geometry:
                        writer.write_geometry(src)
                    for isubcase, results in sorted(subcase_results.items()):
                        writer.write_results(results)
                    nresults = sum(len(results) for results in subcase_results.values())
                    assert writer.total_case_count == nresults, (writer.total_case_count, nresults)
                    if include_geometry:
                        with self.assertRaises(RuntimeError):
                            writer.write_geometry(src)
                with self.assertRaises(RuntimeError):
                    writer.write(None)

                out = read_op2_geom(op2_filename_out, log=log)
                if include_geometry:
                    assert list(out.nodes) == list(src.nodes)
                    assert sorted(out.elements) == sorted(src.elements)
                if src.eigenvalues:
                    assert writer.table_names[0] == 'LAMA', writer.table_names
                    for title, eigenvalue in src.eigenvalues.items():
                        eigenvalue2 = out.eigenvalues[title]
                        assert np.allclose(eigenvalue.eigenvalues, eigenvalue2.eigenvalues)
                ntables = 0
                for table_type in table_types:
                    res_dict = src.get_result(table_type)
                    res_dict2 = out.get_result(table_type)
                    assert set(res_dict) == set(res_dict2), table_type
                    for key, res in res_dict.items():
                        data2 = res_dict2[key].data
                        # other test modules call np.seterr(all='raise');
                        # rtol*|tiny float32| underflows
                        with np.errstate(under='ignore'):
                            is_close = np.allclose(res.data, data2, rtol=1e-6, atol=1e-2,
                                                   equal_nan=True)
                        assert is_close, table_type
                        ntables += 1
                assert ntables > 0, name

            # an open file handle isn't closed by the writer
            op2_filename_out = Path(tmp_dir) / 'handle_stream.op2'
            with open(op2_filename_out, 'wb') as op2_file:
                with OP2StreamWriter(op2_file, nastran_format='nx', log=log) as writer:
                    writer.write_results(list(static_src.displacements.values()))
                assert not op2_file.closed
            out = read_op2(op2_filename_out, log=log)
            assert np.allclose(out.displacements[1].data, static_src.displacements[1].data)

    @unittest.skipIf(not IS_SCIPY, 'scipy not installed')
    def test_stream_writer_matrix(self):
        """
        Tests OP2StreamWriter.write_matrix.

        Tests:
         - the A, B, ATB, BTA, MYDOF matrices from a Nastran OUTPUT2 file are
           rewritten byte-for-byte (exact)
         - dense/sparse (CSC, CSR, unsorted CSC indices, explicit zeros),
           float32/float64/complex64/complex128/int input, null columns,
           and split row strings round-trip through read_op2 (exact)
         - form (1 square, 2 rectangular, 6 symmetric) and tout are written
         - a non-CSC sparse matrix (CSR) logs one copy warning; CSC/dense don't
         - matrices can follow result tables
         - bad form/shape and long names raise
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        op2_filename = MODEL_PATH / 'matrix' / 'mymatrix.op2'
        names = ['A', 'B', 'ATB', 'BTA', 'MYDOF']
        src = OP2(log=log)
        src.set_additional_matrices_to_read({name: True for name in names})
        try:
            src.read_op2(op2_filename)
        except FatalError:
            # the OP2 doesn't have a trailing zero marker
            pass

        with tempfile.TemporaryDirectory() as tmp_dir:
            from pyNastran.op2.result_objects.matrix import Matrix
            op2_filename_out = Path(tmp_dir) / 'stream_matrix.op2'
            with open(op2_filename_out, 'wb') as op2_file:
                with OP2StreamWriter(op2_file, nastran_format='nx', log=log) as writer:
                    nheader = op2_file.tell()
                    for name in names:
                        writer.write(src.matrices[name])
                    nend = op2_file.tell()
            with open(op2_filename_out, 'rb') as op2_file:
                op2_file.seek(nheader)
                matrix_bytes = op2_file.read(nend - nheader)
            with open(op2_filename, 'rb') as op2_file:
                assert matrix_bytes == op2_file.read(), 'matrix bytes differ from Nastran'

            # dense/sparse/complex variations, after a result table
            rng = np.random.default_rng(42)
            a = np.zeros((6, 6))
            a[[0, 1, 3, 5], 0] = [1., 2., 3., 4.]  # 2 row strings
            a[:, 2] = 5.                          # column 1 is null
            sym = a + a.T
            rect = rng.standard_normal((4, 7)).astype('float32')
            rect[:, 3] = 0.
            cplx = (rng.standard_normal((5, 3)) + 1j * rng.standard_normal((5, 3)))
            csc_unsorted = scipy.sparse.csc_matrix(
                (np.array([1., 0., 2.]), np.array([4, 2, 0]), np.array([0, 0, 3])),
                shape=(5, 2))  # null column, unsorted rows, explicit zero
            matrices = [
                # name, matrix, form, expected_form, tout, expected
                ('DENSE', a, None, 1, 2, a),
                ('SYM', scipy.sparse.csr_matrix(sym), 6, 6, 2, sym),
                ('RECT', rect, None, 2, 1, rect),
                ('RECTD', rect, None, 2, None, rect),
                ('CPLX64', cplx.astype('complex64'), None, 2, 3, cplx.astype('complex64')),
                ('CPLX128', scipy.sparse.csc_matrix(cplx), None, 2, 4, cplx),
                ('CSCUNSRT', csc_unsorted, None, 2, 2, csc_unsorted.toarray()),
                ('INT', np.eye(3, dtype='int32'), None, 1, 2, np.eye(3)),
            ]
            static = read_op2(MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2',
                              log=log)
            op2_filename_out = Path(tmp_dir) / 'stream_matrix2.op2'
            writer_log, msgs = capture_log(level='warning')
            with OP2StreamWriter(op2_filename_out, nastran_format='msc', log=writer_log) as writer:
                writer.write_results(list(static.displacements.values()))
                for name, matrix, form, expected_form, tout, unused_expected in matrices:
                    mat_form = expected_form if form is None else form
                    mat_obj = Matrix(name, mat_form, matrix)
                    if name == 'RECTD':
                        writer.write(mat_obj, tout=2)
                    else:
                        writer.write(mat_obj)
                with self.assertRaises(ValueError):
                    writer.write(Matrix('BAD', 6, rect))
                with self.assertRaises(NotImplementedError):
                    writer.write(Matrix('BAD', 3, a))
                with self.assertRaises(AssertionError):
                    writer.write(Matrix('NAMETOOLONG', 1, a))
            # only the CSR matrix is copied; CSC and dense inputs aren't
            convert_msgs = [msg for msg in msgs if 'to CSC' in msg]
            assert len(convert_msgs) == 1 and 'SYM: converting a CSR' in convert_msgs[0], msgs
            out = read_op2(op2_filename_out, log=log)
            assert np.allclose(out.displacements[1].data, static.displacements[1].data)
            for name, matrix, unused_form, expected_form, tout, expected in matrices:
                out_matrix = out.matrices[name]
                actual = out_matrix.data.toarray()
                assert out_matrix.form == expected_form, (name, out_matrix.form)
                if name == 'RECTD':
                    assert actual.dtype == np.float64, (name, actual.dtype)
                elif tout is not None:
                    expected_dtype = {1: 'float32', 2: 'float64',
                                      3: 'complex64', 4: 'complex128'}[tout]
                    assert actual.dtype == expected_dtype, (name, actual.dtype)
                assert np.array_equal(actual, expected), name

    def test_open_op2_writer_and_open_table(self):
        """
        Tests OP2.open_op2_writer(), write_params, write_grid_point_weight,
        and incremental OP2TableWriter via open_table().
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        src = read_op2_geom(
            MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2',
            log=log,
        )
        with tempfile.TemporaryDirectory() as tmp_dir:
            op2_out = Path(tmp_dir) / 'open_table_out.op2'
            with src.open_op2_writer(op2_out, nastran_format='nx', size=4) as stream:
                stream.write_params(src.params)
                stream.write_geometry(src)
                for weight in src.grid_point_weight.values():
                    stream.write(weight)

                stream.write_results([src.displacements[1]])
                with stream.open_table('OES1X1') as tbl:
                    # Cannot open a second table or close stream while a table is open
                    with self.assertRaises(RuntimeError):
                        stream.open_table('OUGV1')
                    with self.assertRaises(RuntimeError):
                        stream.close()
                    # Cannot write a result belonging to a different table
                    with self.assertRaises(ValueError):
                        tbl.write_result(src.displacements[1])
                    tbl.write_result(src.op2_results.stress.cquad4_stress[1])
                    tbl.write_result(src.op2_results.stress.chexa_stress[1])
                    tbl.write_result(src.op2_results.stress.cbar_stress[1])
                self.assertIn('OES1X1', stream.table_names)

            out = read_op2_geom(op2_out, log=log)
            self.assertEqual(list(out.nodes), list(src.nodes))
            self.assertEqual(sorted(out.elements), sorted(src.elements))
            # other test modules call np.seterr(all='raise');
            # rtol*|tiny float32| underflows (e.g. subnormal CBAR margins 1.4e-45)
            with np.errstate(under='ignore'):
                self.assertTrue(np.allclose(out.displacements[1].data, src.displacements[1].data))
                self.assertTrue(np.allclose(out.op2_results.stress.cquad4_stress[1].data, src.op2_results.stress.cquad4_stress[1].data, rtol=1e-6, atol=1e-2))
                self.assertTrue(np.allclose(out.op2_results.stress.chexa_stress[1].data, src.op2_results.stress.chexa_stress[1].data, rtol=1e-6, atol=1e-2))
                self.assertTrue(np.allclose(out.op2_results.stress.cbar_stress[1].data, src.op2_results.stress.cbar_stress[1].data, rtol=1e-6, atol=1e-2))

    @unittest.skipIf(not IS_SCIPY, 'scipy not installed')
    def test_stream_writer_64bit_and_interleaved_matrices(self):
        """
        Tests 64-bit (size=8) NX OP2 streaming: header, params, geometry,
        matrices interleaved before/between/after subcases, and multi-subcase
        displacements + stresses.
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        src = read_op2_geom(
            MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2',
            log=log,
        )
        disp1 = src.displacements[1]
        stress1 = src.op2_results.stress.cquad4_stress[1]
        disp2 = deepcopy(disp1)
        disp2.isubcase = 2
        disp2.data = disp2.data * 2.0
        stress2 = deepcopy(stress1)
        stress2.isubcase = 2
        stress2.data = stress2.data * 2.0

        k_mat = np.array([[4.0, -1.0, 0.0], [-1.0, 4.0, -1.0], [0.0, -1.0, 4.0]], dtype=np.float64)
        m_csc = scipy.sparse.csc_matrix(np.diag([1.5, 2.5, 3.5]))
        c_mat = np.array([[1.0 + 2.0j, 0.0], [0.0, 3.0 - 4.0j]], dtype=np.complex128)

        with tempfile.TemporaryDirectory() as tmp_dir:
            op2_out = Path(tmp_dir) / 'stream_64bit.op2'
            # Validation guards for size=8
            with self.assertRaises(NotImplementedError):
                OP2StreamWriter(op2_out, nastran_format='msc', size=8, log=log)
            with self.assertRaises(NotImplementedError):
                OP2StreamWriter(op2_out, nastran_format='nx', endian=b'>', size=8, log=log)
            with self.assertRaises(NotImplementedError):
                OP2StreamWriter(op2_out, nastran_format='nx', post=-2, size=8, log=log)

            from pyNastran.op2.result_objects.matrix import Matrix
            with OP2StreamWriter(op2_out, nastran_format='nx', size=8, log=log) as stream:
                stream.write_params(src.params)
                stream.write_geometry(src)
                stream.write(Matrix('KGG', 6, k_mat))
                stream.write_results([disp1, stress1])
                stream.write(Matrix('MGG', 6, m_csc))
                stream.write_results([disp2, stress2])
                stream.write(Matrix('QHHL', 1, c_mat))

            self.assertEqual(
                [t for t in stream.table_names if t != 'PVT0'],
                ['KGG', 'OUGV1', 'OES1X1', 'MGG', 'OUGV1', 'OES1X1', 'QHHL'],
            )

            out = read_op2_geom(op2_out, log=log)
            self.assertEqual(list(out.nodes), list(src.nodes))
            self.assertEqual(sorted(out.elements), sorted(src.elements))
            self.assertEqual(out.displacements[1].data.dtype, np.float64)
            self.assertTrue(np.allclose(out.displacements[1].data, disp1.data, rtol=1e-6))
            self.assertTrue(np.allclose(out.displacements[2].data, disp2.data, rtol=1e-6))
            self.assertTrue(np.allclose(out.op2_results.stress.cquad4_stress[1].data, stress1.data, rtol=1e-6, atol=1e-2))
            self.assertTrue(np.allclose(out.op2_results.stress.cquad4_stress[2].data, stress2.data, rtol=1e-6, atol=1e-2))
            np.testing.assert_array_equal(out.matrices['KGG'].data.toarray(), k_mat)
            np.testing.assert_array_equal(out.matrices['MGG'].data.toarray(), m_csc.toarray())
            qhhl_out = out.matrices['QHHL'].data
            if hasattr(qhhl_out, 'toarray'):
                qhhl_out = qhhl_out.toarray()
            np.testing.assert_array_equal(qhhl_out, c_mat)

    def test_stream_writer_subcase_ordering_and_delete_on_error(self):
        """
        Tests subcase-major grouping in write_results (sort_tables=True/False)
        and delete_on_error cleanup.
        """
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        src = read_op2(
            MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2',
            include_results=['displacements', 'stress.cquad4_stress'],
            log=log,
        )
        d1 = src.displacements[1]
        s1 = src.op2_results.stress.cquad4_stress[1]
        d2 = deepcopy(d1)
        d2.isubcase = 2
        s2 = deepcopy(s1)
        s2.isubcase = 2

        with tempfile.TemporaryDirectory() as tmp_dir:
            # sort_tables=True: SC1 OUGV1 -> SC1 OES1X1 -> SC2 OUGV1 -> SC2 OES1X1
            out_sorted = Path(tmp_dir) / 'sorted.op2'
            with OP2StreamWriter(out_sorted, nastran_format='nx', log=log) as stream:
                stream.write_results([s1, d1, s2, d2], sort_tables=True)
            self.assertEqual(stream.table_names, ['OUGV1', 'OES1X1', 'OUGV1', 'OES1X1'])

            # sort_tables=False: preserves caller's table order within each subcase
            out_unsorted = Path(tmp_dir) / 'unsorted.op2'
            with OP2StreamWriter(out_unsorted, nastran_format='nx', log=log) as stream:
                stream.write_results([s1, d1, s2, d2], sort_tables=False)
            self.assertEqual(stream.table_names, ['OES1X1', 'OUGV1', 'OES1X1', 'OUGV1'])

            # delete_on_error=True removes incomplete file on exception
            out_err = Path(tmp_dir) / 'aborted.op2'
            with self.assertRaises(ValueError):
                with OP2StreamWriter(out_err, nastran_format='nx',
                                     delete_on_error=True, log=log) as stream:
                    stream.write_results([d1])
                    raise ValueError('simulated solver failure')
            self.assertFalse(out_err.exists())

    def test_stream_writer_matpool_and_bdfv_geometry(self):
        """Tests write_matpool (DMIG) and vectorized bdfv geometry writing."""
        from pyNastran.bdf.cards.dmig import DMIG
        from pyNastran.bdfv.bdf import read_bdf as read_bdfv

        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_path = MODEL_PATH / 'solid_bending' / 'solid_bending.bdf'
        bdfv = read_bdfv(bdf_path, log=log)

        dmig = DMIG(
            name='KAAX',
            ifo=6,
            tin=2,
            tout=2,
            polar=0,
            ncols=2,
            GCj=np.array([[1, 1], [1, 1], [1, 2]], dtype=np.int32),
            GCi=np.array([[1, 1], [1, 2], [1, 2]], dtype=np.int32),
            Real=np.array([10.0, -2.0, 20.0], dtype=np.float64),
            Complex=None,
            finalize=True,
        )

        with tempfile.TemporaryDirectory() as tmp_dir:
            op2_out = Path(tmp_dir) / 'bdfv_matpool.op2'
            with OP2StreamWriter(op2_out, nastran_format='nx', size=4, log=log) as stream:
                stream.write_geometry(bdfv)
                stream.write(dmig)

            out = OP2Geom(log=log)
            out.read_matpool = True
            out.read_op2(op2_out)
            self.assertEqual(len(out.nodes), len(bdfv.grid.node_id))
            self.assertIn('KAAX', out.matrices)
            kaax = out.matrices['KAAX'].data
            if hasattr(kaax, 'toarray'):
                kaax = kaax.toarray()
            np.testing.assert_allclose(kaax, [[10.0, -2.0], [-2.0, 20.0]])

            # 64-bit bdfv geometry
            op2_out64 = Path(tmp_dir) / 'bdfv_64.op2'
            with OP2StreamWriter(op2_out64, nastran_format='nx', size=8, log=log) as stream:
                stream.write_geometry(bdfv)
            out64 = read_op2_geom(op2_out64, log=log)
            self.assertEqual(len(out64.nodes), len(bdfv.grid.node_id))

    def test_stream_writer_matpool_32_64_real_complex(self):
        """Tests write_matpool for 32/64-bit OP2 with real and complex (tout=1,2,3,4)."""
        from pyNastran.bdf.cards.dmig import DMIG

        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        gcj = np.array([[1, 1], [1, 1], [1, 2]], dtype=np.int32)
        gci = np.array([[1, 1], [1, 2], [1, 2]], dtype=np.int32)
        real_vals = np.array([10.5, -2.25, 20.75], dtype=np.float64)
        imag_vals = np.array([1.5, -0.5, 3.25], dtype=np.float64)
        expected_real = np.array([[10.5, -2.25], [-2.25, 20.75]], dtype=np.float64)
        expected_cplx = np.array([
            [10.5 + 1.5j, -2.25 - 0.5j],
            [-2.25 - 0.5j, 20.75 + 3.25j],
        ], dtype=np.complex128)

        with tempfile.TemporaryDirectory() as tmp_dir:
            for size in (4, 8):
                for tout in (1, 2, 3, 4):
                    is_complex = tout in (3, 4)
                    dmig = DMIG(
                        name=f'MD{size}{tout}',
                        ifo=6,
                        tin=tout,
                        tout=tout,
                        polar=0,
                        ncols=2,
                        GCj=gcj,
                        GCi=gci,
                        Real=real_vals.astype(np.float32 if tout in (1, 3) else np.float64),
                        Complex=(imag_vals.astype(np.float32 if tout == 3 else np.float64)
                                 if is_complex else None),
                        finalize=True,
                    )
                    op2_path = Path(tmp_dir) / f'matpool_s{size}_t{tout}.op2'
                    with OP2StreamWriter(op2_path, nastran_format='nx', size=size, log=log) as stream:
                        stream.write(dmig)

                    out = OP2(log=log)
                    out.read_matpool = True
                    out.read_op2(op2_path)
                    expected = expected_cplx if is_complex else expected_real
                    exp_dtype = (
                        {1: np.float32, 2: np.float64, 3: np.complex64, 4: np.complex128}[tout]
                        if size == 4 else
                        (np.complex128 if is_complex else np.float64)
                    )
                    mname = f'MD{size}{tout}'
                    self.assertIn(mname, out.matrices)
                    mat = out.matrices[mname].data
                    self.assertEqual(mat.dtype, exp_dtype)
                    dense = mat.toarray() if hasattr(mat, 'toarray') else mat
                    np.testing.assert_allclose(dense, expected, rtol=1e-6)

                # tout=0 default follows OP2 word size (size=4 -> 32-bit, size=8 -> 64-bit)
                dmig_auto_r = DMIG(
                    name='AUR', ifo=6, tin=2, tout=0, polar=0, ncols=2,
                    GCj=gcj, GCi=gci, Real=real_vals, Complex=None, finalize=True,
                )
                dmig_auto_c = DMIG(
                    name='AUC', ifo=6, tin=4, tout=0, polar=0, ncols=2,
                    GCj=gcj, GCi=gci, Real=real_vals, Complex=imag_vals, finalize=True,
                )
                op2_auto = Path(tmp_dir) / f'matpool_auto_s{size}.op2'
                with OP2StreamWriter(op2_auto, nastran_format='nx', size=size, log=log) as stream:
                    stream.write(dmig_auto_r)
                    stream.write(dmig_auto_c)
                out_auto = OP2(log=log)
                out_auto.read_matpool = True
                out_auto.read_op2(op2_auto)
                exp_r_dt = np.float32 if size == 4 else np.float64
                exp_c_dt = np.complex64 if size == 4 else np.complex128
                for mname, exp_dt, exp_val in (
                    ('AUR', exp_r_dt, expected_real),
                    ('AUC', exp_c_dt, expected_cplx),
                ):
                    mat = out_auto.matrices[mname].data
                    self.assertEqual(mat.dtype, exp_dt)
                    np.testing.assert_allclose(mat.toarray(), exp_val, rtol=1e-6)

            # Explicit tout takes priority over dmig.tout
            dmig_f64 = DMIG(
                name='OVR1', ifo=6, tin=2, tout=2, polar=0, ncols=2,
                GCj=gcj, GCi=gci, Real=real_vals, Complex=None, finalize=True,
            )
            op2_ovr = Path(tmp_dir) / 'matpool_tout_override.op2'
            with OP2StreamWriter(op2_ovr, nastran_format='nx', size=4, log=log) as stream:
                stream.write(dmig_f64, tout=1)
            out_ovr = OP2(log=log)
            out_ovr.read_matpool = True
            out_ovr.read_op2(op2_ovr)
            mat = out_ovr.matrices['OVR1'].data
            self.assertEqual(mat.dtype, np.float32)
            np.testing.assert_allclose(mat.toarray(), expected_real, rtol=1e-6)

            # Ungrouped/interleaved gcj columns are grouped automatically
            dmig_ungrp = DMIG(
                name='UNGRP', ifo=6, tin=2, tout=2, polar=0, ncols=2,
                GCj=np.array([[1, 1], [1, 2], [1, 1]], dtype=np.int32),
                GCi=np.array([[1, 1], [1, 2], [1, 2]], dtype=np.int32),
                Real=np.array([10.5, 20.75, -2.25], dtype=np.float64),
                Complex=None, finalize=True,
            )
            op2_ungrp = Path(tmp_dir) / 'matpool_ungrouped.op2'
            with OP2StreamWriter(op2_ungrp, nastran_format='nx', size=4, log=log) as stream:
                stream.write(dmig_ungrp)
            out_ungrp = OP2(log=log)
            out_ungrp.read_matpool = True
            out_ungrp.read_op2(op2_ungrp)
            np.testing.assert_allclose(out_ungrp.matrices['UNGRP'].data.toarray(), expected_real, rtol=1e-6)

    def test_stream_writer_lazy_and_write_result(self):
        """Tests lazy=True (no empty file created) and OP2StreamWriter.write(result)."""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        src = read_op2(
            MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2',
            include_results=['displacements'],
            log=log,
        )
        disp1 = src.displacements[1]

        with tempfile.TemporaryDirectory() as tmp_dir:
            # 1. lazy=True with no writes leaves no file on disk
            empty_path = Path(tmp_dir) / 'never_created.op2'
            with OP2StreamWriter(empty_path, nastran_format='nx', size=4,
                                 lazy=True, log=log) as stream:
                self.assertFalse(stream.has_written)
                self.assertIsNone(stream.op2_file)
                self.assertEqual(stream.write(None), 0)
                self.assertEqual(stream.write_results([]), 0)
                self.assertFalse(stream.has_written)
            self.assertFalse(empty_path.exists())

            # 2. lazy=True opens on first write(result) and round-trips
            out_path = Path(tmp_dir) / 'lazy_single.op2'
            with OP2StreamWriter(out_path, nastran_format='nx', size=4,
                                 lazy=True, log=log) as stream:
                self.assertFalse(stream.has_written)
                self.assertFalse(out_path.exists())
                self.assertEqual(stream.write(disp1), 1)
                self.assertTrue(stream.has_written)
                self.assertIsNotNone(stream.op2_file)
            self.assertEqual(stream.table_names, ['OUGV1'])
            out = read_op2(out_path, log=log)
            np.testing.assert_allclose(out.displacements[1].data, disp1.data, rtol=1e-6)

    def test_stream_writer_write_table_and_write_step(self):
        """
        Tests ``table = writer.open_table()`` with interleaved
        ``table.write_step(dt, disp_obj)`` and ``table.write_step(dt, accel_obj)``
        at both 32-bit (size=4) and 64-bit (size=8), for:
        - reusable 1-step template objects (stamping scalar dt without mutating)
        - multi-step objects (slicing matching scalar dt without mutating)
        - complex frequency response objects
        - chunked 1D dt array, None result no-op, empty table, and error guards
        """
        from pyNastran.op2.tables.oug.oug_displacements import (
            RealDisplacementArray, ComplexDisplacementArray,
        )
        from pyNastran.op2.tables.oug.oug_accelerations import (
            RealAccelerationArray, ComplexAccelerationArray,
        )

        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        times = [0.0, 0.1, 0.25]

        with tempfile.TemporaryDirectory() as tmp_dir:
            for size in (4, 8):
                idtype = np.int32 if size == 4 else np.int64
                fdtype = np.float32 if size == 4 else np.float64
                cdtype = np.complex64 if size == 4 else np.complex128
                ng = np.array([[1, 1], [2, 1]], dtype=idtype)

                # 1. Explicit table = writer.open_table() with reusable
                #    1-step templates and interleaved disp/accel steps
                disp_tmpl = RealDisplacementArray.add_transient_case(
                    'OUGV1', ng, np.zeros((1, 2, 6), dtype=fdtype), 1,
                    np.array([0.0], dtype=fdtype), is_msc=False,
                )
                accel_tmpl = RealAccelerationArray.add_transient_case(
                    'OUGV1', ng, np.zeros((1, 2, 6), dtype=fdtype), 1,
                    np.array([0.0], dtype=fdtype), is_msc=False,
                )
                self.assertEqual(accel_tmpl.table_code, 11)

                expected_disp = np.stack([
                    np.full((2, 6), k + 1.0, dtype=fdtype) for k in range(len(times))
                ], axis=0)
                expected_accel = expected_disp * fdtype(10.0)

                out_path = Path(tmp_dir) / f'step_tmpl_{size}.op2'
                with OP2StreamWriter(out_path, nastran_format='nx', size=size, log=log) as writer:
                    with writer.open_table() as table:
                        self.assertEqual(table.write_step(0.0, None, expected_disp[0]), -1)
                        with self.assertRaises(ValueError):
                            table.write_step(0.0, disp_tmpl, None)
                        for k, dt in enumerate(times):
                            table.write_step(dt, disp_tmpl, expected_disp[k])
                            table.write_step(dt, accel_tmpl, expected_accel[k])
                    with self.assertRaises(RuntimeError):
                        table.write_step(0.5, disp_tmpl, expected_disp[0])

                    # Empty table opened via open_table() writes nothing on close
                    with writer.open_table():
                        pass

                self.assertEqual(writer.table_names, ['OUGV1'])
                # Templates were not mutated by write_step
                self.assertEqual(float(disp_tmpl._times[0]), 0.0)
                self.assertEqual(float(accel_tmpl._times[0]), 0.0)

                r = read_op2(out_path, log=log)
                np.testing.assert_allclose(r.displacements[1]._times, times, rtol=1e-6)
                np.testing.assert_allclose(r.accelerations[1]._times, times, rtol=1e-6)
                np.testing.assert_allclose(r.displacements[1].data, expected_disp, rtol=1e-6)
                np.testing.assert_allclose(r.accelerations[1].data, expected_accel, rtol=1e-6)

                # 2. Complex frequency response + chunked 1D dt array
                freqs = [10.0, 20.0]
                cdisp = ComplexDisplacementArray.add_freq_case(
                    'OUGV1', ng,
                    np.array([
                        np.full((2, 6), 1.0 + 2.0j, dtype=cdtype),
                        np.full((2, 6), 3.0 - 4.0j, dtype=cdtype),
                    ]),
                    1, np.array([0.0, 0.0], dtype=fdtype), is_msc=False,
                )
                cacc = ComplexAccelerationArray.add_freq_case(
                    'OUGV1', ng,
                    np.full((1, 2, 6), 5.0 + 6.0j, dtype=cdtype),
                    1, np.array([0.0], dtype=fdtype), is_msc=False,
                )
                self.assertEqual(cacc.table_code, 11)

                out_freq = Path(tmp_dir) / f'step_freq_{size}.op2'
                with OP2StreamWriter(out_freq, nastran_format='nx', size=size, log=log) as writer:
                    with writer.open_table() as table:
                        table.write_step(freqs, cdisp, cdisp.data)
                        for f in freqs:
                            table.write_step(f, cacc, cacc.data[0])
                        with self.assertRaises(ValueError):
                            table.write_step(np.zeros((1, 2)), cdisp, cdisp.data)

                rf = read_op2(out_freq, log=log)
                np.testing.assert_allclose(rf.displacements[1]._times, freqs, rtol=1e-6)
                np.testing.assert_allclose(rf.displacements[1].data, cdisp.data, rtol=1e-6)
                np.testing.assert_allclose(rf.accelerations[1]._times, freqs, rtol=1e-6)
                np.testing.assert_allclose(rf.accelerations[1].data[0], cacc.data[0], rtol=1e-6)

            # 4. Guard against SORT2 in write_step and mismatched table_name
            disp_sort2 = RealDisplacementArray.add_transient_case(
                'OUGV1', np.array([[1, 1], [2, 1]], dtype=np.int32),
                np.zeros((2, 2, 6), dtype=np.float32), 1,
                np.array([0.0, 0.1], dtype=np.float32),
                is_sort1=False, is_msc=False,
            )
            out_guard = Path(tmp_dir) / 'step_guard.op2'
            with OP2StreamWriter(out_guard, nastran_format='nx', size=4, log=log) as writer:
                with writer.open_table() as table:
                    with self.assertRaises(NotImplementedError):
                        table.write_step(0.0, disp_sort2, disp_sort2.data[0])
                with writer.open_table() as table:
                    table.write_step(0.0, disp_tmpl, expected_disp[0])
                    other_tbl = deepcopy(disp_tmpl)
                    other_tbl.table_name = 'OES1X'
                    with self.assertRaises(ValueError):
                        table.write_step(0.0, other_tbl, expected_disp[0])

            # 5. Passing data= into write_step with empty result.data = np.array([])
            #    plus element tables (OES1X, OEF1X) and OGPFB1
            from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateStressArray
            from pyNastran.op2.tables.oef_forces.oef_force_objects import RealRodForceArray
            from pyNastran.op2.tables.ogf_gridPointForces.ogf_objects import RealGridPointForcesArray

            for size in (4, 8):
                idtype = np.int32 if size == 4 else np.int64
                fdtype = np.float32 if size == 4 else np.float64
                ng = np.array([[1, 1], [2, 1]], dtype=idtype)

                disp_empty = RealDisplacementArray.add_transient_case(
                    'OUGV1', ng, np.zeros((1, 2, 6), dtype=fdtype), 1,
                    np.array([0.0], dtype=fdtype), is_msc=False,
                )
                disp_empty.data = np.array([])
                accel_empty = RealAccelerationArray.add_transient_case(
                    'OUGV1', ng, np.zeros((1, 2, 6), dtype=fdtype), 1,
                    np.array([0.0], dtype=fdtype), is_msc=False,
                )
                accel_empty.data = np.array([])

                en_plate = np.array([[201, 0], [201, 0], [202, 0], [202, 0]], dtype=idtype)
                fd_plate = np.array([-0.5, 0.5, -0.5, 0.5], dtype=fdtype)
                plate_data = np.arange(len(times) * 4 * 8, dtype=fdtype).reshape(len(times), 4, 8)
                plate_data[:, :, 0] = fd_plate[np.newaxis, :]
                plate_tmpl = RealPlateStressArray.add_transient_case(
                    'OES1X', 'CQUAD4', 1, en_plate, fd_plate, plate_data[:1].copy(),
                    isubcase=1, times=np.array([0.0], dtype=fdtype), is_msc=False,
                )
                plate_tmpl.data = np.array([])

                rod_eids = np.array([101, 102], dtype=idtype)
                rod_data = np.arange(len(times) * 2 * 2, dtype=fdtype).reshape(len(times), 2, 2) + fdtype(1.0)
                rod_full = RealRodForceArray.add_transient_case(
                    'OEF1X', 'CROD', rod_eids, rod_data,
                    isubcase=1, times=np.asarray(times, dtype=fdtype), is_msc=False,
                )

                gpf_ne = np.array([[1, 101], [1, 0]], dtype=idtype)
                gpf_names = np.array(['ROD     ', '*TOTALS*'])
                gpf_data = np.arange(len(times) * 2 * 6, dtype=fdtype).reshape(len(times), 2, 6) + fdtype(0.5)
                gpf_full = RealGridPointForcesArray.add_transient_case(
                    'OGPFB1',
                    [gpf_ne for _ in times],
                    [gpf_names for _ in times],
                    [gpf_data[k:k + 1] for k in range(len(times))],
                    1, np.asarray(times, dtype=fdtype), is_msc=False,
                )

                u_steps = np.stack([
                    np.full((2, 6), k + 1.5, dtype=fdtype) for k in range(len(times))
                ], axis=0)
                a_steps = u_steps * fdtype(4.0)

                out_data = Path(tmp_dir) / f'step_data_elem_{size}.op2'
                with OP2StreamWriter(out_data, nastran_format='nx', size=size, log=log) as writer:
                    with writer.open_table() as table:
                        # 2D data (nnodes, 6) for step 0, 3D (1, nnodes, 6) for step 1, 2D for step 2
                        table.write_step(times[0], disp_empty, data=u_steps[0])
                        table.write_step(times[0], accel_empty, data=a_steps[0])
                        table.write_step(times[1], disp_empty, data=u_steps[1:2])
                        table.write_step(times[1], accel_empty, data=a_steps[1:2])
                        table.write_step(times[2], disp_empty, data=u_steps[2])
                        table.write_step(times[2], accel_empty, data=a_steps[2])
                        # Shape validation guards
                        with self.assertRaises(ValueError):
                            table.write_step(0.0, disp_empty, data=np.zeros((3, 6), dtype=fdtype))
                        with self.assertRaises(ValueError):
                            table.write_step(0.0, disp_empty, data=np.zeros((2, 2, 6), dtype=fdtype))
                        with self.assertRaises(ValueError):
                            table.write_step(0.0, disp_empty, data=np.zeros((6,), dtype=fdtype))
                    with writer.open_table() as table:
                        # Chunked 3D data with 1D dt array
                        table.write_step(times[:2], plate_tmpl, data=plate_data[:2])
                        table.write_step(times[2], plate_tmpl, data=plate_data[2])
                    with writer.open_table() as table:
                        for k, dt in enumerate(times):
                            table.write_step(dt, rod_full, rod_data[k])
                    with writer.open_table() as table:
                        for k, dt in enumerate(times):
                            table.write_step(dt, gpf_full, gpf_data[k])

                # Empty templates remain untouched
                self.assertEqual(disp_empty.data.size, 0)
                self.assertEqual(accel_empty.data.size, 0)
                self.assertEqual(plate_tmpl.data.size, 0)

                rd = read_op2(out_data, log=log)
                np.testing.assert_allclose(rd.displacements[1]._times, times, rtol=1e-6)
                np.testing.assert_allclose(rd.displacements[1].data, u_steps, rtol=1e-6)
                np.testing.assert_allclose(rd.accelerations[1].data, a_steps, rtol=1e-6)
                np.testing.assert_allclose(rd.op2_results.stress.cquad4_stress[1].data, plate_data, rtol=1e-6)
                np.testing.assert_allclose(rd.op2_results.force.crod_force[1].data, rod_data, rtol=1e-6)
                np.testing.assert_allclose(rd.grid_point_forces[1].data, gpf_data, rtol=1e-6)

                # 6. Per-step params (modal eign/mode_cycle, complex eigr/eigi)
                from pyNastran.op2.tables.oug.oug_eigenvectors import (
                    RealEigenvectorArray, ComplexEigenvectorArray,
                )

                eig_tmpl = RealEigenvectorArray.add_modal_case(
                    'OUGV1', ng, np.zeros((1, 2, 6), dtype=fdtype), 1,
                    np.array([1], dtype=idtype), np.array([0.0], dtype=fdtype),
                    np.array([0.0], dtype=fdtype), is_msc=False,
                )
                eig_tmpl.data = np.array([])
                phi_modes = np.stack([
                    np.full((2, 6), m + 1.0, dtype=fdtype) for m in range(3)
                ], axis=0)
                eigns_exp = np.array([100.0, 400.0, 900.0], dtype=fdtype)
                cycles_exp = np.sqrt(eigns_exp) / (2.0 * np.pi)

                out_modal = Path(tmp_dir) / f'step_modal_{size}.op2'
                with OP2StreamWriter(out_modal, nastran_format='nx', size=size, log=log) as writer:
                    with writer.open_table() as table:
                        # Single mode with 1D ndarray plural kwargs
                        table.write_step(1, eig_tmpl, data=phi_modes[0],
                                         eigns=eigns_exp[:1], mode_cycles=cycles_exp[:1])
                        # Multi-mode chunk with 1D ndarray plural kwargs
                        table.write_step([2, 3], eig_tmpl, data=phi_modes[1:],
                                         eigns=eigns_exp[1:], mode_cycles=cycles_exp[1:])
                        with self.assertRaises(ValueError):
                            table.write_step(1, eig_tmpl, data=phi_modes[0],
                                             eigns=np.array([100.0, 200.0], dtype=fdtype))
                        with self.assertRaises(TypeError):
                            table.write_step(1, eig_tmpl, data=phi_modes[0],
                                             subtitle='BAD')
                        with self.assertRaises(TypeError):
                            table.write_step(1, eig_tmpl, data=phi_modes[0],
                                             modes=np.array([1], dtype=idtype))
                        with self.assertRaises(TypeError):
                            table.write_step(1, eig_tmpl, data=phi_modes[0],
                                             mode_cycle=np.array([1.0]))
                        with self.assertRaises(TypeError):
                            table.write_step(1, eig_tmpl, data=phi_modes[0],
                                             eigns=[100.0])
                        with self.assertRaises(AttributeError):
                            table.write_step(1, eig_tmpl, data=phi_modes[0],
                                             eigrs=np.array([1.0], dtype=fdtype))
                rm = read_op2(out_modal, log=log)
                np.testing.assert_array_equal(rm.eigenvectors[1].modes, [1, 2, 3])
                np.testing.assert_allclose(rm.eigenvectors[1].eigns, eigns_exp, rtol=1e-6)
                np.testing.assert_allclose(rm.eigenvectors[1].mode_cycles, cycles_exp, rtol=1e-6)
                np.testing.assert_allclose(rm.eigenvectors[1].data, phi_modes, rtol=1e-6)

                cdtype = np.complex64 if size == 4 else np.complex128
                ceig_tmpl = ComplexEigenvectorArray.add_complex_modes_case(
                    'OUGV1', ng, np.zeros((1, 2, 6), dtype=cdtype), 1,
                    np.array([1], dtype=idtype), np.array([0.0], dtype=fdtype),
                    np.array([0.0], dtype=fdtype), is_msc=False,
                )
                ceig_tmpl.data = np.array([])
                cphi = np.stack([
                    np.full((2, 6), (m + 1.0) + 0.5j, dtype=cdtype) for m in range(2)
                ], axis=0)
                out_cmodal = Path(tmp_dir) / f'step_cmodal_{size}.op2'
                with OP2StreamWriter(out_cmodal, nastran_format='nx', size=size, log=log) as writer:
                    with writer.open_table() as table:
                        table.write_step(1, ceig_tmpl, data=cphi[0],
                                         eigrs=np.array([-0.25], dtype=fdtype),
                                         eigis=np.array([10.0], dtype=fdtype))
                        table.write_step(2, ceig_tmpl, data=cphi[1],
                                         eigrs=np.array([-0.50], dtype=fdtype),
                                         eigis=np.array([20.0], dtype=fdtype))
                rcm = read_op2(out_cmodal, log=log)
                np.testing.assert_array_equal(rcm.eigenvectors[1].modes, [1, 2])
                np.testing.assert_allclose(rcm.eigenvectors[1].eigrs, [-0.25, -0.50], rtol=1e-6)
                np.testing.assert_allclose(rcm.eigenvectors[1].eigis, [10.0, 20.0], rtol=1e-6)
                np.testing.assert_allclose(rcm.eigenvectors[1].data, cphi, rtol=1e-6)

            # 7. data= dtype coercion, bytes table names, and static analysis_code=1 nonlinear_factor
            for size, wrong_dtype in ((4, np.float64), (8, np.float32)):
                idtype = np.int32 if size == 4 else np.int64
                fdtype = np.float32 if size == 4 else np.float64
                ng = np.array([[1, 1], [2, 1]], dtype=idtype)
                tmpl = RealDisplacementArray.add_transient_case(
                    'OUGV1', ng, np.zeros((1, 2, 6), dtype=fdtype), 1,
                    np.array([0.0], dtype=fdtype), is_msc=False,
                )
                tmpl.data = np.array([])
                step_data = np.full((2, 6), 3.25, dtype=wrong_dtype)
                out_coerce = Path(tmp_dir) / f'step_coerce_{size}.op2'
                with OP2StreamWriter(out_coerce, nastran_format='nx', size=size, log=log) as writer:
                    with writer.open_table(b'OUGV1') as table:
                        table.write_step(0.5, tmpl, data=step_data)
                rc = read_op2(out_coerce, log=log)
                np.testing.assert_allclose(rc.displacements[1].data[0], step_data, rtol=1e-6)

            static_disp = RealDisplacementArray.add_static_case(
                'OUGV1', np.array([[1, 1], [2, 1]], dtype=np.int32),
                np.full((1, 2, 6), 2.5, dtype=np.float32), 1, is_msc=False,
            )
            out_bytes = Path(tmp_dir) / 'bytes_static.op2'
            with OP2StreamWriter(out_bytes, nastran_format='nx', size=4, log=log) as writer:
                writer.write(static_disp)
            rb = read_op2(out_bytes, log=log)
            self.assertEqual(rb.displacements[1].analysis_code, 1)
            self.assertTrue(np.isnan(rb.displacements[1].nonlinear_factor))
            np.testing.assert_allclose(rb.displacements[1].data, static_disp.data, rtol=1e-6)

            out_static_step = Path(tmp_dir) / 'static_step.op2'
            with OP2StreamWriter(out_static_step, nastran_format='nx', size=4, log=log) as writer:
                with writer.open_table() as table:
                    table.write_step(1, static_disp, static_disp.data[0])
            rs1 = read_op2(out_static_step, log=log)
            self.assertEqual(rs1.displacements[1].analysis_code, 1)
            self.assertTrue(np.isnan(rs1.displacements[1].nonlinear_factor))
            np.testing.assert_allclose(rs1.displacements[1].data, static_disp.data, rtol=1e-6)


if __name__ == '__main__':   # pragma: no cover
    unittest.main()
