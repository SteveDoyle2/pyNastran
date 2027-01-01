import getpass
from pathlib import Path
import unittest

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.utils import print_bad_path
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.op2.tools.solution_combination import (
    run_load_case_combinations, run_load_case_multi_combinations)
from pyNastran.op2.tools.envelope import envelope

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

np.seterr(all='raise')
DIRNAME = Path(__file__).parent
PKG_PATH = Path(pyNastran.__path__[0]).parent
MODEL_PATH = PKG_PATH / 'models'


class TestCombination(unittest.TestCase):
    def test_envelope_solid_shell_bar(self):
        log = SimpleLogger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.bdf'
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2'
        model = read_bdf(bdf_filename, log=log)
        model_results = read_op2(op2_filename, log=log)
        envelope(
            model, model_results,
            element_ids=[2],  # 2,3 are CPENTA, so this should make 1 stress
            # rod_strain='max',
            bar_strain='max',
            plate_strain='max',
            comp_plate_strain='max',
            solid_strain='max',
            consider_solid_nodes=True, log=log)
        envelope(
            model, model_results,
            # rod_strain='max',
            bush_force='mxy_rss',
            bar_strain='max',
            plate_strain='max',
            comp_plate_strain='max',
            solid_strain='max',
            consider_solid_nodes=True, log=log)
        envelope(
            model, model_results,
            # rod_strain='min',
            bar_strain='min',
            plate_strain='min',
            comp_plate_strain='min',
            solid_strain='min',
            consider_solid_nodes=True, log=log)
        envelope(
            model, model_results,
            rod_strain='abs_max',
            bar_strain='abs_max',
            plate_strain='abs_max',
            comp_plate_strain='abs_max',
            solid_strain='abs_max',
            consider_solid_nodes=True, log=log)
        envelope(
            model, model_results,
            rod_strain='abs_max',
            bar_strain='abs_max',
            plate_strain='abs_max',
            comp_plate_strain='abs_max',
            solid_strain='abs_max',
            consider_plate_nodes=False,
            consider_solid_nodes=False, log=log)
        envelope(
            model, model_results,
            rod_stress='max_shear',
            # bar_stress='max_shear',
            plate_stress='max_shear',
            comp_plate_stress='max_shear',
            solid_stress='max_shear',
            consider_solid_nodes=True, log=log)
        envelope(
            model, model_results,
            rod_stress='von_mises',
            # bar_stress='von_mises',
            plate_stress='von_mises',
            comp_plate_stress='von_mises',
            solid_stress='von_mises',
            consider_solid_nodes=True, log=log)
        envelope(
            model, model_results,
            rod_stress='abs_max',
            bar_stress='abs_max',
            plate_stress='abs_max',
            comp_plate_stress='abs_max',
            solid_stress='abs_max',
            consider_solid_nodes=True, log=log)

    @unittest.skipIf(getpass.getuser() != 'sdoyle', 'local test')
    def test_envelope_bwb_saero(self):  # pragma: no cover
        log = SimpleLogger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'bwb' / 'bwb_saero.bdf'
        op2_filename = MODEL_PATH / 'bwb' / 'bwb_saero.op2'
        envelope(
            bdf_filename, op2_filename,
            bush_force='fxy_rss',
            bar_stress='abs_max',
            comp_plate_stress='abs_max',
            consider_solid_nodes=True, log=log)

    def test_envelope_solid_bending(self):
        log = SimpleLogger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.bdf'
        op2_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.op2'
        # no solid strain
        # envelope(
        #     bdf_filename, op2_filename,
        #     solid_strain='max_shear',
        #     consider_solid_nodes=True)
        # return

        model = read_bdf(bdf_filename, log=log)
        model_results = read_op2(
            op2_filename, log=log,
            # include_results=['stress*', 'displacements'],
        )
        # assert model.log.level == 'warning'
        # assert model_results.log.level == 'warning'
        # solid_stress: str='omax',
        # solid_strain: str='',
        # consider_solid_nodes: bool=True,
        envelope(
            model, model_results,
            displacement=['tx_max', 'tx_abs_max', 'txyz_max', 'txyz_abs_max'],
            solid_stress='abs_max',
            consider_solid_nodes=True, log=log)
        envelope(
            model, model_results,
            solid_stress='von_mises',
            consider_solid_nodes=False, log=log)
        envelope(
            model, model_results,
            solid_stress='max',
            consider_solid_nodes=False, log=log)
        envelope(
            # model, model_results,
            bdf_filename, op2_filename,
            solid_stress='max_shear',
            consider_solid_nodes=True, log=log)

    def test_op2_combination_solid_bending(self):
        log = SimpleLogger(level=LOG_LEVEL)
        lines = """
        # this is line 0. line 1 has the input subcase ids
                 ,     ,       1,
        # Subcase, Name,      Scale1,
        10,        case10,    1.0,
        20,        case20,    1.2
        30,        "case 30", 1.2,
        """
        op2_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.op2'
        combination_filename = DIRNAME / 'combination_file.txt'

        assert op2_filename.exists(), print_bad_path(op2_filename)
        with open(combination_filename, 'w') as combination_file:
            combination_file.write(lines)

        # combinations = load_combinations([combination_filename], delimiter=',')

        run_load_case_combinations(
            op2_filename, combination_filename, log=log)
        combination_filename.unlink()

    def test_op2_combination_solid_shell_bar(self):
        log = SimpleLogger(level=LOG_LEVEL)
        lines = """
        # this is line 0. line 1 has the input subcase ids
        Null     , Subcases,  1,    # subcases
        # Subcase, Name,      Scale1,
        10,        case10,    1.0,  # some comment
        20,        case20,    1.2
        30,        "case 30", 1.2,
        """
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2'
        combination_filename = DIRNAME / 'combination_file.txt'

        assert op2_filename.exists(), print_bad_path(op2_filename)
        with open(combination_filename, 'w') as combination_file:
            combination_file.write(lines)

        # combinations = load_combinations([combination_filename], delimiter=',')

        run_load_case_combinations(
            op2_filename, combination_filename, log=log)
        combination_filename.unlink()

    def test_op2_multi_combination_solid_shell_bar(self):
        log = SimpleLogger(level=LOG_LEVEL)
        lines = """
        # this is line 0. line 1 has the input subcase ids
                 , iOP2s,     0,  0 # op2
                 , Subcases,  1,  1 # subcases
        # Subcase, Name,      Scales,
        10,        case10,    1.0, 2.0,
        20,        case20,    1.2, 1.,
        30,        "case 30", 1.2, 0.
        """
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2'
        combination_filename = DIRNAME / 'combination_file.txt'

        assert op2_filename.exists(), print_bad_path(op2_filename)
        with open(combination_filename, 'w') as combination_file:
            combination_file.write(lines)

        model = read_op2(op2_filename, log=log)
        run_load_case_multi_combinations(
            {0: model}, combination_filename, log=log,
            mode='nx')

        run_load_case_multi_combinations(
            [op2_filename], combination_filename, log=log,
            mode='nx', include_results=['displacements'],
        )
        run_load_case_multi_combinations(
            [op2_filename, model], combination_filename, log=log,
            mode='nx', include_results=['displacements'],
        )

        run_load_case_multi_combinations(
            {0: op2_filename}, combination_filename, log=log,
            mode='nx', include_results=['displacements'])
        combination_filename.unlink()

    def test_op2_multi_combination_solid_shell_bar_string(self):
        log = SimpleLogger(level=LOG_LEVEL)
        lines = """
        # this is line 0. line 1 has the input subcase ids
                 , iOP2s,     bending,  bending # op2
                 , Subcases,  1,  1 # subcases
        # Subcase, Name,      Scales,
        10,        case10,    1.0, 2.0,
        20,        case20,    1.2, 1.,
        30,        "case 30", 1.2, 0.
        """
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2'
        combination_filename = DIRNAME / 'combination_file.txt'

        assert op2_filename.exists(), print_bad_path(op2_filename)
        with open(combination_filename, 'w') as combination_file:
            combination_file.write(lines)

        model = read_op2(op2_filename, log=log)
        run_load_case_multi_combinations(
            {'bending': model}, combination_filename, log=log,
            mode='nx')

        run_load_case_multi_combinations(
            {'bending': op2_filename}, combination_filename, log=log,
            mode='nx', include_results=['displacements'])
        combination_filename.unlink()

    def test_op2_combination_strain_energy(self):
        """Strain energy combination with different rows vs the Nastran combined case.

        Model: 10-CBAR cantilever (models/bar_strain_energy/cantilever_ese.bdf)
          SC 1: Fz=-100 on GRIDs 2-11; SC 2: Fz=-1000 on GRID 11;
          SC 3: Nastran's SC 1 + SC 2.  ESE(THRESH=0.05) drops element 10
          from SC 1 (0.0052%), so SC 1 has 10 rows and SC 2/3 have 11.

        Tests:
         - combine and multi_combine merge the rows (union of elements, then
           the total row) for SC 10 = SC 1 + SC 2
         - elements 1-9: within 0.1% of Nastran SC 3 and >= Nastran (the
           sqrt-sum is an upper bound; exact for in-phase deformation)
         - total row / etotpos: within 0.05% of Nastran SC 3
         - percent: within 0.01 (absolute %) for elements 1-9
         - a linear sum would be >40% low (why energy isn't summed linearly)
         - element 10 equals SC 2 alone (0 in SC 1); -17% vs Nastran
         - SC 20 = 2 * SC 2 is exactly 4 * SC 2 (rtol=1e-6)
         - write/read op2 keeps the rows and etotpos (rtol=1e-6)
         - make_rows_common is a no-op on a table with common rows
        """
        from pyNastran.op2.tools.solution_combination import (
            run_load_case_combinations_from_data, multi_combine)
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'bar_strain_energy' / 'cantilever_ese.op2'
        assert op2_filename.exists(), print_bad_path(op2_filename)
        model = read_op2(op2_filename, log=log)
        ese = model.op2_results.strain_energy.cbar_strain_energy
        assert ese[1].element.shape == (1, 10), ese[1].element.shape
        assert ese[2].element.shape == (1, 11), ese[2].element.shape
        nastran = ese[3]

        combinations = [
            (10, 'sc1+sc2', np.array([1., 1.])),
            (20, '2*sc2', np.array([0., 2.])),
        ]
        op2_filename_out = DIRNAME / 'tmp_cantilever_ese_combined.op2'
        unused_nbase, op2s, unused_ncases = run_load_case_combinations_from_data(
            model, [op2_filename_out], [([1, 2], combinations)],
            include_results=['strain_energy.cbar_strain_energy'],
            log=log, mode='nx', write_op2=True)
        combined = op2s[0].op2_results.strain_energy.cbar_strain_energy

        multi = multi_combine(
            {0: model}, op2_filename_out,
            [(10, 'sc1+sc2', [('0', [1, 2], [1., 1.])])],
            log, 'nx', '', write_op2=False)
        multi_ese = multi[0].op2_results.strain_energy.cbar_strain_energy

        for case in [combined[10], multi_ese[10]]:
            assert np.array_equal(case.element, nastran.element), case.element
            energy = case.data[0, :, 0]
            energy_nx = nastran.data[0, :, 0]
            error = (energy - energy_nx) / energy_nx

            # elements 1-9
            assert np.all(np.abs(error[:9]) < 1e-3), error
            assert np.all(energy[:9] >= energy_nx[:9] * (1 - 1e-6)), error
            assert np.allclose(case.data[0, :9, 1], nastran.data[0, :9, 1], atol=0.01)

            # total row
            assert abs(error[10]) < 5e-4, error
            assert abs(case.etotpos - nastran.etotpos) / nastran.etotpos < 5e-4

            # element 10 is only in SC 2
            assert np.isclose(energy[9], ese[2].data[0, 9, 0], rtol=1e-6)
            assert -0.18 < error[9] < -0.17, error[9]

        energy_linear = ese[1].data[0, -1, 0] + ese[2].data[0, -1, 0]
        assert energy_linear < 0.6 * nastran.data[0, -1, 0]

        # quadratic scaling
        assert np.allclose(combined[20].data[0, :, 0], 4. * ese[2].data[0, :, 0], rtol=1e-6)

        # op2 round trip
        model2 = read_op2(op2_filename_out, log=log)
        op2_filename_out.unlink()
        ese2 = model2.op2_results.strain_energy.cbar_strain_energy[10]
        assert np.array_equal(ese2.element, combined[10].element)
        assert np.allclose(ese2.data, combined[10].data, rtol=1e-6, equal_nan=True)
        assert np.isclose(ese2.etotpos, combined[10].etotpos, rtol=1e-6)

        data0 = ese2.data.copy()
        ese2.make_rows_common()
        assert np.allclose(ese2.data, data0, equal_nan=True)


if __name__ == '__main__':
    unittest.main()
