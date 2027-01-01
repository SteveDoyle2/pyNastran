"""
tests:
 - plot sol_145
"""
import os
import re
import tempfile
import warnings
from pathlib import Path
import unittest

import numpy as np
try:
    from scipy.spatial import KDTree
    from scipy.interpolate import interp1d, splrep, splev
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False

from cpylog import SimpleLogger
try:
    import matplotlib  # pylint: disable=unused-import
    IS_MATPLOTLIB = True
except ModuleNotFoundError:  # pragma: no cover
    IS_MATPLOTLIB = False

if IS_MATPLOTLIB:
    #matplotlib.use('Qt5Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba

    #try:  # pragma: no cover
        #plt.figure()
        #plt.close()
    #except Exception:  # pragma: no cover
    plt.switch_backend('Agg')

import pyNastran
from pyNastran.utils import print_bad_path
from pyNastran.bdf.bdf import read_bdf
from pyNastran.bdf.mesh_utils.aero.export_caero_mesh import export_caero_mesh

from pyNastran.f06.utils import (
    split_float_colons, split_int_colon,
    cmd_line_plot_flutter, cmd_line as cmd_line_f06)
from pyNastran.f06.parse_flutter import (
    plot_flutter_f06, make_flutter_plots, make_flutter_response,
    FlutterResponse,
)
from pyNastran.f06.flutter_response import _reshape_eigenvectors, get_damping_crossings
from pyNastran.f06.parse_trim import read_f06_trim
from pyNastran.f06.f06_matrix_parser import _parse_real_row_lines, _parse_complex_row_lines
from pyNastran.f06.f06_to_pressure_loads import f06_to_pressure_loads
from pyNastran.op2.op2 import OP2

IS_DEV = pyNastran.DEV
# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'
if IS_DEV: # pragma: no cover
    from pyNastran.f06.dev.read_sol_200 import plot_sol_200, read_sol_200

DIRNAME = os.path.dirname(__file__)
PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'
AERO_PATH = MODEL_PATH / 'aero'

#pyNastran\bdf\cards\aero\examples\flutter\case6
AERO_EXAMPLES = PKG_PATH / 'bdf' / 'cards' / 'aero' / 'examples'
assert AERO_EXAMPLES.exists(), print_bad_path(AERO_EXAMPLES)


class TestF06Flutter(unittest.TestCase):

    def test_reshape_eigenvectors(self):
        """
        tests reshape_eigenvectors, but hacks the
        standard input in order to confirm the dimensions
        and organization are correct. This is done using
        an extra row in the input matrix.
        """
        nmode = 2
        nvel = 1

        # 2x2 -> 2x2x1
        #(imode, jmode, ivel)
        eigenvectors = np.array([
            [1.+0.j, -0.0223484-0.00115277j],
            [-0.00381052-0.00061724j, 1.+0.j],
            [0.1, 0.2],   # fake row
        ])
        assert eigenvectors.shape == (nmode+1, nmode*nvel), eigenvectors.shape

        # (ivel, imode, mpfs)
        ivel = 0
        eigenvectors_expected = np.zeros((nvel, nmode, nmode+1), dtype=eigenvectors.dtype)
        eigenvectors_expected[ivel, 0, :] = eigenvectors[:, 0]
        eigenvectors_expected[ivel, 1, :] = eigenvectors[:, 1]

        #(nmode*nvel*nvel) -> (nmode, nvel)?
        eigr_eigi_vel = np.array([
            [-9.88553e-02, 1.71977e+01, 1.52383e+02],
            [-1.71903e-01, 6.60547e+01, 1.52383e+02]])
        eigr_eigi_vel_expected = np.zeros((nvel, nmode, 3))
        assert eigr_eigi_vel.shape == (nmode*nvel, 3), eigr_eigi_vel.shape

        eigenvectors2, eigr_eigi_vel2 = _reshape_eigenvectors(
            eigenvectors, eigr_eigi_vel, incorrect_shape=True)
        assert eigenvectors2.dtype == eigenvectors_expected.dtype, (eigenvectors2.dtype, eigenvectors_expected.dtype)
        assert eigenvectors2.shape == eigenvectors_expected.shape, (eigenvectors2.shape, eigenvectors_expected.shape)
        assert np.allclose(eigenvectors2, eigenvectors_expected)

        assert eigr_eigi_vel2.shape == eigr_eigi_vel_expected.shape, (eigr_eigi_vel2.dtype, eigr_eigi_vel_expected.dtype)
        assert eigr_eigi_vel2.shape == eigr_eigi_vel_expected.shape, (eigr_eigi_vel2.shape, eigr_eigi_vel_expected.shape)

    def test_reshape_eigenvectors2(self):
        """
        we use a faked number of modes (modes+1) to
        make sure we're swapping the correct axes
        """
        # 2 modes, 4 vel
        ivel = 0
        nmode = 2
        nvel = 4
        eigenvectors = np.array([
            [1, 2, 3, 4, 5, 6, 7, 8],
            [10, 20, 30, 40, 50, 60, 70, 80],
        ])
        eigr_eigi_vel = np.array([
            [1, 10, 100],
            [2, 20, 200],
            [3, 30, 300],
            [4, 40, 400],
            [5, 50, 500],
            [6, 60, 600],
            [7, 70, 700],
            [8, 80, 800],
        ])
        eigenvectors_expected = np.zeros((nvel, nmode, nmode), dtype=eigenvectors.dtype)
        eigenvectors_expected[ivel+0, 0, :] = eigenvectors[:, 0]
        eigenvectors_expected[ivel+0, 1, :] = eigenvectors[:, 1]
        eigenvectors_expected[ivel+1, 0, :] = eigenvectors[:, 2]
        eigenvectors_expected[ivel+1, 1, :] = eigenvectors[:, 3]
        eigenvectors_expected[ivel+2, 0, :] = eigenvectors[:, 4]
        eigenvectors_expected[ivel+2, 1, :] = eigenvectors[:, 5]
        eigenvectors_expected[ivel+3, 0, :] = eigenvectors[:, 6]
        eigenvectors_expected[ivel+3, 1, :] = eigenvectors[:, 7]

        eigr_eigi_vel_expected = np.zeros((nvel, nmode, 3))
        eigr_eigi_vel_expected[ivel+0, 0, :] = eigr_eigi_vel[0, :]
        eigr_eigi_vel_expected[ivel+0, 1, :] = eigr_eigi_vel[1, :]
        eigr_eigi_vel_expected[ivel+1, 0, :] = eigr_eigi_vel[2, :]
        eigr_eigi_vel_expected[ivel+1, 1, :] = eigr_eigi_vel[3, :]
        eigr_eigi_vel_expected[ivel+2, 0, :] = eigr_eigi_vel[4, :]
        eigr_eigi_vel_expected[ivel+2, 1, :] = eigr_eigi_vel[5, :]
        eigr_eigi_vel_expected[ivel+3, 0, :] = eigr_eigi_vel[6, :]
        eigr_eigi_vel_expected[ivel+3, 1, :] = eigr_eigi_vel[7, :]
        eigenvectors2, eigr_eigi_vel2 = _reshape_eigenvectors(
            eigenvectors, eigr_eigi_vel)
        assert np.allclose(eigr_eigi_vel2.shape, eigr_eigi_vel_expected.shape)
        assert np.allclose(eigenvectors2, eigenvectors_expected)
        assert np.allclose(eigr_eigi_vel2, eigr_eigi_vel_expected)

    def test_get_damping_crossings_1(self):
        damping_required = 0.0
        damping_required_tol_in = 0.01
        damping_limit = 0.03
        damping_crossings, damping_required_tol = get_damping_crossings(damping_required,
                          damping_required_tol_in, damping_limit)
        assert damping_required_tol == 0.01, damping_required_tol
        assert damping_crossings == {0.03: 0.03, 0.0: 0.01}, damping_crossings

    def test_get_damping_crossings_2(self):
        damping_required = 0.0
        damping_required_tol_in = None
        damping_limit = 0.03
        damping_crossings, damping_required_tol = get_damping_crossings(damping_required,
                          damping_required_tol_in, damping_limit)
        assert damping_required_tol == 0.0, damping_required_tol
        assert damping_crossings == {0.03: 0.03, 0.0: 0.0}, damping_crossings

    def test_get_damping_crossings_3(self):
        damping_required = 0.0
        damping_required_tol_in = None
        damping_limit = None
        damping_crossings, damping_required_tol = get_damping_crossings(damping_required,
                          damping_required_tol_in, damping_limit)
        assert damping_required_tol == 0.0, damping_required_tol
        assert damping_crossings == {0.0: 0.0}, damping_crossings

    def test_get_damping_crossings_3(self):
        cases = [
            # ((g_required, g_required_tol_in, g_limit),
            #  (g_required_tol_expected, g_crossings_expected)),
            ((None, None, None),
             (0.0, {})),
            ((0.0, None, None),
             (0.0, {0.0: 0.0})),
            ((0.0, 0.0,  None),
             (0.0, {0.0: 0.0})),
            ((0.0, 0.01, None),
             (0.01, {0.0: 0.01})),
            ((1.0, 0.02, None),
             (0.02, {1.0: 1.02})),
            ((0.0, 0.02, 0.5),
             (0.02, {0.0: 0.02, 0.5: 0.5})),
        ]
        for icase, case in enumerate(cases):
            (g_required, g_required_tol_in, g_limit), (g_required_tol_expected, g_crossings_expected) = case
            g_crossings, g_required_tol = get_damping_crossings(g_required,
                              g_required_tol_in, g_limit)
            assert g_required_tol == g_required_tol_expected, f'icase={icase} g_required_tol={g_required_tol}, g_required_tol_expected={g_required_tol_expected}'
            assert g_crossings == g_crossings_expected, (g_crossings, g_crossings_expected)

    def test_make_grid_point_singularity_table(self):
        model = OP2()
        failed = [
            (1, 1), (1, 2), (1, 7),
            (2, 1), (2, 2), (2, 7),
        ]
        table = model.make_grid_point_singularity_table(failed)
        msg = '\n'.join(table.split('\n')[:-2]) + '\n'
        expected = (
            '0                                         G R I D   P O I N T   S I N G U L A R I T Y   T A B L E\n'
            '0                             POINT    TYPE   FAILED      STIFFNESS       OLD USET           NEW USET\n'
            '                               ID            DIRECTION      RATIO     EXCLUSIVE  UNION   EXCLUSIVE  UNION\n'
            '                                1        G      1         0.00E+00          B        F         SB       SB   *\n'
            '                                1        G      2         0.00E+00          B        F         SB       SB   *\n'
            '                                1        G      7         0.00E+00          B        F         SB       SB   *\n'
            '                                2        G      1         0.00E+00          B        F         SB       SB   *\n'
            '                                2        G      2         0.00E+00          B        F         SB       SB   *\n'
            '                                2        G      7         0.00E+00          B        F         SB       SB   *\n'
            #'1                                                                           JANUARY   1, 2000  pyNastran v1.5.0+dev.140b9348d  PAGE     1\n'
        )
        #print(msg)
        assert msg == expected

        failed = []
        msg = model.make_grid_point_singularity_table(failed)
        assert msg == '', msg
        #print(msg)

    def test_f06_pt145(self):
        """tests read_f06_trim"""
        log = SimpleLogger(level=LOG_LEVEL)
        f06_filename = AERO_PATH / 'pt145.f06'

        plot_methods = [
            '--eas', '--tas', '--rho', '--alt',
            '--mach', '--q', '--index',
        ]
        orig_cwd = os.getcwd()
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmpdir:
            try:
                os.chdir(tmpdir)
                for plot_method in plot_methods:
                    argv = ['f06', 'plot_145', str(f06_filename),
                            plot_method]
                    cmd_line_plot_flutter(argv=argv, plot=False,
                                          show=False, log=log)

                argv = [
                    'f06', 'plot_145', str(f06_filename),
                    '--tas',
                    '--in_units', 'si',
                    '--out_units', 'english_in',
                    '--freq_tol', '0.02',
                    '--freq_tol_remove', '0.01',
                    '--vd_limit', '100.',
                    '--ylimfreq', '0:',
                    '--damping_limit', '0.001',
                ]
                cmd_line_plot_flutter(argv=argv, plot=IS_MATPLOTLIB,
                                      show=False, log=log)
            finally:
                os.chdir(orig_cwd)

    def test_plot_flutter_bah(self):
        """tests plot_flutter_f06"""
        f06_filename = AERO_PATH / 'bah_plane' / 'bah_plane.f06'
        log = SimpleLogger(level=LOG_LEVEL)
        flutters, data = plot_flutter_f06(
            f06_filename, show=False, close=True,
            plot_vg=True, plot_vg_vf=True, plot_root_locus=True, plot_kfreq_damping=True,
            plot=IS_MATPLOTLIB,
            log=log)
        matrices = data['matrices']
        assert 'freq' in matrices
        assert 'KHH' in matrices
        assert 'BHH' in matrices
        assert 'MHH' in matrices
        assert len(flutters) == 2, list(flutters.keys())
        assert flutters[1].results.shape == (10, 22, 7), flutters[1].results.shape
        assert flutters[2].results.shape == (10, 30, 7), flutters[2].results.shape
        if IS_SCIPY:
            fix_modes_2024(flutters[1])
            fix_modes_2024(flutters[2])
        # plot_flutter_f06(f06_filename, show=True, close=False,
        #                 plot_vg=False, plot_vg_vf=True, plot_root_locus=True, plot_kfreq_damping=False,
        #                 subcases=[1, 3],
        #                 log=log)

    @unittest.skipIf(not IS_MATPLOTLIB, 'no matplotlib')
    def test_plot_root_locus_modes_velocity_freq_tol(self):
        """
        Tests the root locus:
         - only the requested modes are plotted
         - the point size scales with velocity over all plotted modes
         - freq_tol modes are gray/dashed with no points
         - freq_tol_remove modes are removed
        """
        f06_filename = AERO_PATH / 'bah_plane' / 'bah_plane.f06'
        log = SimpleLogger(level=LOG_LEVEL)
        resps, data = make_flutter_response(
            f06_filename, f06_units='english_in', out_units='english_kt', log=log)
        resp = resps[1]
        nmodes = len(resp.modes)

        # restricted modes + velocity point size
        fig, axes = resp.plot_root_locus(modes=[5, 7], show=False)
        labels = [text.get_text().split(';')[0] for text in axes.get_legend().get_texts()]
        assert labels == ['Mode 5', 'Mode 7'], labels
        assert len(axes.collections) == 2, len(axes.collections)

        vel_all = resp.results[[4, 6], :, resp.ivelocity]
        vel_min = vel_all.min()
        vel_max = vel_all.max()
        for collection, imode in zip(axes.collections, [4, 6]):
            vel = resp.results[imode, :, resp.ivelocity]
            sizes_expected = 0.75 + (50. - 0.75) * (vel - vel_min) / (vel_max - vel_min)
            sizes = collection.get_sizes()
            assert np.allclose(sizes, sizes_expected), f'mode={imode+1}\nsizes={sizes}\nexpected={sizes_expected}'
        plt.close(fig)

        # freq_tol filters modes with a small frequency change that are stable
        freq = resp.results[:, :, resp.ifreq]
        damping = resp.results[:, :, resp.idamping]
        dfreq = freq.max(axis=1) - freq.min(axis=1)
        is_stable = damping.max(axis=1) <= 0.
        freq_tol = float(dfreq[is_stable].min()) + 1e-6
        is_filtered = is_stable & (dfreq <= freq_tol)
        nfiltered = is_filtered.sum()
        assert 0 < nfiltered < nmodes, nfiltered

        fig, axes = resp.plot_root_locus(freq_tol=freq_tol, show=False)
        gray = to_rgba('gray')
        gray_dashed_lines = [line for line in axes.lines
                             if line.get_linestyle() == '--' and to_rgba(line.get_color()) == gray]
        assert len(gray_dashed_lines) == nfiltered, (len(gray_dashed_lines), nfiltered)
        assert len(axes.collections) == nmodes - nfiltered, (len(axes.collections), nmodes, nfiltered)
        for collection in axes.collections:
            assert not np.allclose(collection.get_facecolor()[0], gray), 'filtered mode has points'
        legend_modes = [int(text.get_text().split(';')[0].split()[1])
                        for text in axes.get_legend().get_texts()]
        modes_expected = resp.modes[~is_filtered].tolist()
        assert legend_modes == modes_expected, f'filtered modes in legend: {legend_modes} expected={modes_expected}'
        plt.close(fig)

        fig, axes = resp.plot_root_locus(freq_tol=freq_tol, freq_tol_remove=freq_tol, show=False)
        assert len(axes.lines) == nmodes - nfiltered, (len(axes.lines), nmodes, nfiltered)
        plt.close(fig)

    @unittest.skipIf(not IS_MATPLOTLIB, 'no matplotlib')
    def test_plot_freq_tol_legend(self):
        """modes filtered by freq_tol (gray/dashed) aren't in any legend"""
        f06_filename = AERO_PATH / 'bah_plane' / 'bah_plane.f06'
        log = SimpleLogger(level=LOG_LEVEL)
        resps, data = make_flutter_response(
            f06_filename, f06_units='english_in', out_units='english_kt', log=log)
        resp = resps[1]

        freq = resp.results[:, :, resp.ifreq]
        damping = resp.results[:, :, resp.idamping]
        dfreq = freq.max(axis=1) - freq.min(axis=1)
        is_stable = damping.max(axis=1) <= 0.
        freq_tol = float(dfreq[is_stable].min()) + 1e-6
        is_filtered = is_stable & (dfreq <= freq_tol)
        assert 0 < is_filtered.sum() < len(resp.modes), is_filtered.sum()
        modes_expected = resp.modes[~is_filtered].tolist()

        def legend_modes(fig) -> list[int]:
            modes = []
            for ax in fig.axes:
                legend = ax.get_legend()
                if legend is None:
                    continue
                modes.extend(int(text.get_text().split(';')[0].split()[1])
                             for text in legend.get_texts()
                             if text.get_text().startswith('Mode '))
            return modes

        plt.close('all')
        plots = {
            'plot_root_locus': lambda: resp.plot_root_locus(freq_tol=freq_tol, show=False),
            'plot_vg': lambda: resp.plot_vg(freq_tol=freq_tol, show=False),
            'plot_vg_vf': lambda: resp.plot_vg_vf(freq_tol=freq_tol, plot_type='tas', show=False),
            'plot_kfreq_damping': lambda: resp.plot_kfreq_damping(freq_tol=freq_tol, plot_type='tas', show=False),
        }
        for name, plot in plots.items():
            fig = plot()[0]
            modes = legend_modes(fig)
            assert modes == modes_expected, f'{name}: legend modes={modes} expected={modes_expected}'
            plt.close('all')

    @unittest.skipIf(not IS_MATPLOTLIB, 'no matplotlib')
    def test_plot_kfreq_damping_legend_outside(self):
        """the x-kfreq legend is placed like the x-freq legend: right of the axes"""
        f06_filename = AERO_PATH / 'bah_plane' / 'bah_plane.f06'
        log = SimpleLogger(level=LOG_LEVEL)
        resps, data = make_flutter_response(
            f06_filename, f06_units='english_in', out_units='english_kt', log=log)
        resp = resps[1]

        plt.close('all')
        plots = {
            'plot_vg_vf': lambda: resp.plot_vg_vf(plot_type='tas', show=False),
            'plot_kfreq_damping': lambda: resp.plot_kfreq_damping(plot_type='tas', show=False),
        }
        x0_legends = {}
        for name, plot in plots.items():
            fig, (damp_axes, freq_axes) = plot()
            fig.canvas.draw()
            legend = damp_axes.get_legend()
            assert legend is not None, name
            legend_box = legend.get_window_extent()
            axes_box = damp_axes.get_window_extent()
            assert legend_box.x0 >= axes_box.x1, f'{name}: legend overlaps the axes; legend.x0={legend_box.x0} axes.x1={axes_box.x1}'
            x0_legends[name] = legend_box.x0 - axes_box.x1
            plt.close(fig)
        assert np.isclose(x0_legends['plot_vg_vf'], x0_legends['plot_kfreq_damping']), x0_legends

    @unittest.skipIf(not IS_MATPLOTLIB, 'no matplotlib')
    def test_plot_root_locus_legend(self):
        """
        The root locus legend matches the eas plots:
         - each entry shows the mode's symbol and color (same as its points)
         - the legend is outside, to the right of the axes
        """
        from matplotlib.colors import to_rgba
        f06_filename = AERO_PATH / 'bah_plane' / 'bah_plane.f06'
        log = SimpleLogger(level=LOG_LEVEL)
        resps, data = make_flutter_response(
            f06_filename, f06_units='english_in', out_units='english_kt', log=log)
        resp = resps[1]

        plt.close('all')
        for name, plot in [('plot_root_locus', resp.plot_root_locus), ('plot_vg', resp.plot_vg)]:
            fig, axes = plot(show=False)
            fig.canvas.draw()
            legend = axes.get_legend()
            handles = legend.legend_handles if hasattr(legend, 'legend_handles') else legend.legendHandles
            assert len(handles) == len(resp.modes), (name, len(handles))
            if name == 'plot_vg':
                # V-g points are on the lines (no velocity-scaled scatter)
                assert len(axes.collections) == 0, (name, len(axes.collections))
                for handle, text, line in zip(handles, legend.get_texts(), axes.get_lines()):
                    assert handle.get_marker() == line.get_marker(), f'{name}: {text.get_text()!r} symbol differs from its points'
                    assert handle.get_color() == line.get_color(), f'{name}: {text.get_text()!r} color differs from its points'
                    assert line.get_markersize() > 0, f'{name}: {text.get_text()!r} points are not visible'
            else:
                assert len(axes.collections) == len(resp.modes), (name, len(axes.collections))
            for handle, text, collection in zip(handles, legend.get_texts(), axes.collections):
                marker = handle.get_marker()
                assert marker not in {'', 'None', None}, f'{name}: {text.get_text()!r} has no symbol'
                assert handle.get_markersize() > 0, f'{name}: {text.get_text()!r} symbol is not visible'
                point_color = collection.get_facecolor()[0]
                assert np.allclose(to_rgba(handle.get_color()), point_color), \
                    f'{name}: {text.get_text()!r} color={handle.get_color()} points={point_color}'
                # the points use the same marker as the legend entry
                handle_path = handle._marker.get_path().transformed(handle._marker.get_transform())
                point_path = collection.get_paths()[0]
                assert np.allclose(handle_path.vertices, point_path.vertices), \
                    f'{name}: {text.get_text()!r} symbol differs from its points'

            legend_box = legend.get_window_extent()
            axes_box = axes.get_window_extent()
            assert legend_box.x0 >= axes_box.x1, f'{name}: legend overlaps the axes; legend.x0={legend_box.x0} axes.x1={axes_box.x1}'
            plt.close(fig)

    @unittest.skipIf(not IS_MATPLOTLIB, 'no matplotlib')
    def test_plot_legend_line_symbol_style(self):
        """
        The mode legend entries for freq, kfreq, root locus, and zimmerman
        show the line if lines are shown and the symbol if points are shown
        (e.g., line+symbol when both are shown)
        """
        f06_filename = AERO_PATH / '2_mode_flutter' / '0012_flutter.f06'  # PKNL for zimmerman
        log = SimpleLogger(level=LOG_LEVEL)
        resps, data = make_flutter_response(
            f06_filename, f06_units='english_in', out_units='english_in', log=log)
        resp = resps[1]

        plots = {
            'x-damp-freq': lambda: resp.plot_vg_vf(plot_type='eas', show=False)[0],
            'x-damp-kfreq': lambda: resp.plot_kfreq_damping(plot_type='eas', show=False)[0],
            'root-locus': lambda: resp.plot_root_locus(show=False)[0],
            'zimmerman': lambda: resp.plot_zimmerman(modes=[1, 2], show=False),
        }
        plt.close('all')
        for show_lines, show_points in [(True, True), (True, False), (False, True)]:
            resp.noline = not show_lines
            resp.set_symbol_settings(nopoints=not show_points)
            for name, plot in plots.items():
                fig = plot()
                legend = fig.axes[0].get_legend()
                handles = legend.legend_handles if hasattr(legend, 'legend_handles') else legend.legendHandles
                # mode entries ('Mode 1; 2.7 Hz', 'F(1, 2)'), not the crossing points ('Mode 2: g=0%; ...')
                entries = [(handle, text.get_text()) for handle, text in zip(handles, legend.get_texts())
                           if re.match(r'(Mode \d+; |Fs?\()', text.get_text())]
                assert len(entries) >= 2, (name, [text for handle, text in entries])
                for handle, text in entries:
                    has_line = handle.get_linestyle() not in {'None', '', ' '}
                    has_symbol = handle.get_marker() not in {'None', '', None} and handle.get_markersize() > 0
                    assert (has_line, has_symbol) == (show_lines, show_points), (
                        f'{name}: {text!r} legend line={has_line} symbol={has_symbol}; '
                        f'expected line={show_lines} symbol={show_points}')
                plt.close(fig)
        resp.noline = False
        resp.set_symbol_settings(nopoints=False)

    @unittest.skipIf(not IS_MATPLOTLIB, 'no matplotlib')
    def test_plot_point_size_root_locus_only(self):
        """
        The point size grows with velocity ONLY for the root locus;
        V-g and kfreq plots use a constant point size on the lines
        """
        f06_filename = AERO_PATH / '2_mode_flutter' / '0012_flutter.f06'
        log = SimpleLogger(level=LOG_LEVEL)
        resps, data = make_flutter_response(
            f06_filename, f06_units='english_in', out_units='english_in', log=log)
        resp = resps[1]

        plots = {
            'root-locus': lambda: resp.plot_root_locus(show=False),
            'vg': lambda: resp.plot_vg(plot_type='eas', show=False),
            'x-damp-kfreq': lambda: resp.plot_kfreq_damping(plot_type='eas', show=False),
            'kfreq-damp-freq': lambda: resp.plot_kfreq_damping2(show=False),
        }
        plt.close('all')
        for noline in [False, True]:
            resp.noline = noline
            for name, plot in plots.items():
                fig, unused_axes = plot()
                for axes in fig.axes:
                    sizes = [collection.get_sizes() for collection in axes.collections]
                    sizes = np.hstack(sizes) if sizes else np.zeros(0)
                    is_varied = len(sizes) > 1 and sizes.min() != sizes.max()
                    if name == 'root-locus':
                        assert is_varied, f'{name}: point size should grow with velocity'
                    else:
                        assert not is_varied, f'{name} noline={noline}: point size should be constant; sizes=[{sizes.min()}, {sizes.max()}]'
                        lines = axes.get_lines()[:len(resp.modes)]
                        assert all(line.get_markersize() > 0 for line in lines), f'{name} noline={noline}: points are not visible'
                        has_line = all(line.get_linestyle() not in {'None', '', ' '} for line in lines)
                        assert has_line == (not noline), f'{name} noline={noline}: line shown={has_line}'
                plt.close(fig)
        resp.noline = False

    @unittest.skipIf(not IS_MATPLOTLIB, 'no matplotlib')
    def test_plot_zimmerman_given_fig(self):
        """
        Tests the zimmerman plot draws into the given fig:
         - 2 modes: the given axes is used
         - N modes: an (N-1)x(N-1) grid with 1 subplot per mode pair
        """
        # zimmerman needs PKNL (eas); 40 modes
        f06_filename = MODEL_PATH / 'bwb' / 'bwb_saero_flutter.f06'
        if not f06_filename.exists():
            return
        log = SimpleLogger(level=LOG_LEVEL)
        resps, data = make_flutter_response(
            f06_filename, f06_units='english_in', out_units='english_kt', log=log)
        resp = resps[1]

        plt.close('all')
        fig = plt.figure()
        axes = fig.add_subplot(111)
        fig_out = resp.plot_zimmerman(fig=fig, axes=axes, modes=[5, 7], show=False)
        assert fig_out is fig
        assert plt.get_fignums() == [fig.number], plt.get_fignums()
        assert fig.axes == [axes], fig.axes
        labels = [line.get_label() for line in axes.lines]
        assert labels == ['F(5, 7)', 'Fs(5, 7)'], labels
        plt.close(fig)

        fig = plt.figure()
        axes = fig.add_subplot(111)
        resp.plot_zimmerman(fig=fig, axes=axes, modes=[5, 6, 7], show=False)
        assert plt.get_fignums() == [fig.number], plt.get_fignums()
        assert len(fig.axes) == 4, len(fig.axes)  # 2x2 grid
        npairs = sum(1 for ax in fig.axes if len(ax.lines))
        assert npairs == 3, npairs  # (5,6), (5,7), (6,7)
        plt.close(fig)

    def test_get_flutter_crossings(self):
        """
        Tests that a hump mode below the tolerance (1%)
        isn't flagged as a crossing
        """
        dirname = AERO_PATH / 'flutter_bug'
        f06_filename = dirname / 'bad_mode.f06'

        #log = SimpleLogger(level=LOG_LEVEL)
        # log = get_logger(log=None, level=False, encoding='utf-8')
        log = SimpleLogger(level=LOG_LEVEL)
        resps, data = make_flutter_response(f06_filename, f06_units='english_in', out_units='english_kt', log=log)
        assert data == {'matrices': {}}, data
        del data
        # print(resp)
        crossing_dict = {
            0.00: 0.01,
            0.03: 0.03,
        }
        resp = resps[1]
        vl_vf_crossing_dict, vd_crossing_dict = resp.get_flutter_crossings(
            crossing_dict,
            freq_round=2, eas_round=2,
            divergence_freq_tol=0.1)

        # raise RuntimeError(f'vl_vf_crossing_dict = {vl_vf_crossing_dict}')
        vl_vf_crossing_dict_expected = {
            0.0: {27:
                      [(0.0, np.array([193., 2.38, 0., 22.71]),
                             np.array([199., 2.49, 0., 69.59]),
                             np.array([193., 2.37, 0.107738, 33.78]))]},
            0.03: {27:
                      [(0.03, np.array([193., 2.38, 3.0e-2, 25.79]),
                              np.array([199., 2.49, 3.0e-2, 69.59]),
                              np.array([193., 2.37, 7.7738e-02, 33.78]))]}}

        assert len(vl_vf_crossing_dict) == len(vl_vf_crossing_dict_expected), list(vl_vf_crossing_dict.keys())
        for damping, data_dict in vl_vf_crossing_dict.items():
            data_dict_expected = vl_vf_crossing_dict_expected[damping]
            assert len(data_dict) == len(data_dict_expected)
            assert isinstance(data_dict, dict), type(data_dict)
            for mode, crossings_list in data_dict.items():
                crossings_list_expected = data_dict_expected[mode]
                assert isinstance(crossings_list, list), type(crossings_list)
                assert len(crossings_list) == len(crossings_list_expected)
                assert isinstance(crossings_list, list), type(crossings_list)

                for crossing, crossing_expected in zip(crossings_list, crossings_list_expected):
                    assert isinstance(crossing, tuple), type(crossing)
                    assert len(crossing) == len(crossing_expected), (crossing, crossing_expected)
                    for var, var_expected in zip(crossing, crossing_expected):
                        if isinstance(var, float):
                            assert np.allclose(var, var_expected)
                        else:
                            assert np.allclose(var, var_expected), f'damping={damping} mode={mode} var={var} var_expected={var_expected}'

        assert vd_crossing_dict == {0.0: {}}, vd_crossing_dict




    def test_plot_flutter_0012(self):
        """
        tests plot_flutter_f06

        has issues with writing the subcase...
        """
        dirname = AERO_PATH / '2_mode_flutter'
        f06_filename = dirname / '0012_flutter.f06'

        #log = SimpleLogger(level=LOG_LEVEL)
        # log = get_logger(log=None, level=False, encoding='utf-8')
        log = SimpleLogger(level=LOG_LEVEL)
        plot_flutter_f06(
            f06_filename,
            modes=[2],
            plot_type='alt',
            f06_units='si', out_units='english_ft',
            plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
            plot_kfreq_damping=True,
            plot=IS_MATPLOTLIB, show=False, log=log,
            close=True,
        )

        flutters, data = plot_flutter_f06(
            f06_filename,
            f06_units='si', out_units=None,
            plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
            plot_kfreq_damping=True,
            export_csv_filename=dirname/'nastran.csv',
            export_f06_filename=dirname/'nastran.f06',
            export_veas_filename=dirname/'nastran.veas',
            export_zaero_filename=dirname/'zaero.f06',
            vg_filename='vg_subcase_%i.png',
            vg_vf_filename='vg_vf_subcase_%i.png',
            kfreq_damping_filename='kfreq_damping_subcase_%i.png',
            root_locus_filename='root_locus_subcase_%i.png',
            modal_participation_filename='modal_participation_subcase_%i.png',
            plot=IS_MATPLOTLIB, show=False, log=log,
            close=True,
        )
        matrices = data['matrices']
        matrices['freq']
        matrices['MHH']
        matrices['BHH']
        matrices['KHH']
        flutter = flutters[1]
        assert flutter.results.shape == (2, 93, 12), flutter.results.shape
        if IS_SCIPY:
            fix_modes_2024(flutter)

        if IS_MATPLOTLIB:
            os.remove('vg_subcase_1.png')
            os.remove('vg_vf_subcase_1.png')
            os.remove('kfreq_damping_subcase_1.png')
            os.remove('root_locus_subcase_1.png')

            os.remove(dirname/'nastran.csv')
            os.remove(dirname/'nastran.f06')
            os.remove(dirname/'nastran.veas')
            os.remove(dirname/'zaero.f06')

        with self.assertRaises(NotImplementedError):
            plot_flutter_f06(
                f06_filename,
                plot_type='tas',
                f06_units='cat', out_units=None,
                plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
                plot_kfreq_damping=True,
                plot=IS_MATPLOTLIB, show=False, close=True, log=log)
        with self.assertRaises(NotImplementedError):
            plot_flutter_f06(
                f06_filename,
                plot_type='density',
                f06_units='si', out_units='english_ft',
                plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
                plot_kfreq_damping=True,
                show=False, close=True, log=log)

        flutters, mass = plot_flutter_f06(
            f06_filename,
            plot_type='rho',
            f06_units='si', out_units='english_ft',
            plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
            plot_kfreq_damping=True,
            plot=IS_MATPLOTLIB, show=False, close=True, log=log)
        #flutters[1].plot_zimmerman([1, 2], show=True)
        if IS_MATPLOTLIB:
            flutters[1].plot_zimmerman([1, 2], show=False)

        plot_flutter_f06(
            f06_filename,
            plot_type='freq',
            f06_units='si', out_units='english_ft',
            plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
            plot_kfreq_damping=True,
            plot=IS_MATPLOTLIB, show=False, clear=True, close=True, log=log)

        plot_flutter_f06(
            f06_filename,
            plot_type='kfreq',
            f06_units='si', out_units='english_ft',
            plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
            plot_kfreq_damping=True,
            plot=IS_MATPLOTLIB, show=False, clear=True, close=True, log=log)

        plot_flutter_f06(
            f06_filename,
            plot_type='ikfreq',
            f06_units='si', out_units='english_ft',
            plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
            plot_kfreq_damping=True,
            plot=IS_MATPLOTLIB, show=False, clear=True, close=True, log=log)

        plot_flutter_f06(
            f06_filename,
            modes=[2],
            plot_type='damp',
            f06_units='si', out_units='english_ft',
            plot_vg=True, plot_vg_vf=True, plot_root_locus=True,
            plot_kfreq_damping=True,
            plot=IS_MATPLOTLIB, show=False, clear=True, close=True, log=log)

        plot_type = 'eas'
        modes = None
        # xlim = [0., 500000.] # in/s
        xlim = None
        ylim_damping = [-0.2, 0.2]
        ylim_freq = None
        ylim_kfreq = None
        if IS_MATPLOTLIB:
            make_flutter_plots(modes, flutters, xlim, ylim_damping, ylim_freq, ylim_kfreq,
                               plot_type,
                               plot_vg=True, plot_vg_vf=True,
                               plot_root_locus=True, plot_kfreq_damping=True,
                               nopoints=True, noline=False,
                               # export_zaero_filename=export_zaero_filename,
                               # export_veas_filename=export_veas_filename,
                               # export_f06_filename=export_f06_filename,
                               # vg_filename=vg_filename,
                               # vg_vf_filename=vg_vf_filename,
                               # root_locus_filename=root_locus_filename,
                               # kfreq_damping_filename=kfreq_damping_filename,
                               show=False, clear=True, close=True)

            export_csv_filename = os.path.join(DIRNAME, 'csv_%d.csv')
            export_zaero_filename = os.path.join(DIRNAME, 'zaero_%d.f06')
            export_veas_filename = os.path.join(DIRNAME, 'flutter_%d.veas')
            export_f06_filename = os.path.join(DIRNAME, 'flutter_%d.f06')
            make_flutter_plots(modes, flutters, xlim, ylim_damping, ylim_freq, ylim_kfreq,
                               plot_type,
                               plot_vg=True, plot_vg_vf=True,
                               plot_root_locus=True, plot_kfreq_damping=True,
                               nopoints=True, noline=False,
                               export_csv_filename=export_csv_filename,
                               export_zaero_filename=export_zaero_filename,
                               export_veas_filename=export_veas_filename,
                               export_f06_filename=export_f06_filename,
                               # vg_filename=vg_filename,
                               # vg_vf_filename=vg_vf_filename,
                               # root_locus_filename=root_locus_filename,
                               # kfreq_damping_filename=kfreq_damping_filename,
                               show=False, clear=True, close=True)

    def test_cmd_line_plot_flutter_0012(self):
        log = SimpleLogger(level=LOG_LEVEL)
        f06_filename = AERO_PATH / '2_mode_flutter' / '0012_flutter.f06'
        ivel = '0'
        mode = '1:2'
        argv = [
            'f06', 'plot_145', str(f06_filename), '--eas',
            '--in_units', 'si', '--out_units', 'english_in',
            '--modal', ivel, mode,
            '--mag_tol', '0.1',
            '--modes', '1:', '--ylimdamp', '-.3:', '--export_csv',
            '--ncol', '2',
        ]
        orig_cwd = os.getcwd()
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmpdir:
            try:
                os.chdir(tmpdir)
                cmd_line_plot_flutter(argv=argv, plot=IS_MATPLOTLIB, show=False, log=log)
                cmd_line_f06(argv=argv, plot=IS_MATPLOTLIB, show=False, log=log)
            finally:
                os.chdir(orig_cwd)

    def test_cmd_line_plot_flutter_no_input_0012(self):
        """no input???"""
        log = SimpleLogger(level=LOG_LEVEL)
        f06_filename = AERO_PATH / '2_mode_flutter' / '0012_flutter.f06'
        argv = ['f06', 'plot_145', str(f06_filename), '--eas',
                '--out_units', 'english_in']
        orig_cwd = os.getcwd()
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmpdir:
            try:
                os.chdir(tmpdir)
                flutters = cmd_line_plot_flutter(argv=argv, plot=IS_MATPLOTLIB, show=False, log=log)
                cmd_line_f06(argv=argv, plot=IS_MATPLOTLIB, show=False, log=log)
            finally:
                os.chdir(orig_cwd)

    @unittest.skipIf(not IS_MATPLOTLIB, 'no matplotlib')
    def test_plot_func_0012(self):
        log = SimpleLogger(level=LOG_LEVEL)
        dirname = AERO_PATH / '2_mode_flutter'
        f06_filename = dirname / '0012_flutter.f06'
        zaero_filename = dirname / 'junk.zaero'
        flutters, data = make_flutter_response(f06_filename, f06_units='si', log=log)
        flutter = flutters[1]
        flutter.set_plot_settings(
            #figsize=(4,4),
            xtick_major_locator_multiple=[50.0, 50.0],
            ytick_major_locator_multiple=[0.05, None],
        )
        flutter.set_plot_options(noline=False)
        flutter.set_symbol_settings(
            nopoints=False,
            show_mode_number=False,
            point_spacing=3,
            markersize=None,
            #markersize=0,
        )
        flutter.plot_vg_vf(plot_type='eas')
        flutter.plot_vg(plot_type='eas')
        #---------------------------------
        flutter.set_plot_settings(figsize=(4, 4),)
        flutter.set_symbol_settings(
            nopoints=False,
            show_mode_number=True,
            point_spacing=3,
            markersize=None,
        )
        flutter.plot_vg_vf(plot_type='eas')
        flutter.plot_vg_vf(plot_type='eas', show_detailed_mode_info=True)
        flutter.plot_vg_vf(plot_type='eas', mode_switch_method='freq')
        flutter.plot_vg_vf(plot_type='eas', mode_switch_method='damping')
        with self.assertRaises(RuntimeError):
            flutter.plot_vg_vf(plot_type='eas', mode_switch_method='cat')
        flutter.plot_vg(plot_type='eas')
        flutter.export_to_zaero(zaero_filename)
        str(flutter.object_methods())

        flutter.set_symbol_settings(
            nopoints=False,
            show_mode_number=False,
            point_spacing=3,
            markersize=8,
        )
        flutter.plot_vg_vf(plot_type='eas')
        flutter.plot_vg(plot_type='eas')
        flutter.plot_kfreq_damping()
        flutter.plot_kfreq_damping2()

    def test_fix_modes_0012(self):
        log = SimpleLogger(level=LOG_LEVEL)
        f06_filename = AERO_PATH / '2_mode_flutter' / '0012_flutter.f06'
        flutters, mass = make_flutter_response(f06_filename, f06_units='si', log=log)
        flutter = flutters[1]
        if IS_SCIPY:
            fix_modes_2024(flutter)

    @unittest.skipIf(not IS_SCIPY, 'no scipy')
    def test_fix_modes_constant(self):
        """constant to check dxyz"""
        # nmodes, nvel
        eigr = np.array([
            [0., 1., 2.],
            [0., 1., 2.],
        ])
        eigi = np.array([
            [1., 1., 1.],
            [10., 10., 10.],
        ])
        nmodes, nvel = eigr.shape
        out = _fix_modes(eigr, eigi, nmodes, nvel, kmodes=0)

    @unittest.skipIf(not IS_SCIPY, 'no scipy')
    def test_fix_modes_linear(self):
        """constant to check dxyz"""
        # nmodes, nvel
        eigr = np.array([
            [0., 1., 2.],
            [0., 1., 2.],
        ])
        eigi = np.array([
            [1., 1., 1.],
            [0., .5, 1.1],
        ])
        nmodes, nvel = eigr.shape
        out = _fix_modes(eigr, eigi, nmodes, nvel, kmodes=0)

        def fix_modes_dumb(self):
            """
            steps
            1. sort by frequency
            """
            coeffs = [0, -40, -2, 0.5]
            x = np.linspace(-10, 13., num=100)
            y1 = coeffs[0] + coeffs[1] * x + coeffs[2] * x**2 + coeffs[3] * x**3

            coeffs2 = [-20, 5, 1, 0.1]
            y2 = coeffs[0] + coeffs[1] * x + coeffs[2] * x ** 2 + coeffs[3] * x ** 3

            fig = plt.Figure(1)
            ax = fig.gca()
            ax.plot(x, y1, label='y1')
            ax.plot(x, y2, label='y2')
            plt.grid(True)
            #plt.show()
            #flutter.sort_modes_by_freq(freq)


def fix_modes_2024(flutter: FlutterResponse,
                   kmodes: int=0,
                   debug: bool=False) -> None:
    ieigr = flutter.ieigr
    ieigi = flutter.ieigi
    eigr = flutter.results[:,]

    # results[imode, ivelocity, iresponse]
    eigr = flutter.results[:, :, ieigr]
    eigi = flutter.results[:, :, ieigi]
    nmodes, nvel, nresponses = flutter.results.shape

    out = _fix_modes(eigr, eigi, nmodes, nvel, kmodes=kmodes, debug=debug)
    outi_expected = np.arange(nmodes)
    out_expected = np.repeat(outi_expected, nvel).reshape(nmodes, nvel)
    if np.array_equal(out, out_expected):
        if debug:
            print('no mode switching')
    else:
        raise RuntimeError('mode_switching')
    return


def _fix_modes(eigr: np.ndarray,
               eigi: np.ndarray,
               nmodes: int, nvel: int,
               kmodes: int=0,
               debug: bool=False) -> np.ndarray:
    if kmodes == 0:
        kmodes = max(2, nmodes // 2)
    kmodes = min(kmodes, nmodes)
    # scipy.interpolate.interp1d(eigr, eigi)
    # scipy.interpolate.interp2d

    # all_data = [nmode, nvel, 2]
    all_data = np.dstack([eigr, eigi])
    data0 = np.column_stack([eigr[:, 0], eigi[:, 0]])
    assert np.array_equal(data0, all_data[:, 0, :])
    assert all_data.shape == (nmodes, nvel, 2), all_data.shape
    imode_expected = np.arange(nmodes, dtype='int32')

    # floats because ????
    ivelocity = np.arange(nvel, dtype='float64')

    data0 = all_data[:, 0, :]
    out = np.full((nmodes, nvel), -1, dtype='int32')
    out[:, 0] = np.arange(nmodes)
    tree0 = KDTree(data0)
    for ivel in range(1, nvel):
        # datai = [imode, 2=real/imag]
        datai = np.column_stack([eigr[:, ivel], eigi[:, ivel]])
        dxyz, ixyz = tree0.query(datai, k=kmodes)
        if debug:  # pragma: no cover
            print(f'\ndata0[{ivel}]:\n{data0}')
            print(f'datai[{ivel}]:\n{datai}')
            print(f'dxyz[{ivel}]:\n{dxyz}')
            print(f'ixyz[{ivel}]:\n{ixyz}')

        imode_next = ixyz[:, 0]
        iunique, idx, inv, counts = np.unique(
            imode_next,
            return_index=True,
            return_inverse=True,
            return_counts=True)

        assert counts.min() > 0, counts  # no points...
        isort = np.full(nmodes, -1)
        i1 = np.where(counts == 1)[0]
        i2 = np.where(counts > 1)[0]

        if len(i1):
            # fill the points with no mode switching
            #idx0_i1 = idx[i1]
            idx_i1 = inv[i1]
            try:
                iunique_idx = iunique[idx_i1]
                isort[idx_i1] = iunique[idx_i1]
            except IndexError:
                bad_index

        if len(i2):
            if debug:
                print(f'*ivel={ivel}: switching; i2={i2}')

            # multiple modes found the same closest point
            if ivel == 1:
                # first point
                raise NotImplementedError('not handling 2nd point')
            else:
                nx = ivel
                x = ivelocity[:ivel]
                assert len(x) == nx
                xi = ivel
                s = min(ivel-1, 5)
                eigri_predicted = np.empty((nmodes, 2), dtype='float64')

                # pack up the next predicted_eigris for all the modes
                # for imodei, imode in enumerate(i2):
                for imode in range(nmodes):
                    # all_data = [nmode, nvel, 2]
                    eigr_mode = all_data[imode, :ivel, 0]
                    eigi_mode = all_data[imode, :ivel, 1]
                    assert len(eigr_mode) == nx
                    if nx == 2:
                        # y2 = (y1-y0)/(x1-x0) * (x2-x0) + y0
                        #    = (y1-y0) * (x2-x0)/(x1-x0) + y0
                        #    = (y1-y0) * m + y0
                        #    = y1*m + y0 - y0*m
                        #    = y1*m + y0 * (1-m)
                        #
                        # let x[i] = [0, 1, 2, 3, ...]
                        # so m = (2-0)/(1-0) = (3-1)/(2-1) = 2
                        m = 2.0
                        yr0 = eigr_mode[-2]
                        yr1 = eigr_mode[-1]
                        eigrii = eigr_mode[-1]*m + eigr_mode[-2]*(1-m)
                        yi0 = eigi_mode[-2]
                        yi1 = eigi_mode[-1]
                        eigiii = eigi_mode[-1]*m + eigi_mode[-2]*(1-m)
                        #func_eigr = interp1d(x, eigr_mode, fill_value="extrapolate")
                        #func_eigi = interp1d(x, eigi_mode, fill_value="extrapolate")
                        #eigrii = func_eigr(xi)
                        #eigiii = func_eigi(xi)
                        if debug:
                            print(f'  eig_predicted[{imode+1}] = {eigrii} + {eigiii}j')
                        x = 1
                    else:
                        spline_eigr = splrep(x, eigr_mode, s=s)
                        spline_eigi = splrep(x, eigi_mode, s=s)
                        eigrii = splev(xi, spline_eigr)
                        eigiii = splev(xi, spline_eigi)
                    # eigri_predicted[imodei, :] = [eigrii, eigiii]
                    eigri_predicted[imode, :] = [eigrii, eigiii]

                # using the predicted_eigris, find the closest point
                etree = KDTree(eigri_predicted)
                adxyz, aixyz = tree0.query(datai, k=kmodes)
                aimode_next = aixyz[:, 0]

                isort_predicted = np.full(nmodes, -1)
                for imodei, imode in enumerate(aimode_next):
                    # if the predicted mode = the actual mode,
                    # default to not changing it (e.g., constant)
                    if imodei == imode:
                        isort_predicted[imodei] = imode

                imissing = np.where(isort_predicted == -1)[0]
                nmissing = len(imissing)
                if nmissing:
                    tree1 = KDTree(eigri_predicted[imissing, :])
                    # datai = [imode, 2=real/imag]
                    kmodesb = min(kmodes, nmissing)
                    bdxyz, bixyz = tree1.query(datai[imissing, :], k=kmodesb)
                    if nmissing == 1:
                        isort_predicted = imode_expected
                    else:
                        nmissing2
                        for imodei, imiss in enumerate(imissing):
                            asdf
                        isort_predicted
                else:
                    if 0:
                        aiunique, aidx, ainv, acounts = np.unique(
                            aimode_next,
                            return_index=True,
                            return_inverse=True,
                            return_counts=True)
                        assert acounts.min() > 0, acounts  # no points...
                        a1 = np.where(acounts == 1)[0]
                        a2 = np.where(acounts != 1)[0]
                        assert len(a1) == len(i2)
                        assert len(a2) == 0, a2
                        bbb
            isort = isort_predicted
        elif debug:
            print(f'ivel={ivel}: no switching')

        out[:, ivel] = isort
        imode_next
        data0 = all_data[:, ivel, :]
        tree0 = KDTree(data0)
    return out


class TestZaeroFlutter(unittest.TestCase):
    def test_zaero_gafa(self):
        from pyNastran.f06.dev.flutter.read_zaero_out import read_zaero_out
        #bdf_filename = AERO_EXAMPLES / 'flutter' / 'case6' / 'agardztran.bdf'
        f06_filename = AERO_EXAMPLES / 'flutter' / 'case6' / 'agardztran.out'
        png_filename = AERO_EXAMPLES / 'flutter' / 'case6' / 'agardztran.png'
        responses, mass = read_zaero_out(f06_filename, debug=False)
        # plot_sol_200(f06_filename, png_filename=png_filename,
        #              show=True)
        if len(responses) == 1:
            warnings.warn('nresponses=1 and should be 2')
        else:
            assert len(responses) == 2, list(responses.keys())


class TestF06Utils(unittest.TestCase):
    @unittest.skipIf(not IS_DEV, 'skipping plot_sol_200')
    def test_opt_aerobeam(self):
        """tests optimization"""
        log = SimpleLogger(level=LOG_LEVEL)
        f06_filename = AERO_PATH / 'aerobeam.f06'
        png_filename = AERO_PATH / 'aerobeam.png'
        if IS_MATPLOTLIB:
            plot_sol_200(f06_filename, png_filename=png_filename,
                         show=False, log=log)
        else:
            read_sol_200(f06_filename, log=log)
        argv = ['f06', 'plot_200', str(f06_filename)]
        cmd_line_f06(argv, plot=False, show=False, log=log)

    @unittest.skipIf(not IS_DEV, 'skipping plot_sol_200')
    def test_opt_mdb200(self):
        """tests optimization"""
        f06_filename = MODEL_PATH / 'other' / 'mdb200.f06'
        png_filename = MODEL_PATH / 'other' / 'mdb200.png'
        log = SimpleLogger(level=LOG_LEVEL)
        if IS_MATPLOTLIB:
            plot_sol_200(
                f06_filename, png_filename=png_filename,
                log=log, show=False)
        else:
            read_sol_200(f06_filename, log=log)

    def test_f06_trim_bwb(self):
        """tests f06_to_pressure_loads"""
        bdf_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.bdf'
        aerobox_caero_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.caero.bdf'
        f06_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.f06'
        loads_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.blk'
        nid_csv_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.nid'
        eid_csv_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.eid'
        log = SimpleLogger(level=LOG_LEVEL)
        model = read_bdf(bdf_filename, log=log)
        # export_caero_mesh(
        #     model,
        #     caero_bdf_filename=aerobox_caero_filename,
        #     is_aerobox_model=True,
        #     pid_method='caero',
        #     rotate_panel_angle_deg=45.,
        #     write_panel_xyz=False)
        export_caero_mesh(
            model,
            caero_bdf_filename=aerobox_caero_filename,
            is_aerobox_model=True,
            pid_method='caero',
            write_panel_xyz=True)

        # auto-generated files
        trim_results = f06_to_pressure_loads(
            f06_filename, aerobox_caero_filename,
            loads_filename,
            log=log, nlines_max=1_000_000, show=False, plot=IS_MATPLOTLIB)

        # set the file names?
        trim_results = f06_to_pressure_loads(
            f06_filename, aerobox_caero_filename,
            loads_filename,
            nid_csv_filename=nid_csv_filename,
            eid_csv_filename=eid_csv_filename,
            log=log, nlines_max=1_000_000, show=False, plot=IS_MATPLOTLIB)

        argv = [
            'f06', 'plot_144', str(f06_filename),
            '--aerobox', str(aerobox_caero_filename)]
        #log = SimpleLogger(level=LOG_LEVEL)
        cmd_line_f06(argv=argv, plot=IS_MATPLOTLIB,
                     show=False, log=log)

        argv = ['f06', 'plot_144', str(f06_filename)]
        cmd_line_f06(argv=argv, plot=IS_MATPLOTLIB,
                     show=False, log=log)

        # --- hinge moment derivatives ---
        out_dict = read_f06_trim(f06_filename, log=log, nlines_max=1_000_000,
                                 debug=None)
        hmd = out_dict['trim_results'].hinge_moment_derivatives
        assert len(hmd) == 1, f'expected 1 hinge moment entry, got {len(hmd)}'
        assert (1, 'TFLAP') in hmd

        hm = hmd[(1, 'TFLAP')]
        assert hm.cs_name == 'TFLAP'
        assert hm.subcase == 1
        assert hm.mach == 0.789
        assert hm.q == 1.5
        assert hm.cref == 1.0
        assert hm.sref == 1.0

        expected_names = ['ANGLEA', 'PITCH', 'URDD3', 'URDD5', 'TFLAP']
        assert list(hm.names) == expected_names, f'names mismatch: {list(hm.names)}'
        assert hm.data.shape == (5, 5), f'data shape {hm.data.shape} != (5, 5)'

        # columns: rigid, elastic_restrained, elastic_unrestrained,
        #          inertial_restrained, inertial_unrestrained
        assert np.isclose(hm.data[0, 0], -1.182591e+06, rtol=1e-5)
        assert np.isclose(hm.data[4, 2], -3.332897e+06, rtol=1e-5)
        assert np.allclose(hm.data[:, 3], 0.0)
        assert np.allclose(hm.data[:, 4], 0.0)

        # test get_stats and write_f06
        stats = hm.get_stats()
        assert 'TFLAP' in stats

        import io
        f06_out = io.StringIO()
        hm.write_f06(f06_out, header=[], page_stamp='PAGE %d\n', page_num=1)
        written = f06_out.getvalue()
        assert 'H I N G E' in written
        assert 'TFLAP' in written
        assert 'ANGLEA' in written
        assert 'AT REFERENCE' not in written

    def test_f06_trim_bwb_force(self):
        """tests f06_to_pressure_loads force/moment path"""
        bdf_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.bdf'
        aerobox_caero_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.caero.bdf'
        f06_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim.f06'
        loads_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim_force.blk'
        nid_csv_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim_force.nid'
        eid_csv_filename = MODEL_PATH / 'bwb' / 'bwb_saero_trim_force.eid'
        log = SimpleLogger(level=LOG_LEVEL)
        model = read_bdf(bdf_filename, log=log)
        export_caero_mesh(
            model,
            caero_bdf_filename=aerobox_caero_filename,
            is_aerobox_model=True,
            pid_method='caero',
            write_panel_xyz=False)

        trim_results = f06_to_pressure_loads(
            f06_filename, aerobox_caero_filename,
            loads_filename,
            nid_csv_filename=nid_csv_filename,
            eid_csv_filename=eid_csv_filename,
            log=log, nlines_max=1_000_000)

        # verify force data was written
        assert loads_filename.exists(), f'{loads_filename} not found'
        with open(loads_filename) as f:
            loads_text = f.read()
        assert 'FORCE' in loads_text, 'no FORCE cards in loads file'
        assert 'MOMENT' in loads_text, 'no MOMENT cards in loads file'

        # verify CSV has Fz/My columns
        with open(nid_csv_filename) as f:
            header = f.readline()
        assert 'Fz_Sub' in header, f'Fz not in nid csv header: {header}'
        assert 'My_Sub' in header, f'My not in nid csv header: {header}'

        with open(eid_csv_filename) as f:
            header = f.readline()
        assert 'Fz_Sub' in header, f'Fz not in eid csv header: {header}'
        assert 'My_Sub' in header, f'My not in eid csv header: {header}'

    def test_f06_trim_freedlm(self):
        """tests read_f06_trim"""
        bdf_filename = AERO_PATH / 'freedlm' / 'freedlm.bdf'
        caero_filename = AERO_PATH / 'freedlm' / 'freedlm_caero.bdf'
        model = read_bdf(bdf_filename, debug=None)
        export_caero_mesh(
            model,
            caero_bdf_filename=caero_filename,
            is_aerobox_model=True,
            pid_method='caero',
            write_panel_xyz=True)
        model2 = read_bdf(bdf_filename, debug=None)
        #print(f'nnodes = {len(model2.nodes)}')
        #print(f'nelements = {len(model2.elements)}')

        f06_filename = AERO_PATH / 'freedlm' / 'freedlm.f06'
        trim_results = read_f06_trim(
            f06_filename,
            log=None, nlines_max=1_000_000, debug=None)['trim_results']
        assert len(trim_results.aero_force.keys()) == 2
        assert len(trim_results.aero_pressure.keys()) == 2
        assert len(trim_results.controller_state.keys()) == 2
        assert len(trim_results.trim_variables.keys()) == 2
        assert len(trim_results.structural_monitor_loads.keys()) == 2
        keys = list(trim_results.aero_pressure)
        key0 = keys[0]
        #print(f'keys = {list(trim_results.aero_pressure.keys())}')
        apress = trim_results.aero_pressure[key0]
        # print(trim_results.aero_force[key0])
        nids = apress.nodes
        press = apress.pressure

        aforce = trim_results.aero_force[key0]
        nids = aforce.nodes
        force = aforce.force

        # --- hinge moment derivatives (2 subcases, 1 control surface) ---
        hmd = trim_results.hinge_moment_derivatives
        assert len(hmd) == 2, f'expected 2 hinge moment entries, got {len(hmd)}'
        assert (1, 'ELEV_L') in hmd
        assert (2, 'ELEV_L') in hmd

        hm1 = hmd[(1, 'ELEV_L')]
        assert hm1.cs_name == 'ELEV_L'
        assert hm1.subcase == 1
        assert hm1.mach == 0.4
        assert hm1.q == 1.65

        assert len(hm1.names) == 16
        assert hm1.data.shape == (16, 5)
        assert 'ELEV_L' in list(hm1.names)
        assert 'ANGLEA' in list(hm1.names)
        assert 'URDD3' in list(hm1.names)

        # ELEV_L rigid derivative
        assert np.isclose(hm1.data[0, 0], -9.655379e+02, rtol=1e-5)
        # PITCH elastic_restrained
        pitch_idx = list(hm1.names).index('PITCH')
        assert np.isclose(hm1.data[pitch_idx, 1], 3.824662e+03, rtol=1e-5)

        # subcase 2 should have same structure
        hm2 = hmd[(2, 'ELEV_L')]
        assert hm2.subcase == 2
        assert hm2.data.shape == hm1.data.shape
        assert list(hm2.names) == list(hm1.names)

    def test_f06_trim_aerobeam(self):
        """tests read_f06_trim"""
        f06_filename = AERO_PATH / 'aerobeam.f06'
        trim_results = read_f06_trim(f06_filename,
                                     log=None, nlines_max=1_000_000, debug=None)['trim_results']
        assert len(trim_results.aero_force.keys()) == 0
        assert len(trim_results.aero_pressure.keys()) == 0
        assert len(trim_results.controller_state.keys()) == 2
        assert len(trim_results.trim_variables.keys()) == 2
        assert len(trim_results.structural_monitor_loads.keys()) == 2

    #def test_f06_trim_cpmopt(self):
        #"""tests read_f06_trim"""
        #f06_filename = MODEL_PATH / 'aero' / 'cpmopt.f06'
        #trim_results = read_f06_trim(f06_filename,
        #                             log=None, nlines_max=1_000_000, debug=None)['trim_results']
        #assert len(trim_results.aero_force.keys()) == 0
        #assert len(trim_results.aero_pressure.keys()) == 0
        #assert len(trim_results.controller_state.keys()) == 4
        #assert len(trim_results.trim_variables.keys()) == 4
        #assert len(trim_results.structural_monitor_loads.keys()) == 4

    def test_split_float_colon(self):
        """tests split_float_colon"""
        a = split_float_colons('1:')
        b = split_float_colons('1:5')
        c = split_float_colons(':4')
        d = split_float_colons(None)

        assert a == [1.0, None], a
        assert b == [1.0, 5.0], b
        assert c == [None, 4.0], c
        assert d is None, d
        with self.assertRaises(AssertionError):
            split_float_colons('1:5:2')

    def test_split_int_colon(self):
        """tests split_int_colon"""
        a = split_int_colon('1:5')
        assert a == [1, 2, 3, 4, 5], a

        b = split_int_colon('1:5:2')
        assert b == [1, 3, 5], b

        ## TODO: wrong?
        b2 = split_int_colon('1:6:2')
        assert b2 == [1, 3, 5], b2

        c = split_int_colon(':4')
        assert c == [0, 1, 2, 3, 4], c

        d = split_int_colon('1:5,10:15')
        assert d == [1, 2, 3, 4, 5, 10, 11, 12, 13, 14, 15], d

        e = split_int_colon('10:15,1:5')
        assert e == [1, 2, 3, 4, 5, 10, 11, 12, 13, 14, 15], e

        f = split_int_colon('1,3,5')
        assert f == [1, 3, 5], f

    def test_parse_real_row_lines(self):
        lines = [
            '        1)    1.1010E+01  1.3762E+00 -4.2021E+00 -5.2526E-01',
        ]
        row1, data1 = _parse_real_row_lines(lines)
        assert np.array_equal(row1, [1, 2, 3, 4])
        assert np.array_equal(data1, [1.1010E+01, 1.3762E+00, -4.2021E+00, -5.2526E-01])

    def test_parse_complex_row_lines(self):
        lines = [
            '        1) -3.5846E+01,-1.3275E+02  -1.5510E+01, 2.3578E-01  -3.2339E+01,-4.9373E+00   6.8078E+01, 1.3428E+01   3.0262E+01, 2.4554E+01',
            '        6)  1.5360E-04,-1.1042E-04  -4.7606E-04, 2.3069E-04   1.0359E-03,-1.5668E-04  -1.3075E-03, 7.8472E-04   2.3471E-04,-4.8359E-04',
        ]
        row1, data1 = _parse_complex_row_lines(lines)
        assert np.array_equal(row1, [1, 2, 3, 4, 5,
                                        6, 7, 8, 9, 10]), row1
        reals = [
            -3.5846E+01, -1.5510E+01, -3.2339E+01,  6.8078E+01, 3.0262E+01,
            1.5360E-04,  -4.7606E-04,  1.0359E-03, -1.3075E-03, 2.3471E-04]
        imags = [
            -1.3275E+02, 2.3578E-01, -4.9373E+00, 1.3428E+01,  2.4554E+01,
            -1.1042E-04, 2.3069E-04, -1.5668E-04, 7.8472E-04, -4.8359E-04]
        assert np.array_equal(data1.real, reals)
        assert np.array_equal(data1.imag, imags)

        lines = [
            '        1) -3.5846E+01,-1.3275E+02',
            '        6)  1.5360E-04,-1.1042E-04',
        ]
        row2, data2 = _parse_complex_row_lines(lines)
        assert np.array_equal(row2, [1, 6])
        assert np.array_equal(data2.real, [-3.5846E+01, 1.5360E-04])
        assert np.array_equal(data2.imag, [-1.3275E+02, -1.1042E-04])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
