"""
defines:
 - cmd_line_plot_flutter()
 - cmd_line_plot_trim()
 - cmd_line_plot_optimization()
 - cmd_line_degif()
 - cmd_line()

"""
from __future__ import annotations
import argparse
import os
import sys
from typing import Optional, TYPE_CHECKING

import pyNastran
from pyNastran.utils import PathLike, print_bad_path

#import matplotlib
#matplotlib.use('Qt5Agg')
#from pyNastran.gui.matplotlib_backend import  matplotlib_backend
#print(matplotlib_backend)
#matplotlib.use(matplotlib_backend)
#from pyNastran.gui.qt_version import qt_version

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.f06.flutter_response import FlutterResponse


def cmd_line_plot_trim(argv=None, plot: bool=True, show: bool=True,
                       log: Optional[SimpleLogger]=None):
    """the interface to ``f06 plot_144`` on the command line"""
    if argv is None:  # pragma: no cover
        argv = sys.argv
    ver = str(pyNastran.__version__)

    parser = argparse.ArgumentParser(
        prog='f06 plot_144',
        epilog='Examples:\n  f06 plot_144 model.f06\n',
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('F06_FILENAME', help='path to input F06 file', type=str)

    bdf_aero_group = parser.add_mutually_exclusive_group()
    bdf_aero_group.add_argument('--bdf', type=str, help='path to input BDF file containing CAEROs')
    bdf_aero_group.add_argument('--aerobox', type=str, help='path to exported CAERO file')

    parser.add_argument('--cp', help='plot Cp (pressure coefficients)', action='store_true')
    parser.add_argument('--force', help='plot aerodynamic forces (Fz)', action='store_true')
    parser.add_argument('--moment', help='plot aerodynamic moments (My)', action='store_true')
    parser.add_argument('--debug', help='add debug messages', action='store_true')
    parser.add_argument('-v', '--version', action='version', version=ver)
    args = parser.parse_args(args=argv[2:])

    f06_filename = args.F06_FILENAME
    aerobox_caero_filename = args.aerobox
    bdf_filename = args.bdf
    plot_cp = args.cp
    plot_force = args.force
    plot_moment = args.moment
    debug = args.debug

    dirname = os.path.dirname(f06_filename)
    base, ext = os.path.splitext(f06_filename)
    if aerobox_caero_filename is None:
        if bdf_filename is None:
            bdf_filename = base + '.bdf'
        assert os.path.exists(bdf_filename), print_bad_path(bdf_filename)

        from pyNastran.bdf.mesh_utils.aero.export_caero_mesh import export_caero_mesh
        base_bdf, ext_bdf = os.path.splitext(bdf_filename)
        aerobox_caero_filename = f'{base_bdf}.aerobox{ext_bdf}'
        export_caero_mesh(
            bdf_filename,
            caero_bdf_filename=aerobox_caero_filename,
            is_aerobox_model=True,
            pid_method='caero',
            write_panel_xyz=False)

    assert os.path.exists(aerobox_caero_filename), print_bad_path(aerobox_caero_filename)
    assert isinstance(aerobox_caero_filename, PathLike), aerobox_caero_filename
    loads_filename = os.path.join(dirname, 'loads.blk')
    base = os.path.splitext(f06_filename)[0]
    if f06_filename.lower().endswith(('.bdf', '.op2')):
        f06_filename = base + '.f06'

    from cpylog import get_logger
    from pyNastran.f06.f06_to_pressure_loads import f06_to_pressure_loads
    nid_csv_filename = os.path.join(dirname, 'nid_pyNastran.csv')
    eid_csv_filename = os.path.join(dirname, 'eid_pyNastran.csv')

    log = get_logger(log, debug, encoding='utf-8')
    loads = f06_to_pressure_loads(f06_filename,
                                  aerobox_caero_filename,
                                  loads_filename,
                                  nid_csv_filename=nid_csv_filename,
                                  eid_csv_filename=eid_csv_filename,
                                  log=log,
                                  nlines_max=1_000_000,
                                  debug=False,
                                  plot_cp=plot_cp,
                                  plot_force=plot_force,
                                  plot_moment=plot_moment)
    return loads


def cmd_line_degif(argv=None, plot: bool=True, show: bool=True,
                   log: Optional[SimpleLogger]=None) -> None:
    """the interface to ``f06 degif``; splits a GIF into PNG frames"""
    if argv is None:  # pragma: no cover
        argv = sys.argv
    ver = str(pyNastran.__version__)

    parser = argparse.ArgumentParser(prog='f06 degif')
    parser.add_argument('GIF_FILENAME', help='path to input GIF file', type=str)
    parser.add_argument('-v', '--version', action='version', version=ver)
    args = parser.parse_args(args=argv[2:])

    gif_filename = args.GIF_FILENAME
    from PIL import Image

    # Open the static GIF image
    # with Image.open("image.gif") as img:
    #     # Save the file as a PNG
    #     img.save("output.png", "PNG")

    dirname = os.path.dirname(gif_filename)
    basename = os.path.basename(gif_filename)
    gif_dirname = os.path.splitext(basename)[0]
    output_folder = os.path.join(dirname, gif_dirname)
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    with Image.open(gif_filename) as img:
        frame_num = 0

        while True:
            # Define a unique filename for each frame
            frame_filename = os.path.join(output_folder, f"frame_{frame_num:03d}.png")

            # Convert the frame to RGBA to preserve transparency correctly
            frame_rgba = img.convert("RGBA")
            frame_rgba.save(frame_filename, "PNG")

            print(f"Saved: {frame_filename}")
            frame_num += 1

            try:
                # Move to the next frame in the animation sequence
                img.seek(img.tell() + 1)
            except EOFError:
                # Break the loop when the end of the GIF file is reached
                break


# options whose value may start with '-' (e.g., ``--ylimdamp -.3:``)
NEGATIVE_VALUE_OPTIONS_145 = {
    '--xlim', '--ylimdamp', '--ylimfreq', '--vd_limit', '--damping_limit',
    '--freq_tol', '--freq_tol_remove', '--mag_tol',
}


def _join_negative_values(argv: list[str], options: set[str]) -> list[str]:
    """
    Joins ``['--opt', '-value']`` into ``['--opt=-value']``.

    Notes
    -----
    argparse treats a value such as ``-.3:`` as an unknown option, so
    ``--ylimdamp -.3:`` fails with "expected one argument".
    ``--ylimdamp=-.3:`` parses correctly.
    """
    argv2 = []
    i = 0
    nargs = len(argv)
    while i < nargs:
        arg = argv[i]
        if arg in options and i + 1 < nargs and argv[i + 1].startswith('-'):
            argv2.append(f'{arg}={argv[i + 1]}')
            i += 2
            continue
        argv2.append(arg)
        i += 1
    return argv2


def cmd_line_plot_flutter(argv=None, plot: bool=True, show: bool=True,
                          log: Optional[SimpleLogger]=None) -> dict[int, FlutterResponse]:
    """the interface to ``f06 plot_145`` on the command line"""
    from pyNastran.f06.parse_flutter import plot_flutter_f06, float_types
    if argv is None:  # pragma: no cover
        argv = sys.argv

    is_gui = '--gui' in argv
    is_trade = '--trade' in argv
    if is_trade:
        is_gui = True
        argv.remove('--trade')
        from pyNastran.f06.dev.flutter.gui.gui_flutter_plot import main as gui_flutter
    elif is_gui:
        argv.remove('--gui')
        from pyNastran.f06.dev.flutter.gui.gui_flutter import main as gui_flutter

    if len(argv) == 2 and is_gui:
        gui_flutter()
        return

    ver = str(pyNastran.__version__)
    units = ['si', 'si_mm', 'english_in', 'english_ft', 'english_kt']
    epilog = (
        'Units:\n'
        '  si         (kg, m, s) -> m/s\n'
        '  si_mm      (Mg, mm, s) -> mm/s\n'
        '  english_ft (slug/ft^3, ft, s) -> ft/s\n'
        '  english_in (slinch/in^3, in, s) -> in/s\n'
        '  english_kt (slinch/in^3, nm, s) -> knots (out_units only)\n'
        '\n'
        'Examples:\n'
        '  f06 plot_145 model.f06\n'
        '  f06 plot_145 model.f06 --modes 1:10\n'
        '  f06 plot_145 model.f06 --eas --in_units english_in --out_units english_kt --vd_limit 200 --freq_tol 1.0\n'
        '  f06 plot_145 model.f06 --modal 0 2:4 --mag_tol 0.1\n'
        '  f06 plot_145 model.f06 --gui\n'
    )
    parser = argparse.ArgumentParser(
        prog='f06 plot_145', epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('F06_FILENAME', help='path to input F06 file', type=str)

    xaxis = parser.add_argument_group('x-axis for V-g/V-f (default=--tas)')
    xaxis_group = xaxis.add_mutually_exclusive_group()
    xaxis_group.add_argument('--tas', dest='plot_type', action='store_const', const='tas',
                             help='plot true airspeed (default)')
    xaxis_group.add_argument('--eas', dest='plot_type', action='store_const', const='eas',
                             help='plot equivalent airspeed')
    xaxis_group.add_argument('--density', '--rho', dest='plot_type', action='store_const', const='rho',
                             help='plot density')
    xaxis_group.add_argument('--mach', dest='plot_type', action='store_const', const='mach',
                             help='plot Mach number')
    xaxis_group.add_argument('--alt', dest='plot_type', action='store_const', const='alt',
                             help='plot altitude')
    xaxis_group.add_argument('--q', dest='plot_type', action='store_const', const='q',
                             help='plot dynamic pressure')
    xaxis_group.add_argument('--index', dest='plot_type', action='store_const', const='index',
                             help='plot the index')

    plots = parser.add_argument_group('additional plots')
    plots.add_argument('--rootlocus', action='store_true', help='plots a root locus')
    plots.add_argument('--kfreq', action='store_true', help='plots a kfreq-g/kfreq-f plot')
    plots.add_argument('--modal', nargs=2, metavar=('IVEL', 'MODE'),
                       help='make a modal participation plot')

    parser.add_argument('--in_units', default='si', type=str.lower, choices=units,
                        help='the input unit system (default=si)')
    parser.add_argument('--out_units', type=str.lower, choices=units,
                        help='the output unit system (default=in_units)')

    parser.add_argument('--modes', help='the modes to plot (e.g. 1:10,20:22)')
    parser.add_argument('--subcases', help='the subcases to plot (e.g. 1,3)')
    parser.add_argument('--xlim', help='the velocity limits (default=no limit)')
    parser.add_argument('--ylimdamp', default='-0.3:0.3',
                        help='the damping limits (default=-0.3:0.3)')
    parser.add_argument('--ylimfreq', help='the frequency limits (default=no limit)')
    parser.add_argument('--ncol', type=int, default=0,
                        help='the number of columns for the legend')
    parser.add_argument('--nopoints', action='store_true', help="don't plot the points")
    parser.add_argument('--noline', action='store_true', help="don't plot the lines")
    parser.add_argument('--rhoref', action='store_true',
                        help='use sea level rho0 (density is actually density ratio; rho/rhoSL)')
    parser.add_argument('--vd_limit', type=float, help='add a Vd and 1.15*Vd line')
    parser.add_argument('--damping_limit', type=float, help='add a damping limit')
    parser.add_argument('--freq_tol', type=float, default=-1.0,
                        help='the delta frequency tolerance for Vg-Vf and kfreq to dash a line')
    parser.add_argument('--freq_tol_remove', type=float, default=-1.0,
                        help='the delta frequency tolerance for Vg-Vf and kfreq to hide a line')
    parser.add_argument('--mag_tol', type=float, default=-1.0,
                        help='the magnitude tolerance for modal participation')
    parser.add_argument('--export_zaero', action='store_true', help='export a ZAERO file')
    parser.add_argument('--export_csv', action='store_true', help='export a CSV file')
    parser.add_argument('--export_f06', action='store_true', help='export an F06 file (temporary)')
    parser.add_argument('--zaero', action='store_true', help='flag a ZAERO file')
    parser.add_argument('-v', '--version', action='version', version=ver)
    args = parser.parse_args(args=_join_negative_values(argv[2:], NEGATIVE_VALUE_OPTIONS_145))

    f06_filename = args.F06_FILENAME
    base = os.path.splitext(f06_filename)[0]
    if f06_filename.lower().endswith(('.bdf', '.op2')):
        f06_filename = base + '.f06'

    if is_gui:
        gui_flutter(f06_filename)
        return
    is_zaero = args.zaero
    modes = split_int_colon(args.modes, start_value=1)

    subcases = None
    if args.subcases:
        subcases = split_int_colon(args.subcases, start_value=1)

    xlim = [None, None]
    if args.xlim:
        xlim = split_float_colons(args.xlim)
    ylim_damping = split_float_colons(args.ylimdamp)
    ylim_freq = [None, None]
    if args.ylimfreq:
        ylim_freq = split_float_colons(args.ylimfreq)

    ivelocity = None
    mode = None
    if args.modal:
        ivelocity = int(args.modal[0])
        mode = split_int_colon(args.modal[1], start_value=1)

    use_rhoref = args.rhoref
    ncol = args.ncol

    # the default units is in SI because there isn't a great default unit
    # system for English.  Better to just make it easy for one system.
    # I rarely want my --out_units to be english_in (I use english_kt), whereas
    # SI has consistent in_units/out_units.
    in_units = args.in_units

    # The default used to be SI, but it's really weird when I'm working in
    # English units and my output is in SI
    out_units = in_units if args.out_units is None else args.out_units

    plot_type = args.plot_type
    if plot_type is None:
        plot_type = 'tas'
        sys.stderr.write('plot_type not set; assumed to be --tas\n')

    vd_limit = args.vd_limit
    damping_limit = args.damping_limit
    freq_tol = args.freq_tol
    freq_tol_remove = args.freq_tol_remove
    mag_tol = args.mag_tol

    plot_kfreq_damping = args.kfreq
    plot_root_locus = args.rootlocus
    nopoints = args.nopoints
    noline = args.noline

    export_f06 = args.export_f06
    export_csv = args.export_csv
    export_zaero = args.export_zaero

    base = os.path.splitext(os.path.basename(f06_filename))[0]
    export_f06_filename = None if export_f06 is False else 'nastran.f06'
    export_zaero_filename = None if export_zaero is False else 'nastran.zaero'
    export_veas_filename = None if export_zaero is False else 'nastran.veas'

    # TODO: need a new parameter
    export_csv_filename = None if export_csv is None else base + '.plot_145_subcase_%d.csv'

    # TODO why does export_zona break this?
    vg_filename = None if export_zaero is None else f'vg_{base}_subcase_%d.png'
    vg_vf_filename = None if export_zaero is None else f'vg_vf_{base}_subcase_%d.png'
    kfreq_damping_filename = None if export_zaero is None else f'kfreq_damping_{base}_subcase_%d.png'
    root_locus_filename = None if export_zaero is None else f'root_locus_{base}_subcase_%d.png'
    modal_participation_filename = None if export_zaero is None else f'modal_participation_{base}_subcase_%d.png'
    if not plot:
        return

    assert vd_limit is None or isinstance(vd_limit, float_types), vd_limit
    assert damping_limit is None or isinstance(damping_limit, float_types), damping_limit

    ylim_kfreq = None
    if is_zaero:
        plot_vg = False
        plot_vg_vf = False
        from pyNastran.f06.dev.flutter.read_zaero_out import read_zaero_out, SimpleLogger
        log = SimpleLogger(level='debug')
        flutters, mass = read_zaero_out(f06_filename, log=log)

        from pyNastran.f06.parse_flutter import make_flutter_plots
        make_flutter_plots(modes, flutters, xlim, ylim_damping, ylim_freq, ylim_kfreq,
                           plot_type,
                           plot_vg, plot_vg_vf, plot_root_locus, plot_kfreq_damping,
                           nopoints, noline, ncol=ncol,
                           ivelocity=ivelocity, mode=mode,
                           vd_limit=vd_limit, damping_limit=damping_limit,
                           freq_tol=freq_tol, freq_tol_remove=freq_tol_remove,
                           mag_tol=mag_tol,
                           export_csv_filename=export_csv_filename,
                           export_zaero_filename=export_zaero_filename,
                           export_veas_filename=export_veas_filename,
                           export_f06_filename=export_f06_filename,
                           vg_filename=vg_filename,
                           vg_vf_filename=vg_vf_filename,
                           root_locus_filename=root_locus_filename,
                           modal_participation_filename=modal_participation_filename,
                           kfreq_damping_filename=kfreq_damping_filename,
                           subcases=subcases,
                           show=show, clear=False, close=False)
        return flutters

    flutter_responses = plot_flutter_f06(
        f06_filename, modes=modes,
        subcases=subcases,
        plot_type=plot_type,
        f06_units=in_units,
        out_units=out_units,
        plot_root_locus=plot_root_locus, plot_vg_vf=True, plot_vg=False,
        plot_kfreq_damping=plot_kfreq_damping,
        xlim=xlim,
        ylim_damping=ylim_damping, ylim_freq=ylim_freq, ylim_kfreq=ylim_kfreq,
        vd_limit=vd_limit,
        damping_limit=damping_limit,
        freq_tol=freq_tol, freq_tol_remove=freq_tol_remove,
        mag_tol=mag_tol,
        use_rhoref=use_rhoref,
        ivelocity=ivelocity, mode=mode,
        nopoints=nopoints,
        noline=noline,
        ncol=ncol,
        export_csv_filename=export_csv_filename,
        export_veas_filename=export_veas_filename,
        export_zaero_filename=export_zaero_filename,
        export_f06_filename=export_f06_filename,
        vg_filename=vg_filename,
        vg_vf_filename=vg_vf_filename,
        root_locus_filename=root_locus_filename,
        modal_participation_filename=modal_participation_filename,
        kfreq_damping_filename=kfreq_damping_filename, show=show, log=log)
    return flutter_responses


def split_float_colons(string_values: str | None) -> list[float]:
    """
    Uses numpy-ish syntax to parse a set of two floats.  Blanks are interpreted as None.

    Parse the following:
       1:10
       1:
       :100
       1.1:200
       1:300.
    """
    if string_values:
        assert ',' not in string_values, string_values
        sline = string_values.split(':')
        assert len(sline) <= 2, sline

        values = []
        for svalue in sline:
            if svalue == '':
                val = None
            else:
                val = float(svalue)
            values.append(val)
    else:
        assert string_values is None, None
        values = None  # all values
    return values


def split_int_colon(modes: str, nmax: int=1000,
                    start_value: int=0) -> list[int]:
    """
    Uses numpy-ish syntax to parse a set of integers.  Values are inclusive.
    Blanks are interpreted as 0 unless start_value is specified.

    Parse the following:
       1:10
       1:
       :100
       1:5:2
       :5,11:15:2,10:20
       1,3:

    """
    modes2 = []
    if modes is not None:
        assert isinstance(modes, str), modes
        smodes = modes.strip().split(',')
        for mode in smodes:
            mode = mode.strip()
            if ':' in mode:
                smode = mode.split(':')
                if len(smode) == 2:
                    #start_str, stop_str = smode
                    if smode[0] == '':
                        smode[0] = start_value
                    istart = int(smode[0])

                    if smode[1] == '':
                        iend = None
                        modes2 = slice(istart, nmax)
                        assert len(smode) == 2, smode
                    else:
                        iend = int(smode[1])
                        assert iend > istart, f'smode={smode}; istart={istart} iend={iend}'
                        modes2 += list(range(istart, iend + 1))
                elif len(smode) == 3:
                    #start_str, stop_str, step_str = smode
                    if smode[0] == '':
                        smode[0] = start_value
                    istart = int(smode[0])

                    if smode[2] == '':
                        smode[2] = 1
                    istep = int(smode[2])

                    if smode[1] == '':
                        #iend = None
                        modes2 += list(range(istart, nmax, istep))
                    else:
                        iend = int(smode[1]) + 1
                        assert iend > istart, f'smode={smode}; istart={istart} iend={iend}'
                        modes2 += list(range(istart, iend, istep))

                else:
                    raise NotImplementedError(f'mode={mode!r}; len={len(smode)}')
            else:
                imode = int(mode)
                modes2.append(imode)
        #modes = np.array(modes2, dtype='int32') - 1
        modes = modes2

    #print('modes =', list(modes))
    #if None not in modes:
        #modes.sort()
    try:
        modes.sort()
    except AttributeError:
        pass
    return modes


def cmd_line_plot_optimization(argv=None, plot: bool=True, show: bool=True,
                               log: Optional[SimpleLogger]=None):
    """the interface to ``f06 plot_200`` on the command line"""
    from pyNastran.f06.dev.read_sol_200 import plot_sol_200, read_sol_200
    if argv is None:  # pragma: no cover
        argv = sys.argv
    ver = str(pyNastran.__version__)
    parser = argparse.ArgumentParser(prog='f06 plot_200')
    parser.add_argument('F06_FILENAME', help='path to input F06 file', type=str)
    parser.add_argument('-v', '--version', action='version', version=ver)
    args = parser.parse_args(args=argv[2:])
    f06_filename = args.F06_FILENAME

    if plot:
        plot_sol_200(f06_filename, show=show, log=log)
    else:
        read_sol_200(f06_filename, log=log)


def cmd_line(argv=None, plot: bool=True, show: bool=True,
             log: Optional[SimpleLogger]=None) -> None:
    """the interface to ``f06`` on the command line"""
    if argv is None:  # pragma: no cover
        argv = sys.argv

    msg = (
        'Usage:\n'
        '  f06 plot_144 F06_FILENAME [options]   plot SOL 144 trim pressures/loads\n'
        '  f06 plot_145 F06_FILENAME [options]   plot SOL 145 flutter (V-g/V-f)\n'
        '  f06 plot_200 F06_FILENAME             plot SOL 200 optimization history\n'
        '  f06 degif GIF_FILENAME                split a GIF into PNG frames\n'
        '\n'
        '  f06 <command> -h | --help\n'
        '  f06 -v | --version\n'
    )
    if len(argv) == 1:
        sys.exit(msg)
    if argv[1] in {'-v', '--version'}:
        sys.exit(str(pyNastran.__version__))

    #assert sys.argv[0] != 'bdf', msg
    if argv[1] == 'plot_144':
        cmd_line_plot_trim(argv=argv, plot=plot, show=show, log=log)
    elif argv[1] == 'plot_145':
        cmd_line_plot_flutter(argv=argv, plot=plot, show=show, log=log)
    elif argv[1] == 'degif':
        cmd_line_degif(argv=argv, plot=plot, show=show, log=log)
    elif argv[1] == 'plot_200':
        cmd_line_plot_optimization(argv=argv, plot=plot, show=show, log=log)
    else:  # pragma: no cover
        sys.exit(msg)
        #raise NotImplementedError('arg1=%r' % argv[1])


if __name__ == '__main__':  # pragma: no cover
    cmd_line()
