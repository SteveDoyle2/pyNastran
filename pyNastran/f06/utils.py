"""
defines:
 - cmd_line_plot_flutter()
 - cmd_line_plot_trim()
 - cmd_line_plot_optimization()

"""
from __future__ import annotations
import os
import sys
from typing import Optional, TYPE_CHECKING

from docopt import docopt, __version__ as docopt_version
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


USAGE_144 = (
    'Usage:\n'
    '  f06 plot_144 F06_FILENAME [--aerobox AEROBOX_CAERO_FILENAME] | [--bdf BDF_FILENAME] [--cp] [--force] [--moment]\n'
)


def cmd_line_plot_trim(argv=None, plot: bool=True, show: bool=True,
                       log: Optional[SimpleLogger]=None):
    """the interface to ``f06 plot_144`` on the command line"""
    msg = (
        USAGE_144 +
        '  f06 plot_144 -h | --help\n'
        '  f06 plot_144 -v | --version\n'
        '\n'
        'Positional Arguments:\n'
        '  F06_FILENAME            path to input F06 file\n'
        '\n'
        'Options:\n'
        '  --aerobox AEROBOX_CAERO_FILENAME  path to exported CAERO file\n'
        '  --bdf     BDF_FILENAME            path to input BDF file containing CAEROs\n'
        '  --cp                              plot Cp (pressure coefficients)\n'
        '  --force                           plot aerodynamic forces (Fz)\n'
        '  --moment                          plot aerodynamic moments (My)\n'
        '\n'
        'Info:\n'
        '  -h, --help      show this help message and exit\n'
        "  -v, --version   show program's version number and exit\n"
        '\n'
        'Examples:\n'
        '  f06 plot_144 model.f06\n'

    )
    if len(argv) == 1:
        sys.exit(msg)

    #print(f'argv = {argv}')
    ver = str(pyNastran.__version__)

    if 1:
        if argv is None:
            argv = sys.argv[1:]  # ['run_jobs'] + sys.argv[2:]
        else:
            # FILE = os.path.abspath(__file__)
            argv = ['f06'] + argv[2:]  # ['run_jobs'] + sys.argv[2:]
            # print(argv)

        import argparse
        parent_parser = argparse.ArgumentParser(prog='plot_trim')
        # positional arguments
        parent_parser.add_argument('F06_FILENAME', help='path to input F06 file', type=str)
        # _add_parser_arguments(parent_parser, ['--lax'])

        bdf_aero_group = parent_parser.add_mutually_exclusive_group()
        bdf_aero_group.add_argument('--bdf', type=str, help='path to input BDF file containing CAEROs')
        bdf_aero_group.add_argument('--aerobox', type=str, help='path to exported CAERO file')
        #bdf_aero_group.add_argument('--encoding', help=f'the encoding method (default=None -> {repr(encoding)})', type=str)

        parent_parser.add_argument('--cp', help='plot Cp (pressure coefficients)', action='store_true')
        parent_parser.add_argument('--force', help='plot aerodynamic forces (Fz)', action='store_true')
        parent_parser.add_argument('--moment', help='plot aerodynamic moments (My)', action='store_true')
        parent_parser.add_argument('--debug', help='add debug messages', action='store_true')
        parent_parser.add_argument('-v', '--version', action='version', version=ver)
        args = parent_parser.parse_args(args=argv[1:])

        f06_filename = args.F06_FILENAME
        aerobox_caero_filename = args.aerobox
        bdf_filename = args.bdf
        plot_cp = args.cp
        plot_force = args.force
        plot_moment = args.moment
        debug = args.debug
    else:  # pragma: no cover
        if argv is None:  # pragma: no cover
            argv = sys.argv
        assert docopt_version >= '0.9.0', docopt_version
        data = docopt(msg, version=ver, argv=argv[1:])
        if data['--bdf'] is False:
            data['--bdf'] = None

        # print(data)
        f06_filename = data['F06_FILENAME']
        aerobox_caero_filename = data['--aerobox']  # 0.9.0
        # happens if you mess up the docopt `msg` and things are consistent
        # aerobox_caero_filename = data['AEROBOX_CAERO_FILENAME']
        bdf_filename = data['--bdf']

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


PLOT_TYPES = '[--eas|--tas|--density|--mach|--alt|--q|--index]'
AXES = '[--xlim XLIM] [--ylimdamp DAMP] [--ylimfreq FREQ]'
EXPORTS = '[--export_csv] [--export_zaero] [--export_f06]'
USAGE_145 = (
    'Usage:\n'
    '  f06 plot_145 F06_FILENAME [--modes MODES] [--subcases SUB] '
    f'{PLOT_TYPES} [--kfreq] [--rootlocus] '
    '[--in_units IN] [--out_units OUT] [--rhoref] '
    f'[--vd_limit VD_LIMIT] [--damping_limit DAMPING_LIMIT] {AXES} '
    f'[--noline] [--nopoints] [--ncol NCOL] {EXPORTS} '
    '[--modal IVEL MODE] [--freq_tol FREQ_TOL] [--freq_tol_remove FREQ_TOL_REMOVE] [--mag_tol MAG_TOL] [--zaero]\n'
)


def cmd_line_degif(argv=None, plot: bool=True, show: bool=True,
                   log: Optional[SimpleLogger]=None) -> None:
    if argv is None:
        argv = sys.argv[1:]
    else:
        # FILE = os.path.abspath(__file__)
        argv = ['f06'] + argv[2:]
        # print(argv)

    import argparse
    ver = str(pyNastran.__version__)

    parent_parser = argparse.ArgumentParser(prog='degif')
    # positional arguments
    parent_parser.add_argument('GIF_FILENAME', help='path to input GIF file', type=str)
    # _add_parser_arguments(parent_parser, ['--lax'])

    # bdf_aero_group = parent_parser.add_mutually_exclusive_group()
    # bdf_aero_group.add_argument('--bdf', type=str, help='path to input BDF file containing CAEROs')
    # bdf_aero_group.add_argument('--aerobox', type=str, help='path to exported CAERO file')
    # bdf_aero_group.add_argument('--encoding', help=f'the encoding method (default=None -> {repr(encoding)})', type=str)

    # parent_parser.add_argument('--cp', help='plot Cp (pressure coefficients)', action='store_true')
    # parent_parser.add_argument('--force', help='plot aerodynamic forces (Fz)', action='store_true')
    # parent_parser.add_argument('--moment', help='plot aerodynamic moments (My)', action='store_true')
    parent_parser.add_argument('-v', '--version', action='version', version=ver)
    args = parent_parser.parse_args(args=argv[1:])

    gif_filename = args.GIF_FILENAME
    import os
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

    msg = (
        USAGE_145 +
        '  f06 plot_145 -h | --help\n'
        '  f06 plot_145 -v | --version\n'
        '\n'

        'Positional Arguments:\n'
        '  F06_FILENAME    path to input F06 files\n'

        'Plot Types for V-g/V-f:\n'
        #'  --vgvf           plots a V-g/V-f plot\n'
        '  --rootlocus      plots a root locus\n'
        '  --kfreq          plots a kfreq-g/kfreq-f plot\n'
        '\n'
        'Plot Types for V-g/V-f:\n'
        '  --tas            plot true airspeed (default)\n'
        '  --eas            plot equivalent airspeed\n'
        '  --density        plot density\n'
        '  --mach           plot Mach number\n'
        '  --alt            plot altitude\n'
        '  --q              plot dynamic pressure\n'
        '  --index          plot the index\n'
        '\n'
        'Units:\n'
        '  --in_units IN    Selects the input unit system\n'
        '                   si (kg, m, s) -> m/s (default)\n'
        '                   si_mm (Mg, mm, s) -> mm/s\n'
        '                   english_ft (slug/ft^3, ft, s) -> ft/s\n'
        '                   english_in (slinch/in^3, in, s) -> in/s\n'

        '  --out_units OUT  Selects the output unit system (default=in_units)\n'
        '                   si (kg, m, s) -> m/s\n'
        '                   si_mm (Mg, mm, s) -> mm/s\n'
        '                   english_ft (slug/ft^3, ft, s) -> ft/s\n'
        '                   english_in (slinch/in^3, in, s) -> in/s\n'
        '                   english_kt (slinch/in^3, nm, s) -> knots\n'
        '\n'
        'Options:\n'
        '  --modes MODES    the modes to plot (e.g. 1:10,20:22)\n'
        '  --subcases SUB   the subcases to plot (e.g. 1,3); unused\n'
        '  --xlim XLIM      the velocity limits (default=no limit)\n'
        '  --ylimfreq FREQ  the damping limits (default=no limit)\n'
        '  --ylimdamp DAMP  the damping limits (default=-0.3:0.3)\n'
        '  --ncol NCOL      the number of columns for the legend\n'
        "  --nopoints       don't plot the points\n"
        "  --noline         don't plot the lines\n"
        '  --rhoref         use sea level rho0 (density is actually density ratio; rho/rhoSL)\n'
        '  --export_zaero   export a ZAERO file\n'
        '  --export_csv     export a CSV file\n'
        '  --export_f06     export an F06 file (temporary)\n'
        '  --vd_limit VD_LIMIT            add a Vd and 1.15*Vd line\n'
        '  --damping_limit DAMPING_LIMIT  add a damping limit\n'
        '  --modal IVEL MODE              make a modal participation plot\n'
        '  --freq_tol FREQ_TOL            sets the delta frequency tolerance for Vg-Vf and kfreq to dash a line\n'
        '  --freq_tol_remove HIDE_FREQ_TOL  sets the delta frequency tolerance for Vg-Vf and kfreq to hide a line\n'
        '  --mag_tol MAG_TOL              sets the magnitude tolerance for modal participation\n'
        '  --zaero          flag a zaero file\n'
        '\n'
        'Info:\n'
        '  -h, --help      show this help message and exit\n'
        "  -v, --version   show program's version number and exit\n"
        '\n'
        'Examples:\n'
        '  f06 plot_145 model.f06\n'
        '  f06 plot_145 model.f06 --modes 1:10\n'
        '  f06 plot_145 model.f06 --eas --in_units english_in --out_units english_kt -vd_limit 200 --freq_tol 1.0\n'
        '  f06 plot_145 model.f06 --modal 0 2:4 --mag_tol 0.1\n'

    )
    if len(argv) == 1:
        sys.exit(msg)

    ver = str(pyNastran.__version__)
    #type_defaults = {
    #    '--nerrors' : [int, 100],
    #}
    assert docopt_version >= '0.9.0', docopt_version
    data = docopt(msg, version=ver, argv=argv[1:])
    f06_filename = data['F06_FILENAME']
    base = os.path.splitext(f06_filename)[0]
    if f06_filename.lower().endswith(('.bdf', '.op2')):
        f06_filename = base + '.f06'

    if is_gui:
        gui_flutter(f06_filename)
        return
    is_zaero = data['--zaero']
    modes = split_int_colon(data['--modes'], start_value=1)

    subcases = None
    if data['--subcases']:
        subcases = split_int_colon(data['--subcases'], start_value=1)

    xlim = [None, None]
    if data['--xlim']:
        xlim = split_float_colons(data['--xlim'])

    ylim_damping = [-.3, .3]
    if data['--ylimdamp']:
        ylim_damping = split_float_colons(data['--ylimdamp'])

    ylim_freq = [None, None]
    if data['--ylimfreq']:
        ylim_freq = split_float_colons(data['--ylimfreq'])

    ivelocity = None
    mode = None
    if data['--modal']:
        # '[--modal IVEL MODE]'
        ivelocity = int(data['--modal'])
        mode = split_int_colon(data['MODE'], start_value=1)

    use_rhoref = data['--rhoref']
    ncol = 0
    if data['--ncol']:
        ncol = int(data['--ncol'])

    # the default units is in SI because there isn't a great default unit
    # system for English.  Better to just make it easy for one system.
    # I rarely want my --out_units to be english_in (I use english_kt), whereas
    # SI has consistent in_units/out_units.
    in_units = 'si'
    if data['--in_units']:
        if 'IN' in data:
            in_units = data['IN']
        else:
            in_units = data['--in_units']
    in_units = in_units.lower()
    assert in_units in {'si', 'si_mm', 'english_in', 'english_ft', 'english_kt'}, f'in_units={in_units!r}'

    # The default used to be SI, but it's really weird when I'm working in
    # English units and my output is in SI
    out_units = in_units
    if data['--out_units']:
        if 'OUT' in data:
            out_units = data['OUT']
        else:
            out_units = data['--out_units']
    out_units = out_units.lower()

    assert out_units in {'si', 'si_mm', 'english_in', 'english_ft', 'english_kt'}, 'out_units=%r' % out_units

    plot_type = 'tas'
    if data['--eas']:
        plot_type = 'eas'
    elif data['--tas']:
        plot_type = 'tas'
    elif data['--alt']:
        plot_type = 'alt'
    elif data['--mach']:
        plot_type = 'mach'
    elif data['--density']:
        plot_type = 'rho'
    elif data['--q']:
        plot_type = 'q'
    elif data['--index']:
        plot_type = 'index'
    else:
        sys.stderr.write('plot_type not set; assumed to be --tas\n')

    vd_limit = None
    if data['--vd_limit']:
        vd_limit = get_cmd_line_float(data, '--vd_limit')

    freq_tol = -1.0
    if data['--freq_tol']:
        #if isinstance(data['--freq_tol'], bool):
        #    data['--freq_tol'] = data['FREQ_TOL']
        freq_tol = get_cmd_line_float(data, '--freq_tol')

    freq_tol_remove = -1.0
    if data['--freq_tol_remove']:
        freq_tol_remove = get_cmd_line_float(data, '--freq_tol_remove')

    mag_tol = -1.0
    if data['--mag_tol']:
        if isinstance(data['--mag_tol'], bool):
            data['--mag_tol'] = data['MAG_TOL']
        mag_tol = get_cmd_line_float(data, '--mag_tol')

    damping_limit = None
    if data['--damping_limit']:
        damping_limit = get_cmd_line_float(data, '--damping_limit')

    plot_kfreq_damping = data['--kfreq']
    plot_root_locus = data['--rootlocus']

    nopoints = data['--nopoints']
    noline = data['--noline']

    export_f06 = data['--export_f06']
    export_csv = data['--export_csv']
    export_zaero = data['--export_zaero']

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


def get_cmd_line_float(data: dict[str, str], key: str) -> float:
    try:
        svalue = data[key]
    except KeyError:
        print(data)
        raise
    value = float(svalue)
    return value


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


USAGE_200 = (
    'Usage:\n'
    '  f06 plot_200 F06_FILENAME\n'
)


def cmd_line_plot_optimization(argv=None, plot: bool=True, show: bool=True,
                               log: Optional[SimpleLogger]=None):
    """the interface to ``f06 plot_145`` on the command line"""
    from pyNastran.f06.dev.read_sol_200 import plot_sol_200
    if argv is None:  # pragma: no cover
        argv = sys.argv
    msg = (
        USAGE_200 +
        '  f06 plot_200 -h | --help\n'
        '  f06 plot_200 -v | --version\n'
        '\n'

        'Positional Arguments:\n'
        '  F06_FILENAME    path to input F06 files\n'

        #'Plot Types for V-g/V-f:\n'
        #'  --vgvf           plots a V-g/V-f plot\n'
        #'  --rootlocus      plots a root locus\n'
        #'  --kfreq          plots a kfreq-g/kfreq-f plot\n'
        #'\n'
        #'Plot Types for V-g/V-f:\n'
        #'  --tas            plot true airspeed (default)\n'
        #'  --eas            plot equivalent airspeed\n'
        #'  --density        plot density\n'
        #'  --mach           plot Mach number\n'
        #'  --alt            plot altitude\n'
        #'  --q              plot dynamic pressure\n'
        #'\n'
        #'Units:\n'
        #'  --in_units IN    Selects the input unit system\n'
        #'                   si (kg, m, s) -> m/s\n'
        #'                   english_ft (slug/ft^3, ft, s) -> ft/s\n'
        #'                   english_in (slinch/in^3, in, s) -> in/s (default)\n'

        #'  --out_units OUT  Selects the output unit system\n'
        #'                   si (kg, m, s) -> m/s\n'
        #'                   english_ft (slug/ft^3, ft, s) -> ft/s\n'
        #'                   english_in (slinch/in^3, in, s) -> in/s (default)\n'
        #'                   english_kt (slinch/in^3, nm, s) -> knots\n'
        #'\n'
        #'Options:\n'
        #'  --modes MODES    the modes to plot (e.g. 1:10,20:22)\n'
        #'  --subcases SUB   the subcases to plot (e.g. 1,3); unused\n'
        #'  --xlim XLIM      the velocity limits (default=no limit)\n'
        #'  --ylimfreq FREQ  the damping limits (default=no limit)\n'
        #'  --ylimdamp DAMP  the damping limits (default=-0.3:0.3)\n'
        #"  --nopoints       don't plot the points\n"
        #"  --noline         don't plot the lines\n"
        #"  --export_zona    export a zona file\n"
        #"  --export_f06     export an F06 file (temporary)\n"
        '\n'
        'Info:\n'
        '  -h, --help      show this help message and exit\n'''
        "  -v, --version   show program's version number and exit\n"
    )
    if len(argv) == 1:
        sys.exit(msg)

    ver = str(pyNastran.__version__)
    #type_defaults = {
    #    '--nerrors' : [int, 100],
    #}
    data = docopt(msg, version=ver, argv=argv[1:])
    f06_filename = data['F06_FILENAME']

    plot_sol_200(f06_filename, show=show, log=log)


def cmd_line(argv=None, plot: bool=True, show: bool=True,
             log: Optional[SimpleLogger]=None) -> None:
    """the interface to ``f06`` on the command line"""
    if argv is None:  # pragma: no cover
        argv = sys.argv

    msg = (
        USAGE_144 + USAGE_145 + USAGE_200 +
        '\n'
        '  f06 plot_144 -h | --help\n'
        '  f06 plot_145 -h | --help\n'
        '  f06 degif -h | --help\n'
        '  f06 plot_200 -h | --help\n'
        '  f06 -v | --version\n'
        '\n'
    )
    if len(argv) == 1:
        sys.exit(msg)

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
