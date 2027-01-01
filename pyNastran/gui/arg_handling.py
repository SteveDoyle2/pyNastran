"""pyNastranGUI argument parsing"""
import os
import sys
from typing import Optional, Any

from cpylog import SimpleLogger
import pyNastran
from pyNastran import DEV
from pyNastran.utils import check_path
from pyNastran.utils.arg_handling import argparse_to_dict, swap_key, update_message
from pyNastran.gui.user_formats import read_user_formats, get_user_format_names

#from gui.formats import format_string
if sys.version_info < (3, 10):  # pragma: no cover
    sys.exit("requires Python 3.10+...")

# load in multiple files at once (tecplot, stl)
SUPPORT_MULTIMODEL = False

OUTPUT_FORMAT_TO_EXTENSION = {
    'nastran': ['.op2'],
    'cart3d': ['.triq'],
    'shabp': ['.out'],
}
INPUT_FORMAT_TO_EXTENSION = {
    # an extension should not be added to this list if it is
    # shared with another type
    'nastran': ['.bdf', '.ecd', '.nas', '.op2', '.pch', '.blk', '.neu'],  # '.dat'
    # MSC h5; MainWindow loads h5 with nastranv (h5nastran isn't in its format list)
    # a pyNastran BDF/OP2 h5 needs '-f nastran'
    'nastranv': ['.h5'],
    #'nastran2': ['.bdf', '.ecd', '.nas',],

    'stl': ['.stl'],
    'cart3d': ['.tri', '.triq'],
    'tecplot': ['.plt'],  # .dat
    'ugrid': ['.ugrid'],
    'plot3d': ['.p3d', '.p3da'],
    'surf': ['.surf'],
    'lawgs': ['.wgs'],
    'shabp': ['.mk5'],
    'usm3d': ['.front'],  # .cogsg
    'bedge': ['.bedge'],
    'su2': ['.su2'],
    'tetgen': ['.smesh', '.ele'],
    'obj': ['.obj'],
    'fast': ['.fgrid'],
    'avl': ['.avl'],
    'vrml': ['.wrl'],
    'vtk': ['.vtk', '.vtu'],
    'fld': ['.fld'],
    'fluent': ['.vrt', '.cel', '.daten'],
    'pynas': ['.pynas'],
    #'abaqus': ['.inp'],
    #'plot3d': ['.p3d', '.p3da'],

    #'fast': ['.cogsg'],
    'avus': ['.grd'],

    # no duplicate extensions are allowed; use the explicit --format option
    #'ugrid3d' : ['.ugrid'],
    #'panair' : ['.inp'],
    #'abaqus' : ['.inp'],
}


def _get_user_formats() -> dict[str, dict[str, Any]]:
    """reads ~/pynastrangui_formats.json; bad entries are logged and skipped"""
    log = SimpleLogger(level='warning')
    return read_user_formats(log=log)


def get_input_format_to_extension() -> dict[str, list[str]]:
    """
    Gets INPUT_FORMAT_TO_EXTENSION with the user formats.

    A user format with extensions overwrites the built-in extensions
    (e.g., a user cart3d with .tri), so ``model.tri`` maps to the user format.
    """
    format_to_extension = {key: list(value) for key, value in INPUT_FORMAT_TO_EXTENSION.items()}
    user_formats = _get_user_formats()
    for name, user_format in user_formats.items():
        extensions = user_format['extensions']
        if not extensions or os.path.isdir(user_format['path']):
            # a directory's format names come from its classes, so its
            # extensions can't be assigned to a format
            continue
        # an extension belongs to one format
        for exts in format_to_extension.values():
            for ext in extensions:
                if ext in exts:
                    exts.remove(ext)
        format_to_extension[name] = list(extensions)
    return format_to_extension


# h5 root format attribute -> GUI format (others are the same name, e.g., fluent)
H5_TAG_TO_FORMAT = {
    'pynastran': 'nastran',  # pyNastran BDF/OP2 h5
}


def get_h5_format(h5_filename: str) -> Optional[str]:
    """
    Gets the GUI format of an .h5 file from its contents.

    Parameters
    ----------
    h5_filename : str
        the path to the .h5 file

    Returns
    -------
    h5_format : str / None
        'nastran'  : pyNastran BDF/OP2 h5 (root attribute format='pynastran',
                     or an older file with the 'minor_attributes'/'info' groups)
        'fluent'   : pyNastran fluent h5 cache (root attribute or /format dataset)
        'nastranv' : MSC Nastran h5 (/NASTRAN group)
        None       : unknown, missing file, or PyTables isn't installed

    Notes
    -----
    The extension can't tell these apart, so the writers tag the root
    with a ``format`` attribute.  Files written before the tag existed
    are identified by their groups.  The tag names the file type, not the
    GUI format ('pynastran' is loaded by the 'nastran' format).
    """
    if not os.path.isfile(h5_filename):
        return None
    try:
        import tables
    except ImportError:
        return None

    try:
        h5_file = tables.open_file(h5_filename, 'r')
    except (OSError, tables.HDF5ExtError):
        # not an HDF5 file (or unreadable); fall back to the extension
        return None

    with h5_file:
        root = h5_file.root
        attrs = root._v_attrs
        if 'format' in attrs._v_attrnames:
            h5_format = str(attrs['format'])
            return H5_TAG_TO_FORMAT.get(h5_format, h5_format)
        if '/format' in h5_file:
            # fluent h5 caches written before the root attribute
            value = h5_file.get_node('/format').read()[0]
            return value.decode('latin1') if isinstance(value, bytes) else str(value)
        if '/NASTRAN' in h5_file:
            return 'nastranv'
        if '/minor_attributes' in h5_file or '/info' in h5_file:
            # pyNastran BDF/OP2 h5 written before the root attribute
            return 'nastran'
    return None


def determine_input_output_formats(log: SimpleLogger,
                                   filenames: list[str],
                                   allowed_formats: list[str]) -> list[str]:
    filenames2 = []
    formats = []
    exts2 = []
    for filename in filenames:
        try:
            ext = os.path.splitext(filename)[1].lower()
            exts2.append(ext)
            filenames2.append(filename)
        except TypeError:
            log.warning(f'no extension for {filename}')
            continue
    if exts2 == 0:
        return formats

    extension_to_format = {
        ext: formati for formati, format_exts in get_input_format_to_extension().items()
        for ext in format_exts}
    for formati, format_exts in OUTPUT_FORMAT_TO_EXTENSION.items():
        for ext in format_exts:
            extension_to_format[ext] = formati

    found_exts = []
    for ext, filename in zip(exts2, filenames2):
        if ext in extension_to_format:
            found_exts.append(ext)
            formati = extension_to_format[ext]
            formats.append(formati)
        else:
            log.warning(f'unknown extension: {ext!r} for {filename}')
            continue
    return formats


def determine_format(input_filename: str,
                     output_filenames: Optional[list[str]]=None,
                     allowed_formats: Optional[list[str]]=None) -> str:
    """
    Tries to map the input filename to an extension.

    .. note :: this function will not support generic extensions (e.g. .inp, .dat)

    Notes
    -----
    .h5 is read to get the format (see ``get_h5_format``); an untagged or
    unreadable .h5 falls back to nastranv.
    """
    if output_filenames is None:
        output_filenames = []
    assert None not in output_filenames, output_filenames

    try:
        out_exts = [os.path.splitext(fname)[1] for fname in output_filenames]
    except TypeError:
        print(f'output_filenames = {output_filenames}')
        raise
    out_ext = '' if len(out_exts) == 0 else out_exts[0]

    if allowed_formats is None:
        # used to include None...
        allowed_formats = [
            'nastran', 'nastran_aero', 'nastranv',
            'stl', 'cart3d', 'fld', 'fluent', 'tecplot', 'ugrid', 'ugrid3d', 'panair',
            #'plot3d',
            'surf', 'lawgs', 'shabp', 'avus', 'fast', 'abaqus',
            'usm3d', 'bedge', 'su2', 'tetgen',
            'avl', 'vtk', 'pynas',
        ]
        if DEV:
            allowed_formats.extend(['degen_geom', 'obj', 'vrml', 'h5nastran', 'nastran2'])
        allowed_formats.extend(name for name in get_user_format_names(_get_user_formats())
                               if name not in allowed_formats)
    # print(f'allowed_formats = {allowed_formats}')

    in_ext = os.path.splitext(input_filename)[1].lower()
    in_extension_to_format = {val: key for key, value in get_input_format_to_extension().items()
                              for val in value}
    out_extension_to_format = {val: key for key, value in OUTPUT_FORMAT_TO_EXTENSION.items()
                               for val in value}
    h5_format = get_h5_format(input_filename) if in_ext == '.h5' else None
    if h5_format is not None:
        # .h5 is shared by nastran/nastranv/fluent; the file says which
        formati = h5_format
    elif in_ext in in_extension_to_format:
        formati = in_extension_to_format[in_ext]
    elif out_ext in out_extension_to_format:
        formati = out_extension_to_format[out_ext]
    elif in_ext == '.dat':
        formati = 'nastran'
    else:
        #print('allowed_formats =', allowed_formats)
        msg = 'format=%r was not found\nSpecify the format as [%s]' % (
            in_ext, ', '.join(allowed_formats))
        raise TypeError(msg)
    if (formati == 'nastran' and h5_format is None
            and 'nastran' not in allowed_formats and 'nastranv' in allowed_formats):
        formati = 'nastranv'
    return formati


def get_inputs(print_inputs: bool=False,
               argv: Optional[list[str]]=None) -> dict[str, Any]:
    """Gets the inputs for pyNastranGUI using argparse."""
    if argv is None:
        argv = sys.argv[1:]  # same as argparse
        #print('get_inputs; argv was None -> %s' % argv)
    else:
        # drop the pyNastranGUI; same as argparse
        argv = argv[1:]

    if len(argv) >= 1:
        argdict = run_argparse(argv)
        if print_inputs:
            for key, value in sorted(argdict.items()):
                print(key, value)
        return argdict

    inputs = {
        'format': None,  # input_format
        'input': None,  # input_filename
        'output': None,  # output_filename
        'debug': True,  # debug
        'geomscript': None,  # geom_script
        'postscript': None,  # post_script
        'user_points': None,  # user_points
        'user_geom': None,  # user_geom
        'is_groups': True,
        'log': None,
        'test': False,
    }
    return inputs


def run_argparse(argv: list[str]) -> dict[str, str]:
    """Gets the inputs for pyNastranGUI using argparse."""
    import argparse
    #msg = "Usage:\n"

    # INPUT format may be explicitly or implicitly defined with or
    # without an output file
    #test = ' [--test]'
    #qt = ' [--qt QT] [--plugin]'

    #msg += "  pyNastranGUI INPUT [-f FORMAT] [-o OUTPUT]\n"
    #msg += '               [-q] [--noupdate] [--log LOG]%s%s\n' % (test, qt)

    # You don't need to throw a -o flag
    #msg += "  pyNastranGUI INPUT OUTPUT [-f FORMAT] [-o OUTPUT]\n"
    #msg += '               [-q] [--noupdate] [--log LOG]%s%s\n' % (test, qt)

    dev = ''
    dev_list: list[str] = []
    if not pyNastran.is_pynastrangui_exe:
        #dev = ' [--noupdate] [--test] [--qt Qt] [--plugin]'
        dev_list = ['--noupdate', '--test', '--qt', '--plugin']
        dev = ''.join([' [%s]' % devi for devi in dev_list])

    usage = (
        'Usage:\n'
        # no input/output files
        # can you ever have an OUTPUT, but no INPUT?
        '  pyNastranGUI INPUT [-f FORMAT] [-o OUTPUT] [options]\n'

        # You don't need to throw a -o flag
        '  pyNastranGUI INPUT OUTPUT [-f FORMAT] [-o OUTPUT] [options]\n'

        # no input/output files
        # can you ever have an OUTPUT, but no INPUT?
        '  pyNastranGUI [-f FORMAT] [-i INPUT] [-o OUTPUT...] [options]\n'

        #usage += '  pyNastranGUI -h | --help\n'
        '  pyNastranGUI -v | --version\n'
        '  [options] = [-g GSCRIPT] [-p PSCRIPT]\n'
        '              [-u POINTS_FNAME...] [--user_geom GEOM_FNAME...]\n'
        f'              [-q] [--log LOG]{dev}\n'
    )

    arg_msg = (
        ''
        '\n'
        'Primary Options:\n'
        # plot3d,
        '  -f FORMAT, --format FORMAT  format type (avus, bedge, cart3d, lawgs, nastran,\n'
        '                                  panair, stl, surf, tetgen, usm3d, ugrid, ugrid3d)\n'
        '  -i INPUT, --input INPUT     path to input file\n'
        '  -o OUTPUT, --output OUTPUT  path to output file\n'
        #"  -r XYZ, --rotation XYZ      [x, y, z, -x, -y, -z] default is ???\n"
        '\n'
    )

    arg_msg += (
        'Secondary Options:\n'
        '  -g GSCRIPT, --geomscript        path to geometry script file (runs before load geometry)\n'
        '  -p PSCRIPT, --postscript        path to post script file (runs after load geometry)\n'
        '  --user_geom GEOM_FNAME          add user specified geometry (repeatable)\n'
        '  -u POINTS_FNAME, --user_points  add user specified points (repeatable)\n'
        '\n'

        'Debug:\n'
    )
    if not pyNastran.is_pynastrangui_exe:
        arg_msg += (
            '  --noupdate     disables the update check\n'
            '  --test         temporary dev mode (default=False)\n'
            '  --qt QT        sets the qt version (pyqt5, pyside2; default=QT_API)\n'
            '  --plugin       disables the format check\n'
        )

    arg_msg += (
        '  --log LOG      disables HTML logging; prints to the screen\n'
        '\n'

        'Info:\n'
        '  -q, --quiet    prints debug messages (default=True)\n'
        '  -h, --help     show this help message and exits\n'
        "  -v, --version  show program's version number and exit\n"
        '\n'
    )
    #msg += "\n"
    #parser = argparse.ArgumentParser(
        #prog=None, usage=None, description=None, epilog=None,
        #version=None, parents=[], formatter_class=HelpFormatter,
        #prefix_chars='-', fromfile_prefix_chars=None, argument_default=None,
        #conflict_handler='error', add_help=True)

    #usage = '[options]'
    examples = (
        'Examples\n'
        '--------\n'
        '  pyNastranGUI\n'
        '  pyNastranGUI fem.bdf\n'
        '  pyNastranGUI fem.bdf fem.op2\n'
        '  pyNastranGUI fem.dat fem.op2 --format nastran -o fem2.op2\n\n'
    )
    #import textwrap
    parent_parser = argparse.ArgumentParser(
        #prog = 'pyNastranGUI',
        #usage = usage,
        #description='A foo that bars',
        #epilog="And that's how you'd foo a bar",
        #formatter_class=argparse.RawDescriptionHelpFormatter,
        #description=textwrap.dedent(text),
        #version=pyNastran.__version__,
        #add_help=False,
    )
    # pyNastranGUI INPUT OUTPUT [-f FORMAT] [-o OUTPUT]
    # positional arguments
    parent_parser.add_argument('INPUT', nargs='?', help='path to input file', type=str)
    parent_parser.add_argument('OUTPUT', nargs='?', help='path to output file', type=str)

    #nargs : str/int
    #   * : 0 or more
    #   + : one or more
    #   ? : optional
    #   int : int values
    #SUPPORT_MULTIMODEL = False
    #append_nargs = 1 if SUPPORT_MULTIMODEL else 1
    append_action = 'append' if SUPPORT_MULTIMODEL else None
    parent_parser.add_argument('-i', '--input', help='path to input file',
                               nargs=1, action=append_action)
    parent_parser.add_argument('-o', '--output', help='path to output file',
                               nargs=1, action=append_action)
    #parent_parser.add_argument('--user_geom', type=str, help='log msg')

    parent_parser.add_argument('-f', '--format', type=str, nargs=1, action=append_action,
                               help='format type (avus, bedge, cart3d, lawgs, nastran, '
                               'panair, '
                               'stl, surf, tetgen, usm3d, ugrid, ugrid3d, #plot3d)')

    # double args
    #parent_parser.add_argument('-f', '--format', type=str,
                               #help='format type (avus, bedge, cart3d, lawgs, nastran, '
                               #'panair, '
                               #'stl, surf, tetgen, usm3d, ugrid, ugrid3d, #plot3d)',
                               #action='append')
    parent_parser.add_argument('-g', '--geomscript', type=str,
                               help='path to geometry script file (runs before load geometry)')
    parent_parser.add_argument('-p', '--postscript', type=str,
                               help='path to post script file (runs after load geometry)')
    parent_parser.add_argument(
        '-u', '--points_fname', type=str, action='append',
        help='an (nrows, 3) comma/tab/space separated list of points (repeatable)')
    parent_parser.add_argument('--user_geom', type=str, action='append',
                               help='add user specified geometry (repeatable)')
    parent_parser.add_argument('--log', type=str, help='{debug, info, warning, error} msg')

    # no arguments
    if dev:
        parent_parser.add_argument('--qt', type=str, help='{pyqt5, pyside2} msg')
        parent_parser.add_argument('--test', help='test msg', action='store_true')
        parent_parser.add_argument('--noupdate', help='noupdate msg', action='store_true')
        parent_parser.add_argument('--plugin', help='disables the format check',
                                   action='store_true')

    parent_parser.add_argument('-q', '--quiet',
                               help='prints debug messages (default=True)', action='store_true')
    #parent_parser.add_argument('-h', '--help', help='show this help message and exits',
                               #action='store_true')
    parent_parser.add_argument('-v', '--version', action='version',
                               version=pyNastran.__version__)

    #foo_parser = argparse.ArgumentParser(parents=[parent_parser])
    #foo_parser.parse_args(['INPUT', '--format', '--output',
                           #'--geomscript', '--postscript', '--points_fname', '--user_geom',
                           #'--quiet', '--log' '--help'] + dev_list)

    #msg += "  pyNastranGUI INPUT [-f FORMAT] [-o OUTPUT]\n"
    #parser_no_output = p

    #parser = argparse.ArgumentParser(
        #description='A foo that bars',
        #epilog="And that's how you'd foo a bar",
        #version=pyNastran.__version__,
    #)
    #parser.add_argument("square", help="display a square of a given number",
                        #type=int)
    #parser.add_argument('-v', '--version', action='version',
                        #version='%%(prog)s %s' % pyNastran.__version__)
    #parser.add_argument("-w", "--verbosity", type=int, choices=[0, 1, 2],
                        #help="increase output verbosity")

    #mymsg = 'replacing argparse message'
    #def print_help(self, file=None):
        #if file is None:
            #file = _sys.stdout
        #self._print_message(self.format_help(), file)

    update_message(parent_parser, usage, arg_msg, examples)
    args = parent_parser.parse_args(args=argv)
    #args.plugin = True
    argdict = argparse_to_dict(args)
    _update_argparse_argdict(argdict)
    return argdict


def _add_inputs_outputs(positional_inputs, optional_inputs,
                        word: str='input') -> list[str]:
    input_filenames = []
    if isinstance(optional_inputs, str):
        input_filenames.append(optional_inputs)
    elif isinstance(optional_inputs, list):
        for input_filenamesi in optional_inputs:
            if isinstance(input_filenamesi, str):
                input_filenames.append(input_filenamesi)
            elif isinstance(input_filenamesi, list):
                input_filenames.extend(input_filenamesi)
            else:
                raise TypeError('%s_filenamesi=%s type=%s' % (
                    word, input_filenames, type(input_filenamesi)))
    #print('input_filenames =', input_filenames)

    if isinstance(positional_inputs, str):
        input_filenames += [positional_inputs]
    return input_filenames


def _update_argparse_argdict(argdict: dict[str, Any]) -> dict[str, Any]:
    """converts to the pyNastranGUI argument format"""
    argdict['debug'] = not argdict['quiet']
    del argdict['quiet']

    # groups are always on
    argdict['is_groups'] = True
    swap_key(argdict, 'points_fname', 'user_points')

    input_filenames = _add_inputs_outputs(argdict['INPUT'], argdict['input'], word='input')
    del argdict['INPUT']
    argdict['input'] = input_filenames

    output_filenames = _add_inputs_outputs(argdict['OUTPUT'], argdict['output'], word='output')
    del argdict['OUTPUT']
    argdict['output'] = output_filenames

    for output_filename in output_filenames:
        check_path(output_filename, name='output_filename')
    for input_filename in input_filenames:
        check_path(input_filename, name='input file')

    plugin = False
    if 'plugin' in argdict and argdict['plugin']:
        plugin = True
    input_formats = _update_format(argdict, input_filenames, output_filenames)

    if not plugin:
        _validate_format(input_formats)

    if argdict['geomscript']:
        geom_script = argdict['geomscript']
        check_path(geom_script, name='geomscript')
    if argdict['postscript']:
        post_script = argdict['postscript']
        check_path(post_script, name='postscript')

    if argdict.get('qt') is not None:
        qt = argdict['qt'].lower()
        assert qt in ['pyqt5', 'pyside2', 'pyside6', 'pyqt6'], 'qt=%r' % qt
        os.environ.setdefault('QT_API', qt)

    #if argdict['input'] is None:
        #argdict['input'] = []

    #inputs = {
        #'format' : input_format,
        #'input' : input_filename,
        #'output' : output_filename,
        #'debug' : debug,
        #'geomscript' : geom_script,
        #'postscript' : post_script,
        #'user_points' : user_points,
        #'user_geom' : user_geom,
        #'is_groups' : is_groups,
        #'log' : log,
        #'test' : test,
    #}

    formats = argdict['format']
    ninput_files = len(input_filenames)
    if formats:
        if isinstance(formats, str):
            formats = [formats]
        nformats = len(formats)
        if nformats == 1 and ninput_files > 1:
            formats *= ninput_files
        argdict['format'] = formats
        if nformats != ninput_files:
            msg = (
                'nformats=%s formats=%s\n'
                'ninput_files=%s input_filenames=%s' % (
                    nformats, formats,
                    ninput_files, input_filenames))
            raise RuntimeError(msg)
    return argdict


def _update_format(argdict: dict[str, Any],
                   input_filenames: list[str],
                   output_filenames: list[str]) -> list[str]:
    formats: Optional[list[str]] = argdict['format']

    input_formats: list[str] = []
    if input_filenames and formats is None:
        for input_filenamei in input_filenames:
            if isinstance(input_filenamei, str):
                formati = determine_format(input_filenamei,
                                           output_filenames=output_filenames)
            else:  # pragma: no cover
                raise TypeError('input_filenamei=%s type=%s' % (
                    input_filenamei, type(input_filenamei)))
            input_formats.append(formati)
        #input_formats = [determine_format(input_filenamei) for input_filenamei in input_filenames]
        argdict['format'] = input_formats
    elif formats:
        for formati in formats:
            if isinstance(formati, str):
                input_formats.append(formati)
            else:
                input_formats.extend(formati)
        argdict['format'] = input_formats
    return input_formats


def _validate_format(input_formats: list[str]) -> None:
    # None is for custom geometry
    allowed_formats = [
        'nastran', 'nastran_aero', 'nastranv',
        'stl', 'cart3d', 'fld', 'fluent', 'tecplot',
        'ugrid', 'ugrid3d', 'panair',
        #'plot3d',
        'surf', 'lawgs', 'degen_geom', 'shabp', 'avus', 'fast', 'abaqus',
        'usm3d', 'bedge', 'su2', 'tetgen',
        'avl', 'vtk', 'pynas',
        None,  # I think None is for the null case
    ]

    if DEV:
        allowed_formats += ['obj', 'h5nastran', 'nastran2']
    allowed_formats += [name for name in get_user_format_names(_get_user_formats())
                        if name not in allowed_formats]

    for input_format in input_formats:
        if None in allowed_formats:
            allowed_formats.remove(None)
        #print('allowed_formats =', allowed_formats)
        fmts = ", ".join(allowed_formats)
        assert input_format in allowed_formats, f'format={input_format} is not supported\nallowed_formats=[{fmts}]'
