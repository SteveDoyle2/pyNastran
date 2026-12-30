"""Multi-input/output format converter"""
from __future__ import annotations
import os
import sys
import glob
import argparse
from typing import Optional, Any, TYPE_CHECKING

from pyNastran import DEV
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
# stl_to_plot3d ???


def process_nastran(bdf_filename: str, fmt2: str, fname2: str,
                    log: Optional[SimpleLogger]=None,
                    data: Optional[dict[str, Any]]=None,
                    debug: bool=True,
                    quiet: bool=False) -> None:
    """
    Converts Nastran to STL/Cart3d/Tecplot/UGRID3d
    """
    ALLOWED_FORMATS = ['stl', 'cart3d', 'tecplot', 'ugrid', 'nastran', 'abaqus', 'zaero']
    assert fmt2 in ALLOWED_FORMATS, f'format2={fmt2} ALLOWED_FORMATS={ALLOWED_FORMATS}'
    if data is None:
        data = {'--scale': 1.0,}

    from pyNastran.bdf.bdf import BDF
    xref = True
    if fmt2 in {'ugrid', 'zaero'}:
        xref = False
    model = BDF(log=log, debug=debug)
    model.read_bdf(bdf_filename, validate=False, xref=xref)

    if data['--scale'] != 1.0:
        scale = data['--scale']
        data['--scale'] = 1.0
        for node in model.nodes.values():
            node.xyz = node.get_position() * scale
            node.cp = 0
            del node.cp_ref

    if fmt2 == 'stl':
        from pyNastran.converters.nastran.nastran_to_stl import nastran_to_stl
        nastran_to_stl(model, fname2, is_binary=data['--binary'])
    elif fmt2 == 'cart3d':
        from pyNastran.converters.nastran.nastran_to_cart3d import nastran_to_cart3d
        cart3d = nastran_to_cart3d(model)
        cart3d.write_cart3d(fname2)
    elif fmt2 == 'tecplot':
        from pyNastran.converters.nastran.nastran_to_tecplot import nastran_to_tecplot
        tecplot = nastran_to_tecplot(model)
        tecplot_filename = fname2
        tecplot.write_tecplot(tecplot_filename, adjust_nids=False)
    elif fmt2 == 'ugrid':
        from pyNastran.converters.nastran.nastran_to_ugrid import nastran_to_ugrid
        nastran_to_ugrid(model, fname2)
    elif fmt2 == 'abaqus':
        from pyNastran.converters.nastran.nastran_to_abaqus import nastran_to_abaqus
        nastran_to_abaqus(model, fname2)
    elif fmt2 == 'nastran':
        model.write_bdf(fname2, size=16)
    elif fmt2 == 'zaero':
        # from pyNastran.bdf.cards.aero.zaero_interface.zaero_to_nastran import zaero_to_nastran
        # return zaero_to_nastran(self, save=save)
        from pyNastran.bdf.cards.aero.zaero_interface.nastran_to_zaero import nastran_to_zaero
        zaero_filename = fname2
        length_unit = 'IN'
        mass_unit = 'SLIN'
        nastran_to_zaero(model, zaero_filename,
                         length_unit=length_unit, mass_unit=mass_unit)
    else:  # pragma: no cover
        raise NotImplementedError(f'fmt2={fmt2!r} is not supported by process_nastran')


def process_abaqus(abaqus_filename: str, fmt2: str, fname2: str,
                   log: SimpleLogger,
                   data: dict[str, Any],
                   quiet: bool=False) -> None:
    """Converts Abaqus to Nastran"""
    assert fmt2 in ['nastran'], f'format2={fmt2!r}'
    encoding = None
    if 'ENCODING' in data:
        encoding = data['ENCODING']
    #if data is None:
        #data = {'--scale': 1.0,}

    from pyNastran.converters.abaqus.abaqus import read_abaqus
    model = read_abaqus(abaqus_filename, encoding=encoding, log=log)
    #if data['--scale'] != 1.0:
        #model.points *= data['--scale']
        #data['--scale'] = 1.0

    if fmt2 == 'nastran':
        from pyNastran.converters.abaqus.abaqus_to_nastran import abaqus_to_nastran_filename
        nastran_model = abaqus_to_nastran_filename(model, fname2, log=log)
    else:
        raise NotImplementedError(f'fmt2={fmt2!r} is not supported by process_abaqus; use nastran')
    return nastran_model


def process_cart3d(cart3d_filename: str, fmt2: str, fname2: str,
                   log: SimpleLogger,
                   data: dict[str, Any],
                   quiet: bool=False) -> None:
    """
    Converts Cart3d to STL/Nastran/Tecplot/Cart3d
    """
    assert fmt2 in ['stl', 'nastran', 'tecplot', 'cart3d'], f'format2={fmt2}'
    if data is None:
        data = {'--scale': 1.0,}

    from pyNastran.converters.cart3d.cart3d import read_cart3d

    model = read_cart3d(cart3d_filename, log=log)
    if data['--scale'] != 1.0:
        model.points *= data['--scale']
        data['--scale'] = 1.0

    if fmt2 == 'stl':
        from pyNastran.converters.cart3d.cart3d_to_stl import cart3d_to_stl_filename
        cart3d_to_stl_filename(model, fname2, log=log, is_binary=data['--binary'])
    elif fmt2 == 'nastran':
        from pyNastran.converters.cart3d.cart3d_to_nastran import cart3d_to_nastran_filename
        cart3d_to_nastran_filename(model, fname2, log=log)
    elif fmt2 == 'tecplot':
        from pyNastran.converters.cart3d.cart3d_to_tecplot import cart3d_to_tecplot
        cart3d_to_tecplot(model, fname2, log=log)
    elif fmt2 == 'cart3d':
        model.write_cart3d(fname2, is_binary=data['--binary'])
    # elif fmt2 == 'ugrid':
        # cart3d_to_ugrid(model, fname2)
    else:  # pragma: no cover
        raise NotImplementedError(f'fmt2={fmt2!r} is not supported by process_cart3d')


def process_stl(stl_filename: str, fmt2: str, fname2: str,
                log: SimpleLogger,
                data: Optional[dict[str, Any]]=None,
                quiet: bool=False) -> None:
    """
    Converts STL to Nastran/Cart3d
    """
    assert fmt2 in ['stl', 'nastran', 'cart3d'], 'format2=%s' % fmt2
    if data is None:
        data = {'--scale': 1.0,}

    if '*' in stl_filename:
        stl_filenames = glob.glob(stl_filename)
    else:
        stl_filenames = [stl_filename]
    assert len(stl_filenames) > 0, stl_filenames
    from pyNastran.converters.stl.utils import merge_stl_files

    model = merge_stl_files(stl_filenames, stl_out_filename=None, log=log)
    scale = data['--scale']
    if scale is not None:
        assert isinstance(scale, float), 'scale=%r type=%r' % (scale, type(scale))
        model.nodes *= scale

    # model = STL()
    # model.read_stl(stl_filename)
    if fmt2 == 'nastran':
        from pyNastran.converters.stl.stl_to_nastran import stl_to_nastran
        stl_to_nastran(model, fname2, log=log)
    elif fmt2 == 'cart3d':
        from pyNastran.converters.stl.stl_to_cart3d import stl_to_cart3d
        stl_to_cart3d(model, fname2, log=log)
    elif fmt2 == 'stl':
        is_binary = data['--binary']
        model.write_stl(fname2, is_binary=is_binary, float_fmt='%6.12f', stop_on_failure=False)
    # elif fmt2 == 'tecplot':
        # stl_to_tecplot(model, fname2)
    # elif fmt2 == 'ugrid':
        # stl_to_ugrid(model, fname2)
    else:  # pragma: no cover
        raise NotImplementedError(f'fmt2={fmt2!r} is not supported by process_stl')


def element_slice(tecplot, data: dict[str, Any]) -> None:
    """removes solid elements from a tecplot model"""
    xslice = data['--xx']
    yslice = data['--yy']
    zslice = data['--zz']
    # if xslice is not None:
        # xslice = data['--xx']
        # tecplot.slice_x(xslice)
    # if yslice is not None:
        # yslice = data['--yy']
        # tecplot.slice_y(yslice)
    # if zslice is not None:
        # zslice = data['--zz']
        # tecplot.slice_z(zslice)
    #print(tecplot)
    tecplot.slice_xyz(xslice, yslice, zslice)


def process_tecplot(tecplot_filename: str, fmt2: str, fname2: str,
                    log: SimpleLogger,
                    data: Optional[dict[str, Any]]=None,
                    quiet: bool=False) -> None:
    """
    Converts Tecplot to Tecplot

    Globs all input tecplot files (e.g. tecplot*.plt)
    """
    assert fmt2 in ['stl', 'nastran', 'cart3d', 'tecplot'], 'format2=%s' % fmt2
    if '*' in tecplot_filename:
        tecplot_filenames = glob.glob(tecplot_filename)
    else:
        tecplot_filenames = [tecplot_filename]
    assert len(tecplot_filenames) > 0, tecplot_filename
    from pyNastran.converters.tecplot.utils import merge_tecplot_files
    from pyNastran.converters.tecplot.tecplot_to_nastran import tecplot_to_nastran_filename
    from pyNastran.converters.tecplot.tecplot_to_cart3d import tecplot_to_cart3d_filename

    model = merge_tecplot_files(tecplot_filenames, tecplot_filename_out=None, log=log)
    #if fmt2 == 'cart3d':
        #tecplot_to_cart3d(model, fname2)
    #elif fmt2 == 'stl':
        #tecplot_to_stl(model, fname2)
    # elif fmt2 == 'ugrid':
        # tecplot_to_ugrid(model, fname2)
    res_types = data['RESTYPE']
    unused_is_points = not data['--block']
    if fmt2 == 'tecplot':
        if not quiet:  # pragma: no cover
            print(data)
        element_slice(model, data)

        # this is a good way to merge files
        model.write_tecplot(fname2, res_types=res_types) # is_points=is_points
    elif fmt2 == 'nastran':
        tecplot_to_nastran_filename(model, fname2)
    elif fmt2 == 'stl':
        cart3d_filename = fname2 + '.tri'
        tecplot_to_cart3d_filename(model, cart3d_filename, log=log)
        process_cart3d(cart3d_filename, fmt2, fname2, log, data=data, quiet=quiet)
        os.remove(cart3d_filename)
        #tecplot_to_nastran_filename(model, fname2 + '.bdf')
        #process_nastran(fname2 + '.bdf', fmt2, fname2, log, data=data, quiet=quiet)
    elif fmt2 == 'cart3d':
        # supports tris/quads, not loads
        #tecplot_to_nastran_filename(model, fname2 + '.bdf')
        #process_nastran(fname2 + '.bdf', fmt2, fname2, log, data=data, quiet=quiet)

        # supports quads/loads, not tris
        tecplot_to_cart3d_filename(model, fname2, log=log)
    else:  # pragma: no cover
        raise NotImplementedError(f'fmt2={fmt2!r} is not supported by process_tecplot')


def process_ugrid(ugrid_filename: str, fmt2: str, fname2: str,
                  log: SimpleLogger,
                  data: Optional[SimpleLogger]=None,
                  quiet: bool=False) -> None:
    """
    Converts UGRID to Nastran/Cart3d/STL/Tecplot
    """
    format2s = ['stl', 'nastran', 'cart3d', 'tecplot']
    if not fmt2 in format2s:
        raise NotImplementedError(f'fmt2={fmt2} is not supported by ugrid; '
                                  f'use {", ".join(format2s)}')
    read_shells = True
    read_solids = True
    if fmt2 in ['stl', 'cart3d']:
        read_shells = True
        read_solids = False

    from pyNastran.converters.aflr.ugrid.ugrid_reader import UGRID
    model = UGRID(read_shells=read_shells, read_solids=read_solids, log=log)
    model.read_ugrid(ugrid_filename)
    if fmt2 == 'nastran':
        # ugrid_to_nastran(model, fname2
        include_shells = True
        include_solids = True
        bdf_filename = fname2
        model.write_bdf(bdf_filename, include_shells=include_shells, include_solids=include_solids)
    elif fmt2 == 'cart3d':
        include_shells = True
        include_solids = False
        #bdf_filename = fname2 + '.bdf'
        cart3d_filename = fname2
        #model.write_bdf(bdf_filename, include_shells=include_shells, include_solids=include_solids)
        model.write_cart3d(cart3d_filename, float_fmt='%f', check=True)
        # ugrid_to_cart3d(model, fname2)
        #process_nastran(bdf_filename, 'cart3d', fname2, data=None)
    elif fmt2 == 'stl':
        #include_shells = True
        #include_solids = False
        #bdf_filename = fname2 + '.bdf'
        #model.write_bdf(bdf_filename, include_shells=include_shells, include_solids=include_solids)
        #process_nastran(bdf_filename, 'cart3d', fname2, data=None)
        # ugrid_to_stl(model, fname2)
        from pyNastran.converters.cart3d.cart3d_to_stl import cart3d_to_stl_filename
        cart3d_filename = fname2 + '.tri'
        try:
            model.write_cart3d(cart3d_filename, float_fmt='%.10e', check=True)
            cart3d_to_stl_filename(cart3d_filename, fname2, log=log, is_binary=data['--binary'])
        finally:
            try:
                if os.path.exists(cart3d_filename):
                    os.remove(cart3d_filename)
            except OSError:
                pass

    elif fmt2 == 'tecplot':
        from pyNastran.converters.aflr.ugrid.ugrid3d_to_tecplot import ugrid_to_tecplot
        # ugrid_to_tecplot(model, fname2)
        tecplot, unused_zone = ugrid_to_tecplot(model)
        element_slice(tecplot, data)
        tecplot_filename = fname2
        tecplot.write_tecplot(tecplot_filename)
    else:  # pragma: no cover
        raise NotImplementedError(f'fmt2={fmt2!r} is not supported by process_ugrid')


def run_format_converter(fmt1: str, fname1: str,
                         fmt2: str, fname2: str,
                         data: dict[str, Any],
                         log: SimpleLogger,
                         quiet: bool=False) -> None:
    """Runs the format converter"""
    if fmt1 == 'nastran':
        process_nastran(fname1, fmt2, fname2, log, data=data, quiet=quiet)
    elif fmt1 == 'cart3d':
        process_cart3d(fname1, fmt2, fname2, log, data=data, quiet=quiet)
    elif fmt1 == 'stl':
        process_stl(fname1, fmt2, fname2, log, data=data, quiet=quiet)
    elif fmt1 == 'tecplot':
        process_tecplot(fname1, fmt2, fname2, log, data=data, quiet=quiet)
    elif fmt1 == 'ugrid':
        process_ugrid(fname1, fmt2, fname2, log, data=data, quiet=quiet)
    elif fmt1 == 'abaqus':
        process_abaqus(fname1, fmt2, fname2, log, data=data, quiet=quiet)
    elif fmt1 == 'vrml' and DEV:
        process_vrml(fname1, fmt2, fname2, log, data=data, quiet=quiet)
    else:
        format1s = ['nastran', 'cart3d', 'stl', 'tecplot', 'ugrid', 'abaqus']
        if DEV:
            format1s.append('vrml')
        #format2s = ['nastran', 'cart3d', 'stl', 'ugrid', 'tecplot']
        raise NotImplementedError(f'fmt1={fmt1} is not supported by run; '
                                  f'use {", ".join(format1s)}')


def cmd_line_format_converter(argv: Optional[list[str]]=None,
                              log: Optional[SimpleLogger]=None,
                              quiet: bool=False) -> None:
    """Interface for format_converter"""
    if argv is None:  # pragma: no cover
        argv = sys.argv
    format1_dev = ', abaqus, vrml' if DEV else ''

    import pyNastran
    default_encoding = sys.getdefaultencoding()
    description = 'Converts between mesh formats'
    epilog = (
        'Notes:\n'
        '  Nastran->Tecplot assumes sequential nodes and consistent types (shell/solid)\n'
        '  STL/Tecplot supports globbing as the input filename\n'
        "  Tecplot slicing doesn't support multiple slice values and will give bad results (not crash)\n"
        '  UGRID outfiles must be of the form model.b8.ugrid, where\n'
        '    b8, b4, lb8, lb4 are valid choices and periods are important\n'
        '  Scale has only been tested on STL -> STL\n'
        '\n'
        'Format List:\n'
        '  nastran: nastran, cart3d, stl, tecplot, ugrid, abaqus\n'
        '  cart3d:  nastran, cart3d, stl, tecplot\n'
        '  stl:     nastran, cart3d, stl\n'
        '  tecplot: nastran, cart3d, stl, tecplot\n'
        '  ugrid:   nastran, cart3d, stl, tecplot\n'
        '  abaqus:  nastran\n'
    )
    parser = argparse.ArgumentParser(
        prog='format_converter', description=description, epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('format1', help=f'format type (nastran, cart3d, stl, ugrid, tecplot{format1_dev})')
    parser.add_argument('INPUT', help='path to input file')
    parser.add_argument('format2', help='format type (nastran, cart3d, stl, ugrid, tecplot, abaqus)')
    parser.add_argument('OUTPUT', help='path to output file')
    parser.add_argument('-v', '--version', action='version',
                        version=str(pyNastran.__version__))

    nastran_group = parser.add_argument_group('Nastran Options')
    nastran_group.add_argument('-o', '--op2', default=None,
                               help='path to results file (nastran-specific); '
                               'only used for Tecplot (not supported)')
    nastran_group.add_argument('--no_xref', action='store_true',
                               help="Don't cross-reference (nastran-specific)")
    nastran_group.add_argument('--punch', action='store_true', help='Assume a punch file')

    abaqus_group = parser.add_argument_group('Abaqus Options')
    abaqus_group.add_argument('--encoding', default=default_encoding,
                              help='Specify the encoding (e.g., latin1, cp1252, utf8, utf-8-sig); '
                              f'default={default_encoding!s}')

    tecplot_group = parser.add_argument_group('Tecplot Options')
    tecplot_group.add_argument('-x', '--xx', type=float, default=None,
                               help='Creates a constant x slice; keeps points < X')
    tecplot_group.add_argument('-y', '--yy', type=float, default=None,
                               help='Creates a constant y slice; keeps points < Y')
    tecplot_group.add_argument('-z', '--zz', type=float, default=None,
                               help='Creates a constant z slice; keeps points < Z')
    tecplot_group.add_argument('--block', action='store_true',
                               help='Writes the data in BLOCK (vs. POINT) format')
    tecplot_group.add_argument('-r', '--results', nargs='+', default=[], metavar='RESTYPE',
                               help='Specifies the results to write to limit output')

    common_group = parser.add_argument_group('Tecplot/Cart3d/STL Options')
    common_group.add_argument('--scale', type=float, default=1.0,
                              help='Apply a scale factor to the XYZ locations (default=1.0)')
    common_group.add_argument('-b', '--binary', action='store_true',
                              help='writes the STL in binary (not supported for Tecplot)')

    args = parser.parse_args(argv[1:])

    # the process_* functions use the original docopt-style keys
    data = {
        '<format1>': args.format1,
        '<INPUT>': args.INPUT,
        '<format2>': args.format2,
        '<OUTPUT>': args.OUTPUT,
        '--op2': args.op2,
        '--no_xref': args.no_xref,
        '--punch': args.punch,
        'ENCODING': args.encoding,
        '--xx': args.xx,
        '--yy': args.yy,
        '--zz': args.zz,
        '--block': args.block,
        'RESTYPE': args.results,
        '--scale': args.scale,
        '--binary': args.binary,
    }
    if not quiet:  # pragma: no cover
        print(data)
    format1 = args.format1
    format2 = args.format2
    input_filename = args.INPUT
    output_filename = args.OUTPUT
    if log is None:
        level = 'warning' if quiet else 'debug'
        from cpylog import SimpleLogger
        log = SimpleLogger(level=level)

    run_format_converter(
        format1, input_filename,
        format2, output_filename,
        data, log=log, quiet=quiet)


def process_vrml(vrml_filename: str, fmt2: str, fname2: str,
                 log: SimpleLogger,
                 data: dict[str, Any],
                 quiet: bool=False) -> None:
    """
    Converts VRML to Nastran
    """
    assert fmt2 in ['nastran', 'stl'], 'format2=%s' % fmt2
    #if data['--scale'] != 1.0:
        #model.points *= data['--scale']
        #data['--scale'] = 1.0

    from pyNastran.converters.dev.vrml.vrml import vrml_to_nastran, vrml_to_stl
    if fmt2 == 'nastran':
        vrml_to_nastran(vrml_filename, fname2, log=log)
    elif fmt2 == 'stl':
        vrml_to_stl(vrml_filename, fname2, log=log)
    else:  # pragma: no cover
        raise NotImplementedError(f'fmt2={fmt2!r}  is not supported by process_vrml')

if __name__ == '__main__':  # pragma: no cover
    cmd_line_format_converter()
