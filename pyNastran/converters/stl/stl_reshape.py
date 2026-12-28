import sys
import argparse
from copy import deepcopy
from typing import Optional

import pyNastran
from pyNastran.converters.stl.stl import read_stl

def main(argv: Optional[list[str]]=None) -> None:
    """Interface for stl_reshape"""
    if argv is None:  # pragma: no cover
        argv = sys.argv
    ver = str(pyNastran.__version__)
    parser = argparse.ArgumentParser(prog='stl_reshape', description='Reshapes an STL model')
    parser.add_argument('in_stl_filename', help='the input filename')
    parser.add_argument('out_stl_filename', nargs='?', default=None,
                        help='the output filename (not used by --stats)')
    parser.add_argument('-v', '--version', action='version', version=ver)
    # --ascii <fmt> doesn't work for binary properly, so we set:
    # --ascii False
    parser.add_argument('--ascii', dest='fmt', default=None,
                        help='writes the model is ascii using the format fmt; False -> binary')

    axes_group = parser.add_mutually_exclusive_group()
    axes_group.add_argument('--xy', action='store_true', help='flip the x and y axes')
    axes_group.add_argument('--yz', action='store_true', help='flip the y and z axes')
    axes_group.add_argument('--xz', action='store_true', help='flip the x and z axes')
    parser.add_argument('--scale', default=None, help='scale the xyz values by S')

    parser.add_argument('--xscale', default=None, help='scale the x values by X')
    parser.add_argument('--yscale', default=None, help='scale the y values by Y')
    parser.add_argument('--zscale', default=None, help='scale the z values by Z')

    action_group = parser.add_mutually_exclusive_group()
    action_group.add_argument('--delta', nargs=3, default=None,
                              metavar=('XSHIFT', 'YSHIFT', 'ZSHIFT'),
                              help='shift the model by (xshift, yshift, zshift)')
    action_group.add_argument('--mirror', nargs=2, default=None, metavar=('XYZ', 'TOL'),
                              help='create a mirror model about the x, y, or z direction '
                              'with tolerance TOL')
    action_group.add_argument('--flip_normals', action='store_true',
                              help='flip the normals of the elements')
    action_group.add_argument('--stats', action='store_true',
                              help='print the min/max locations')
    args = parser.parse_args(argv[1:])
    if args.out_stl_filename is None and not args.stats:
        parser.error('out_stl_filename is required unless --stats is used')

    # stl_reshape uses the original docopt-style keys
    xshift, yshift, zshift = args.delta if args.delta else (None, None, None)
    xyz, tol = args.mirror if args.mirror else (None, None)
    data = {
        '<in_stl_filename>': args.in_stl_filename,
        '<out_stl_filename>': args.out_stl_filename,
        '--ascii': args.fmt is not None,
        '<fmt>': args.fmt,
        '--xy': args.xy,
        '--yz': args.yz,
        '--xz': args.xz,
        '--scale': args.scale,
        '--xscale': args.xscale,
        '--yscale': args.yscale,
        '--zscale': args.zscale,
        '--delta': args.delta is not None,
        '<xshift>': xshift,
        '<yshift>': yshift,
        '<zshift>': zshift,
        '--mirror': args.mirror is not None,
        '<xyz>': xyz,
        '<tol>': tol,
        '--flip_normals': args.flip_normals,
        '--stats': args.stats,
    }
    print(data)
    stl_reshape(data)


def stl_reshape(data):
    if '--xy' not in data:
        data['--xy'] = False
    if '--yz' not in data:
        data['--yz'] = False
    if '--xz' not in data:
        data['--xz'] = False
    if '--scale' not in data:
        data['--scale'] = None

    if '--xscale' not in data:
        data['--xscale'] = None
    if '--yscale' not in data:
        data['--yscale'] = None
    if '--zscale' not in data:
        data['--zscale'] = None

    if '<xshift>' not in data:
        data['<xshift>'] = None
    if '<yshift>' not in data:
        data['<yshift>'] = None
    if '<zshift>' not in data:
        data['<zshift>'] = None

    if '--stats' not in data:
        data['--stats'] = None
    if '--mirror' not in data:
        data['--mirror'] = None
    if '--flip_normals' not in data:
        data['--flip_normals'] = None

    in_stl_filename = data['<in_stl_filename>']
    out_stl_filename = data['<out_stl_filename>']
    assert in_stl_filename != out_stl_filename

    stl = read_stl(in_stl_filename)

    if data['<fmt>'] in ['False', False]:
        is_binary = True
        fmt = None
    else:
        # --ascii not given -> use the write_stl default format
        fmt = '%6.12f' if data['<fmt>'] is None else data['<fmt>']
        is_binary = False
    print('is_binary=%s' % is_binary)

    if data['--xy'] or data['--yz'] or data['--xz']:
        scale = 1.
        if data['--scale'] is not None:
            scale = float(data['--scale'])

        if data['--xy']:
            assert data['--yz'] is False
            assert data['--xz'] is False
            axes = 'xy'
        elif data['--yz']:
            assert data['--xy'] is False
            assert data['--xz'] is False
            axes = 'yz'
        elif data['--xz']:
            assert data['--xy'] is False
            assert data['--yz'] is False
            axes = 'xz'
        #print('flip_axes = %r' % axes)
        #print(data)
        stl.flip_axes(axes, scale)

    elif data['--xscale'] or data['--yscale'] or data['--zscale']:
        xscale = 1.
        yscale = 1.
        zscale = 1.
        if data['--xscale'] is not None:
            xscale = float(data['--xscale'].strip("'"))
        if data['--yscale'] is not None:
            yscale = float(data['--yscale'].strip("'"))
        if data['--zscale'] is not None:
            zscale = float(data['--zscale'].strip("'"))
        x = deepcopy(stl.nodes[:, 0])
        y = deepcopy(stl.nodes[:, 1])
        z = deepcopy(stl.nodes[:, 2])
        stl.nodes[:, 0] = x * xscale
        stl.nodes[:, 1] = y * yscale
        stl.nodes[:, 2] = z * zscale
    elif data['<xshift>'] or data['<yshift>'] or data['<zshift>']:
        xshift = 1.
        yshift = 1.
        zshift = 1.
        if data['<xshift>'] is not None:
            if isinstance(xshift, str):
                xshift = float(data['<xshift>'].strip("'"))
            else:
                xshift = float(data['<xshift>'])

        if data['<yshift>'] is not None:
            if isinstance(xshift, str):
                yshift = float(data['<yshift>'].strip("'"))
            else:
                yshift = float(data['<yshift>'])

        if data['<zshift>'] is not None:
            if isinstance(xshift, str):
                zshift = float(data['<zshift>'].strip("'"))
            else:
                zshift = float(data['<zshift>'])

        print('delta = (%s, %s, %s)' % (xshift, yshift, zshift))
        stl.nodes[:, 0] += xshift
        stl.nodes[:, 1] += yshift
        stl.nodes[:, 2] += zshift
    elif data['--scale']:
        scale = float(data['--scale'])
        stl.nodes *= scale
    elif data['--stats']:
        xmax, ymax, zmax = stl.nodes.max(axis=0)
        xmin, ymin, zmin = stl.nodes.min(axis=0)
        print('xyz_max = (%g, %g, %g)' % (xmax, ymax, zmax))
        print('xyz_min = (%g, %g, %g)' % (xmin, ymin, zmin))
        return
    elif data['--mirror']:
        #plane = data['plane']
        #assert plane in ['xy', 'yz', 'xz'], 'plane=%r' % plane
        xyz = data['<xyz>']
        tol = float(data['<tol>'])
        stl.create_mirror_model(xyz, tol)
    elif data['--flip_normals']:
        stl.flip_normals()
    else:
        raise RuntimeError('unsupported reshape...data=%s' % data)

    stl.write_stl(out_stl_filename, is_binary=is_binary, float_fmt=fmt)

if __name__ == '__main__':  # pragma: no cover
    main()
