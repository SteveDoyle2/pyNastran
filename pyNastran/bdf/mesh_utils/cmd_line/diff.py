from __future__ import annotations
import sys


def cmd_line_apply_diff(argv=None, quiet: bool=False) -> None:
    if argv is None:  # pragma: no cover
        argv = sys.argv
    if not quiet:  # pragma: no cover
        print(f'argv = {argv}')

    import argparse
    from pyNastran.bdf.mesh_utils.bdf_diff_remove import apply_diff

    parser = argparse.ArgumentParser(
        prog='bdf diff_apply',
        description='Remove diff BDF cards from a main BDF file',
    )
    parser.add_argument("bdf_filename", help='path to main BDF/DAT/NAS file', type=str)
    parser.add_argument("diff_filename", help='path to diff BDF/DAT/NAS file', type=str)
    args = parser.parse_args(argv[2:])
    if not quiet:  # pragma: no cover
        print(f'args = {args}')
    bdf_filename = args.bdf_filename
    diff_filename = args.diff_filename
    apply_diff(bdf_filename, diff_filename)


def cmd_line_diff(argv=None, quiet: bool=False):
    """command line interface to bdf_diff"""
    if argv is None:  # pragma: no cover
        argv = sys.argv

    import argparse
    import pyNastran

    if len(argv) == 1:
        sys.exit("bdf diff: use 'bdf diff -h' for help")

    ver = str(pyNastran.__version__)

    parser = argparse.ArgumentParser(
        prog='bdf diff',
        description='Diff two BDF files',
    )
    parser.add_argument('-v', '--version', action='version', version=ver)
    parser.add_argument('IN_BDF_FILENAME1',
                        help='path to baseline/old BDF/DAT/NAS file')
    parser.add_argument('IN_BDF_FILENAME2',
                        help='path to comparison/new BDF/DAT/NAS file')
    parser.add_argument('--punch', action='store_true',
                        help='uses a punch file (no executive/case control deck)')
    parser.add_argument('--skip_cards', default=None, metavar='CARDS',
                        help='comma-separated list of cards to skip')
    parser.add_argument('--bdfv', action='store_true',
                        help='use the vectorized pyNastran.bdfv diff engine')
    parser.add_argument('--added', default='', metavar='OUT_ADDED_BDF',
                        help='output filename for added/new-version cards')
    parser.add_argument('--removed', default='', metavar='OUT_REMOVED_BDF',
                        help='output filename for removed/old-version cards')
    parser.add_argument('--no_write', action='store_true',
                        help='do not write .added/.removed BDF files (summary/report only)')
    parser.add_argument('--tol', '--atol', dest='atol', type=float, default=0.0,
                        help='absolute floating-point tolerance (default: 0.0)')
    parser.add_argument('--rtol', type=float, default=0.0,
                        help='relative floating-point tolerance (default: 0.0)')
    parser.add_argument('--global_xyz', action='store_true',
                        help='compare GRID nodes in global (CID 0) coordinates')
    parser.add_argument('-V', '--verbose', action='store_true',
                        help='print changed IDs and field-level differences')
    parser.add_argument('--max_ids', type=int, default=10,
                        help='max IDs/entries per category in verbose output (0 for all)')
    parser.add_argument('--json', dest='json_filename', default='', metavar='OUT_JSON',
                        help='write structured JSON diff report to file')
    parser.add_argument('--size', type=int, choices=[8, 16], default=8,
                        help='output BDF field width (8 or 16; default: 8)')
    parser.add_argument('--double', action='store_true',
                        help='write double precision fields (implies --size 16)')
    parser.add_argument('--encoding', default=None,
                        help='file encoding for reading/writing BDFs')

    args = parser.parse_args(argv[2:])
    if not quiet:  # pragma: no cover
        print(vars(args))

    bdf_filename1 = args.IN_BDF_FILENAME1
    bdf_filename2 = args.IN_BDF_FILENAME2
    skip_cards = []
    if args.skip_cards:
        skip_cards = [c.strip() for c in args.skip_cards.split(',') if c.strip()]

    size = 16 if args.double else args.size
    level = 'warning' if quiet else 'info'

    from cpylog import SimpleLogger
    log = SimpleLogger(level=level)

    if args.bdfv:
        from pyNastran.bdfv.mesh_utils.bdf_diff import diff_bdfs
    else:
        from pyNastran.bdf.mesh_utils.bdf_diff import diff_bdfs

    result = diff_bdfs(
        bdf_filename1,
        bdf_filename2,
        added_bdf_filename=args.added,
        removed_bdf_filename=args.removed,
        skip_cards=skip_cards or None,
        punch=args.punch,
        encoding=args.encoding,
        atol=args.atol,
        rtol=args.rtol,
        compare_global_xyz=args.global_xyz,
        write_files=not args.no_write,
        size=size,
        is_double=args.double,
        log=log,
    )

    if args.json_filename:
        result.write_json(args.json_filename)

    if not quiet:  # pragma: no cover
        print(result.summary(verbose=args.verbose, max_ids=args.max_ids))

    return result
