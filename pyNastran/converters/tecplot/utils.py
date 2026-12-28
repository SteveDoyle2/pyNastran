import sys
import argparse
from typing import Optional

from pyNastran.converters.tecplot.tecplot import Tecplot


def merge_tecplot_files(tecplot_filenames: list[str],
                        tecplot_filename_out: Optional[str]=None,
                        log=None) -> Tecplot:
    """merges one or more tecplot files"""
    assert isinstance(tecplot_filenames, (list, tuple)), type(tecplot_filenames)
    assert len(tecplot_filenames) > 0, tecplot_filenames

    model = Tecplot(log=log)
    model.log.info('reading %s' % tecplot_filenames[0])
    model.read_tecplot(tecplot_filenames[0])
    model.log.info(f'  nzones0 = {model.nzones}')
    zones = model.zones

    if len(tecplot_filenames) == 1 and tecplot_filename_out is not None:
        model.write_tecplot(tecplot_filename_out)
        return model

    for tecplot_filename in tecplot_filenames[1:]:
        model = Tecplot(log=log)
        model.log.info('reading %s' % tecplot_filename)
        model.read_tecplot(tecplot_filename)
        model.log.info(f'  nzones = {model.nzones}')
        zones += model.zones
    model.zones = zones

    if tecplot_filename_out is not None:
        model.write_tecplot(tecplot_filename_out)
    return model

def merge_tecplot(argv: Optional[list[str]] = None, log=None) -> Tecplot:
    """Interface for merge_tecplot; argv excludes the program name"""
    if argv is None:  # pragma: no cover
        argv = sys.argv[1:]

    import pyNastran
    ver = str(pyNastran.__version__)
    parser = argparse.ArgumentParser(prog='merge_tecplot',
                                     description='Merges one or more Tecplot files')
    parser.add_argument('TECPLOT_FILE', nargs='+', help='path to input Tecplot file')
    parser.add_argument('-o', '--out', '--output', dest='output', default='out.plt',
                        help='path to output Tecplot file (default=out.plt)')
    parser.add_argument('-b', '--binary', action='store_true', help='write to a binary file')
    parser.add_argument('-v', '--version', action='version', version=ver)
    args = parser.parse_args(argv)
    print('args =', args)

    is_binary = args.binary
    tecplot_filename_out = args.output
    tecplot_filenames = args.TECPLOT_FILE

    print(f'tecplot_filenames={tecplot_filenames} '
          f'tecplot_filename_out={tecplot_filename_out}')
    model = merge_tecplot_files(
        tecplot_filenames,
        tecplot_filename_out=None, log=log)

    model.log.info(f'nzones_total = {model.nzones}')
    if is_binary:
        model.write_tecplot_binary(
            tecplot_filename_out, version='102')
    else:
        model.write_tecplot_ascii(
            tecplot_filename_out, res_types=None, adjust_nids=True)
    model.log.info(f'finished creating {tecplot_filename_out}')
    return model

if __name__ == '__main__':  # pragma: no cover
    merge_tecplot()
