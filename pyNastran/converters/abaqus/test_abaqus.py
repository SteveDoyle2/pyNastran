"""
``test_abaqus`` runs multiple checks on a ABAQUS in order to make sure that:
  - materials exist

As such, ``test_abaqus`` is very useful for debugging models.

"""
import os
import sys
import argparse
from typing import Optional
import numpy as np
#warnings.simplefilter('always')

import pyNastran
#from pyNastran.utils.numpy_utils import integer_types
from pyNastran.converters.abaqus.abaqus import read_abaqus

np.seterr(all='raise')


def run_abaqus(abaqus_filename, write_abaqus=True, debug=False):
    """
    Runs a single abaqus deck

    Parameters
    ----------
    abaqus_filename : str
       the abaqus filename to read

    """
    fem1 = read_abaqus(abaqus_filename, debug=debug, log=None)
    if write_abaqus:
        base, ext = os.path.splitext(abaqus_filename)
        abqaqus_filename_out = '%s.test_abqaus%s' % (base, ext)
        fem1.write(abqaqus_filename_out)



def main(argv: Optional[list[str]]=None) -> None:
    """
    The main function for the command line ``test_abaqus`` script.
    """
    if argv is None:  # pragma: no cover
        argv = sys.argv
    ver = str(pyNastran.__version__)
    parser = argparse.ArgumentParser(
        prog='test_abaqus',
        description=f'Tests to see if an Abaqus INP will work with pyNastran {ver}.')
    parser.add_argument('ABAQUS_FILENAME', help='path to Abaqus INP file')
    parser.add_argument('-d', '--debug', action='store_true', help='debug mode')
    parser.add_argument('-w', '--write', action='store_true',
                        help='write test.test_abaqus.inp')
    parser.add_argument('-v', '--version', action='version', version=ver)
    args = parser.parse_args(argv[1:])

    import time
    time0 = time.time()
    run_abaqus(
        args.ABAQUS_FILENAME,
        args.write,
        debug=args.debug,
    )
    print(f'total time:  {time.time() - time0:.2f} sec')


if __name__ == '__main__':  # pragma: no cover
    main()
