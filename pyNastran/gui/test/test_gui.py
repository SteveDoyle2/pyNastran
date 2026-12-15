# coding: latin1
"""defines the command line tool test_gui"""
import os
import sys
import time
import argparse
import itertools
import traceback
from typing import Optional

from pyNastran.utils import PathLike

import pyNastran
from cpylog import get_logger

from pyNastran.gui.errors import NoGeometry
from pyNastran.bdf.errors import (CrossReferenceError, CardParseSyntaxError,
                                  DuplicateIDsError, MissingDeckSections)

from pyNastran.gui.testing_methods import FakeGUIMethods
from pyNastran.gui.formats import CLASS_MAP
from pyNastran.converters.nastran.gui.nastran_io import NastranIO

from pyNastran.gui.arg_handling import determine_format
from pyNastran.utils import print_bad_path, check_path
from pyNastran.utils.dev import get_files_of_type
from pyNastran.op2.test.op2_test import get_failed_files

from pyNastran.gui.arg_handling import (
    INPUT_FORMAT_TO_EXTENSION, OUTPUT_FORMAT_TO_EXTENSION)
INPUT_FORMAT_TO_EXTENSION['nastran'].append('.dat')
#INPUT_FORMAT_TO_EXTENSION['tecplot'].append('.dat')


#pkg_path = pyNastran.__path__[0]
#model_path = os.path.join(pkg_path, '..', 'models')

class FakeGUI(FakeGUIMethods, NastranIO):
    """spoofs the gui for testing"""

    def __init__(self, formati, inputs=None):
        """
        Parameters
        ----------
        formati : str
            the file format (e.g., 'nastran', 'cart3d')
        inputs : None
            pass for the fake gui

        """
        self._formati = formati
        FakeGUIMethods.__init__(self, inputs=inputs)
        NastranIO.__init__(self)
        self.format_class_map = CLASS_MAP

    def load_geometry(self, input_filename: PathLike):
        """loads a model"""
        load_geometry_name = f'load_{self._formati}_geometry'
        if self._formati in self.format_class_map:
            cls = self.format_class_map[self._formati]
            self.log.warning(self._formati)
            self.log.warning(cls)
            if cls is None:
                # nastran_aero
                self.log.warning('nastran_aero')
                # load_geometry_name = f'load_nastran_geometry'
                getattr(self, load_geometry_name)(input_filename)
            else:
                self.log.warning('B')
                cls_obj = cls(self)
                getattr(cls_obj, load_geometry_name)(input_filename)
        elif hasattr(self, load_geometry_name):
            self.log.warning('C')
            # self.load_nastran_geometry(bdf_filename, None)
            getattr(self, load_geometry_name)(input_filename)
            cls = self
        else:
            self.log.warning('D')
            msg = f"load_geometry_name={load_geometry_name} doesn't exist"
            raise NotImplementedError(msg)
        self._cls = cls
        return cls

    def load_results(self, output_filename: PathLike):
        """loads a model"""
        load_results_name = 'load_%s_results' % self._formati
        if self._formati in self.format_class_map:
            cls = (self._cls if self._cls is not None else
                self.format_class_map[self._formati](self) )
            getattr(cls, load_results_name)(output_filename)
        elif hasattr(self, load_results_name):
            # self.load_nastran_results(op2_filename, None)
            getattr(self, load_results_name)(output_filename)
        else:
            msg = "load_results_name=%s doesn't exist" % load_results_name
            raise NotImplementedError(msg)


def run_argparse(argv: Optional[list[str]]=None) -> tuple:
    """
    Parses the arguments for the command line ``test_pynastrangui`` script.

    Notes
    -----
    INPUT is a file unless -d/--dir or -r/--regenerate is used (or it is
    left off), in which case it is the directory to run tests on.
    """
    if argv is None:  # pragma: no cover
        argv = sys.argv
    ver = str(pyNastran.__version__)
    epilog = (
        'Usage:\n'
        '  test_pynastrangui [-f FORMAT]           INPUT_FILENAME [OUTPUT_FILENAME]\n'
        '  test_pynastrangui  -f FORMAT  [-r] [-d] [INPUT_DIRECTORY]\n'
    )
    parser = argparse.ArgumentParser(
        prog='test_pynastrangui', description='Tests the pyNastran GUI readers',
        epilog=epilog, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('INPUT', nargs='?', default=None,
                        help='path to input file or directory')
    parser.add_argument('OUTPUT_FILENAME', nargs='?', default=None,
                        help='path to output file')
    parser.add_argument('-f', '--format', default=None,
                        help='format type (avus, cart3d, lawgs, nastran, panair, '
                        'su2, stl, surf, tetgen, usm3d, ugrid)')
    parser.add_argument('-d', '--dir', action='store_true', help='directory to run tests on')
    parser.add_argument('-r', '--regenerate', action='store_true', help='Resets the tests')
    parser.add_argument('--log', default=None,
                        help='debug, info, warning, error; default=debug')
    parser.add_argument('--noquality', action='store_true',
                        help='nastran specific thing to skip quality')
    parser.add_argument('--test', action='store_true',
                        help='temporary dev mode (default=False)')
    parser.add_argument('-v', '--version', action='version', version=ver)
    args = parser.parse_args(argv[1:])

    isdir = args.dir or args.regenerate or args.INPUT is None
    if isdir and args.format is None:
        parser.error('-f/--format is required when testing a directory')
    if isdir and args.OUTPUT_FILENAME is not None:
        parser.error('OUTPUT_FILENAME is not supported when testing a directory')

    # the rest of the function uses the original docopt-style keys
    data = {
        'INPUT_DIRECTORY': args.INPUT if isdir else None,
        'INPUT_FILENAME': None if isdir else args.INPUT,
        'OUTPUT_FILENAME': args.OUTPUT_FILENAME,
        '--format': args.format,
        '--dir': args.dir,
        '--regenerate': args.regenerate,
        '--log': args.log,
        '--test': args.test,
        '--noquality': args.noquality,
    }

    isdir = data['INPUT_DIRECTORY'] or not data['INPUT_FILENAME'] or data['--dir']
    if isdir or data['--dir']:
        formati = data['--format'].lower()
        #print("sys.version_info[:2]) =", sys.version_info[:2])
        failed_cases_filename = 'failed_cases_%s_%s%s.in' % (
            formati, sys.version_info[0], sys.version_info[1])
        print(failed_cases_filename)

        if data['--regenerate'] or not os.path.exists(failed_cases_filename):
            dirname = data['INPUT_DIRECTORY']
            if not os.path.exists(dirname):
                msg = f'dirname={dirname!r} does not exist\n{print_bad_path(dirname)}'
                raise RuntimeError(msg)
            if not os.path.isdir(dirname):
                raise RuntimeError(f'dirname={dirname!r} is not a directory')
            extensions = INPUT_FORMAT_TO_EXTENSION[formati]
            input_filenames = [
                get_files_of_type(
                    dirname, extension=extension,
                    max_size_mb=100., limit_file='no_dig.txt')
                for extension in extensions
            ]
            input_filenames = list(itertools.chain.from_iterable(input_filenames))
        else:
            input_filenames = get_failed_files(failed_cases_filename)
        output_filenames = [None] * len(input_filenames)
    else:
        failed_cases_filename = None
        input_filename = data['INPUT_FILENAME']
        output_filename = data['OUTPUT_FILENAME']
        check_path(input_filename, 'input_filename')
        if not os.path.isfile(input_filename):
            raise RuntimeError(f'input_filename={input_filename!r} is not a file')
        input_filenames = [input_filename]
        output_filenames = []
        if output_filename is not None:
            output_filenames.append(output_filename)

        assert None not in output_filenames, output_filenames
        if data['--format']:
            formati = data['--format'].lower()
        else:
            print('output_filenames = ', output_filenames)
            formati = determine_format(
                input_filename, output_filenames=output_filenames)
            print('formati', formati)
    #assert formati == 'nastran', 'format=%r' % formati

    if data['--log']:
        log_method = data['--log'].lower()
        assert log_method in ['debug', 'info', 'warning', 'error'], 'log_method={log_method!r}'
    else:
        log_method = 'debug'
    test = data['--test']
    quality = not data['--noquality']
    return formati, input_filenames, output_filenames, failed_cases_filename, log_method, test, quality


def main():
    """runs the gui"""
    (formati, input_filenames, output_filenames,
     failed_cases_filename, log_method, test, quality) = run_argparse()
    log = get_logger(log=None, level=log_method, encoding='utf-8')
    npass = 0
    nfailed = 0
    failed_files = []
    ntotal = len(input_filenames)

    print('test =', test)
    test_gui = FakeGUI(formati)
    nastran_settings = test_gui.settings.nastran_settings
    assert isinstance(nastran_settings.is_element_quality, bool)
    nastran_settings.is_element_quality = quality
    test_gui.log = log
    stop_on_failure = ntotal == 1
    time0 = time.time()
    for input_filename, output_filename in zip(input_filenames, output_filenames):
        input_filename = os.path.abspath(input_filename)
        #output_filename =
        print(f'filename = {input_filename}')
        is_passed = True
        try:
            test_gui.load_geometry(input_filename)
        except KeyboardInterrupt:
            sys.exit('KeyboardInterrupt...sys.exit()')
        except SystemExit:
            sys.exit('sys.exit...')

        except NoGeometry:
            traceback.print_exc(file=sys.stdout)
            print('failed test because NoGeometry...ignoring')
        except CrossReferenceError:
            traceback.print_exc(file=sys.stdout)
            print('failed test because CrossReferenceError...ignoring')
        except CardParseSyntaxError:
            traceback.print_exc(file=sys.stdout)
            print('failed test because CardParseSyntaxError...ignoring')
        except DuplicateIDsError:
            traceback.print_exc(file=sys.stdout)
            print('failed test because DuplicateIDsError...ignoring')
        except MissingDeckSections:
            traceback.print_exc(file=sys.stdout)
            print('failed test because MissingDeckSections...ignoring')
        except OverflowError:
            traceback.print_exc(file=sys.stdout)
            print('failed test because OverflowError...ignoring')

        except Exception:
            is_passed = False
            traceback.print_exc(file=sys.stdout)
            if stop_on_failure:
                print('input_filenames =', input_filenames)
                raise

        if output_filename:
            test_gui.load_results(output_filename)

        if is_passed:
            sys.stderr.write('%i  %s' % (npass, input_filename))
            npass += 1
        else:
            sys.stderr.write('*%s ' % nfailed + input_filename)
            nfailed += 1
            failed_files.append(input_filename)
        sys.stderr.write('\n')

        if not stop_on_failure:
            print('-' * 80)
    dt = time.time() - time0
    nfailed = len(failed_files)
    npassed = ntotal - nfailed
    time_msg = 'dt = %.0f sec = %.1f min' % (dt, dt/60.)
    sys.stderr.write('%i/%i passed\n' % (npassed, ntotal))
    sys.stderr.write(time_msg)

    if ntotal > 1:
        with open(failed_cases_filename, 'w') as failed_cases_file:
            for fname in failed_files:
                failed_cases_file.write(f'{fname}\n')
        print(time_msg)
        sys.exit('finished...')

    #test_gui.load_nastran_geometry(bdf_filename, None)
    #test_gui.load_nastran_results(op2_filename, None)


# command-line / helper functions, not pytest tests (pytest collects any
# test_* name in a test_*.py file, including `main as test_op2` imports)
main.__test__ = False


if __name__ == '__main__':   # pragma: no cover
    main()
