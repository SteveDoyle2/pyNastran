import os
import sys
import argparse
from pathlib import Path
from typing import Optional

import pyNastran
from pyNastran.utils import PathLike
from pyNastran.utils.arg_handling import update_message
from pyNastran.utils.dev import get_files_of_types  # get_files_of_type,
PKG_PATH = Path(pyNastran.__path__[0])


def get_failed_files(filename: PathLike) -> list[str]:
    """Gets the list of failed files"""
    with open(filename, 'r') as infile:
        lines = infile.readlines()

    files = []
    for line in lines:
        line = line.strip()
        if line not in files:
            files.append(line)
    return files


def parse_skipped_cards(fname):
    """
    An outdated method to read the log file created by this script to
    determine what was skipped."""
    with open(fname, 'r') as skip_file:
        lines = skip_file.readlines()

    results = {}
    for line in lines:
        if 'OES' in line[0:3]:
            (fore, aft) = line.strip().split('->')
            (unused_oes, form, element_type_num) = fore.strip().split(' ')
            (unused_element_type, etype) = element_type_num.strip().split('=')
            (msg, fpath) = aft.strip().split('-')
            #print("fpath=%r" % fpath)
            fpath = fpath.lstrip()[6:]
            ename = msg.split(' ')[0]
            #print "eName=%s eType=%s form=%s fpath=%r" % (ename, etype, form, fpath)
            key = (ename, etype, form)
            if key not in results:
                results[key] = fpath

    files_to_analyze = []
    for key, value in sorted(results.items()):
        files_to_analyze.append(value)

    with open('new_elements.in', 'w') as new_elements_file:
        for file_to_analyze in files_to_analyze:
            new_elements_file.write(file_to_analyze + '\n')
    return files_to_analyze


def get_directories(folders_file: str) -> list[str]:
    with open(folders_file, 'r') as file_obj:
        lines = file_obj.readlines()

    dirnames = []
    for line in lines:
        line = line.strip()
        if line == '' or line.startswith('#'):
            continue
        if '"' in line:
            # "C:\Program Files\Siemens\NX 12.0\NXNASTRAN\nxn12\nast"
            line = line.strip('"')
            #pthi = line.split('\\')
            #unused_pth = os.path.join(*pthi)
            move_dir = os.path.join(line)
        else:
            # C:\MSC.Software\MSC.Nastran\msc20051\nast\doc
            move_dir = os.path.join(line)
        #move_dir = line.strip()

        if move_dir:
            if not os.path.exists(move_dir):
                #print("***move_dir doesn't exist = %r" % move_dir)
                continue
            dirnames.append(move_dir)
    return dirnames


def get_all_files(folders_file: str, file_types: list[str],
                  max_size_mb: float=4.2) -> list[str]:
    """
    Gets all the files in the folder and subfolders.  Ignores missing folders.

    Parameters
    ----------
    folders_file : str
        path to the file with a list of folders
    file_types : list[str]
        a file extension
    max_size : float; default=4.2
        size in MB for max file size

    Returns
    -------
    filenames : list[str]
        a series of filenames that were found
    """
    dirnames = get_directories(folders_file)
    files2 = get_files_from_directories(dirnames, file_types, max_size_mb=max_size_mb)
    return files2


def get_files_from_directories(dirnames: list[str], file_types: list[str],
                               max_size_mb: float=4.2) -> list[str]:
    """
    Gets all the files in the folder and subfolders.  Ignores missing folders.

    Parameters
    ----------
    dirnames : list[str]
        paths to the file with a list of folders
    file_types : list[str]
        a file extension
    max_size : float; default=4.2
        size in MB for max file size

    Returns
    -------
    filenames : list[str]
        a series of filenames that were found

    """
    files2 = []
    for move_dir in dirnames:
        print('move_dir = %s' % move_dir)
        sys.stdout.flush()
        #assert os.path.exists(move_dir), '%s doesnt exist' % move_dir
        files_in_dir = get_files_of_types(move_dir, file_types, max_size_mb=max_size)
        files2 += files_in_dir
        #print('nfiles = %s/%s' % (len(files_in_dir), len(files2)))
    print('nfiles = %s' % len(files2))
    return files2


def get_files_of_types2(dirnames: list[str], extensions: list[str],
                        max_size_mb: float=0.0,
                        check_extension: bool=True,
                        allow_digging: bool=True) -> list[str]:

    max_size_bytes = int(max_size_mb * 1024 ** 2) + 1

    files_out = []
    if check_extension:
        dirnames = list(set(dirnames))

    for dirname in dirnames:
        print(dirname)
        assert isinstance(dirname, str), dirname
        if not os.path.exists(dirname):
            print(f'missing dirname {dirname}')
            continue
        fnames = os.listdir(dirname)
        fnames = [os.path.join(dirname, fname) for fname in fnames]
        for fname_dirname in fnames:
            if os.path.isfile(fname_dirname):
                files_out.append(fname_dirname)
            elif os.path.isdir(fname_dirname):
                if allow_digging:
                    fnames2 = get_files_of_types2(
                        [fname_dirname],
                        extensions,
                        max_size_mb=0.0,
                        check_extension=False,
                        allow_digging=allow_digging,
                    )
                    files_out.extend(fnames2)
                    # assert len(filenames2) > 0, dirnamei
                else:
                    print(f'no digging in dirname={fname_dirname}')
            else:
                print(f'{fname_dirname!r} is not a file or directory')

    if check_extension:
        assert len(files_out) > 0, files_out
        assert isinstance(extensions, (set, list, tuple)), extensions
        extensions_set = set(extensions)
        files_out = [fname for fname in files_out
                     if os.path.splitext(fname)[1] in extensions_set]
        assert len(files_out) > 0, files_out
    if max_size_mb > 0.0:
        files_out = [fname for fname in files_out
                     if os.path.getsize(fname) < max_size_bytes]
    if check_extension:
        assert len(files_out) > 0, files_out
    return files_out


def get_op2_model_directories(folders_filennames: list[str],
                              filter_simcenter: bool) -> list[str]:
    dirnames = []
    for filename in folders_filennames:
        dirnames.extend(get_directories(filename))
    if filter_simcenter:
        dirnames2 = []
        for dirname in list(set(dirnames)):
            if 'Siemens' not in dirname and 'simcenter' not in dirname:
                #print(filename)
                dirnames2.append(dirname)
            #else:
                #print('*', filename)
        dirnames = dirnames2
    return dirnames


def run(regenerate=True, make_geom=False, combine=True,
        write_bdf=False, build_pandas=True,
        xref_safe=False,
        include_results: Optional[str] | list[str]=None,
        exclude_results: Optional[str] | list[str]=None,
        save_cases=True, debug=False, write_f06=True, write_op2=False,
        stop_on_skip=False,
        compare=True, short_stats=False, write_hdf5=True):
    # works
    #files = get_files_of_type('tests', '.op2')
    #dirname = os.path.dirname(__file__)
    #test_dir = os.path.join(dirname, 'tests')
    #files = get_files_of_types2([test_dir], ['.op2'])
    print(' '.join(sys.argv))

    #files = []
    folders_file1 = str(PKG_PATH / 'bdf' / 'test' / 'tests' / 'foldersRead.txt')
    folders_file2 = str(PKG_PATH / 'op2' / 'test' / 'folders_read.txt')

    #unused_isubcases = []
    # binary_debug = [True, False]  # catch any errors
    binary_debug = [False]
    quiet = True

    stop_on_failure = False
    get_skip_cards = False

    # max_size_mb = 4000. # MB
    max_size_mb = 500.  # MB
    filter_simcenter = False
    failed_cases_filename = 'failed_cases%s%s.in' % tuple(sys.version_info[:2])
    failed_cases_temp_filename = 'failed_cases%s%s.temp.in' % tuple(sys.version_info[:2])
    if get_skip_cards:
        files2 = parse_skipped_cards('skipped_cards.out')
    elif regenerate or not os.path.exists(failed_cases_filename):
        dirnames = get_op2_model_directories([folders_file1, folders_file2], filter_simcenter)
        dirnames = [dirname for dirname in dirnames
                    if os.path.exists(dirname)]

        for dirname in dirnames:
            print(dirname)
        #files2 = get_files_from_directories(dirnames, ['.op2'], max_size_mb=max_size_mb)
        files2 = get_files_of_types2(dirnames, ['.op2'], max_size_mb=max_size_mb)
        # files2 = [fname for fname in files2
        #           if '.test_op2.' not in fname]
        assert len(files2) > 0, files2
    else:
        print(f'failed_cases_filename = {failed_cases_filename!r}')
        files2 = get_failed_files(failed_cases_filename)
    assert len(files2) > 0, files2
    files = list(set(files2))
    files.sort()
    files = [filename for filename in files if '.test_op2.' not in filename]
    # files = [filename for filename in files
    #          if 'Siemens' not in filename and 'simcenter' not in filename]
    assert len(files)
    # if regenerate:
    #     print('files:')
    #     for filename in files:
    #         print(filename)

    skip_files = []
    #skip_files = ['nltrot99.op2', 'rot12901.op2', 'plan20s.op2'] # giant

    nstart = 0
    nstop = 20000
    if os.path.exists('skipped_cards.out'):
        os.remove('skipped_cards.out')

    #try:
    #os.remove('skipped_cards.out')
    #except F:
        #pass

    print(f'nfiles = {len(files):d}')
    import time
    time0 = time.time()

    from pyNastran.op2.test.test_op2 import run_lots_of_files
    with open(failed_cases_temp_filename, 'w') as temp_file:
        failed_files = run_lots_of_files(
            files, temp_file,
            make_geom=make_geom, combine=combine,
            write_bdf=write_bdf,
            xref_safe=xref_safe,
            include_results=include_results,
            exclude_results=exclude_results,
            write_f06=write_f06, delete_f06=True,
            write_op2=write_op2, delete_op2=True,
            write_hdf5=write_hdf5, delete_hdf5=True,
            build_pandas=build_pandas,
            stop_on_skip=stop_on_skip,
            debug=debug,
            skip_files=skip_files, stop_on_failure=stop_on_failure,
            nstart=nstart, nstop=nstop, binary_debug=binary_debug,
            compare=compare, short_stats=short_stats,
            quiet=quiet, dev=True)
    if save_cases:
        with open(failed_cases_filename, 'w') as failed_cases_file:
            for op2file in failed_files:
                failed_cases_file.write('%s\n' % op2file)

    seconds = time.time() - time0
    minutes = seconds / 60.
    print(f'dt = {seconds:.2f} seconds = {minutes:.2f} minutes')
    ntotal = len(files)
    nfailed = len(failed_files)
    npassed = ntotal - nfailed

    msg = '-----done with all models %s/%s=%.2f%%  nfailed=%s-----' % (
        npassed, ntotal,
        100. * npassed / float(ntotal),
        ntotal - npassed)
    print(msg)
    sys.exit(f'{msg}\ndt = {seconds:.2f} seconds = {minutes:.2f} minutes')


def main(argv: Optional[list[str]]=None) -> None:
    """
    the interface for op2_test

    Notes
    -----
    -h is --write_hdf5, so only --help prints the help message.
    """
    if argv is None:  # pragma: no cover
        argv = sys.argv
    ver = str(pyNastran.__version__)

    msg = (
        "Usage:  "
        #is_release = False
        #is_dev = 'dev' in ver
        'op2_test [-r] [-s] [-c] [-u] [-t] [-g] [-n] [-f] [-o] [-h] [-d] [-b] '
        '[-x <arg>]... [-i <arg>]... '
        '[--safe] [--skip_dataframe] [--nocombine] [--stop_on_skip]\n'
        '        op2_test -h | --help\n'
        '        op2_test -v | --version\n'
        '\n'
        f'Tests to see if an OP2 will work with pyNastran {ver}.\n'
        '\n'
        #msg += "Positional Arguments:\n"
        #msg += "  OP2_FILENAME         Path to OP2 file\n"
        #msg += "\n"
        "Options:\n"
        "  -r, --regenerate       Resets the tests\n"
        "  -b, --binary_debug     Dumps the OP2 as a readable text file\n"
        "  -c, --disablecompare   Doesn't do a validation of the vectorized result\n"
        "  -t, --short_stats      Short get_op2_stats printout\n"
        "  -g, --geometry         Reads the OP2 for geometry, which can be written out\n"
        # n is for NAS
        "  -n, --write_bdf        Writes the bdf to fem.test_op2.bdf (default=False)\n"
        "  -f, --write_f06        Writes the f06 to fem.test_op2.f06\n"
        "  -o, --write_op2        Writes the op2 to fem.test_op2.op2\n"
        "  -h, --write_hdf5       Writes the hdf5 to fem.test_op2.h5\n"
        "  --skip_dataframe       Disables pandas dataframe building; [default: False]\n"
        "  --nocombine            Disables case combination\n"
        "  -s, --save_cases       Disables saving of the cases (default=False)\n"
        "  -x <arg>, --exclude    Exclude specific results\n"
        "  -i <arg>, --include    Include specific results\n"
        "  --safe                 Safe cross-references BDF (default=False)\n"
        "  --stop_on_skip         Raise an error if a results table is skipped\n"
        #msg += "  -z, --is_mag_phase    F06 Writer writes Magnitude/Phase instead of\n"
        #msg += "                        Real/Imaginary (still stores Real/Imag); [default: False]\n"
        #msg += "  -s <sub>, --subcase   Specify one or more subcases to parse; (e.g. 2_5)\n"
        "   -d, --debug            debug logging\n"
    )
    parser = argparse.ArgumentParser(prog='op2_test', add_help=False)
    parser.add_argument('--help', action='help')
    parser.add_argument('-v', '--version', action='version', version=ver)
    parser.add_argument('-r', '--regenerate', action='store_true')
    parser.add_argument('-b', '--binary_debug', action='store_true')
    parser.add_argument('-c', '--disablecompare', action='store_true')
    parser.add_argument('-t', '--short_stats', action='store_true')
    parser.add_argument('-g', '--geometry', action='store_true')
    parser.add_argument('-n', '--write_bdf', action='store_true')
    parser.add_argument('-f', '--write_f06', action='store_true')
    parser.add_argument('-o', '--write_op2', action='store_true')
    parser.add_argument('-h', '--write_hdf5', action='store_true')
    parser.add_argument('--skip_dataframe', action='store_true')
    parser.add_argument('--nocombine', action='store_true')
    parser.add_argument('-s', '--save_cases', action='store_true')
    parser.add_argument('-x', '--exclude', action='append', default=[])
    parser.add_argument('-i', '--include', action='append', default=[])
    parser.add_argument('--safe', action='store_true')
    parser.add_argument('--stop_on_skip', action='store_true')
    parser.add_argument('-d', '--debug', action='store_true')

    # print the docopt-style message for --help
    ioptions = msg.index('Options:')
    update_message(parser, msg[:ioptions], msg[ioptions:], '')
    args = parser.parse_args(argv[1:])
    data = {'--' + key: value for key, value in vars(args).items()}
    debug = data['--debug']
    #binary_debug = data['--binary_debug']
    regenerate = data['--regenerate']
    make_geom = data['--geometry']
    write_bdf = data['--write_bdf']
    write_f06 = data['--write_f06']
    write_op2 = data['--write_op2']
    write_hdf5 = data['--write_hdf5']
    save_cases = not data['--save_cases']
    short_stats = data['--short_stats']
    compare = not data['--disablecompare']
    build_pandas = not data['--skip_dataframe']
    include_results = data['--include']
    exclude_results = data['--exclude']
    xref_safe = data['--safe']
    combine = not data['--nocombine']
    stop_on_skip = not data['--stop_on_skip']
    run(regenerate=regenerate, make_geom=make_geom,
        combine=combine,
        write_bdf=write_bdf,
        xref_safe=xref_safe,
        include_results=include_results,
        exclude_results=exclude_results,
        save_cases=save_cases, write_f06=write_f06,
        write_op2=write_op2, write_hdf5=write_hdf5,
        short_stats=short_stats,
        build_pandas=build_pandas,
        stop_on_skip=stop_on_skip,
        compare=compare, debug=debug)


if __name__ == '__main__':   # pragma: no cover
    main()
