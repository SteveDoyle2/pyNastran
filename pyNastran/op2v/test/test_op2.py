"""Defines the command line tool `test_op2` for vectorized OP2Geom (`op2v`)."""
from __future__ import annotations
import os
import sys
from typing import Optional, Any

from pyNastran.op2v.op2_geom import OP2, OP2Geom, DuplicateIDsError
from pyNastran.op2.test.test_op2 import (
    parse_table_names_from_f06,
    write_op2_as_bdf,
    get_test_op2_data,
    remove_file,
    set_versions,
    run_op2 as _run_op2,
    main as _main,
)
from pyNastran.utils import is_binary_file, PathLike

IS_PANDAS = False
IS_PYTABLES = False


def run_lots_of_files(files, make_geom: bool=True, combine: bool=True,
                      write_bdf: bool=False, write_f06: bool=True,
                      delete_f06: bool=True, delete_op2: bool=True, delete_hdf5: bool=True,
                      delete_debug_out: bool=True, build_pandas: bool=True, write_op2: bool=False,
                      write_hdf5: bool=True, debug: bool=True, skip_files: Optional[list[str]]=None,
                      exclude: Optional[str]=None,
                      stop_on_failure: bool=False, nstart: int=0, nstop: int=1000000000,
                      short_stats: bool=False, binary_debug: bool=False,
                      compare: bool=True, quiet: bool=False, dev: bool=True, xref_safe: bool=False):
    """used by op2_test.py to run thousands of files"""
    if skip_files is None:
        skip_files = []
    if binary_debug in [True, False]:
        binary_debug = [binary_debug]

    subcases = []
    failed_cases = []
    for i, op2file in enumerate(files[nstart:nstop], nstart):
        if not is_binary_file(op2file):
            continue
        basename = os.path.basename(op2file)
        sys.stderr.write(f'{i} file={op2file}\n')
        if basename not in skip_files and '#' not in op2file:
            print('%' * 80)
            print(f'file={op2file}\n')
            is_passed = True
            for binary_debugi in binary_debug:
                print(f'------running binary_debug={binary_debugi}------')
                is_passedi = run_op2(
                    op2file, make_geom=make_geom, combine=combine,
                    write_bdf=write_bdf, write_f06=write_f06, write_op2=write_op2,
                    is_mag_phase=False,
                    delete_f06=delete_f06, delete_op2=delete_op2,
                    delete_hdf5=delete_hdf5, delete_debug_out=delete_debug_out,
                    build_pandas=build_pandas, write_hdf5=write_hdf5,
                    exclude=exclude, short_stats=short_stats,
                    subcases=subcases, debug=debug,
                    stop_on_failure=stop_on_failure,
                    binary_debug=binary_debugi,
                    compare=compare, dev=dev, xref_safe=xref_safe,
                    is_testing=True)[1]
                if not is_passedi:
                    is_passed = False
                    break
            if not is_passed:
                sys.stderr.write(f'**file={op2file}\n')
                failed_cases.append(op2file)
    return failed_cases


def run_op2(op2_filename: PathLike, make_geom: bool=False,
            run_geom_check: bool=True, combine: bool=True,
            write_bdf: bool=False, read_bdf: Optional[bool]=None,
            write_f06: bool=True, write_op2: bool=False,
            write_hdf5: bool=True,
            is_mag_phase: bool=False, is_sort2: bool=False,
            is_nx: Optional[bool]=None,
            is_optistruct: Optional[bool]=None,
            is_autodesk: Optional[bool]=None,
            delete_f06: bool=False, delete_op2: bool=False, delete_hdf5: bool=False,
            delete_debug_out: bool=False,
            build_pandas: bool=True,
            subcases: Optional[str]=None,
            include_results: Optional[str]=None,
            exclude: Optional[str]=None,
            exclude_results: Optional[str]=None,
            stop_on_skip: bool=False,
            short_stats: bool=False, compare: bool=True,
            debug: bool=False, log: Any=None,
            binary_debug: bool=False, quiet: bool=False,
            stop_on_failure: bool=True,
            dev: bool=False, xref_safe: bool=False,
            post: Any=None, load_as_h5: bool=False,
            is_testing: bool=False,
            slice_nodes=None,
            slice_elements=None,
            name: str='') -> tuple[OP2, bool]:
    """see ``pyNastran.op2.test.test_op2.run_op2``"""
    if exclude_results is None:
        exclude_results = exclude
    return _run_op2(
        op2_filename, make_geom=make_geom, combine=combine,
        write_bdf=write_bdf, read_bdf=read_bdf,
        write_f06=write_f06, write_op2=False,
        write_hdf5=write_hdf5 and IS_PYTABLES,
        is_mag_phase=is_mag_phase, is_sort2=is_sort2,
        is_nx=is_nx, is_optistruct=is_optistruct, is_autodesk=is_autodesk,
        delete_f06=delete_f06, delete_op2=delete_op2, delete_hdf5=delete_hdf5,
        delete_debug_out=delete_debug_out,
        build_pandas=build_pandas and IS_PANDAS,
        subcases=subcases,
        include_results=include_results,
        exclude_results=exclude_results,
        stop_on_skip=stop_on_skip,
        short_stats=short_stats, compare=compare,
        debug=debug, log=log,
        binary_debug=binary_debug, quiet=quiet,
        stop_on_failure=stop_on_failure,
        dev=dev, xref_safe=xref_safe,
        post=post, load_as_h5=load_as_h5 and IS_PYTABLES,
        is_testing=is_testing,
        slice_nodes=slice_nodes,
        slice_elements=slice_elements,
        name=name,
        op2_geom_cls=OP2Geom,
        run_geom_check=run_geom_check,
    )


def main(argv=None, show_args: bool=True) -> None:
    """the interface for test_op2"""
    _main(argv=argv, show_args=show_args, run_op2_func=run_op2)


# command-line / helper functions, not pytest tests (pytest collects any
# test_* name in a test_*.py file, including `main as test_op2` imports)
main.__test__ = False


if __name__ == '__main__':  # pragma: no cover
    main(show_args=True)
