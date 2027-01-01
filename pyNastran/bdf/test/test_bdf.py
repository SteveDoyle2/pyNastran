"""
``test_bdf`` runs multiple checks on a BDF in order to make sure that:
  - no data is lost on IO
  - card field types are correct (e.g. node_ids are integers)
  - various card methods (e.g. Area) work correctly

As such, ``test_bdf`` is very useful for debugging models.

"""
import builtins
import os
import sys
import traceback
import warnings
from contextlib import contextmanager
from io import StringIO
from pathlib import PurePath
from collections import defaultdict
from typing import Optional, Any, Iterator

import numpy as np
from cpylog import get_logger, SimpleLogger, WarningRedirector

#from pyNastran.gui.qt_version import qt_version
#import PySide2
#import matplotlib
#matplotlib.use('Qt5Agg')

from pyNastran.utils import check_path, print_bad_path, PathLike
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.errors import (
    #CrossReferenceError,
    CardParseSyntaxError, DuplicateIDsError, MissingDeckSections,
    UnsupportedCard,
    DisabledCardError,
    ReplicationError,
    EnvironmentVariableError,
)
from pyNastran.bdf.subcase import Subcase
from pyNastran.bdf.bdf import (
    BDF, read_bdf, map_version, CaseControlDeck,
    FREQ1, FREQ2, FREQ3, FREQ4, FREQ5)
from pyNastran.bdf.bdf_interface.stats import get_stats_groups

from pyNastran.bdf.mesh_utils.export_mcids import export_mcids, export_mcids_all
from pyNastran.bdf.mesh_utils.extract_bodies import extract_bodies
from pyNastran.bdf.mesh_utils.forces_moments import get_temperatures_array
from pyNastran.bdf.mesh_utils.mpc_dependency import (
    get_mpc_node_ids, get_mpc_node_ids_c1,
    get_dependent_nid_to_components, get_mpcs)
from pyNastran.bdf.mesh_utils.loads import (
    sum_forces_moments, sum_forces_moments_elements,
    get_static_force_vector_from_subcase_id)
from pyNastran.bdf.mesh_utils.skin_solid_elements import write_skin_solid_faces
from pyNastran.bdf.mesh_utils.aero.export_caero_mesh import export_caero_mesh

from pyNastran.bdf.test.compare import compare
#from pyNastran.bdf.mesh_utils.convert import convert
#from pyNastran.bdf.mesh_utils.remove_unused import remove_unused
from pyNastran.bdf.mesh_utils.breakdowns import get_mass_breakdown
from pyNastran.bdf.mesh_utils.mass_properties import mass_properties

import pyNastran.bdf.test
TEST_PATH = pyNastran.bdf.test.__path__[0]
#warnings.filterwarnings("ignore", category=DeprecationWarning)

#warnings.simplefilter('always')
warnings.simplefilter('default')
np.seterr(all='raise')

MESH_OPT_CARDS = [
    'GRIDG', 'CGEN', 'SPCG', 'FEEDGE', 'FEFACE', 'ADAPT',  # 'EQUIV',
    'PVAL', 'GMCURV', 'GMSURF',
]
FREQS = FREQ1 | FREQ2 | FREQ3 | FREQ4 | FREQ5


class MeshOptimizationError(RuntimeError):
    pass


@contextmanager
def suppress_prints(
        enabled: bool=True,
        warn_path: Optional[PathLike]=None) -> Iterator[None]:
    """
    Context manager that suppresses ``builtins.print`` calls targeting stdout.

    Does not redirect ``sys.stdout``, so logger output (e.g., ``cpylog``
    WARNING/ERROR messages) and tracebacks are unaffected. Calls with an
    explicit non-stdout ``file`` argument are passed through unchanged.

    Parameters
    ----------
    enabled : bool; default=True
        When False, this context manager is a no-op.
    warn_path : PathLike | None; default=None
        Optional file path. When provided, each suppressed ``print(...)``
        call writes a warning with the caller's ``file:line`` and message.

    """
    if not enabled:
        yield
        return

    orig_print = builtins.print
    warn_file = open(warn_path, 'w', encoding='utf-8') if warn_path is not None else None

    def _quiet_print(*args: Any, sep: str=' ', end: str='\n',
                     file: Any=None, flush: bool=False) -> None:
        if file is not None and file is not sys.stdout:
            orig_print(*args, sep=sep, end=end, file=file, flush=flush)
            return
        if warn_file is not None:
            frame = sys._getframe(1)
            filename = frame.f_code.co_filename
            lineno = frame.f_lineno
            msg = sep.join(str(arg) for arg in args)
            warn_file.write(f'WARNING: {filename}:{lineno}: print({msg!r})\n')
            if flush:
                warn_file.flush()

    builtins.print = _quiet_print
    try:
        yield
    finally:
        builtins.print = orig_print
        if warn_file is not None:
            warn_file.close()


def _remove_file(filename: PathLike, log: Optional[SimpleLogger]=None) -> None:
    """Removes a file if it exists, ignoring deletion errors."""
    if not filename or not os.path.exists(filename):
        return
    try:
        os.remove(filename)
    except OSError:  # pragma: no cover
        if log is not None:
            log.warning(f'cannot remove {filename} due to a permissions error')


def run_lots_of_files(filenames: list[str], folder: str='',
                      debug: bool=False,
                      xref: bool=True,
                      check: bool=True,
                      hdf5: bool=True,
                      punch: bool=False,
                      nastran: str='',
                      encoding: Optional[str]=None,
                      size: int | list[int] | None=None,
                      post: int | list[int] | None=None,
                      is_lax_parser: list[bool] | None=None,
                      is_double: bool | list[bool] | None=None,
                      sum_load: bool=True,
                      run_mass: bool=True,
                      run_mcid: bool=True,
                      run_export_caero: bool=True,
                      run_skin_solids: bool=True,
                      allow_similar_eid: bool=True,
                      sort_cards: bool=True,
                      allow_tabs: bool=True,
                      dev: bool=True,
                      crash_cards: Optional[list[str]]=None,
                      run_pickle: bool=True, quiet: bool=False,
                      cleanup: bool=True) -> list[str]:
    """
    Runs multiple BDFs

    Parameters
    ----------
    folder : str
        the folder where the bdf_filename is
    filenames : list[str]
        the bdf files to analyze
    debug : bool, optional
        run with debug logging (default=False)
    xref : bool / str / list[bool/str], optional
        True : cross reference the model
        False  : don't cross reference the model
        'safe' : do safe cross referencing
    check : bool / list[bool], optional
        validate cards for things like mass, area, etc. (default=True)
    punch : bool / list[bool], optional
        this is a PUNCH file (no executive/case control decks; default=False)
    size : int / list[int], optional
        The field width of the model (8/16)
    is_double : bool / list[bool], optional
        Is this a double precision model?
            True : size = 16
            False : size = {8, 16}
    nastran : str, optional
        the path to nastran (default=''; no analysis)
    post : int / list[int], optional
        the PARAM,POST,value to run
    sum_load : bool; default=True
        should the loads be summed
    run_mass : bool; default=True
        should the mass be summed
    dev : bool; default=True
        True : crashes if an Exception occurs
        False : doesn't crash; useful for running many tests
    allow_similar_eid : bool; default=False
        overwrites a duplicate element???
    crash_cards : list[str, str, ...]
        list of cards that are invalid and automatically crash the run
    run_mcid : bool; default=True
        verify you can calculate the material coordinate systems on each ply
    run_export_caero : bool; default=True
        expert CAEROs into a separate mesh (no effect if there is no aero model)
    run_skin_solids : bool; default=True
        finds the exposed area of a solid model; no effect for shell/bar models
    run_pickle : bool; default=True
        tests pickling
    write_hdf5 : bool; default=True
        test saving and loading a pyNastran HDF5
    is_lax_parser : bool; default=False
        allows floats of 1 vs. 1.0

    Usage
    -----
    All control lists must be the same length.
    You can run xref=True and xref=False with:

    .. python ::

        run_lots_of_files(filenames, xref=[True, False]) # valid

    """
    filenames = list(set(filenames))
    filenames.sort()

    if size is None:
        sizes = [8]
    elif isinstance(size, integer_types):
        sizes = [size]
    else:
        sizes = size

    if is_double is None:
        is_doubles = [False]
    elif isinstance(is_double, bool):
        is_doubles = [is_double]
    else:
        is_doubles = is_double

    if is_lax_parser is None:
        is_lax_parser = [False]
    else:
        assert isinstance(is_lax_parser, list), is_lax_parser

    if post is None:
        posts = [-1]
    elif isinstance(post, integer_types):
        posts = [post]
    else:
        posts = post

    size_doubles_post = []
    #print('posts=%s' % posts)
    for sizei, is_doublei, posti, is_lax_parseri in zip(sizes, is_doubles, posts, is_lax_parser):
        size_doubles_post.append((sizei, is_doublei, posti, is_lax_parseri))

    #debug = True
    filenames2 = []
    diff_cards: list[str] = []
    for filename in filenames:
        if (filename.endswith(('.bdf', '.dat', '.nas')) and
                'pyNastran_crash' not in filename and
                'skin_file' not in filename):
            filenames2.append(filename)
    nfiles = len(filenames2)

    failed_files = []
    npass = 1
    nfailed = 1
    log_debug = None if quiet and debug is False else debug
    log = get_logger(None, log_debug, encoding='utf-8')
    with WarningRedirector(log) as unused_warn:
        for ifile, filename in enumerate(filenames2):
            abs_filename = os.path.abspath(os.path.join(folder, filename))
            if folder != '':
                print(f'filename = {abs_filename}')
            is_passed = False
            try:
                for sizei, is_doublei, posti, is_lax_parseri in size_doubles_post:
                    fem1, fem2, diff_cards2 = run_bdf(
                        folder, filename, debug=debug,
                        xref=xref, check=check, punch=punch,
                        encoding=encoding,
                        is_folder=True, dynamic_vars={},
                        nastran=nastran, size=sizei, is_double=is_doublei,
                        nerrors=0,
                        post=posti,
                        is_lax_parser=is_lax_parseri,
                        sum_load=sum_load, run_mass=run_mass, run_mcid=run_mcid,
                        run_extract_bodies=False,
                        run_export_caero=run_export_caero,
                        run_skin_solids=run_skin_solids,
                        allow_similar_eid=allow_similar_eid,
                        sort_cards=sort_cards,
                        allow_tabs=allow_tabs,

                        dev=dev,
                        crash_cards=crash_cards,
                        limit_mesh_opt=True,
                        run_pickle=run_pickle,
                        write_hdf5=hdf5, quiet=quiet, log=log,
                        cleanup=cleanup)
                    del fem1
                    del fem2
                    if diff_cards2:
                        diff_cards += diff_cards2
                is_passed = True
            except KeyboardInterrupt:
                sys.exit('KeyboardInterrupt...sys.exit()')
            except DisabledCardError:
                # if dev:
                #     pass
                raise
            # except IOError:
            #     pass
            # except RuntimeError:  # only temporarily uncomment this when running lots of tests
            #     pass
            # except SyntaxError:  # only temporarily uncomment this when running lots of tests
            #     pass
            #
            # except AttributeError:  # only temporarily uncomment this when running lots of tests
            #     pass
            # except KeyError:  # only temporarily uncomment this when running lots of tests
            #     pass
            # except AssertionError:  # only temporarily uncomment this when running lots of tests
            #     pass
            # except IndexError:  # only temporarily uncomment this when running lots of tests
            #     pass
            # except ValueError:  # only temporarily uncomment this when running lots of tests
            #     pass
            except (ReplicationError, MeshOptimizationError) as e:
                if not dev:
                    raise
            except SystemExit:
                sys.exit('sys.exit...')
            except Exception:
                traceback.print_exc(file=sys.stdout)
                #raise
            print('-' * 80)

            if is_passed:
                sys.stderr.write(f'{npass:d}  {abs_filename}')
                npass += 1
            else:
                sys.stderr.write(f'*{nfailed:d} {abs_filename}')
                nfailed += 1
                failed_files.append(abs_filename)
            if ifile % 500 == 0:
                sys.stderr.write(f'\n{npass:d}/{nfiles:d}; nfailed={nfailed:d}')
            sys.stderr.write('\n')

    print('*' * 80)
    try:
        print("diff_cards1 = %s" % list(set(diff_cards)))
    except TypeError:
        print(f'diff_cards2 = {diff_cards}')
    return failed_files


def test_bdf(bdf_filename: PathLike, **kwargs: Any) -> None:
    run_bdf('.', bdf_filename, **kwargs)


def run_bdf(folder: str, bdf_filename: PathLike,
            debug: bool=False, xref: bool=True, check: bool=True,
            punch: bool=False,
            mesh_form: str='separate', is_folder: bool=False,
            print_stats: bool=False,
            encoding: Optional[str]=None,
            size: int=8, is_double: bool=False,
            allow_tabs: bool=True,
            write_hdf5: bool=False,
            write_obj: bool=False,
            is_lax_parser: bool=False,
            allow_duplicates: bool=False,
            allow_similar_eid: bool=True,
            skip_cards: Optional[list[str]]=None,
            remove_cards: Optional[list[str]]=None,
            skip_aero_zero_check: bool=False,
            is_csv: bool=False,
            sort_cards: bool=True,
            stop: bool=False, nastran: str='', post: int=-1,
            dynamic_vars: Optional[dict[str, int | float | str | None]]=None,
            quiet: bool=False, dumplines: bool=False, dictsort: bool=False,
            limit_mesh_opt: bool=False,
            sum_load: bool=True,
            run_mass: bool=True,
            run_dependent_checks: bool=True,
            run_eid_checks: bool=True,
            run_mcid: bool=True,
            run_extract_bodies: bool=False,
            run_skin_solids: bool=True,
            run_mass_breakdown: bool=True,
            run_export_caero: bool=True,
            save_file_structure: bool=False,
            nerrors: int=0, dev: bool=False,
            nocomments: bool=False,
            crash_cards: Optional[list[str]]=None,
            safe_xref: bool=False, run_pickle: bool=False,
            version: Optional[str]=None,
            validate_case_control: bool=True,
            stop_on_failure: bool=True,
            log: Optional[SimpleLogger]=None,
            name: str='',
            cleanup: bool=True,
            print_warn_path: Optional[PathLike]=None) -> tuple[BDF, Optional[BDF], Optional[list[str]]]:
    """
    Runs a single BDF

    Parameters
    ----------
    folder : str
        the folder where the bdf_filename is
    bdf_filename : str
        the bdf file to analyze
    debug : bool / None, default=False
        True : run with debug logging
        False : run with info logging
        None : run with warning logging
    xref : bool / str, optional
        True : cross reference the model
        False  : don't cross reference the model
        'safe' : do safe cross referencing
    check : bool, optional
        validate cards for things like mass, area, etc.
    punch : bool, optional
        this is a PUNCH file (no executive/case control decks)
    mesh_form : str, optional, {'combined', 'separate'}
        'combined' : interspersed=True
        'separate' : interspersed=False
    is_folder : bool, optional
        attach the test path and the folder to the bdf_filename
    print_stats : bool, optional
        get a nicely formatted message of all the cards in the model
    sum_load : bool; default=True
        Sum the static loads (doesn't work for frequency-based loads)
    run_mass : bool; default=True
        Sum the mass
    size : int, optional, {8, 16}
        The field width of the model
    is_double : bool, optional
        Is this a double precision model?
            True : size = 16
            False : size = {8, 16}
    stop : bool; default=False
        stop reading the first BDF
    nastran : str, optional
        the path to nastran (default=''; no analysis)
    post : int, optional
        the PARAM,POST,value to run
    dynamic vars : dict[str]=int / float / str / None
        support OpenMDAO syntax  %myvar; max variable length=7
    quiet : bool; default=False
        suppresses print messages
    dumplines: bool; default=False
        writes pyNastran_dump.bdf
    dictsort : bool; default=False
        writes pyNastran_dict.bdf
    run_extract_bodies : bool; default=False
        isolate the fem bodies; typically 1 body; code is still buggy
    dev : bool; default=False
        True : crashes if an Exception occurs
        False : doesn't crash; useful for running many tests
    run_pickle : bool; default=True
        tests pickling
    run_dependent_checks : bool; default=True
        checks:
         - rigid elements aren't crazy (e.g., weight=0)
         - sets (S-set, M-set, R-set)
    run_mcid : bool; default=True
        verify you can calculate the material coordinate systems on each ply
    run_export_caero : bool; default=True
        expert CAEROs into a separate mesh (no effect if there is no aero model)
    run_skin_solids : bool; default=True
        finds the exposed area of a solid model; no effect for shell/bar models
    run_eid_checks : bool; default=True
        lots of get area/mass/etc. checks for every card
    save_file_structure : bool; default=False
        save the ifile parameter on the cards; better error messages
        and you can write to INCLUDE files
    is_lax_parser : bool; default=False
        allows floats of 1 vs. 1.0
    allow_duplicates : bool; default=False
        pyNastran treats CBAR/CQUAD4/CTETRA, CONM2s, and RBEs as 3 bags
        Nastran   treats CBAR, CQUAD4, CTETRA, CONM2s, RBEs as 5 bags
        FEMAP     treats CBAR/CQUAD4/CTETRA/CONM2s/RBEs as 1 bag
        True:  pyNastran mode; element ids must be unique in each bag
        False: FEMAP mode; element ids must be unique regardless of bag
    allow_similar_eid : bool; default=False
        overwrites a duplicate element???
    allow_tabs : bool; default=True
        tabs can break other parsers and they can be difficult to find
    sort_cards : bool; default=True
        sort the cards; can be useful to not sort because
        1) it's faster, 2) simpler to compare two decks
    allow_tabs : bool; default=True
        False lets you clean up nastran models
    is_csv : bool; default=False
        hack to write the bdf as a CSV
    crash_cards: list[str]; default=None
        crash on cards to find specific cards
    skip_cards: list[str]; default=None
        don't read specific cards
    stop_on_failure : bool; default=True
        stops if an error is encountered (True=single test, False=many tests)
    cleanup : bool; default=True
        removes temporary output files created during the run (True for
        programmatic/test calls; False by default when invoked via CLI)

    """
    if not quiet:
        print('debug = %s' % debug)
    if dynamic_vars is None:
        dynamic_vars = {}
    if crash_cards is None:
        crash_cards = []

    bdf_model = bdf_filename
    if not quiet:
        print(f'bdf_model = {bdf_model}')
    if is_folder:
        bdf_model = os.path.join(TEST_PATH, folder, bdf_filename)

    model, ext = os.path.splitext(bdf_model)
    out_model = f'{model}.test_bdf{ext}'

    fem1, fem2, diff_cards = run_and_compare_fems(
        bdf_model, out_model, debug=debug, xref=xref, check=check,
        punch=punch, mesh_form=mesh_form,
        print_stats=print_stats, encoding=encoding,
        sum_load=sum_load, size=size, is_double=is_double,
        is_lax_parser=is_lax_parser,
        allow_similar_eid=allow_similar_eid,
        skip_cards=skip_cards,
        remove_cards=remove_cards,
        skip_aero_zero_check=skip_aero_zero_check,
        is_csv=is_csv,
        sort_cards=sort_cards,
        allow_tabs=allow_tabs,
        allow_duplicates=allow_duplicates,
        stop=stop, nastran=nastran, post=post,
        write_hdf5=write_hdf5, write_obj=write_obj,
        dynamic_vars=dynamic_vars,
        quiet=quiet, dumplines=dumplines, dictsort=dictsort,
        nerrors=nerrors, dev=dev,
        crash_cards=crash_cards,
        safe_xref=safe_xref,
        version=version,
        limit_mesh_opt=limit_mesh_opt,
        run_extract_bodies=run_extract_bodies,
        run_skin_solids=run_skin_solids,
        run_mass_breakdown=run_mass_breakdown,
        run_export_caero=run_export_caero,
        run_mass=run_mass,
        run_dependent_checks=run_dependent_checks,
        run_eid_checks=run_eid_checks, run_mcid=run_mcid,
        nocomments=nocomments,
        save_file_structure=save_file_structure,
        run_pickle=run_pickle,
        validate_case_control=validate_case_control,
        stop_on_failure=stop_on_failure,
        log=log,
        name=name,
        cleanup=cleanup,
        print_warn_path=print_warn_path,
    )
    return fem1, fem2, diff_cards


def run_and_compare_fems(
        bdf_model: str,
        out_model: str,
        debug: bool=False,
        xref: bool=True,
        check: bool=True,
        punch: bool=False,
        mesh_form: str='combined',
        print_stats: bool=False,
        encoding: Optional[str]=None,
        sum_load: bool=True,
        size: int=8,
        is_double: bool=False,
        save_file_structure: bool=False,
        is_lax_parser: bool=False,
        allow_tabs: bool=True,
        allow_duplicates: bool=False,
        allow_similar_eid: bool=True,
        skip_cards: Optional[list[str]] = None,
        remove_cards: Optional[list[str]] = None,
        skip_aero_zero_check: bool=False,
        is_csv: bool=False,
        sort_cards: bool=True,
        stop: bool=False,
        nastran: str='',
        post: int=-1,
        write_hdf5: bool=False,
        write_obj: bool=False,
        dynamic_vars: Optional[dict[str, int | float | str | None]]=None,
        quiet: bool=False,
        dumplines: bool=False,
        dictsort: bool=False,
        nerrors: int=0,
        dev: bool=False,
        crash_cards: Optional[list[str]]=None,
        version: Optional[str]=None,
        limit_mesh_opt: bool=False,
        safe_xref: bool=True,
        run_extract_bodies: bool=False,
        run_skin_solids: bool=True,
        run_mass_breakdown: bool=True,
        run_export_caero: bool=True,
        run_mass: bool=True,
        run_dependent_checks: bool=True,
        run_eid_checks: bool=True,
        run_mcid: bool=True,
        nocomments: bool=False,
        run_pickle: bool=False,
        validate_case_control: bool=True,
        stop_on_failure: bool=True,
        log: Optional[SimpleLogger]=None,
        name: str='',
        cleanup: bool=True,
        print_warn_path: Optional[PathLike]=None) -> tuple[BDF, Optional[BDF], Optional[list[str]]]:
    """runs two fem models and compares them"""
    assert os.path.exists(bdf_model), f'{bdf_model!r} doesnt exist\n%s' % print_bad_path(bdf_model)
    if quiet and log is None and debug is False:
        debug = None
    fem1 = BDF(debug=debug, log=log)
    fem1.allow_tabs = allow_tabs
    if quiet:
        fem1._warn_on_equivalent_duplicate = False
        fem1._warn_on_reject_cards = False
    # fem1.log.warning(f'allow_similar_eid={allow_similar_eid}')
    if not allow_similar_eid:
        fem1.allow_duplicate_element_rbe_mass = allow_similar_eid
        fem1._make_card_parser()

    read_cards = []
    if read_cards and skip_cards:  # pragma: no cover
        msg = f'read_cards={read_cards} skip_cards={skip_cards} cannot be used at the same time'
        raise NotImplementedError(msg)
    if skip_cards:
        fem1.disable_cards(skip_cards)
    elif read_cards:  # pragma: no cover
        fem1.enable_cards(read_cards)

    #fem1.force_echo_off = False
    log = fem1.log
    if is_lax_parser:
        fem1.log.warning('using lax card parser')
        fem1.is_strict_card_parser = False
    if allow_duplicates:
        duplicate_cards = {'GRID', 'CONM2'}
        fem1.set_allow_duplicates(duplicate_cards)

    #fem1.use_new_deck_parser = True
    if version:
        map_version(fem1, version)
    fem1.dumplines = dumplines

    fem1.set_error_storage(nparse_errors=nerrors, stop_on_parsing_error=True,
                           nxref_errors=nerrors, stop_on_xref_error=True)
    if dynamic_vars:
        fem1.set_dynamic_syntax(dynamic_vars)

    if not quiet:
        fem1.log.info('starting fem1 (read/write)')
    sys.stdout.flush()
    fem2 = None
    diff_cards = []

    if stop:
        # Disable all these extra checks because saying
        #   "stop after inital read/write" implies we won't run these things
        # In practice, we're just inclizip'ing the deck.
        run_extract_bodies = False
        run_skin_solids = False
        run_mass_breakdown = False
        run_export_caero = False
        run_dependent_checks = False
        run_eid_checks = False
        run_mcid = False
        skip_aero_zero_check = True
        write_hdf5 = False
        run_pickle = False

    #nastran_cmd = 'nastran scr=yes bat=no old=no news=no '
    nastran_cmd = ''
    with suppress_prints(enabled=quiet, warn_path=print_warn_path):
        try:
            #try:
            fem1.log.info('running fem1 (read/write)')
            fem1 = run_fem1(
                fem1, bdf_model, out_model, mesh_form, xref, punch, sum_load,
                size, is_double,
                run_extract_bodies=run_extract_bodies,
                run_skin_solids=run_skin_solids,
                run_mass_breakdown=run_mass_breakdown,
                run_export_caero=run_export_caero,
                run_dependent_checks=run_dependent_checks,
                run_eid_checks=run_eid_checks, run_mcid=run_mcid,
                remove_cards=remove_cards,
                skip_aero_zero_check=skip_aero_zero_check,
                save_file_structure=save_file_structure,
                nocomments=nocomments,
                write_hdf5=write_hdf5, write_obj=write_obj,
                encoding=encoding, crash_cards=crash_cards, safe_xref=safe_xref,
                is_csv=is_csv,
                sort_cards=sort_cards,
                limit_mesh_opt=limit_mesh_opt,
                run_pickle=run_pickle, stop=stop, name=name,
                cleanup=cleanup)

            if stop:
                if not quiet:
                    print('card_count:')
                    print('-----------')
                    for card_name, card_count in sorted(fem1.card_count.items()):
                        print(f'key={card_name:<8s} value={card_count}')
                return fem1, None, None

            ierror = 0
            fem1.log.info('running fem2')
            fem2 = run_fem2(
                bdf_model, out_model, xref, punch,
                sum_load, size, is_double, mesh_form,
                safe_xref=safe_xref,
                encoding=encoding, debug=debug, quiet=quiet,
                ierror=ierror, nerrors=nerrors,
                stop_on_failure=stop_on_failure,
                validate_case_control=validate_case_control, log=log)

            diff_cards = compare(fem1, fem2, xref=xref,
                                 run_mass=run_mass, check=check,
                                 print_stats=print_stats, quiet=quiet)
            log.debug('test_get_cards_by_card_types')
            test_get_cards_by_card_types(fem2)

            fem2.update_model_by_desvars(xref)

            run_nastran(bdf_model, nastran_cmd, post, size, is_double,
                        log=log, debug=debug)

        except KeyboardInterrupt:
            sys.exit('KeyboardInterrupt...sys.exit()')
        except IOError:  # only temporarily uncomment this when running lots of tests
            if not dev:
                raise
        except CardParseSyntaxError:  # only temporarily uncomment this when running lots of tests
            if not dev:
                raise
            print('failed test because CardParseSyntaxError...ignoring')
        except UnsupportedCard:
            if not dev:
                raise
            print('failed test because UnsupportedCard /...ignoring')
        except MissingDeckSections:
            if not dev:
                raise
            print('failed test because MissingDeckSections...ignoring')
        except DuplicateIDsError as error:
            # only temporarily uncomment this when running lots of tests
            if not dev:
                raise
            #elif is_mesh_opt:
                #print('failed test because mesh adaption (GRIDG,CGEN,SPCG)...ignoring')
                #print(error)
            else:
                print('failed test because DuplicateIDsError...ignoring')
        except MeshOptimizationError:
            print('failed test because mesh adaption (GRIDG,CGEN,SPCG)...ignoring')
        except DisabledCardError as error:
            if not dev:
                raise
        except EnvironmentVariableError:
            if not dev:
                raise
        #except RuntimeError as error:
            # only temporarily uncomment this when running lots of tests
            #if not dev:
                #raise
            #elif is_mesh_opt:
                #print('failed test because mesh adaption (GRIDG,CGEN,SPCG)...ignoring')
                #print(error)
            #else:
                #raise
        #except AttributeError:  # only temporarily uncomment this when running lots of tests
            #pass
        #except SyntaxError as error:
            # only temporarily uncomment this when running lots of tests
            #if not dev:
                #raise
            #elif is_mesh_opt:
                #print('failed test because mesh adaption (GRIDG,CGEN,SPCG)...ignoring')
                #print(e)
            #else:
                #raise
        #except KeyError as error:  # only temporarily uncomment this when running lots of tests
            #if not dev:
                #raise
            #elif is_mesh_opt:
                #print('failed test because mesh adaption (GRIDG,CGEN,SPCG)...ignoring')
                #print(error)
            #else:
                #raise
        #except AssertionError:  # only temporarily uncomment this when running lots of tests
            #pass
        except SystemExit:
            sys.exit('sys.exit...')
        except Exception:
            #exc_type, exc_value, exc_traceback = sys.exc_info()
            #print "\n"
            traceback.print_exc(file=sys.stdout)
            #print msg
            print("-" * 80)
            raise
        finally:
            if cleanup:
                _remove_file(out_model, log)
                if dumplines:
                    _remove_file('pyNastran_dump.bdf', log)
                if dictsort:
                    _remove_file('pyNastran_dict.bdf', log)

    if not quiet:
        print("-" * 80)
    return fem1, fem2, diff_cards


def run_nastran(bdf_model: str, nastran: str, post: int=-1,
                size: int=8, is_double: bool=False,
                log: Optional[SimpleLogger]=None,
                debug: bool | None=False) -> None:
    """
    Verifies that a valid bdf was written by running nastran and parsing
    the OP2.  Many cards do not support double precision and since there
    is no list, a test is necessary.

    """
    if nastran:
        from pyNastran.op2.op2 import read_op2
        dirname = os.path.dirname(bdf_model)
        basename = os.path.basename(bdf_model).split('.')[0]

        f04_model = os.path.join(dirname, f'out_{basename}.f04')
        f06_model = os.path.join(dirname, f'out_{basename}.f06')
        op2_model = os.path.join(dirname, f'out_{basename}.f06')
        log_model = os.path.join(dirname, f'out_{basename}.log')
        xdb_model = os.path.join(dirname, f'out_{basename}.xdb')
        pch_model = os.path.join(dirname, f'out_{basename}.pch')
        asm_model = os.path.join(dirname, f'out_{basename}.asm')
        master_model = os.path.join(dirname, f'out_{basename}.master')
        # op2_model = os.path.join(dirname, 'out_%s.op2' % basename)

        # cwd = os.getcwd()
        cwd = dirname
        bdf_model2 = os.path.join(cwd, f'out_{basename}.bdf')
        op2_model2 = os.path.join(cwd, f'out_{basename}.op2')
        # f06_model2 = os.path.join(cwd, 'out_%s.f06' % basename)
        print(bdf_model2)
        # if os.path.exists(bdf_model2):
        #     os.remove(bdf_model2)

        # make sure we're writing an OP2
        bdf = read_bdf(bdf_model, log=log, debug=debug)
        if 'POST' in bdf.params:
            param_post = bdf.params['POST']
            #print('post = %s' % post)
            param_post.update_values(value1=post)
            #print('post = %s' % post)
        else:
            card = ['PARAM', 'POST', post]
            bdf.add_card(card, 'PARAM', is_list=True)
        bdf.write_bdf(bdf_model2, size=size, is_double=is_double)

        #os.rename(outModel, outModel2)
        if not os.path.exists(f06_model):
            os.system(nastran + bdf_model2)
        for fnamei in [f04_model, log_model, xdb_model, pch_model, asm_model, master_model]:
            if os.path.exists(fnamei):
                os.remove(fnamei)
        if not os.path.exists(op2_model):
            raise RuntimeError('%s failed' % op2_model)
        op2 = read_op2(op2_model2, log=log, debug=debug)
        print(op2.get_op2_stats())


def clean_comments(model: BDF) -> None:
    card_dict_groups, list_attrs, scalar_attrs, special_cards = get_stats_groups()
    for group in card_dict_groups:
        obj_dict = getattr(model, group)
        for key, obj in obj_dict.items():
            if hasattr(obj, '_comment'):
                del obj._comment
    for group in list_attrs:
        obj_list = getattr(model, group)
        for obj in obj_list:
            if hasattr(obj, '_comment'):
                del obj._comment

    for group in scalar_attrs:
        obj = getattr(model, group)
        if obj is None:
            continue
        if hasattr(obj, '_comment'):
            del obj._comment

    for group in special_cards:
        obj = getattr(model, group)
        if obj is None:
            continue
        elif isinstance(obj, dict):
            obj_dict = obj
            for key, obj in obj_dict.items():
                if isinstance(obj, list):
                    # spcadds
                    obj_list = obj
                    for obj in obj_list:
                        if hasattr(obj, '_comment'):
                            del obj._comment
                else:
                    # spcs
                    if hasattr(obj, '_comment'):
                        del obj._comment


        elif isinstance(obj, list):
            obj_list = obj
            for obj in obj_list:
                if hasattr(obj, '_comment'):
                    del obj._comment
            # obj = getattr(model, group)
            # if obj is None:
            #     continue
            # if hasattr(obj, '_comment'):
            #     del obj._comment
        else:
            raise NotImplementedError((group, type(obj)))

def _remove_cards(model: BDF, remove_cards: list[str]) -> None:
    """removes the rejected cards in ``remove_cards`` so they aren't written"""
    #print('reject_cards', model.reject_cards)
    #print('reject_lines', model.reject_lines)
    reject_lines2 = []
    log = model.log
    _removed_cards = set([])
    for lines in model.reject_lines:
        assert isinstance(lines, list), type(lines)
        # log.info(f'lines = {lines}')
        for line in lines:
            line = line.split('$')[0].strip()
            if len(line) == 0:
                continue
            break
        else:
            log.info(f'dont remove line0={lines[0]}')
            assert '\x00' not in lines[0], lines
            reject_lines2.extend(lines)
            continue
        # split by nastran rules
        card_name = line.split(',')[0].strip().split(' ')[0].strip('*').upper()
        if card_name in remove_cards:
            if card_name not in _removed_cards:
                _removed_cards.add(card_name)
                log.info(f'removing {card_name!r}')
        else:
            # log.info(f'dont remove {card_name!r}')
            reject_lines2.extend(lines)
    model.reject_lines = reject_lines2


def run_fem1(fem1: BDF, bdf_filename: str, out_model: str, mesh_form: str,
             xref: bool, punch: bool, sum_load: bool,
             size: int, is_double: bool,
             remove_cards: list[str] | None = None,
             run_extract_bodies: bool=False,
             run_skin_solids: bool=True,
             run_mass_breakdown: bool=True,
             run_export_caero: bool=True,
             run_dependent_checks: bool=True,
             run_eid_checks: bool=True, run_mcid: bool=True,
             save_file_structure: bool=False,
             nocomments: bool=False,
             write_hdf5: bool=False, write_obj: bool=False,
             encoding: Optional[str]=None,
             crash_cards: Optional[list[str]]=None,
             limit_mesh_opt: bool=False,
             skip_aero_zero_check: bool=False,
             is_csv: bool=False,
             sort_cards: bool=True,
             safe_xref: bool=True, run_pickle: bool=False, stop: bool=False,
             name: str='', cleanup: bool=True) -> BDF:
    """
    Reads/writes the BDF

    Parameters
    ----------
    fem1 : BDF()
        The BDF object
    bdf_filename : str
        The root path of the bdf filename
    out_model : str
        The path to the output bdf
    mesh_form : str {combined, separate}
        'combined' : interspersed=True
        'separate' : interspersed=False
    xref : bool
        The xref mode
    punch : bool
        punch flag
    sum_load : bool
        static load sum flag
    size : int, {8, 16}
        size flag
    is_double : bool
        double flag
    safe_xref : bool; default=False
        ???
    run_extract_bodies : bool; default=False
        isolate the fem bodies; typically 1 body; code is still buggy
    run_eid_checks: bool; default=True
        runs lots of element checks
    run_mcid: bool; default=True
        export the material coordinate systems
    encoding : str; default=None
        the file encoding
    crash_cards : ???
        ???
    sort_cards : bool; default=True
        sort the cards; can be useful to not sort because
        1) it's faster, 2) simpler to compare two decks
    is_csv : bool; default=False
        hack to write the bdf as a CSV
    run_pickle: bool; default=True
        export model.obj and reload it to test pickle
    run_export_caero : bool; default=True
        expert CAEROs into a separate mesh (no effect if there is no aero model)
    run_skin_solids : bool; default=True
        finds the exposed area of a solid model; no effect for shell/bar models
    save_file_structure : bool; default=False
        save the ifile parameter on the cards; better error messages
        and you can write to INCLUDE files
    run_dependent_checks : bool; default=True
        checks:
         - rigid elements aren't crazy (e.g., weight=0)
         - sets (S-set, M-set, R-set)
    stop : bool; default=True
        stops after initial read
    skip_aero_zero_check : bool; default=False
        if True, verifies that W2GJ, WKK, etc. are not empty
        an empty WKK will result in no aero load
        an empty W2GJ is also likely a bug

    """
    log = fem1.log
    if crash_cards is None:
        crash_cards = []
    if remove_cards is None:
        remove_cards = []
    check_path(bdf_filename, 'bdf_filename')
    if isinstance(out_model, PurePath):
        out_model = str(out_model)
    if isinstance(bdf_filename, PurePath):
        bdf_filename = str(bdf_filename)
    dirname = os.path.dirname(out_model)
    base, ext = os.path.splitext(out_model)
    include_error_filename = os.path.join(dirname, 'pyNastran_include_error.bdf')
    temp_files: list[str] = []
    try:
        if '.pch' in bdf_filename:
            fem1.read_bdf(bdf_filename, xref=False, punch=True, encoding=encoding,
                          save_file_structure=save_file_structure)
            #_remove_cards(fem1, remove_cards)
        else:
            fem1.read_bdf(bdf_filename, xref=False, punch=punch, encoding=encoding,
                          save_file_structure=save_file_structure)
            _remove_cards(fem1, remove_cards)
            if nocomments:
                clean_comments(fem1)

            if os.path.exists(include_error_filename):
                os.remove(include_error_filename)

            if write_obj:
                obj_filename = base + f'{name}.obj'
                temp_files.append(obj_filename)
                fem1.save(obj_filename)

            for card in crash_cards:
                if card in fem1.card_count:
                    raise DisabledCardError(f'card={card!r} has been disabled')
            #fem1.geom_check(geom_check=True, xref=False)

            if not stop and run_export_caero and len(fem1.caeros):
                caero_bdf_filename = base + f'{name}.caero.bdf'
                temp_files.append(caero_bdf_filename)
                export_caero_mesh(fem1, caero_bdf_filename,
                                  is_aerobox_model=True,
                                  pid_method='caero', write_panel_xyz=True,
                                  skip_zero_check=skip_aero_zero_check,
                                  log=fem1.log, debug=fem1.debug)

            if not stop and not xref and run_skin_solids:
                log.info('fem1-write_skin_solid_faces')
                skin_filename = f'{base}{name}.skin_file.bdf' if cleanup else 'skin_file.bdf'
                try:
                    write_skin_solid_faces(fem1, skin_filename, size=16, is_double=False,
                                           log=fem1.log)
                    if os.path.exists(skin_filename):
                        read_bdf(skin_filename, log=fem1.log)
                finally:
                    _remove_file(skin_filename, log)

            if limit_mesh_opt:
                limit_mesh_optimization(fem1)

            if xref:
                if run_extract_bodies:
                    log.info('fem1-run_extract_bodies')
                    extract_bodies(fem1)

                # 1. testing that these methods word without xref
                # fem1._get_rigid()
                # get_dependent_nid_to_components(fem1)
                # fem1._get_maps(eids=None, map_names=None,
                #                consider_0d=True, consider_0d_rigid=True,
                #                consider_1d=True, consider_2d=True, consider_3d=True)
                # get_dependent_nid_to_components(fem1)

                #fem1.uncross_reference()
                if safe_xref:
                    log.debug('fem1.safe_cross_reference()')
                    fem1.safe_cross_reference()
                else:
                    log.debug('fem1.cross_reference()')
                    fem1.cross_reference()

                _fem_xref_methods_check(
                    fem1, run_dependent_checks=run_dependent_checks,
                    run_eid_checks=run_eid_checks, run_mcid=run_mcid)

                fem1._xref = True
                # what was this for???
                # if fem1._nastran_format not in ['optistruct', 'mystran']:
                #     log.info(f'fem1.bdf_filename = {fem1.bdf_filename}')
                #     log.info('trying read_bdf from the raw filename')
                #     read_bdf(fem1.bdf_filename, encoding=encoding, xref=False,
                #              debug=fem1.debug, log=fem1.log)
                if safe_xref:
                    fem1.safe_cross_reference()
                elif xref:
                    fem1.cross_reference()

                fem1 = remake_model(bdf_filename, fem1, run_pickle)
                # fem1.geom_check(geom_check=True, xref=True)
                # fem1.uncross_reference()
                # fem1.cross_reference()

                if not stop and run_mass_breakdown:
                    log.info('fem1-run_mass_breakdown')
                    mass_filename = f'{base}{name}.mass_breakdown.csv' if cleanup else 'mass_breakdown.csv'
                    temp_files.append(mass_filename)
                    write_mass_breakdown(fem1, mass_filename)
    except Exception:
        print(f'failed reading {bdf_filename!r}')
        raise
    finally:
        if cleanup:
            for fname in temp_files:
                _remove_file(fname, log)
            _remove_file(include_error_filename, log)

    #out_model = bdf_filename + '_out'
    #if cid is not None and xref:
        #fem1.resolve_grids(cid=cid)

    if write_hdf5:
        hdf5_filename = f'{out_model}{name}.h5'
        try:
            _test_hdf5(fem1, hdf5_filename)
        finally:
            if cleanup:
                _remove_file(hdf5_filename, log)

    args = {
        'size': size,
        'is_double': is_double,
        'is_csv': is_csv,
        'sort_cards': sort_cards,
    }
    if mesh_form is None:
        pass
    elif mesh_form == 'combined':
        fem1.write_bdf(out_model, interspersed=True, **args)
    elif mesh_form == 'separate':
        fem1.write_bdf(out_model, interspersed=False, **args)
    else:
        msg = "mesh_form=%r; allowed_mesh_forms=['combined','separate']" % mesh_form
        raise NotImplementedError(msg)
    #fem1.write_as_ctria3(out_model)

    fem1._get_maps()
    #remove_unused_materials(fem1)
    #remove_unused(fem1)
    #units_to = ['m', 'kg', 's']
    #units_from = ['m', 'kg', 's']
    #convert(fem1, units_to, units=units_from)
    if xref:
        check_for_cd_frame(fem1)
        #for pid, prop in sorted(fem1.properties.items()):
        #    if prop.type == 'PBARL':
        #        #A, I1, I2, I12 = prop.A_I1_I2_I12()
        #        log.debug(f'  pid={pid:d} type={prop.type!r} A={prop.Area():g} '
        #                  f'I1={prop.I1():g} I2={prop.I2():g} I12={prop.I12():g}')

        if len(fem1.elements) == 0 and len(fem1.masses) == 0:
            fem1.log.warning('no elements found')
        elif len(fem1.elements) == 0:
            fem1.get_mass_breakdown(stop_if_no_mass=False)
            fem1.log.warning('no elements with length/area/volume found, but elements with mass were')
        else:
            # len(elements) > 0 or len(masses) > 0
            fem1.get_length_breakdown(stop_if_no_length=False)
            fem1.get_area_breakdown(stop_if_no_area=False)
            fem1.get_volume_breakdown(stop_if_no_volume=False)
            fem1.get_mass_breakdown(stop_if_no_mass=False)
    return fem1


def _get_card_name(card: Any) -> str:
    """Extracts a human-readable name from a card's comment.

    Looks for Femap-style '$ Femap Property/CONM2/... ID : Name' first,
    then falls back to the last non-empty comment line.
    """
    card_type = card.type
    femap_prefixes = (
        f'$ Femap {card_type}',
        f'$ {card_type}',
        '$ Femap Property',
        '$ Femap Element',
        '$ Property',
    )
    fallback = ''
    for line in card.comment.split('\n'):
        line = line.strip()
        if not line or line == '$':
            continue
        for prefix in femap_prefixes:
            if line.startswith(prefix) and ':' in line:
                return line.split(':', 1)[1].strip()
        if line.startswith('$'):
            fallback = line.lstrip('$ ')
    return fallback


def _csv_str(value: str) -> str:
    """quotes a CSV field if it has a comma, quote, or newline (RFC 4180)"""
    if any(char in value for char in ',"\n'):
        value = '"' + value.replace('"', '""') + '"'
    return value


def write_mass_breakdown(model: BDF, mass_filename: PathLike) -> None:
    """Writes a CSV mass breakdown by property and mass element.

    Columns
    -------
    Type : 'Property', 'Mass Element', or 'Total'
    ID : property ID or mass element ID
    Name : extracted from the card's Femap comment (if present)
    Property Type : PSHELL, PCOMP, CONM2, etc.
    MID : material ID (properties only)
    Structural : structural mass (weight units, scale=1.0)
    NSM : non-structural mass (weight units)
    Total : Structural + NSM
    CG_X, CG_Y, CG_Z : center of gravity in basic coordinates
    Ixx..Iyz : moments/products of inertia

    Inertia reference
    -----------------
    Per-component rows: inertia is about that component's own CG.
    Total row: inertia is about the global (all-mass) CG.
    All values use scale=1.0 (weight units, WTMASS not applied).

    When WTMASS != 1.0, an additional total row is written with
    WTMASS applied (mass units). CG is unchanged; inertia is scaled.

    Parameters
    ----------
    model : BDF
        cross-referenced BDF model
    mass_filename : PathLike
        output CSV path
    """
    if len(model.elements) == 0 and len(model.masses) == 0:
        model.log.warning('requested breakdown, but no elements/masses found')
        return
    (pids_to_mass, pids_to_mass_nonstructural,
     eid_type_to_mass, mass_type_to_mass) = get_mass_breakdown(
        model, property_ids=None,
        stop_if_no_mass=True, detailed=True)

    pid_eids = model.get_element_ids_dict_with_pids(
        pids=None, stop_if_no_eids=False,
        msg=' which is required by write_mass_breakdown')

    wtmass = 1.0
    if 'WTMASS' in model.params:
        wtmass = model.params['WTMASS'].values[0]

    header = (
        'Type,ID,Name,Property Type,MID,'
        'Structural,NSM,Total,'
        'CG_X,CG_Y,CG_Z,'
        'Ixx,Iyy,Izz,Ixy,Ixz,Iyz\n'
    )

    with open(mass_filename, 'w') as mass_file:
        mass_file.write(
            '# Mass Breakdown\n'
            '# Mass/weight values use scale=1.0 (WTMASS not applied)\n'
            '# CG is in basic coordinates\n'
            '# Per-component inertia is about that component\'s own CG\n'
            '# Total row inertia is about the global CG\n'
        )
        mass_file.write(header)

        total_structural = 0.0
        total_nsm = 0.0
        for pid in sorted(pids_to_mass):
            structural = pids_to_mass[pid]
            nsm = pids_to_mass_nonstructural.get(pid, 0.0)
            total = structural + nsm
            total_structural += structural
            total_nsm += nsm

            prop = model.properties[pid]
            prop_type = prop.type
            if prop_type in {'PCOMP', 'PCOMPG'}:
                mids = prop.mids
            else:
                try:
                    mid = prop.Mid() if hasattr(prop, 'Mid') else 0
                except TypeError:
                    print(prop)
                    raise
                mids = [mid]
                del mid
            name = _get_card_name(prop)

            eids = pid_eids.get(pid, [])
            if eids and total > 0.0:
                pmass, cg, I = mass_properties(
                    model, element_ids=eids, mass_ids=[],
                    scale=1.0, inertia_reference='cg')
            else:
                cg = np.zeros(3)
                I = np.zeros(6)

            mids_str = _csv_str(','.join(str(mid) for mid in mids))
            mass_file.write(
                f'Property,{pid},{_csv_str(name)},{prop.type},{mids_str},'
                f'{structural},{nsm},{total},'
                f'{cg[0]},{cg[1]},{cg[2]},'
                f'{I[0]},{I[1]},{I[2]},{I[3]},{I[4]},{I[5]}\n')
        for etype, mass in sorted(eid_type_to_mass.items()):
            # TODO: CONROD
            pass

        total_mass_elements = 0.0
        for eid in sorted(model.masses.keys()):
            elem = model.masses[eid]
            mass_val = elem.Mass()
            total_mass_elements += mass_val
            name = _get_card_name(elem)

            if mass_val > 0.0:
                pmass, cg, I = mass_properties(
                    model, element_ids=[], mass_ids=[eid],
                    scale=1.0, inertia_reference='cg')
            else:
                cg = np.zeros(3)
                I = np.zeros(6)

            # Type,ID,Name,Property Type,MID,Structural,NSM,Total
            # mass elements have no MID/NSM; the mass is structural
            mass_file.write(
                f'Mass Element,{eid},{_csv_str(name)},{elem.type},,'
                f'{mass_val},0.0,{mass_val},'
                f'{cg[0]},{cg[1]},{cg[2]},'
                f'{I[0]},{I[1]},{I[2]},{I[3]},{I[4]},{I[5]}\n')

        grand_total = total_structural + total_nsm + total_mass_elements
        total_mass, total_cg, total_I = mass_properties(
            model, scale=1.0, inertia_reference='cg')
        mass_file.write(
            f'Total,,,,,{total_structural},{total_nsm},{grand_total},'
            f'{total_cg[0]},{total_cg[1]},{total_cg[2]},'
            f'{total_I[0]},{total_I[1]},{total_I[2]},'
            f'{total_I[3]},{total_I[4]},{total_I[5]}\n')

        if wtmass != 1.0:
            total_mass_w, total_cg_w, total_I_w = mass_properties(
                model, inertia_reference='cg')
            mass_file.write(
                f'\nWTMASS,{wtmass}\n'
                f'Total (mass units),,,,,{total_structural * wtmass},'
                f'{total_nsm * wtmass},{grand_total * wtmass},'
                f'{total_cg_w[0]},{total_cg_w[1]},{total_cg_w[2]},'
                f'{total_I_w[0]},{total_I_w[1]},{total_I_w[2]},'
                f'{total_I_w[3]},{total_I_w[4]},{total_I_w[5]}\n')

def limit_mesh_optimization(model: BDF) -> None:
    is_mesh_opt = [card_name in model.card_count for card_name in MESH_OPT_CARDS]
    mesh_opt_cards = [card_name for is_mesh_opti, card_name in zip(is_mesh_opt, MESH_OPT_CARDS)
                      if is_mesh_opti]
    _cards = ', '.join(mesh_opt_cards)
    if any(is_mesh_opt):
        raise MeshOptimizationError(f'model contains [{_cards}]; mesh optimization is not supported')


def _test_hdf5(fem1: BDF, hdf5_filename: str) -> None:
    fem1.export_hdf5_filename(hdf5_filename)
    fem1a = BDF(log=fem1.log)
    fem1a.load_hdf5_filename(hdf5_filename)
    fem1a.validate()
    bdf_stream = StringIO()
    fem1a.write_bdf(bdf_stream, encoding=None, size=8,
                    is_double=False, interspersed=False,
                    enddata=None, write_header=True, close=True)  # hdf5
    for key, unused_value in fem1.card_count.items():
        if key in ['ECHOOFF', 'ECHOON']:
            continue
        #if key == 'ENDDATA':
        hdf5_msg = ''
        if key not in fem1a.card_count:
            hdf5_msg += f'key={key!r} was not loaded to hdf5\n'

        if hdf5_msg:
            hdf5_msg += 'expected=%s\nactual=%s' % (
                fem1.card_count, fem1a.card_count)
            fem1a.log.error(hdf5_msg)
            raise RuntimeError(hdf5_msg)
    #sys.exit('hdf5')


def add_comps(nid_to_components: dict[int, str],
              nid: int, comps: str) -> None:
    """appends the components for a node"""
    assert isinstance(comps, str), comps
    if nid not in nid_to_components:
        nid_to_components[nid] = comps
    else:
        nid_to_components[nid] += comps


def get_dof_map(model: BDF,
                subcase_id: int,
                spc_id: int=0,
                mpc_id: int=0,
                suport1_id: int=0,
                stop_on_failure: bool=True) -> dict[str, dict[int, str]]:
    """
    Builds the set -> {nid: components} map for a subcase

    Considers:
      - MPC, RBE1, RBE2, RBE3, RBAR, RBAR1, RROD, RSPLINE (m-set)
      - SPC / SPC1 (s-set)
      - SUPORT / SUPORT1 (r-set)
      - ASET/BSET/CSET/OMIT/QSET (and the *1 versions)
    doesn't consider:
      - GRID PS
      - loads
      - RSSCON

    Parameters
    ----------
    model : BDF
        the cross-referenced model
    subcase_id : int
        the subcase id (used for logging)
    spc_id / mpc_id / suport1_id : int; default=0
        the case control ids (0 = not used)
    stop_on_failure : bool; default=True
        True : raise a RuntimeError at the end of the function if a
               DOF is duplicated within an a/b/c/o/q-set
        False : only log the error

    Returns
    -------
    dof_map : dict[str, dict[int, str]]
        set_type ('m', 's', 'r', 'p', 'a', 'b', 'c', 'o', 'q') -> {nid: components}

    """
    model.log.info(f'subcase={subcase_id}: MPC={mpc_id} SPC={spc_id} SUPORT1={suport1_id}')
    log = model.log
    mpc_dep_nid_to_comp = get_dependent_nid_to_components(
        model, mpc_id=mpc_id)
    spc_nid_to_components = {}
    if spc_id:
        try:
            spcs = model.get_reduced_spcs(spc_id, consider_spcadd=True)
        except KeyError:
            log.error(f'Could not find SPC={spc_id}')
            spcs = []
        for spc in spcs:
            if spc.type == 'SPC1':
                for nid in spc.nodes:
                    add_comps(spc_nid_to_components, nid, spc.components)
            elif spc.type == 'SPC':
                # components: ['123456']
                # nodes: [9]
                assert len(spc.nodes) == len(spc.components), spc.get_stats()
                for nid, comps in zip(spc.nodes, spc.components):
                    add_comps(spc_nid_to_components, nid, comps)

            elif spc.type == 'GMSPC':
                log.warning(f'skipping\n{str(spc)}{spc.get_stats()}')
            else:  # pragma: no cover
                log.error('skipping\n%s' % spc)
                raise RuntimeError(spc.get_stats())

    suport_nid_to_components = {}
    if suport1_id:
        try:
            suport1 = model.suport1[suport1_id]
        except KeyError:
            msg = (
                f'Could not find suport1={suport1_id}\n'
                f'SUPORT1s = {list(model.suport1)}\n'
                f'SUPORT1 = {str(model.suport1)}\n'
                f'SUPORT = {str(model.suport)}\n'
            )
            log.error(msg)
            raise

        assert len(suport1.nodes) == len(suport1.Cs), suport1.get_stats()
        for nid, comp in zip(suport1.nodes, suport1.Cs):
            add_comps(suport_nid_to_components, nid, comp)

    for suport in model.suport:
        assert len(suport.nodes) == len(suport.Cs), suport.get_stats()
        for nid, comp in zip(suport.nodes, suport.Cs):
            add_comps(suport_nid_to_components, nid, comp)

    loads_nid_to_components = {}
    dof_map = {
        'm': mpc_dep_nid_to_comp,
        's': spc_nid_to_components,
        'r': suport_nid_to_components,
        'p': loads_nid_to_components,
    }
    sets = {
        'a': model.asets,
        'b': model.bsets,
        'c': model.csets,
        'o': model.omits,
        'q': model.qsets,
    }
    duplicate_msgs = []
    for set_type, set_list in sets.items():
        nid_comp_dict: dict[int, str] = {}
        duplicate_nids = set()
        for seti in set_list:
            for nid, comps in seti.get_nid_comp_dict().items():
                comps = str(comps)
                old_comps = nid_comp_dict.get(nid, '')
                overlap = set(old_comps) & set(comps)
                if overlap:
                    dofs = ''.join(sorted(overlap))
                    log.warning(f'{set_type}-set: duplicate (nid,dof) = ({nid}, {dofs})')
                    duplicate_nids.add(nid)
                nid_comp_dict[nid] = old_comps + comps
        dof_map[set_type] = nid_comp_dict
        if duplicate_nids:
            msg = f'{set_type}-set: duplicate_nids={sorted(duplicate_nids)}'
            log.error(msg)
            duplicate_msgs.append(msg)

    verify_dof_map(model, dof_map)

    # report everything first, then stop
    if duplicate_msgs and stop_on_failure:
        raise RuntimeError(f'subcase={subcase_id}\n' + '\n'.join(duplicate_msgs))
    return dof_map


def verify_dof_map(model: BDF,
                   dof_map: dict[str, dict[int, str]],
                   ) -> bool:
    log = model.log
    used_dofs = defaultdict(str)
    duplicate_nids = set()
    for set_type, nid_comp_dict in dof_map.items():
        for nid, comps in nid_comp_dict.items():
            # change 321 to 123
            comps2 = ''.join(sorted(list(set(comps))))
            for comp in comps2:
                dof = (nid, comp)
                used_dofs[dof] += set_type
    for dof, set_types in sorted(used_dofs.items()):
        if len(set_types) > 1:
            nid, comp = dof
            duplicate_nids.add(nid)
            set_types_str = ', '.join(set_types)
            log.warning(f'dof={dof} is used by multiple sets: {set_types_str}')
    if duplicate_nids:
        duplicate_nids_list = list(duplicate_nids)
        duplicate_nids_list.sort()
        log.error(f'duplicate_nids={duplicate_nids_list}')
    return True


def _fem_xref_methods_check(fem1: BDF,
                            run_dependent_checks: bool,
                            run_eid_checks: bool,
                            run_mcid: bool) -> None:
    """
    testing that these methods work with xref
    """
    log = fem1.log
    log.debug(f'_fem_xref_methods_check(fem1, run_dependent_checks={run_dependent_checks}, '
              f'run_eid_checks={run_eid_checks}, run_mcid={run_mcid})')

    if run_dependent_checks:
        fem1._get_rigid()
        common_node_ids = list(fem1.nodes.keys())
        fem1.get_rigid_elements_with_node_ids(common_node_ids)

        for spc_id in set(list(fem1.spcadds.keys()) + list(fem1.spcs.keys())):
            fem1.get_reduced_spcs(spc_id, consider_spcadd=True)
        for mpc_id in set(list(fem1.mpcadds.keys()) + list(fem1.mpcs.keys())):
            fem1.get_reduced_mpcs(mpc_id, consider_mpcadd=True)

        get_dependent_nid_to_components(fem1)

    if run_eid_checks:
        fem1.log.debug('run_eid_checks=True check')
        fem1._get_maps(eids=None, map_names=None,
                       consider_0d=True, consider_0d_rigid=True,
                       consider_1d=True, consider_2d=True, consider_3d=True)
        fem1.get_pid_to_node_ids_and_elements_array(
            pids=None, etypes=None, idtype='int32',
            msg=' which is required by test_bdf')
        fem1.get_property_id_to_element_ids_map(msg=' which is required by test_bdf')
        fem1.get_material_id_to_property_ids_map(msg=' which is required by test_bdf')
        fem1.get_element_ids_list_with_pids(pids=None)
        fem1.get_element_ids_dict_with_pids(pids=None, stop_if_no_eids=False,
                                            msg=' which is required by test_bdf')
        fem1.get_node_id_to_element_ids_map()
        fem1.get_node_id_to_elements_map()

    if run_mcid:
        fem1.log.debug('run_mcid=True check')
        export_mcids(fem1, csv_filename=None, eids=None,
                     export_xaxis=True, export_yaxis=False, iply=0,
                     log=fem1.log, debug=fem1.debug)
        export_mcids_all(fem1, log=fem1.log, debug=fem1.debug)


def remake_model(bdf_model: str, fem1: BDF, run_pickle: bool) -> BDF:
    """reloads the model if we're testing pickling"""
    if not run_pickle:
        return fem1
    #log = fem1.log
    model_name = os.path.splitext(bdf_model)[0]
    obj_model = f'{model_name}.test_bdf.obj'
    #out_model_8 = '%s.test_bdf.bdf' % (model_name)
    #out_model_16 = '%s.test_bdf.bdf' % (model_name)

    try:
        fem1.save(obj_model)
        fem1.save(obj_model, unxref=False)
        #fem1.write_bdf(out_model_8)
        fem1.get_bdf_stats()

        fem1 = BDF(debug=fem1.debug, log=fem1.log)
        # fem1.allow_tabs = allow_tabs
        fem1.load(obj_model)
        #fem1.write_bdf(out_model_8)
        #fem1.log = log
    finally:
        _remove_file(obj_model, fem1.log)
    fem1.get_bdf_stats()

    fem1.cross_reference()
    #fem1.get_bdf_stats()
    fem1._xref = True
    return fem1


def check_for_cd_frame(fem1: BDF) -> None:
    """
    A cylindrical/spherical CD frame will cause problems with the
    grid point force transformation

    """
    is_grid_points = any([card_name in fem1.card_count
                          for card_name in ['GRID', 'SPOINT', 'EPOINT']])  # , 'RINGAX'
    if is_grid_points:
        out = fem1.get_displacement_index_xyz_cp_cd(
            fdtype='float64', idtype='int64', sort_ids=True)
        unused_icd_transform, unused_icp_transform, unused_xyz_cp, nid_cp_cd = out
        cds = np.unique(nid_cp_cd[:, 2])
        cd_coords = []
        for cd in cds:
            if cd == -1:
                continue
            coord = fem1.coords[cd]
            # coordRs work in op2 extraction
            if coord.type not in ['CORD2R', 'CORD1R']:
                cd_coords.append(cd)
        if cd_coords:
            msg = (
                'GRID-CD coords=%s can cause a problem in the OP2 results processing; '
                'be careful' % cd_coords
            )
            fem1.log.warning(msg)


def run_fem2(bdf_model: str, out_model: str, xref: bool, punch: bool,
             sum_load: bool, size: int, is_double: bool, mesh_form: str,
             safe_xref: bool=False,
             encoding: Optional[str]=None, debug: bool=False, quiet: bool=False,
             stop_on_failure: bool=True, validate_case_control: bool=True,
             ierror: int=0, nerrors: int=100,
             log: Optional[SimpleLogger]=None) -> BDF:
    """
    Reads/writes the BDF to verify nothing has been lost

    Parameters
    ----------
    bdf_model : str
        the filename to run
    out_model : ???
        ???
    xref : bool
       xrefs
    punch : bool
       punches
    sum_load : bool
       sums static load
    size : int
        ???
    is_double : bool
        ???
    mesh_form : str {combined, separate}
        'combined' : interspersed=True
        'separate' : interspersed=False
    debug : bool
        debugs
    quiet : bool
        suppress prints
    stop_on_failure : bool; default=True
        stops if an error is encountered (True=single test, False=many tests)

    """
    assert os.path.exists(bdf_model), bdf_model
    assert os.path.exists(out_model), out_model
    assert isinstance(ierror, int), ierror

    if quiet and log is None and debug is False:
        debug = None
    fem2 = BDF(debug=debug, log=log)
    if quiet:
        fem2._warn_on_equivalent_duplicate = False
        fem2._warn_on_reject_cards = False
    #fem2.use_new_deck_parser = True
    if not quiet:
        fem2.log.info('starting fem2')
    sys.stdout.flush()
    try:
        fem2.read_bdf(out_model, xref=False, punch=punch, encoding=encoding)
        if safe_xref:
            fem2.safe_cross_reference()
        elif xref:
            fem2.cross_reference()
    except Exception:
        print(f'failed reading {out_model!r}')
        raise

    out_model_2 = f'{bdf_model}_out2'

    if xref:
        if 'POST' in fem2.params:
            value = fem2.params['POST'].values[0]
            if value >= 0:
                msg = f'PARAM,POST,{value:d} is not supported by the OP2 reader'
                fem2.log.warning(msg)
        else:
            msg = 'PARAM,POST,0 is not supported by the OP2 reader'
            fem2.log.warning(msg)

        p0 = np.array([0., 0., 0.])

        case_control: CaseControlDeck = fem2.case_control_deck
        subcase_keys = case_control.get_subcase_list()
        subcases = fem2.subcases

        sol_200_map = case_control.sol_200_map
        sol_base = fem2.sol
        is_restart = _has_restart(fem2)
        if validate_case_control and not is_restart:
            assert isinstance(ierror, int), ierror
            ierror = _validate_case_control(
                fem2, p0, sol_base, subcase_keys, subcases, sol_200_map,
                sum_load=sum_load,
                ierror=ierror, nerrors=nerrors,
                stop_on_failure=stop_on_failure, quiet=quiet)

    if mesh_form is not None:
        fem2.write_bdf(out_model_2, interspersed=False,
                       size=size, is_double=is_double)
        try:
            os.remove(out_model_2)
        except PermissionError:  # pragma: no cover
            fem2.log.warning(f'cannot remove {out_model_2} due to a permissions error')
    #fem2.write_as_ctria3(out_model_2)
    return fem2


def _has_restart(fem: BDF) -> bool:
    is_restart = False
    for line in fem.system_command_lines:
        if line.strip().upper().startswith('RESTART'):
            is_restart = True
    return is_restart


def _assert_has_spc(subcase: Subcase, fem: BDF) -> None:
    """
    SPCs may be defined on SPC/SPC1 cards or may be defined on
    the GRID PS field

    """
    if 'SPC' not in subcase:
        has_ps = False
        for unused_nid, node in fem.nodes.items():
            if node.ps:
                has_ps = True
                break
        assert subcase.has_parameter('SPC', 'STATSUB') or has_ps, subcase


def _validate_case_control(fem: BDF, p0: Any, sol_base: int,
                           subcase_keys: list[int],
                           subcases: Any, unused_sol_200_map: dict[str, str],
                           sum_load: bool=True,
                           stop_on_failure: bool=True,
                           quiet: bool=False,
                           ierror: int=0, nerrors: int=100) -> int:
    if len(subcase_keys) > 1:
        subcase_keys = subcase_keys[1:]  # drop isubcase = 0

    for isubcase in subcase_keys:
        subcase = subcases[isubcase]
        if len(subcase.params) == 0:
            fem.log.error(f'Subcase {isubcase:d} is empty')
            continue
        str(subcase)

        if fem.is_acoustic():
            pass
        elif sol_base is None:
            raise RuntimeError(f'subcase: {subcase}\n')
        # print('case\n%s' % subcase)
        # if sol_base == 200:
        #     analysis = subcase.get_parameter('ANALYSIS')[0]
        #     sol = sol_200_map[analysis]
        #     if sol is None:
        #         msg = 'sol=%s analysis=%r' % (sol, analysis)
        #         raise NotImplementedError(msg)
        # else:
        #     sol = sol_base
        ierror = check_case(
            sol_base, subcase, fem, p0, isubcase, subcases,
            sum_load=sum_load,
            ierror=ierror, nerrors=nerrors,
            stop_on_failure=stop_on_failure, quiet=quiet)
    return ierror


def check_for_flag_in_subcases(fem2: BDF, subcase: Any,
                               parameters: str | list[str] | tuple[str, ...]) -> None:
    """
    For a multi-subcase deck, you can define specific required cards
    (e.g., TSTEP) in secondary cases, but not primary cases.  This
    results is a non-transient case being defined for the first (1 or more)
    subcase, but the final subcase must have the TSTEP card.

    You can also use this for things like post-buckling and dynamic time
    stepping.  In the dynamic time stepping case, for the first 3 seconds
    you can define one set of time stepping, but then you can switch to
    a much finer time step/increased number of convergence iterations.

    """
    if not any(subcase.has_parameter(*parameters)):
        unused_subcases = fem2.subcases
        #subcase_ids = [isubcase for isubcase in subcases if isubcase > 0]
        has_flag = False
        for unused_isubcase, subcasei in fem2.subcases.items():
            if any(subcasei.has_parameter(*parameters)):
                has_flag = True
        if not has_flag:
            msg = f'sol={fem2.sol!r}; {str(parameters)} not in subcase\n'
            for unused_isubcase, subcasei in fem2.subcases.items():
                msg += str(subcasei)
            raise RuntimeError(msg)


def stop_if_max_error(msg: str, error: type[Exception], ierror: int, nerrors: int) -> int:
    """
    Counts an error and stops if there are too many

    Parameters
    ----------
    msg : str
        the error message
    error : type[Exception]
        the exception to raise
    ierror : int
        the number of errors found so far (before this one)
    nerrors : int
        the number of errors allowed; nerrors=0 raises on the first error

    Returns
    -------
    ierror : int
        the updated error count

    Notes
    -----
    All the ``check_*``/``require_*`` helpers use this, so the
    counting is consistent: with nerrors=N, the (N+1)th error raises.

    """
    if ierror >= nerrors:
        raise error(msg)
    ierror += 1
    return ierror


def check_for_optional_param(keys: list[str] | tuple[str, ...], subcase: Subcase,
                             msg: str, error: type[Exception], log: SimpleLogger,
                             ierror: int, nerrors: int) -> int:
    """one or more must be True"""
    if not any(subcase.has_parameter(*keys)):
        keys_str = ' or '.join(repr(k) for k in keys)
        subcase_label = (
            'the global case control (no SUBCASE defined)'
            if subcase.id == 0 else f'Subcase {subcase.id}'
        )
        msg = (
            f'{subcase_label} is missing a required case control entry.\n'
            f'  At least one of the following is required: {keys_str}\n'
            f'{msg}'
        )
        log.error(msg)
        ierror = stop_if_max_error(msg, error, ierror, nerrors)
    return ierror


def check_sol(sol: int | str,
              subcase: Subcase,
              allowed_sols: list[int],
              case_control_key: str,
              log: SimpleLogger, ierror: int, nerrors: int) -> int:
    """Checks that the solution is valid"""
    if sol not in allowed_sols:
        msg = '%s is not valid in sol=%s allowed_sols=%s\n%s' % (
            case_control_key, sol, allowed_sols, subcase)
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if case_control_key not in subcase:
        msg = f'sol={sol} is missing {case_control_key!r}\n{subcase}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    return ierror


def check_subcase_dmig_matrices(fem: BDF, subcase: Subcase) -> None:
    """verifies that all the DMIG matrices exist"""
    # acoustic/fluid-structure coupling matrix
    check_subcase_dmig_matrix(fem, subcase, 'A2GG')

    # mass matrices
    check_subcase_dmig_matrix(fem, subcase, 'M2GG')
    # mass matrices, which are not included in normal modes.
    check_subcase_dmig_matrix(fem, subcase, 'M2PP', is_real=False)

    # stiffness matrices
    check_subcase_dmig_matrix(fem, subcase, 'K2GG')
    # stiffness matrices, which are not included in normal modes
    check_subcase_dmig_matrix(fem, subcase, 'K2PP', is_real=False)
    # structural damping matrices
    check_subcase_dmig_matrix(fem, subcase, 'K42GG')

    # damping matrices
    check_subcase_dmig_matrix(fem, subcase, 'B2GG')
    check_subcase_dmig_matrix(fem, subcase, 'B2PP')

    # load matrices
    check_subcase_dmig_matrix(fem, subcase, 'P2G')


def check_subcase_dmig_matrix(fem: BDF,
                              subcase: Subcase,
                              matrix_name: str,
                              is_real: bool=True) -> None:
    """
    K2GG=KDMIG1, KDMIG2, KDMIG3
    K2GG=1.25*KDMIG1, 1.0*KDMIG2, 0.75*KDMIG3
    """
    if not any(subcase.has_parameter(matrix_name)):
        return

    #([(1.0, 'MCB')], [(1.0, 'MCB')])
    #[(1.0, 1.0, 'UMASS')]
    scale_names: list[tuple[float, str]] = subcase.get_parameter(matrix_name)[0]
    #print(f'{matrix_name} (scale,names) = {scale_names}')

    #print(f'{matrix_name}_name')
    if is_real:
        for scale, name in scale_names:
            dmig = fem.dmig[name]
    else:
        for scale1, scale2, name in scale_names:
            dmig = fem.dmig[name]
    del dmig


def check_case(sol: int,
               subcase: Subcase,
               fem2: BDF,
               p0: np.ndarray,
               isubcase: int,
               subcases: dict[int, Subcase],
               sum_load: bool =True,
               ierror: int=0, nerrors: int=100,
               stop_on_failure: bool=True,
               quiet: bool=False) -> int:
    """
    Checks to see if the case has all the required case control fields
    and that they are valid.

    For example, a SOL 145 deck could requires:

    SUBCASE 10
       METHOD = 42

       # one or both
       SPC = 20 (optional)
       GRID-PS (optional)

       MPC = 30 (optional)
       AERO

       # one or both
       SUPORT1 = 5 # implicit point to SUPORT1
       # implicit call to SUPORT

    """
    log = fem2.log

    msg = f'sol={sol}\n{subcase}'

    # spc_nid_to_comp = get_dependent_nid_to_components(fem1)
    mpc_id = 0 if 'MPC' not in subcase else subcase['MPC'][0]
    spc_id = 0 if 'SPC' not in subcase else subcase['SPC'][0]
    suport1_id = 0 if 'SUPORT1' not in subcase else subcase['SUPORT1'][0]
    dof_map = get_dof_map(
        fem2,
        subcase_id=subcase.id,
        spc_id=spc_id,
        mpc_id=mpc_id,
        suport1_id=suport1_id,
        stop_on_failure=stop_on_failure)

    if fem2.is_acoustic():
        pass
    elif sol == 24:
        _assert_has_spc(subcase, fem2)
        assert True in subcase.has_parameter('LOAD'), msg
    elif sol == 64:
        # assert 'NLPARM' in subcase, subcase
        # _assert_has_spc(subcase, fem2)
        assert True in subcase.has_parameter('LOAD'), msg
    elif sol == 66:
        assert 'NLPARM' in subcase, subcase
        _assert_has_spc(subcase, fem2)
        ierror = check_for_optional_param(('LOAD', 'TEMPERATURE(LOAD)'), subcase, msg,
                                          RuntimeError, log, ierror, nerrors)
    elif sol == 99:
        assert 'DLOAD' in subcase, subcase
        assert 'LOADSET' in subcase, subcase
        _assert_has_spc(subcase, fem2)
        #assert True in subcase.has_parameter('LOAD', 'TEMPERATURE'), 'sol=%s\n%s' % (sol, subcase)
        ierror = check_for_optional_param(('TSTEP', 'TSTEPNL'),
                                          subcase, msg,
                                          RuntimeError, log, ierror, nerrors)
    elif sol in {1, 101, 'STATIC', 'STATICS', 'SESTATIC', 'SESTATICS'}:
        _assert_has_spc(subcase, fem2)
        ierror = check_for_optional_param(
            ('LOAD', 'TEMPERATURE(LOAD)', 'P2G'),
            subcase, msg, RuntimeError, log, ierror, nerrors)
    elif sol in {3, 103, 'MODES', 'SEMODES'}:
        ierror = check_for_optional_param(
            ('METHOD', 'RSMETHOD', 'RIGID', 'BOLTID', 'BGSET'),
            subcase, msg, RuntimeError, log, ierror, nerrors)
    elif sol in {5, 105, 'BUCK', 'BUCKLING'}: # buckling
        _assert_has_spc(subcase, fem2)
        ierror = check_for_optional_param(
            ('LOAD', 'TEMPERATURE(LOAD)', 'METHOD'),
            subcase, msg, RuntimeError, log, ierror, nerrors)
        # if 0:  # pragma: no cover
        #     if 'METHOD' not in subcase:
        #         subcases = fem2.subcases
        #         subcase_ids = [isubcase for isubcase in subcases if isubcase > 0]
        #         assert len(subcases) == 2, 'METHOD not in subcase and not 2 subcases\n%s' % subcase
        #         subcase_id = subcase.subcase_id
        #         if subcase_id == 1 and 'METHOD' in subcases[2]:
        #             pass
        #         else:
        #             msg = 'METHOD not in subcase and not 2 subcases\n%s' % subcase
        #             raise RuntimeError(msg)

        #assert True in subcase.has_parameter('LOAD', 'TEMPERATURE(LOAD)'), 'sol=%s\n%s' % (sol, subcase)
    elif sol in {106, 'NLSTATIC', 'NLSTATICS'}:  # freq
        assert 'NLPARM' in subcase, subcase
        ierror = check_for_optional_param(
            ('LOAD', 'TEMPERATURE(LOAD)', 'CLOAD'),
            subcase, msg, RuntimeError, log, ierror, nerrors)
    elif sol in {7, 107, 'DCEIG', 'SEDCEIG'}:
        # direct complex eigenvalue
        _assert_has_spc(subcase, fem2)
        ierror = check_for_optional_param(
            ('CMETHOD', ),
            subcase, msg, RuntimeError, log, ierror, nerrors)
        # ierror = check_for_optional_param(('LOAD', 'TEMPERATURE(LOAD)'), subcase, msg,
        #                                   RuntimeError, log, ierror, nerrors)
    elif sol in {8, 108}:  # freq
        assert 'FREQUENCY' in subcase, subcase
    elif sol in {109, 'DTRAN', 'SEDTRAN'}:  # time
        check_for_flag_in_subcases(fem2, subcase, ('TIME', 'TSTEP', 'TSTEPNL'))

    elif sol in {110, 'MCEIG', 'SEMCEIG'}:  # modal complex eigenvalues
        _assert_has_spc(subcase, fem2)
        ierror = check_for_optional_param(
            ('LOAD', 'STATSUB'),
            subcase, msg, RuntimeError, log, ierror, nerrors)
    elif sol in {11, 111, 'SEMFREQ'}:  # modal frequency
        assert subcase.has_parameter('FREQUENCY'), msg
        assert any(subcase.has_parameter('METHOD', 'RMETHOD')), msg
    elif sol in {112, 'MTRAN', 'SEMTRAN'}:  # modal transient
        check_for_flag_in_subcases(fem2, subcase, ('TIME', 'TSTEP', 'TSTEPNL'))
        #assert any(subcase.has_parameter('TIME', 'TSTEP', 'TSTEPNL')), 'sol=%s\n%s' % (sol, subcase)
    elif sol == 114:
        soltype = 'CYCSTATX'
        ierror = require_cards(['LOAD', 'HARMONICS'], log, soltype, sol, subcase,
                               RuntimeError, ierror, nerrors)
        _assert_has_spc(subcase, fem2)
    elif sol == 115:  # cyclic modes
        assert any(subcase.has_parameter('METHOD')), msg
    elif sol == 118:
        soltype = 'CYCFREQ'

        ierror = require_either_cards(['LOAD', 'DLOAD'],
                                      log, soltype, sol, subcase,
                                      RuntimeError, ierror, nerrors)
        ierror = require_cards(['HARMONICS', 'SDAMPING', 'FREQUENCY'],
                               log, soltype, sol, subcase,
                               RuntimeError, ierror, nerrors)
        _assert_has_spc(subcase, fem2)

    elif sol in {29, 129, 'NLTRAN'}:  # nonlinear transient
        assert any(subcase.has_parameter('TIME', 'TSTEP', 'TSTEPNL')), msg
    elif sol in {159, 'NLTCSH'}:  # thermal transient
        assert any(subcase.has_parameter('TIME', 'TSTEP', 'TSTEPNL')), msg

    elif sol in {144, 'AESTAT'}:  # aero - trim, diverg
        ierror = _check_static_aero_case(fem2, log, sol, subcase, ierror, nerrors)
    elif sol in {145, 'SEFLUTTR', 'SEFLUTTER'}:  # aero - flutter
        ierror = _check_flutter_case(fem2, log, sol, subcase, ierror, nerrors)
    elif sol in {146, 'SEAERO'}:  # aero - gust
        ierror = _check_gust_case(fem2, log, sol, subcase, ierror, nerrors)

    elif sol in {153, 'NLSCSH'}:
        # Static structural and/or steady state heat Transfer analysis with options:
        # Linear or nonlinear analysis.
        _assert_has_spc(subcase, fem2)
        if 'NLPARM' not in subcase:
            log.error('A NLPARM card is required for HEAT? - SOL %i\n%s' % (sol, subcase))

        if 'ANALYSIS' in subcase and subcase.get_parameter('ANALYSIS')[0] == 'HEAT':
            assert any(subcase.has_parameter('TEMPERATURE(LOAD)', 'TEMPERATURE(INITIAL)')), 'sol=%s\n%s' % (sol, subcase)
        else:
            assert any(subcase.has_parameter('LOAD', 'TEMPERATURE(LOAD)')), 'sol=%s\n%s' % (sol, subcase)

    elif sol == 159:  # nonlinear transient; heat?
        if 'NLPARM' not in subcase:
            msg = (
                'A NLPARM card is required for NONLINEAR_TRANSIENT? '
                f'- SOL %{sol:d}\n{subcase}')
            log.error(msg)
            ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)

        #assert any(subcase.has_parameter('TIME', 'TSTEP', 'TSTEPNL')), subcase
        #assert any(subcase.has_parameter('GUST', 'LOAD')), subcase
        if 'ANALYSIS' in subcase and subcase.get_parameter('ANALYSIS')[0] == 'HEAT':
            assert any(subcase.has_parameter('TEMPERATURE(LOAD)', 'TEMPERATURE(INITIAL)')), msg

    elif sol in {200, 'DESOPT'}:
        ierror = _check_case_sol_200(sol, subcase, fem2, p0, isubcase, subcases, log,
                            ierror=ierror, nerrors=nerrors,
                                     stop_on_failure=stop_on_failure, quiet=quiet)
    elif sol in [114, 116, 118]:
        # cyclic statics, buckling, frequency
        pass
    elif sol in {401, 'NLSTEP'}:  # nx
        pass
    elif sol in {402, 'NLSTPKIN'}:  # nx
        pass
    elif sol in {187, 'RESDDAM'}:  # DDAM
        pass
    elif sol in {21, 26, 27, 28, 30, 31, 38, 39,
                 47, 48, 61, 63, 67, 68,
                 75, 76, 78, 81, 83, 88, 91,
                 100, 128, 190,
                 400, 600, 601, 700, 701,
                 'AEDB2XDB', 'BUILDIT', 'CATALOG', 'CHKCPY', 'DBDIR',
                 'FTGRSTRT', 'FUNCTEST', 'INPUTT2',
                 'MAIN', 'MXDMAP50', 'MYDMAP', 'MYSOL',
                 'PARAMS', 'PRINT68', 'TABTSTB', 'TSTGINO', 'UPWARD', 'USERDMAP',
                 'U24'}:
        pass
    elif sol == 'NONE' and fem2.is_zaero:
        zaero = fem2.zaero
        if 'FLUTTER' in subcase:
            flutter_id = subcase.get_parameter('FLUTTER')[0]
            fem2.flutters[flutter_id]
        if 'ASE' in subcase:
            ase_id = subcase.get_parameter('ASE')[0]
            zaero.ase[ase_id]
        if 'MLOADS' in subcase:
            mloads_id = subcase.get_parameter('MLOADS')[0]
            zaero.mloads[mloads_id]
        if 'GLOADS' in subcase:
            gloads_id = subcase.get_parameter('GLOADS')[0]
            zaero.mloads[gloads_id]
    else:  # pramga: no cover
        msg = f'SOL = {sol!r}\n'
        msg += str(subcase)
        raise NotImplementedError(msg)
    assert isinstance(ierror, int)
    ierror = _check_case_parameters(
        subcase, fem2, p0, isubcase, sol,
        sum_load=sum_load,
        ierror=ierror, nerrors=nerrors,
        stop_on_failure=stop_on_failure, quiet=quiet)
    assert isinstance(ierror, int)
    return ierror


def _check_static_aero_case(fem2: BDF, log: SimpleLogger, sol: int,
                            subcase: Subcase, ierror: int, nerrors: int) -> int:
    """checks that TRIM/DIVERG is valid"""
    if not any(subcase.has_parameter('TRIM', 'DIVERG')):
        msg = 'A TRIM or DIVERG card is required for STATIC AERO - SOL %i\n%s' % (
            sol, subcase)
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)

    if any(subcase.has_parameter('DIVERG')):
        check_for_flag_in_subcases(fem2, subcase, ('CMETHOD',))

    if fem2.aeros is None:
        msg = 'An AEROS card is required for STATIC AERO - SOL %i; AEROS=%s' % (sol, fem2.aeros)
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if len(fem2.caeros) == 0:
        msg = f'An CAEROx card is required for STATIC AERO - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if len(fem2.splines) == 0:
        msg = f'An SPLINEx card is required for STATIC AERO - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    return ierror


def _check_flutter_case(fem2: BDF, log: SimpleLogger, sol: int, subcase: Subcase,
                        ierror: int, nerrors: int) -> int:
    """checks that FLUTTER is valid"""
    if fem2.aero is None:
        msg = 'An AERO card is required for FLUTTER - SOL %i; AERO=%s' % (sol, fem2.aero)
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)

    if len(fem2.caeros) == 0:
        msg = f'An CAEROx card is required for FLUTTER - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if len(fem2.splines) == 0:
        msg = f'An SPLINEx card is required for FLUTTER - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if len(fem2.mkaeros) == 0:
        msg = f'An MKAERO1/2 card is required for FLUTTER - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    unused_mklist = fem2.get_mklist()

    soltype = 'FLUTTER'
    # METHOD - EIGRL
    # CMETHOD - EIGC
    # FMETHOD - FLUTTER

    ierror = require_cards(['FMETHOD'], log, soltype, sol, subcase,
                           RuntimeError, ierror, nerrors)
    flutter_id: int = subcase.get_int_parameter('FMETHOD')
    flutter = fem2.Flutter(flutter_id, msg=', which is required by test_bdf')

    # valid methods = [K, KE,
    #                  PKS, PKNLS, PKNL, PKE]
    # if flutter.method in ['PK', 'PKNL']: # not supported in SOL 200
    if flutter.method == 'K':
        # EIGC
        ierror = require_cards(['CMETHOD'], log, soltype, sol, subcase,
                               RuntimeError, ierror, nerrors)
    else:
        # EIGRL
        ierror = require_cards(['METHOD'], log, soltype, sol, subcase,
                               RuntimeError, ierror, nerrors)
    return ierror


def _check_gust_case(fem2: BDF, log: SimpleLogger, sol: int, subcase: Subcase,
                     ierror: int, nerrors: int) -> int:
    """checks that GUST is valid"""
    if 'METHOD' not in subcase:  # EIGRL
        msg = 'A METHOD card is required for FLUTTER - SOL %i\n%s' % (sol, subcase)
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if not any(subcase.has_parameter('FREQUENCY', 'TIME', 'TSTEP', 'TSTEPNL')):
        msg = (
            'A FREQUENCY/TIME/TSTEP/TSTEPNL card is required for GUST'
            ' - SOL %i\n%s' % (sol, subcase))
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if not any(subcase.has_parameter('GUST', 'LOAD', 'DLOAD')):
        msg = 'A GUST/LOAD/DLOAD card is required for GUST - SOL %i\n%s' % (sol, subcase)
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if fem2.aero is None:
        msg = f'An AERO card is required for GUST - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)

    if len(fem2.caeros) == 0:
        msg = f'An CAEROx card is required for GUST - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if len(fem2.splines) == 0:
        msg = f'An SPLINEx card is required for GUST - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    if len(fem2.mkaeros) == 0:
        msg = f'An MKAERO1/2 card is required for GUST - SOL {sol:d}'
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    unused_mklist = fem2.get_mklist()
    del unused_mklist
    return ierror


def _check_options(key: str, options: list[str], allowed_options: list[str],
                   log: SimpleLogger, ierror: int, nerrors: int) -> int:
    """checks that the case control options (e.g., DESOBJ(MAX)) are valid"""
    allowed_options_str = ', '.join(allowed_options)
    for option in options:
        if option not in allowed_options:
            msg = f'{key!r} option={option} not in [{allowed_options_str}]'
            log.error(msg)
            ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
        #assert option in {'MIN', 'MAX'},
    return ierror


def _check_case_sol_200(sol: int | str,
                        subcase: Subcase,
                        fem2: BDF,
                        p0: np.ndarray,
                        isubcase: int,
                        subcases: dict[int, Subcase],
                        log: SimpleLogger,
                        ierror: int=0, nerrors: int=100,
                        stop_on_failure: bool=True,
                        quiet: bool=False) -> int:
    """
    helper method for ``check_case``

    local level
    DESSUB - Set constraints (DCONSTR, DCONADD) applied for subcase
             (e.g. STRESS, STRAIN, DAMP)
             optional locally
    DESGLB - Set constraints (DCONSTR, DCONADD) applied globally
             (e.g. WEIGHT, VOLUME, WMPID, FRMASS)
             optional locally
    DESOBJ - The objective function (DRESP1, DRESP2, DRESP3)
             required globally
    1 or more DESSUB/DESGLB are required globally
    1 DESOBJ is required

    Returns
    -------
    ierror : int
        the updated error count (shared with ``check_case``)

    """
    log = fem2.log
    log.info('checking SOL 200...')
    assert 'ANALYSIS' in subcase, 'sol=%s\n%s' % (sol, subcase)

    analysis: str = subcase.get_str_parameter('ANALYSIS')
    if analysis.startswith('SE'):
        analysis = analysis[2:]

    # BUCKLING
    if 'DESOBJ' in subcase:
        key = 'DESOBJ'
        value, options = subcase.get_parameter(key)
        allowed_options = ['MIN', 'MAX']
        ierror = _check_options(key, options, allowed_options, log, ierror, nerrors)
        if value not in fem2.dresps:
            msg = f'DESOBJ={value} not in dresps; Allowed DRESPs={sorted(fem2.dresps)}'
            log.error(msg)
            ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    else:
        log.warning('no DESOBJ (DRESPi) in this subcase; '
                    'is this a buckling preload case?')
        log.warning('\n%s' % subcase)

    nopt = len(fem2.dvprels) + len(fem2.dvmrels) + len(fem2.dvcrels)
    if nopt == 0:
        log.error('no DVPRELs/DVMRELs/DVCRELs found')

    #--------------------------------------------------------------------------
    # DCONSTR
    if 'DESSUB' not in subcase and 'DESGLB' not in subcase:
        log.warning('no DESSUB/DESGLB (DCONSTR) in this subcase;'
                    ' is this a buckling preload case?')
        log.warning('\n%s' % subcase)

    for key in ['DESSUB', 'DESGLB']:
        if key not in subcase:
            continue
        value = subcase.get_int_parameter(key)
        if value not in fem2.dconstrs:
            msg = '%s=%s not in dconstrs; Allowed DCONSTRs=%s' % (
                key, value, np.unique(list(fem2.dconstrs.keys())))
            log.error(msg)
            ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    #--------------------------------------------------------------------------

    analysis_to_solution = {
        'STATIC': 101, 'STATICS': 101,
        'MODE': 103, 'MODES': 103,
        'BUCK': 105, 'BUCKLING': 105,
        'DCEIG': 107,  # direct complex eigenvalues
        'DFREQ': 108,
        'MCEIG': 110,  # modal complex eigenvalues
        'MFREQ': 111,  # 146 if GUST
        'MTRAN': 112, 'MTRANS': 112,
        'SAERO': 144, 'DIVERG': 144, 'DIVERGE': 144,
        'FLUT': 145, 'FLUTTER': 145, 'FLUTTR': 145,
        'HEAT': 159,  # heat transfer analysis
    }
    if analysis not in analysis_to_solution:  # pragma: no cover
        msg = 'analysis = %s\nsubcase =\n%s' % (analysis, subcase)
        raise NotImplementedError(msg)
    solution = analysis_to_solution[analysis]
    if analysis == 'MFREQ' and 'GUST' in subcase:
        solution = 146
    ierror = check_case(solution, subcase, fem2, p0, isubcase, subcases,
                        ierror=ierror, nerrors=nerrors,
                        stop_on_failure=stop_on_failure, quiet=quiet)
    return ierror


def require_cards(card_names: list[str], log: SimpleLogger,
                  soltype: str, sol: int, subcase: Subcase,
                  error: type[Exception], ierror: int, nerrors: int) -> int:
    """all must be True"""
    for card_name in card_names:
        if card_name not in subcase:
            msg = f'A {card_name} card is required for {soltype} - SOL {sol:d}\n{subcase}'
            log.error(msg)
            ierror = stop_if_max_error(msg, error, ierror, nerrors)
    return ierror


def require_either_cards(card_names: list[str], log: SimpleLogger,
                         soltype: str, sol: int, subcase: Subcase,
                         error: type[Exception], ierror: int, nerrors: int) -> int:
    """one or more must be True"""
    if not any(card_name in subcase for card_name in card_names):
        card_names_str = ' or '.join(card_names)
        msg = f'A {card_names_str} card is required for {soltype} - SOL {sol:d}\n{subcase}'
        log.error(msg)
        ierror = stop_if_max_error(msg, error, ierror, nerrors)
    return ierror


def _tstep_msg(fem: BDF,
               subcase: Subcase,
               tstep_id: int,
               tstep_type: str='') -> str:
    """writes the TSTEP/TSTEPNL info"""
    msg = (
        f'tstep{tstep_type}_id={tstep_id}\n'
        f'tsteps={str(fem.tsteps)}\n'
        f'tstepnls={str(fem.tstepnls)}\n'
        #f'tstep1s={str(fem.tstep1s)}\n'
        f'subcase:\n{str(subcase)}'
    )
    return msg


def _check_case_parameters(subcase: Subcase,
                           fem: BDF,
                           p0: np.ndarray,
                           isubcase: int, sol: int,
                           sum_load: bool=True,
                           ierror: int=0, nerrors: int=100,
                           stop_on_failure: bool=True,
                           quiet: bool=False) -> int:
    """helper method for ``check_case``"""
    log = fem.log
    if any(subcase.has_parameter('TIME', 'TSTEP')):
        if 'TIME' in subcase:
            tstep_id: int = subcase.get_int_parameter('TIME')
        elif 'TSTEP' in subcase:
            tstep_id: int = subcase.get_int_parameter('TSTEP')
        else:  # pragma: no cover
            raise NotImplementedError(subcase)
        if tstep_id not in fem.tsteps:
            raise RuntimeError(_tstep_msg(fem, subcase, tstep_id))

    check_subcase_dmig_matrices(fem, subcase)
    if 'TSTEPNL' in subcase:
        tstepnl_id: int = subcase.get_int_parameter('TSTEPNL')
        assert tstepnl_id in fem.tstepnls, _tstep_msg(fem, subcase, tstepnl_id, tstep_type='nl')

    if 'SUPORT1' in subcase:
        suport1_id: int = subcase.get_int_parameter('SUPORT1')
        assert suport1_id in fem.suport1, f'suport1_id={suport1_id}\n suport1={fem.suport1}\n subcase:\n{subcase}'

    ierror = _check_case_parameters_aero(
        subcase, fem, sol,
        ierror=ierror, nerrors=nerrors, stop_on_failure=stop_on_failure,
        quiet=quiet)

    if 'METHOD' in subcase:  # or 'CMETHOD' in subcase:
        method_id = subcase.get_int_parameter('METHOD')
        if method_id in fem.methods:
            unused_method = fem.methods[method_id]
        #elif method_id in fem.cMethods:
            #method = fem.cMethods[method_id]
        else:
            method_ids = list(fem.methods.keys())
            raise RuntimeError('METHOD = %s not in method_ids=%s' % (method_id, method_ids))
        allowed_sols = [3, 5, 76, 100, 101, 103, 105, 106, 107, 108, 110, 111,
                        112, 115, 144, 145, 146, 187, 200, 400]
        ierror = check_sol(sol, subcase, allowed_sols, 'METHOD', log, ierror, nerrors)

    if 'CMETHOD' in subcase:
        cmethod_id = subcase.get_int_parameter('CMETHOD')
        if cmethod_id in fem.cMethods:
            unused_method = fem.cMethods[cmethod_id]
            del unused_method
        #elif method_id in fem.cMethods:
            #unused_method = fem.cMethods[method_id]
        else:
            cmethod_ids = list(fem.cMethods.keys())
            raise RuntimeError('CMETHOD = %s not in cmethod_ids=%s' % (cmethod_id, cmethod_ids))
        allowed_sols = [107, 110, 111, 144, 145, 200, 400]
        ierror = check_sol(sol, subcase, allowed_sols, 'CMETHOD', log, ierror, nerrors)

    if 'RMETHOD' in subcase:
        unused_rmethod_id = subcase.get_int_parameter('RMETHOD')
        del unused_rmethod_id
        # if method_id in fem.methods:
        #     method = fem.methods[method_id]
        # elif method_id in fem.cMethods:
        #     method = fem.cMethods[method_id]
        # else:
        #     method_ids = list(fem.methods.keys())
        #     raise RuntimeError('METHOD = %s not in method_ids=%s' % (method_id, method_ids))

        allowed_sols = [101, 110, 111]
        ierror = check_sol(sol, subcase, allowed_sols, 'RMETHOD', log, ierror, nerrors)

    nid_map = fem.nid_map
    if 'TEMPERATURE(LOAD)' in subcase:
        loadcase_id: int = subcase.get_int_parameter('TEMPERATURE(LOAD)')
        get_temperatures_array(fem, loadcase_id, nid_map=nid_map, fdtype='float32')
    if 'TEMPERATURE(BOTH)' in subcase:
        loadcase_id: int = subcase.get_int_parameter('TEMPERATURE(BOTH)')
        get_temperatures_array(fem, loadcase_id, nid_map=nid_map, fdtype='float32')
    if 'TEMPERATURE(INITIAL)' in subcase:
        loadcase_id: int = subcase.get_int_parameter('TEMPERATURE(INITIAL)')
        get_temperatures_array(fem, loadcase_id, nid_map=nid_map, fdtype='float32')
    if 'TEMPERATURE(MATERIAL)' in subcase:
        loadcase_id: int = subcase.get_int_parameter('TEMPERATURE(MATERIAL)')
        get_temperatures_array(fem, loadcase_id, nid_map=nid_map, fdtype='float32')

    is_not_acoustic = not fem.is_acoustic()
    if 'LOAD' in subcase and is_not_acoustic:
        cid_new = 0
        cid_msg = '' if cid_new == 0 else f'(cid={cid_new:d})'
        loadcase_id = subcase.get_int_parameter('LOAD')
        if sum_load:
            force, moment = sum_forces_moments(
                fem, p0, loadcase_id,
                cid=cid_new, include_grav=False)
            unused_fvec = get_static_force_vector_from_subcase_id(fem, isubcase)
            eids = None
            nids = None
            force2, moment2 = sum_forces_moments_elements(
                fem, p0, loadcase_id, eids, nids,
                cid=cid_new, include_grav=False)
            assert np.allclose(force, force2), 'force=%s force2=%s' % (force, force2)
            assert np.allclose(moment, moment2), 'moment=%s moment2=%s' % (moment, moment2)
            if not quiet:
                print('  isubcase=%i F=%s M=%s%s' % (isubcase, force, moment, cid_msg))
        allowed_sols = [
            1, 5, 24, 38, 61, 64, 66, 100, 101, 103, 105, 106, 107,
            108, 109, 110, 111, 112, 114, 144, 145, 153, 200, 400, 401, 600, 601,
            700,
        ]
        ierror = check_sol(sol, subcase, allowed_sols, 'LOAD', log, ierror, nerrors)
    else:
        #print('is_load =', subcase.has_parameter('LOAD'))
        pass

    if 'FREQUENCY' in subcase and is_not_acoustic:
        # not positive on 107 - complex eigenvalues
        freq_id = subcase.get_int_parameter('FREQUENCY')
        freq = fem.frequencies[freq_id]
        del freq
        allowed_sols = [26, 68, 76, 78, 88, 108, 101, 107, 111, 112, 118, 146, 200]
        ierror = check_sol(sol, subcase, allowed_sols, 'FREQUENCY', log, ierror, nerrors)

    #if 'LSEQ' in subcase:
        #lseq_id = subcase.get_int_parameter('LSEQ')
        #lseq = fem.loads[lseq_id]
        #assert sol in [], sol
        #print(lseq)
    if 'SPC' in subcase:
        spc_id = subcase.get_int_parameter('SPC')
        fem.get_spcs(spc_id, stop_on_failure=False)
        fem.get_reduced_spcs(spc_id, stop_on_failure=False)
        fem.get_SPCx_node_ids_c1(spc_id, stop_on_failure=False)
        fem.get_SPCx_node_ids(spc_id, stop_on_failure=False)

    if 'MPC' in subcase:
        mpc_id = subcase.get_int_parameter('MPC')
        get_mpcs(fem, mpc_id, consider_mpcadd=True, stop_on_failure=False)
        fem.get_reduced_mpcs(mpc_id, consider_mpcadd=True, stop_on_failure=False)
        get_mpc_node_ids_c1(fem, mpc_id, consider_mpcadd=True, stop_on_failure=False)
        get_mpc_node_ids(fem, mpc_id, consider_mpcadd=True, stop_on_failure=False)

    if 'NSM' in subcase:
        nsm_id = subcase.get_int_parameter('NSM')
        fem.get_reduced_nsms(nsm_id, stop_on_failure=False)

    if 'SDAMPING' in subcase:
        sdamping_id = subcase.get_int_parameter('SDAMPING')
        sdamp_sols = [110, 111, 112, 145, 146, 200]
        if sdamping_id not in fem.tables_sdamping and fem.sol in sdamp_sols:
            msg = 'SDAMPING = %s; not in TABDMP1, but must since its SOL %i\n' % (
                sdamping_id, fem.sol)
            msg += 'TABDMP1 = %s\n' % list(fem.tables_sdamping.keys())
            raise RuntimeError(msg)
        if not (sdamping_id in fem.tables_sdamping or sdamping_id in fem.tables_d):
            msg = f'SDAMPING = {sdamping_id}; not in TABDMP1/TABLEDi\n'
            msg += 'TABDMP1 = %s\n' % list(fem.tables_sdamping.keys())
            msg += 'TABLEDi = %s\n' % list(fem.tables_d.keys())
            raise RuntimeError(msg)

    if 'LOADSET' in subcase:
        loadset_id = subcase.get_int_parameter('LOADSET')
        unused_lseq = fem.Load(loadset_id)
        fem.get_reduced_loads(loadset_id)

    if 'DLOAD' in subcase and is_not_acoustic:
        allowed_sols = [
            26, 68, 76, 78, 88, 99, 103, 108, 109, 111, 112, 118, 129, 146,
            153, 159, 200, 400, 401, 601, 700,
        ]
        ierror = check_sol(sol, subcase, allowed_sols, 'DLOAD', log, ierror, nerrors)
        dload_id = subcase.get_int_parameter('DLOAD')
        fem.get_reduced_dloads(dload_id)
        #if 'LOADSET' in subcase:
            #raise NotImplementedError('LOADSET & DLOAD -> LSEQ')
        if 'IC' in subcase:
            ierror = _check_initial_conditions(fem, subcase, sol, ierror, nerrors)

        # DLOAD (case)   -> dynamic loads -> DLOAD, RLOAD1, RLOAD2, TLOAD1, TLOAD2, ACSRCE
        # LOADSET (case) -> static load sequence - > LSEQ
        # LSEQ (bulk)    -> sequence of static load sets
        # IC (case)      -> points to TIC (initial conditions)
        #
        # TYPE 0 (LOAD)
        #  - no LOADSET -> DAREA, static, thermal load entry
        #  -    LOADSET -> static, thermal loads as specified by LSEQ
        # TYPE 1/2/3 (DISP, VELO, ACCE)
        #  - no LOADSET -> SPCD
        #  -    LOADSET -> SPCDs as specified by LSEQ
        loads, scale_factors = fem.get_reduced_dloads(dload_id)
        #fem.log.info('scale_factors=%s loads=%s' % (scale_factors, loads))

        if sol in {108, 111}:  # direct frequency, modal frequency
            for load2, scale_factor in zip(loads, scale_factors):
                freq_id = subcase.get_int_parameter('FREQ')
                freqs: list[FREQS] = fem.frequencies[freq_id]
                for freq in freqs:
                    if freq.type in {'FREQ', 'FREQ1', 'FREQ2'}:
                        fmax = freq.freqs[-1]
                        force = load2.get_load_at_freq(fmax) * scale_factor
                        del force
        elif sol in {118}:
            # 118: Cyclic direct frequency response
            for load2, scale_factor in zip(loads, scale_factors):
                force = load2.get_load_at_freq(0.) * scale_factor
        elif sol in {146}:
            # 146: gust
            if 'RANDOM' in subcase:
                # frequency
                for load2, scale_factor in zip(loads, scale_factors):
                    force = load2.get_load_at_freq(0.) * scale_factor
            else:
                # transient
                for load2, scale_factor in zip(loads, scale_factors):
                    force = load2.get_load_at_time(0.) * scale_factor
                    del force
        elif sol in {109, 112, 129, 159, 400, 401, 601, 700}:
            # 109: direct transient (time linear)
            # 112: modal transient
            # 129: time nonlinear
            # 159: thermal nonlinear
            # 400:
            # 401: NX nonlinear???
            # 601:
            # 700:
            for load2, scale_factor in zip(loads, scale_factors):
                force = load2.get_load_at_time(0.) * scale_factor
        elif sol == 200:
            pass
        else:
            # 112-
            fem.log.warning(f'solution={sol}; DLOAD is not supported')

        #print(loads)
    if 'NLPARM' in subcase:
        allowed_sols = [66, 101, 106, 153, 400, 600, 700]
        ierror = check_sol(sol, subcase, allowed_sols, 'NLPARM', log, ierror, nerrors)
        nlparm_id = subcase.get_int_parameter('NLPARM')
        unused_nlparm = fem.NLParm(nlparm_id, f', which is required for {subcase}')
        del unused_nlparm
    return ierror


def _check_initial_conditions(fem: BDF, subcase: Subcase, sol: int | str,
                              ierror: int, nerrors: int) -> int:
    """
    Checks the IC(option)=n case control entry (with a DLOAD)

    IC options:
      - PHYSICAL (default): n is the TIC set for structural analysis
        (SOL 109, 129, 601, 701) or the TEMP/TEMPD set for heat transfer
        (SOL 159)
      - MODAL: n is the TIC set for modal transient (SOL 112)
      - STATSUB: n is the ID of a static subcase (SOL 109, 112)
      - TZERO: n is a dummy value that is not used

    IC=0 means no initial conditions.

    Notes
    -----
    In SOL 200, the solution type comes from ANALYSIS, so only the
    referenced set is checked.

    """
    log = fem.log
    ic_val, options = subcase.get_parameter('IC')
    ic_val = int(ic_val)
    option = options[0].upper() if options else 'PHYSICAL'
    if ic_val == 0 or option == 'TZERO':
        return ierror
    log.debug(f'IC({option})={ic_val}')

    msg = ''
    if option == 'STATSUB':
        allowed_sols = {109, 112, 200}
        if ic_val not in fem.subcases:
            msg = (f'IC(STATSUB)={ic_val} is not a subcase; '
                   f'subcases={sorted(fem.subcases)}\n{subcase}')
    elif option in {'PHYSICAL', 'MODAL'}:
        allowed_sols = {109, 112, 129, 159, 200, 601, 701}
        if sol == 159:
            # heat transfer -> TEMP/TEMPD
            if ic_val not in fem.loads and ic_val not in fem.tempds:
                msg = (f'IC={ic_val} is not a TEMP/TEMPD set for SOL 159; '
                       f'TEMPD={sorted(fem.tempds)}\n{subcase}')
        elif ic_val not in fem.tics:
            msg = (f'IC({option})={ic_val} is not a TIC set; '
                   f'tics={sorted(fem.tics)}\n{subcase}')
    else:
        allowed_sols = set()
        msg = f'IC option={option!r} is not in [PHYSICAL, MODAL, STATSUB, TZERO]\n{subcase}'

    if not msg and sol not in allowed_sols:
        msg = f'IC({option}) is not valid in sol={sol}; allowed_sols={sorted(allowed_sols)}\n{subcase}'
    if msg:
        log.error(msg)
        ierror = stop_if_max_error(msg, RuntimeError, ierror, nerrors)
    return ierror


def _check_case_parameters_aero(subcase: Subcase, fem: BDF, sol: int,
                                ierror: int=0, nerrors: int=100,
                                stop_on_failure: bool=True,
                                quiet: bool=False) -> int:
    """helper method for ``_check_case_parameters``"""
    #assert isinstance(sol, int), sol
    log = fem.log
    if 'TRIM' in subcase:
        trim_id = subcase.get_int_parameter('TRIM')
        if trim_id not in fem.trims:
            msg = (
                f'SOL={sol}\n'
                f'TRIM = {trim_id}\n'
                f'trims={fem.trims}\n'
                f'subcase:\n{subcase}')
            log_error(sol, [144, 200], msg, log)
        else:
            trim = fem.trims[trim_id]
            suport1 = None
            if 'SUPORT1' in subcase:
                suport_id = subcase.get_int_parameter('SUPORT1')
                suport1 = fem.suport1[suport_id]
            try:
                trim.verify_trim(
                    fem.suport, suport1, fem.aestats, fem.aeparams,
                    fem.aelinks, fem.aesurf, xref=True)
            except RuntimeError:
                if stop_on_failure or ierror == nerrors:
                    raise
                ierror += 1
                exc_info = sys.exc_info()
                traceback.print_exception(*exc_info)
                #traceback.print_stack()
                #fem.log.error(e.msg)
                #raise
            assert 'DIVERG' not in subcase, subcase
            #allowed_sols = [144, 200]

    if 'DIVERG' in subcase:
        value = subcase.get_int_parameter('DIVERG')
        assert value in fem.divergs, 'value=%s\n divergs=%s\n subcase:\n%s' % (value, str(fem.divergs), str(subcase))
        assert 'TRIM' not in subcase, subcase
        #allowed_sols = [144, 200]

    if 'FMETHOD' in subcase:
        # FLUTTER
        fmethod_id: int = subcase.get_int_parameter('FMETHOD')
        unused_fmethod = fem.flutters[fmethod_id]
        allowed_sols = [145, 200]
        ierror = check_sol(sol, subcase, allowed_sols, 'FMETHOD', log, ierror, nerrors)
        del unused_fmethod
    return ierror


def test_get_cards_by_card_types(model: BDF) -> None:
    """Verifies the ``model.get_cards_by_card_types`` method works"""
    # setup to remove hackish cards
    card_types = list(model.card_count.keys())
    removed_cards = []
    for card_type in ['ENDDATA', 'INCLUDE', 'JUNK']:
        if card_type in model.card_count:
            removed_cards.append(card_type)
    for removed_card in removed_cards:
        card_types.remove(removed_card)

    removed_cards = []
    for card_type in card_types:
        if card_type not in model.cards_to_read:
            try:
                removed_cards.append(card_type)
                #print('removed %s' % card_type)
            except ValueError:
                msg = 'card_type=%s cant be removed' % card_type
                raise ValueError(msg)
    for removed_card in removed_cards:
        card_types.remove(removed_card)

    # we now have a list of card types we would like to extract
    # we'll get the associated cards
    card_dict = model.get_cards_by_card_types(card_types,
                                              reset_type_to_slot_map=False)
    for card_type, cards in card_dict.items():
        for card in cards:
            msg = 'this should never crash here...card_type=%s card.type=%s' % (
                card_type, card.type)
            if card_type != card.type and card_type + '1' != card.type:
                raise RuntimeError(msg)


def compute(cards1: dict[str, int],
            cards2: dict[str, int], quiet: bool=False) -> None:
    """Computes the difference between two dictionaries to data is the same"""
    card_keys1 = set(cards1.keys())
    card_keys2 = set(cards2.keys())
    all_keys = card_keys1.union(card_keys2)
    diff_keys1 = list(all_keys.difference(card_keys1))
    diff_keys2 = list(all_keys.difference(card_keys2))

    list_keys1 = list(card_keys1)
    list_keys2 = list(card_keys2)
    msg = ''
    if diff_keys1 or diff_keys2:
        msg = 'diff_keys1=%s diff_keys2=%s' % (diff_keys1, diff_keys2)

    for key in sorted(all_keys):
        msg = ''
        if key in list_keys1:
            value1 = cards1[key]
        else:
            value1 = 0

        if key in list_keys2:
            value2 = cards2[key]
        else:
            value2 = 0

        star = ' ' if key == 'INCLUDE' else '*'
        msg += f'   {star}key={key:-7s} value1={value1:<7d} value2={value2:<7d}\n'
        msg = msg.rstrip()
        if msg:
            print(msg)


def parse_args(argv: Optional[list[str]]=None) -> dict[str, Any]:
    """test_bdf argument parser"""
    if argv is None:
        argv = sys.argv[1:]  # same as argparse
        #print('get_inputs; argv was None -> %s' % argv)
    else:
        # drop the pyNastranGUI; same as argparse
        argv = argv[1:]

    encoding = sys.getdefaultencoding()
    import argparse
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('BDF_FILENAME', help='path to BDF/DAT/NAS file',
                               type=str)
    parent_parser.add_argument('-v', '--version', action='version',
                               version=pyNastran.__version__)

    #nargs : str/int
    #   * : 0 or more
    #   + : one or more
    #   ? : optional
    #   int : int values
    # --------------------------------------------------------------------------
    # Options
    xref_safe_group = parent_parser.add_mutually_exclusive_group()
    xref_safe_group.add_argument(
        '-x', '--xref', action='store_false',
        help='disables cross-referencing and checks of the BDF (default=True -> on)')
    xref_safe_group.add_argument(
        '--safe', action='store_true',
        help='Use safe cross-reference (default=False)')

    parent_parser.add_argument(
        '--csv', action='store_true',
        help='write the BDF as a CSV (default=False)')
    parent_parser.add_argument(
        '-p', '--punch', action='store_true',
        help='disables reading the executive and case control decks in the BDF\n'
        '(default=False -> reads entire deck)')

    stop_check_group = parent_parser.add_mutually_exclusive_group()
    stop_check_group.add_argument(
        '-c', '--check', action='store_true',
        help='disables BDF checks.  Checks run the methods on \n'
        '                 every element/property to test them.  May fails if a \n'
        '                 card is fully not supported (default=False)')
    stop_check_group.add_argument('--stop', action='store_true',  # dev
                                  help='Stop after first read/write (default=False)\n')

    width_group = parent_parser.add_mutually_exclusive_group()
    width_group.add_argument(
        '-l', '--large', action='store_true',
        help='writes the BDF in large field, single precision format (default=False)')
    width_group.add_argument(
        '-d', '--double', action='store_true',
        help='writes the BDF in large field, double precision format (default=False)')

    version_group = parent_parser.add_mutually_exclusive_group()

    version_group_map = {
        '--msc': 'Assume MSC Nastran (default=True)',
        '--nx': 'Assume NX Nastran/Simcenter (default=False)',
        # '--zona': 'Assume ZONA (default=True)',
        '--zaero': 'Assume ZAERO (default=True)',
        '--optistruct': 'Assume Altair OptiStruct (default=False)',
        '--mystran': 'Assume Mystran (default=False)',
    }
    for version, help_msg in version_group_map.items():
        version_group.add_argument(
            version, action='store_true',
            help=help_msg)

    # parent_parser.add_argument(
    #    '-L', '--loads', action='store_false',
    #     help='Disables forces/moments summation for the different subcases (default=True)')

    parent_parser.add_argument('-e', '--nerrors', default=100, type=int,
                               help='Allow for cross-reference errors (default=100)')
    parent_parser.add_argument('--encoding', default=encoding, type=str,
                               help=f'the encoding method (default={encoding!r})\n')
    #parent_parser.add_argument('--skip_nominal', action='store_true',
                               #help='Skip the nominal model comparison (default=False)')

    parent_parser.add_argument('--skip_loads', action='store_true',
                               help='Skip loads calcuations (default=False)')
    parent_parser.add_argument('--skip_mass', action='store_true',
                               help='Skip mass calcuations (default=False)')
    parent_parser.add_argument('--skip_aero', action='store_true',
                               help='Skip the processing of the caero mesh (default=False)')
    parent_parser.add_argument('--skip_skin', action='store_true',
                               help='Skip the solid skinning (default=False)')
    parent_parser.add_argument('--skip_mcid', action='store_true',
                               help='Skip the material coordinate system exporting (default=False)')
    parent_parser.add_argument('--skip_eid_checks', action='store_true',
                               help='Skip the element checks (default=False)')
    parent_parser.add_argument(
        '--skip_all', action='store_true',
        help='Skip all the above flags (loads, mass, aero, etc.; not skip_cards (default=False)')
    parent_parser.add_argument(
        '--no_similar_eid', action='store_true',
        help='No duplicate eids among elements, rigids, and masses (default=False)')
    parent_parser.add_argument('--lax', action='store_true',
                               help='use the lax card parser (default=False)')
    parent_parser.add_argument(
        '--nosort', action='store_true',
        help='Dont sort the nodes, elements, ... (default=False -> sort)')
    parent_parser.add_argument(
        '--notabs', action='store_true',
        help='Dont allow tabs (default=False -> allow tabs)')
    parent_parser.add_argument(
        '--breakdown', action='store_false',
        help='Run a mass breakdown (default=False -> no breakdown)')

    parent_parser.add_argument('--duplicate', action='store_true',
                               help='overwrite duplicates; takes the later card (default=False)')
    parent_parser.add_argument(
        '--ifile', action='store_true',
        help='gives you better log messages when things are bad (default=False)')
    parent_parser.add_argument('--nocomments', action='store_true',
                               help='removes the comments (default=False)')
    parent_parser.add_argument('-q', '--quiet', action='store_true',
                               help='prints debug messages (default=False)')
    # --------------------------------------------------------------------------
    #'Developer:\n'
    parent_parser.add_argument('--crash', nargs=1, type=str,
                               help='Crash on specific cards (e.g. CGEN,EGRID)')
    parent_parser.add_argument('--skip_cards', nargs=1, type=str,
                               help="Define cards to skip (e.g. 'DMI,RBE2')")
    parent_parser.add_argument('--remove_cards', nargs=1, type=str,
                               help="Define cards to remove_cards (e.g. 'DMI,RBE2')")

    parent_parser.add_argument('--dumplines', action='store_true',
                               help='Writes the BDF exactly as read with the INCLUDEs processed\n'
                               '(pyNastran_dump.bdf)')
    parent_parser.add_argument('--dictsort', action='store_true',
                               help='Writes the BDF exactly as read with the INCLUDEs processed\n'
                               '(pyNastran_dict.bdf)')
    parent_parser.add_argument('--profile', action='store_true',
                               help='Profiles the code (default=False)\n')
    parent_parser.add_argument('--pickle', action='store_true',
                               help='Pickles the data objects (default=False)\n')
    parent_parser.add_argument('--hdf5', action='store_true',
                               help='Save/load the BDF in HDF5 format')
    parent_parser.add_argument('--obj', action='store_true',
                               help='Write an obj file')

    usage, args, examples = get_test_bdf_usage_args_examples(encoding)

    # --------------------------------------------------------------------------

    #argv
    #print(argv)
    from pyNastran.utils.arg_handling import (
        replace_args, argparse_to_dict, update_message)  # swap_key
    update_message(parent_parser, usage, args, examples)

    # try:
    #     args = parent_parser.parse_args(args=argv)
    # except SystemExit:
    #     fobj = StringIO()
    #     #args = parent_parser.format_usage()
    #     parent_parser.print_usage(file=fobj)
    #     args = fobj.getvalue()
    #     raise
    replace_map = {
        '--skip_eid_check': '--skip_eid_checks',
        '--skip_load': '--skip_loads',
        '--skip_mcids': '--skip_mcid',
        '--no_similar_eids': '--no_similar_eid',
        '--notab': '--notabs',
        '--dumpline': '--dumplines',
    }
    argv = replace_args(argv, replace_map)
    args = parent_parser.parse_args(args=argv)

    args2 = argparse_to_dict(args)
    _set_version(args2)
    # optional_args = [
    #     'double', 'large', 'crash', 'quiet', 'profile',
    #     'xref', 'safe', 'check', 'punch', 'loads', 'stop', 'encoding',
    #     'dumplines', 'dictsort', 'nerrors', 'pickle', 'hdf5',
    # ]
    # for arg in optional_args:
    #     swap_key(args2, arg, '--' + arg)
    return args2


def log_error(sol: int | str, error_solutions: list[int],
              msg: str, log: SimpleLogger) -> None:
    """raises for the ``error_solutions``; warns otherwise"""
    if sol in error_solutions:
        raise RuntimeError(msg)
    else:
        log.warning(msg)


def _set_version(args: dict[str, Any]) -> None:
    """sets the version flag"""
    if args['msc']:
        version = 'msc'
    elif args['nx']:
        version = 'nx'
    # elif args['zona']:
    #     version = 'zona'
    elif args['zaero']:
        version = 'zaero'
    elif args['optistruct']:
        version = 'optistruct'
    elif args['mystran']:
        version = 'mystran'
    else:
        version = None
    args['version'] = version
    for name in ['msc', 'nx', 'optistruct', 'mystran', 'zona', 'zaero']:
        if name in args:
            del args[name]

def _get_cards(data: dict[str, Any], name: str) -> list[str]:
    """
    Splits a CSV card list from an argparse ``nargs=1`` option
    (e.g., ``--crash GRIDG,CGEN``) into ['GRIDG', 'CGEN']

    """
    if data[name] is None:
        return []
    cards_str = ','.join(data[name])
    return [card.strip().upper() for card in cards_str.split(',') if card.strip()]

# defaults
#check        = False
#crash        = None
#dictsort     = False
#double       = False
#dumplines    = False
#encoding     = None
#hdf5         = False
#help         = False
#large        = False
#loads        = True
#nerrors      = 100
#pickle       = False
#profile      = False
#punch        = False
#quiet        = False
#safe         = False
#stop         = False
#version      = False
#xref         = True


def get_test_bdf_usage_args_examples(encoding: str) -> tuple[str, str, str]:
    """helper method"""
    formats = '--msc|--nx|--optistruct|--zaero|--mystran'

    options_short = (
        '\n  [options] = [-e E] [--encoding ENCODE] [-q] [--dumplines] [--dictsort]\n'
        f'              [--crash C] [--pickle] [--profile] [--hdf5] [--obj] [{formats}]\n'
        #  [--filter_unused]
        f'              [--lax] [--nosort] [--duplicate] [skip_cards CARDS] [remove_cards CARDS] [--ifile]\n'
        f'              [--skip_all] [--skip_loads] [--skip_mass] [--skip_aero] [--skip_skin]\n'
        f'              [--skip_mcid] [--skip_eid_checks] [--csv]\n'
    )
    usage = (
        "Usage:\n"
        '  test_bdf [-x | --safe] [-p] [-c]             BDF_FILENAME [options]\n'
        '  test_bdf [-x | --safe] [-p] [-c] [--double]  BDF_FILENAME [options]\n'
        '  test_bdf [-x | --safe] [-p] [-c] [--large]   BDF_FILENAME [options]\n'
        '  test_bdf               [-p]                  BDF_FILENAME [options]\n'
        '  test_bdf [-x | --safe] [-p] [--stop]         BDF_FILENAME [options]\n'
        '  test_bdf -h | --help\n'
        '  test_bdf -v | --version\n' +
        options_short

        #"  test_bdf [-q] [-p] [-o [<VAR=VAL>]...] BDF_FILENAME\n"
    )

    options = (
        'Options:\n'
        '  -x, --xref     disables cross-referencing and checks of the BDF\n'
        '                 (default=True -> on)\n'
        '  --safe         Use safe cross-reference (default=False)\n'
        '  -p, --punch    disables reading the executive and case control decks in the BDF\n'
        '                 (default=False -> reads entire deck)\n'
        '  -c, --check    disables BDF checks.  Checks run the methods on\n'
        '                 every element/property to test them.  May fails if a\n'
        '                 card is fully not supported (default=False)\n'
        '  --lax          dont be strict on float parsing\n'
        '  --duplicate    overwrite duplicate GRIDs\n'
        '  --ifile        gives you better log messages when things are bad\n'
        '  -l, --large    writes the BDF in large field, single precision format (default=False)\n'
        '  -d, --double   writes the BDF in large field, double precision format (default=False)\n'
        '  --csv          writes the BDF in CSV format; partial (default=False)\n'
        '  --no_similar_eid   No duplicate eids among elements, rigids, and masses\n'
        # '  --filter_unused       Filters unused cards\n'
        '  -e E, --nerrors E  Allow for cross-reference errors (default=100)\n'
        f'  --encoding ENCODE  the encoding method (default=None -> {encoding!r})\n' +
        '  -q, --quiet        prints debug messages (default=False)\n'
    )
    dev_options = (
        'Developer:\n'
        '  --crash C     Crash on specific cards (e.g. CGEN,EGRID)\n'
        '  --stop        Stop after first read/write (default=False)\n'
        '  --dumplines   Writes the BDF exactly as read with the INCLUDEs processed\n'
        '                (pyNastran_dump.bdf)\n'
        '  --dictsort    Writes the BDF exactly as read with the INCLUDEs processed\n'
        '                (pyNastran_dict.bdf)\n'
        '  --nosort      Dont sort the nodes, elements, ... (default=False -> sort)\n'
        '  --notabs      Dont allow tabs (default=False -> allow tabs)\n'
        '  --breakdown   Run a rass breakdown (default=False -> no breakdown)\n'
        '  --profile     Profiles the code (default=False)\n'
        '  --pickle      Pickles the data objects (default=False)\n'
        '  --hdf5        Save/load the BDF in HDF5 format\n'
        '  --obj         Write an obj file (default=False)\n'
        '  --msc         Assume MSC Nastran\n'
        '  --nx          Assume NX Nastran\n'
        '  --optistruct  Assume OptiStruct\n'
        '  --mystran     Assume Mystran\n'
        '  --skip_all    Skip all the above flags (loads, mass, aero, etc.; not skip_cards) '
        '(default=False)\n'
        '  --skip_loads   Skip the loads summation calculations (default=False)\n'
        '  --skip_mass    Skip the mass properties calculations (default=False)\n'
        '  --skip_aero    Skip the processing of the caero mesh (default=False)\n'
        '  --skip_skin    Skip the solid skinning (default=False)\n'
        '  --skip_mcid         Skip the material coordinate system exporting (default=False)\n'
        '  --skip_eid_checks   Skip some element checks (default=False)\n'
        "  --skip_cards   CARDS  CSV list of cards to not parse (e.g., 'DMI,RBE2')\n"
        "  --remove_cards CARDS  CSV list of cards to remove after skipping (e.g., 'DMI,RBE2')\n"
        "  --ifile        save the file structure for better error messages\n"
        '\n'
        'Info:\n'
        '  -h, --help     show this help message and exit\n'
        "  -v, --version  show program's version number and exit\n"
        '\n'
    )

    args = (
        '\n'
        'Positional Arguments:\n'
        '  BDF_FILENAME   path to BDF/DAT/NAS file\n'
        '\n' +
        options +
        '\n' +
        dev_options +
        '\n'
    )
    _check_argparse_options(usage, options, dev_options)

    examples = (
        'Examples\n'
        '--------\n'
        '  test_bdf fem.bdf\n'
        '  test_bdf --xref fem.bdf\n'
    )
    return usage, args, examples


def _check_argparse_options(usage: str, options: str, dev_options: str) -> None:
    """warns if a flag in the help is missing from the usage"""
    all_options = options + dev_options

    missing_flags = []
    for line in all_options.split('\n'):
        line = line.strip()
        if not line.startswith('-'):
            continue
        base = line.split('  ', 1)[0]
        #print(f'base = {base!r}')
        if ',' in base:
            sline = [basei.strip() for basei in base.split(',')]
            #print(f'  sline = {sline!r}')
            flags = []
            for slinei in sline:
                if ' ' in slinei:
                    sline2 = slinei.split(' ')
                    #print(f'  slinei = {slinei!r}')
                    #print(f'    sline2 = {sline2}')
                    flags.append(sline2[0])
                else:
                    flags.append(slinei)
        else:
            flags = base.split(' ')[0]
        #print(f'  flags = {flags!r}')

        for flag in flags:
            if flag in usage:
                pass
            break
        else:
            missing_flags.append(flags)

    log = SimpleLogger(level='warning')
    if missing_flags:
        for flags in missing_flags:
            log.warning(f'couldnt find flags={flags}')
        log.warning(usage)
    # else:
    #     log.warning('No missing flags')


def main(argv: Optional[list[str]]=None, cleanup: bool=False) -> None:
    """The main function for the command line ``test_bdf`` script."""
    if argv is None:  # pragma: no cover
        argv = sys.argv

    data = parse_args(argv)
    debug = True
    quiet = data['quiet']
    if quiet:
        debug = None
    else:
        for key, value in sorted(data.items()):
            print("%-12s = %r" % (key.strip('--'), value))

    import time
    time0 = time.time()

    #data['run_nominal'] = not data['skip_nominal']
    run_all = not data['skip_all']
    data['run_loads'] = not data['skip_loads'] and run_all
    data['run_mass'] = not data['skip_mass'] and run_all
    data['run_export_caero'] = not data['skip_aero'] and run_all
    data['run_skin_solids'] = not data['skip_skin'] and run_all
    data['run_mass_breakdown'] = not data['breakdown'] and run_all
    data['run_eid_checks'] = not data['skip_eid_checks'] and run_all
    data['run_mcid'] = not data['skip_mcid'] and run_all
    allow_similar_eid = not data['no_similar_eid']
    #print(f'allow_similar_eid = {allow_similar_eid}')

    remove_cards = _get_cards(data, 'remove_cards')
    skip_cards = _get_cards(data, 'skip_cards')

    save_file_structure = data['ifile']
    sort_cards = not data['nosort']
    allow_tabs = not data['notabs']
    nocomments = data['nocomments']
    is_csv = data['csv']
    assert is_csv is False, is_csv

    is_double = False
    if data['double']:
        size = 16
        is_double = True
    elif data['large']:
        size = 16
    else:
        size = 8

    #print(data)
    # e.g., --crash GRIDG,CGEN -> crash when those cards are found
    crash_cards = _get_cards(data, 'crash')

    run_kwargs = {
        'debug': debug,
        'xref': data['xref'],
        'check': not data['check'],
        'punch': data['punch'],
        'size': size,
        'is_double': is_double,
        'sum_load': data['run_loads'],
        'run_mass': data['run_mass'],
        'run_export_caero': data['run_export_caero'],
        'run_skin_solids': data['run_skin_solids'],
        'run_mass_breakdown': data['run_mass_breakdown'],
        'run_dependent_checks': True,
        'run_eid_checks': data['run_eid_checks'],
        'run_mcid': data['run_mcid'],
        'run_extract_bodies': False,
        'allow_similar_eid': allow_similar_eid,
        'skip_cards': skip_cards,
        'remove_cards': remove_cards,
        'save_file_structure': save_file_structure,
        'is_lax_parser': data['lax'],
        'allow_duplicates': data['duplicate'],
        'is_csv': is_csv,
        'sort_cards': sort_cards,
        'allow_tabs': allow_tabs,
        'stop': data['stop'],
        'nocomments': nocomments,
        'quiet': quiet,
        'dumplines': data['dumplines'],
        'dictsort': data['dictsort'],
        'nerrors': data['nerrors'],
        'encoding': data['encoding'],
        'crash_cards': crash_cards,
        'run_pickle': data['pickle'],
        'safe_xref': data['safe'],
        'write_hdf5': data['hdf5'],
        'write_obj': data['obj'],
        'version': data['version'],
        'print_stats': True,
        'stop_on_failure': False,
        'cleanup': cleanup,
    }
    bdf_filename = data['BDF_FILENAME']
    if data['profile']:
        import pstats
        import cProfile
        prof = cProfile.Profile()
        prof.runcall(run_bdf, '.', bdf_filename, **run_kwargs)
        prof.dump_stats('bdf.profile')

        stats = pstats.Stats('bdf.profile')
        stats.sort_stats('tottime')  # time in function
        # stats.sort_stats('cumtime')  # time in function & subfunctions
        stats.strip_dirs()
        stats.print_stats(40)
    else:
        run_bdf('.', bdf_filename, **run_kwargs)
    if not quiet:
        print("total time:  %.2f sec" % (time.time() - time0))


# command-line / helper functions, not pytest tests (pytest collects any
# test_* name in a test_*.py file, including `main as test_op2` imports)
main.__test__ = False
test_bdf.__test__ = False
test_get_cards_by_card_types.__test__ = False


if __name__ == '__main__':  # pragma: no cover
    main()
