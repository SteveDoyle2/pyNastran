#pylint: disable=W0201,W0223,R0901,R0902,R0904
"""
Defines the main OP2 class.  Defines:

 - read_op2(op2_filename=None, combine=True, subcases=None,
            exclude_results=None, include_results=None,
            log=None, debug=True, debug_file=None, build_dataframe=False,
            skip_undefined_matrices=True, mode='msc', encoding=None)

 - OP2(debug=True, log=None, debug_file=None, mode='msc')
   - build_dataframe()
   - combine_results(combine=True)
   - create_objects_from_matrices()
   - object_attributes(mode='public', keys_to_skip=None, filter_properties=False)
   - object_methods(mode='public', keys_to_skip=None)
   - print_subcase_key()
   - read_op2(op2_filename=None, combine=True, build_dataframe=False,
              skip_undefined_matrices=False, encoding=None)
   - set_mode(mode)
   - transform_displacements_to_global(i_transform, coords, xyz_cid0=None, debug=False)
   - transform_gpforce_to_global(nids_all, nids_transform, i_transform, coords, xyz_cid0=None)

"""
from __future__ import annotations
import sys
from collections import defaultdict
from pickle import load, dump, dumps
from typing import Optional, Any, TYPE_CHECKING

import numpy as np

#import pyNastran
from pyNastran import IS_CI
from pyNastran.utils import (
    object_attributes, object_methods, ipython_info, PathLike, temporary_log_level)
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.utils.scipy_sparse_utils import USE_SPARRAY_DEFAULT

from pyNastran.f06.errors import FatalError
from pyNastran.op2.errors import (SortCodeError, DeviceCodeError,
                                  FortranMarkerError, SixtyFourBitError,
                                  OverwriteTableError, EmptyRecordError)
from pyNastran.op2.writer.op2_writer import OP2Writer
#from pyNastran.op2.op2_interface.op2_f06_common import Op2F06Attributes
from pyNastran.op2.op2_interface.types import NastranKey
from pyNastran.op2.op2_interface.op2_scalar import OP2_Scalar
from pyNastran.op2.op2_interface.op2_directory import (
    OP2Directory, OP2DataBlock, get_op2_directory,
)
from pyNastran.op2.op2_interface.transforms import (
    transform_displacement_to_global, transform_gpforce_to_globali,
    transform_displacement_global_to_local)
from pyNastran.utils import check_path
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.utils.h5_tables import File as H5File
    from cpylog import SimpleLogger
    from pyNastran.op2.op2_geom import OP2Geom


class OP2(OP2_Scalar, OP2Writer):
    stop_on_op2_missed_table = False
    _properties = ['is_real', 'is_complex', 'is_random',
                   '_sort_method', 'is_sort1', 'is_sort2',
                   'matrix_tables', 'table_name_str']

    def __init__(self,
                 debug: Optional[bool]=True,
                 log: Any=None,
                 debug_file: Optional[PathLike]=None,
                 mode: Optional[str]=None,
                 revision: str='',
                 use_sparray: Optional[bool]=None) -> None:
        """
        Initializes the OP2 object

        Parameters
        ----------
        debug : bool/None; default=True
            used to set the logger if no logger is passed in
                True:  logs debug/info/warning/error messages
                False: logs info/warning/error messages
                None:  logs warning/error messages
        log : Log()
            a logging object to write debug messages to
         (.. seealso:: import logging)
        debug_file : str; default=None (No debug)
            sets the filename that will be written to
        mode : str; default=None -> 'msc'
            {msc, nx}
        revision : str; default=None
            the nastran revision (e.g., XXXXXXXX, 2412.5)

        """
        # Nastran closes the file properly 99.9% of the time, but when working
        # with DMAP, it may not. Rather than fighting it, I've given it :)
        #
        # In general, this should be False because it does a pretty solid job
        # of catching Fatal Errors (assuming you didn't fail on a GEOMCHECK).
        self.stop_on_unclosed_file = True
        self.allow_empty_records = False

        # separate table_passer crasher; previously controlled by is_release
        # TODO: currently no warn option
        self.stop_on_op2_table_passer = False

        ## True=turns on skipping of tables that aren't supported
        # a missed table refers to the not_implemented_error_or_skip method
        self.warn_on_op2_missed_table = True

        # stop takes priority; previously controlled by is_release
        # a missed table refers to the not_implemented_error_or_skip method
        self.stop_on_op2_missed_table = type(self).stop_on_op2_missed_table

        # raise NotImplementedError on unparsed geometry cards (unknown keys in
        # _read_geom_4 or cards mapped to _read_fake / _read_fake_nx)
        self.stop_on_unparsed_geom_card = False

        # you can pass a few more tests if you add the OP2 table name (i.e., OUGV1)
        # to the result key, but rarely do you want to do it
        self.use_table_name_in_code = False

        # flag that you can disable
        self.read_matpool = True

        # sparse matrix format: False -> scipy.sparse.*_matrix, True -> scipy.sparse.*_array
        # automatically switches to sparray on scipy >= 2.2
        self.use_sparray: bool = (
            USE_SPARRAY_DEFAULT if use_sparray is None else bool(use_sparray)
        )

        self.encoding = None
        self.mode = mode
        self._nastran_format = ''
        if mode is not None:
            self.set_mode(mode)
        if revision:
            self._nastran_revision = revision
        make_geom = False

        # Interlacing only applies to 64-bit strings
        #   Non-interlaced string:
        #    - 'ABCDEFGH        '
        #   Interlaced string:
        #    - 'ABCD    EFGH    '
        # MSC likes to be different, so they interlace, while
        # NX does not. Non-interlaced strings are easier to parse.
        self.is_interlaced = True
        assert make_geom is False, make_geom
        OP2_Scalar.__init__(self, debug=debug, log=log, debug_file=debug_file)
        self.ask = False
        self.post = None
        self.table_count = defaultdict(int)
        # self._set_mode(mode)

        # hackery to fix the version
        if self._nastran_format == '':
            self._nastran_format = None


    def __del__(self) -> None:
        if hasattr(self, 'h5_file') and self.h5_file is not None:
            self.h5_file.close()

    def set_revision_from_model(self, model: OP2, revision: str='') -> None:
        if revision:
            self._nastran_revision = revision
        else:
            self._nastran_revision = model._nastran_revision

    def object_attributes(self, mode: str='public',
                          keys_to_skip: Optional[list[str]]=None,
                          filter_properties: bool=False) -> list[str]:
        """
        List the names of attributes of a class as strings. Returns public
        attributes as default.

        Parameters
        ----------
        mode : str
            defines what kind of attributes will be listed
            * 'public' - names that do not begin with underscore
            * 'private' - names that begin with single underscore
            * 'both' - private and public
            * 'all' - all attributes that are defined for the object
        keys_to_skip : list[str]; default=None -> []
            names to not consider to avoid deprecation warnings

        Returns
        -------
        attribute_names : list[str]
            sorted list of the names of attributes of a given type or None
            if the mode is wrong

        """
        if keys_to_skip is None:
            keys_to_skip = []

        #my_keys_to_skip = []
        my_keys_to_skip = _get_keys_to_skip(self)

        # get rid of deprecation warnings
        with temporary_log_level(self.log, 'ERROR'):
            out = object_attributes(self, mode=mode, keys_to_skip=keys_to_skip+my_keys_to_skip,
                                    filter_properties=filter_properties)
        return out

    def object_methods(self, mode: str='public',
                       keys_to_skip: Optional[list[str]]=None) -> list[str]:
        """
        List the names of methods of a class as strings. Returns public methods
        as default.

        Parameters
        ----------
        obj : instance
            the object for checking
        mode : str
            defines what kind of methods will be listed
            * "public" - names that do not begin with underscore
            * "private" - names that begin with single underscore
            * "both" - private and public
            * "all" - all methods that are defined for the object
        keys_to_skip : list[str]; default=None -> []
            names to not consider to avoid deprecation warnings

        Returns
        -------
        method : list[str]
            sorted list of the names of methods of a given type
            or None if the mode is wrong

        """
        if keys_to_skip is None:
            keys_to_skip = []
        #my_keys_to_skip = []
        my_keys_to_skip = _get_keys_to_skip(self)

        # get rid of deprecation warnings
        with temporary_log_level(self.log, 'ERROR'):
            out = object_methods(self, mode=mode, keys_to_skip=keys_to_skip+my_keys_to_skip)
        return out

    def __eq__(self, op2_model: OP2) -> bool:
        """
        Diffs the current op2 model vs. another op2 model.
        Crashes if they're not equal.
        """
        try:
            is_equal = self.assert_op2_equal(op2_model,
                                             stop_on_failure=True, debug=False)
        except (AssertionError, ValueError):
            is_equal = False
            raise
        return is_equal

    def assert_op2_equal(self, op2_model,
                         skip_results: Optional[list[str]]=None,
                         stop_on_failure: bool=True, debug: bool=False) -> bool:
        """
        Diffs the current op2 model vs. another op2 model.

        Parameters
        ----------
        op2_model : OP2()
            the model to compare to
        skip_results : list[str]; default=None -> []
            results that shouldn't be compred
        stop_on_failure : bool; default=True
            True : Crashes if they're not equal
            False : Go to the next object
        debug : bool; default=False
            give slightly more debugging messages

        Returns
        -------
        is_equal : bool
            are the objects equal?

        Raises
        ------
        AssertionError/ValueError : stop_on_failure=True and and error occurred
        NotImplementedError : this is a sign of an unsupported object

        """
        if skip_results is None:
            skip_results_set = set()
        else:
            skip_results_set = set(skip_results)
        del skip_results

        skip_results_set.update({'gpdt', 'bgpdt', 'eqexin', 'psds', 'superelement_tables', 'cstm'})

        if not self.read_mode == op2_model.read_mode:
            self.log.warning('self.read_mode=%s op2_model.read_mode=%s ... assume True' % (
                self.read_mode, op2_model.read_mode))
            return True

        warned_classes: list[str] = []
        table_types = self.get_table_types()
        for table_type in table_types:
            if table_type in skip_results_set or table_type.startswith('responses.'):
                continue
            # model.displacements
            adict = self.get_result(table_type)
            bdict = op2_model.get_result(table_type)
            if adict is None and bdict is None:
                continue

            # check number of subcases
            if len(adict) != len(bdict):
                self.log.warning('len(self.%s)=%s len(op2_model.%s)=%s' % (
                    table_type, len(adict), table_type, len(bdict)))
                if table_type == 'params':
                    continue
                if stop_on_failure:
                    return False
                continue

            # loop over each DisplacementArray
            for key, avalue in adict.items():
                if debug:
                    self.log.debug('working on %r subcase=%s' % (table_type, str(key)))

                # get the displacement for model B
                bvalue = bdict[key]
                is_equal = self._is_op2_case_equal(
                    table_type, key, avalue, bvalue,
                    warned_classes, stop_on_failure=stop_on_failure, debug=debug)
                if not is_equal and stop_on_failure:
                    return is_equal
        return True

    def _is_op2_case_equal(self, table_type: str,
                           key, a_obj, b_obj,
                           warned_classes: list[str],
                           stop_on_failure: bool=True,
                           debug: bool=False) -> bool:
        """
        Helper method for ``assert_op2_equal``

        Parameters
        ----------
        table_type : str
            the type of table (e.g., ``displacements``)
        key : subcase_id / tuple_obj
            subcase_id : int
                the subcase_id
            tuple_obj : tuple(???, ???, ...)
                the fancy tuple thingy that you see in single subcase buckling...

                subcase_id : int
                    the subcase_id
                sort_code : int
                    1 : SORT1
                    2 : SORT2
                title??? : str
                    the case title
                subtitle??? : str
                    the case subtitle
                superelement_id : str???
                    the superelement
                other terms???
                TODO: document better
        a_obj : Op2Object()
            a RealDisplacementArray, ComplexDisplacementArray, RealSolidStressArray, etc.
            for the self model
        b_obj : Op2Object()
            a RealDisplacementArray, ComplexDisplacementArray, RealSolidStressArray, etc.
            for the comparison model
        stop_on_failure : bool; default=True
            True : Crashes if they're not equal
            False : Go to the next object
        debug : bool; default=False
            give slightly more debugging messages

        Returns
        -------
        is_equal : bool
            are the objects equal?

        Raises
        ------
        AssertionError/ValueError : stop_on_failure=True and and error occurred
        NotImplementedError : this is a sign of an unsupported object

        """
        # check the name (e.g., RealDisplacementArray vs. ComplexDisplacementArray)
        aname = a_obj.__class__.__name__
        bname = b_obj.__class__.__name__
        if not aname == bname:
            self.log.warning(f'type(a)={aname} type(b)={bname}')
            return False

        if aname == 'PARAM':  # TODO: update this
            return True

        # does this ever hit?
        skip_names = [
            'Array', 'Eigenvalues', 'GridPointWeight', 'TRMBU', 'TRMBD',
            'FlutterResponse', 'CampbellData',
            # trim
            'TrimVariables',
            'TrimDerivatives', 'HingeMomentDerivatives',
            'ControlSurfacePositionHingeMoment',
            'AeroPressure', 'AeroForce',
        ]
        if aname in skip_names:
            if aname not in warned_classes:
                msg = f'{aname} is not an Array ... assume equal'
                self.log.warning(msg)
                warned_classes.append(aname)
            return True
        if not any(word in aname for word in skip_names):
            msg = f'{aname} is not an Array ... assume equal'
            self.log.warning(msg)
            raise NotImplementedError(f'{aname} __eq__')
            #continue

        # use the array methods to check for equality
        # TODO: this can crash
        try:
            is_not_equal = a_obj != b_obj
        except ValueError:
            if stop_on_failure:
                raise
            is_not_equal = True

        if is_not_equal:
            self.log.warning(f'key={key} table_type={table_type!r} are not equal; class_name={aname!r}')
            return False
        return True

    # def _set_mode(self, mode: str):
    #     """explicitly set the format"""
    #     if mode is None:
    #         return
        # elif mode == 'msc':
            # self.set_as_msc()
        # elif mode == 'nx':
            # self.set_as_nx()
        # elif mode == 'autodesk':
            # self.set_as_autodesk()
        # else:
            # raise NotImplementedError(f'mode={mode!r} must be msc, nx or autodesk.')

    def set_mode(self, mode: str) -> None:
        """
        Sets the mode as 'msc', 'nx', 'autodesk', or 'optistruct'
        """
        assert isinstance(mode, str), mode
        if mode.lower() == 'msc':
            self.set_as_msc()
        elif mode.lower() == 'nx':
            self.set_as_nx()
        elif mode.lower() == 'autodesk':
            self.set_as_autodesk()
        elif mode.lower() == 'optistruct':  # radioss,
            self.set_as_optistruct()
        else:
            raise RuntimeError(f'mode={mode!r} and must be in [msc, nx, '
                               f'autodesk, optistruct]')

    def to_nx(self, msg='') -> None:
        if self.is_msc:
            #assert msg != ''
            self.log.warning(f'switching to NX{msg}')
            self.set_as_nx()
            self.set_table_type()

    def to_msc(self, msg='') -> None:
        if self.is_nx:
            self.log.warning(f'switching to MSC{msg}')
            self.set_as_msc()

    def include_exclude_results(self,
                                flag_dict: dict[str, bool]=None,
                                exclude_results: Optional[list[str]]=None,
                                include_results: Optional[list[str]]=None) -> None:
        """
        Sets results to include/exclude

        Parameters
        ----------
        flag_dict : dict[key, value]
            flags to have finer control over results
            eigenvectors_real: True
            eigenvectors_complex: True
        exclude_results / include_results : list[str] / str; default=None
            a list of result types to exclude/include
            one of these must be None

        """
        if flag_dict:
            # eigenvectors_real: True
            # eigenvectors_complex: True
            for key, flag in flag_dict.items():
                assert key in self.flags, (key, flag)
                assert isinstance(flag, bool), (key, flag)
                self.flags[key] = flag

        if exclude_results and include_results:
            msg = (
                'exclude_results or include_results must be None\n'
                f'exclude_results={exclude_results!r}\n'
                f'include_results={include_results!r}\n'
            )
            raise RuntimeError(msg)

        if exclude_results:
            self.remove_results(exclude_results)
        elif include_results:
            self.set_results(include_results)

    def saves(self) -> str:
        """Saves a pickled string"""
        return dumps(self)

    def __getstate__(self):
        """clears out a few variables in order to pickle the object"""
        # Copy the object's state from self.__dict__ which contains
        # all our instance attributes. Always use the dict.copy()
        # method to avoid modifying the original state.
        state = self.__dict__.copy()
        # Remove the unpicklable entries.
        del state['log']
        if hasattr(self, 'results') and hasattr(self._results, 'log'):
            del state['_results'].log
        #if hasattr(self, '_card_parser_prepare'):
            #del state['_card_parser_prepare']

        # this block let's us identify the objects that are problematic
        # we just play with the value of i to delete all objects past
        # some threshold.  Once we find where the code breaks, we dig
        # into the objects further
        if 0:  # pragma: no cover
            i = 0
            for key, value in sorted(state.items()):
                if isinstance(value, dict) and len(value) == 0:
                    continue
                #if not isinstance(value, (str, int, float)):
                if i > 90:
                    #print(f'deleting  {key}')
                    del state[key]
                else:
                    #print('***', key, value)
                    i += 1
                #else:
                    #print(f'keeping {key}')
                    #print(key, type(value), value)
                    #break
                #i += 1
        return state

    def save(self, obj_filename: str='model.obj', unxref: bool=True) -> None:
        """Saves a pickleable object"""
        #del self.log
        #del self._card_parser, self._card_parser_prepare
        if hasattr(self, 'generalized_tables'):
            del self.generalized_tables
        if hasattr(self, 'op2_reader'):
            del self.op2_reader

        #print(object_attributes(self, mode="all", keys_to_skip=[]))
        with open(obj_filename, 'wb') as obj_file:
            dump(self, obj_file)

    def load(self, obj_filename: str='model.obj') -> None:
        """Loads a pickleable object"""
        with open(obj_filename, 'rb') as obj_file:
            obj = load(obj_file)

        keys_to_skip = [
            'ask',
            'binary_debug',
            '_close_op2',
            '_data_factor',
            '_count',
            '_results',
            '_table_mapper',
            'additional_matrices',
            'apply_symmetry',
            'debug_file',
            'expected_times',
            'f',
            'generalized_tables',
            'is_all_subcases',
            'is_debug_file',
            'is_geometry',
            'is_vectorized',
            'isubcase',
            'log',
            'matrix_tables',
            'mode',
            'n',
            'ntotal',
            'num_wide',
            'op2_reader',
            'table_name',
            'use_vector',
            'words',
        ]
        keys = object_attributes(self, mode="all", keys_to_skip=keys_to_skip,
                                 filter_properties=True)
        for key in keys:
            if key.startswith('__') and key.endswith('__'):
                continue

            try:
                val = getattr(obj, key)
            except AttributeError:
                raise AttributeError(f'obj={obj} key={key!r}')

            except NameError:
                self.log.warning(f'key={key!r} val={val}')
                continue
            #print(key)
            #if isinstance(val, types.FunctionType):
                #continue
            try:
                setattr(self, key, val)
            except AttributeError:
                print(f'key={key!r} val={val}')
                raise

        #self.case_control_deck = CaseControlDeck(self.case_control_lines, log=self.log)
        self.log.debug('done loading!')

    @property
    def is_geometry(self) -> bool:
        return False

    def read_op2(self, op2_filename: Optional[PathLike]=None,
                 combine: bool=True,
                 build_dataframe: Optional[bool]=False,
                 skip_undefined_matrices: bool=False,
                 encoding: Optional[str]=None) -> None:
        """
        Starts the OP2 file reading

        Parameters
        ----------
        op2_filename : str (default=None -> popup)
            the op2_filename
        combine : bool; default=True
            True : objects are isubcase based
            False : objects are (isubcase, subtitle) based;
                    will be used for superelements regardless of the option
        #load_as_h5 : default=False
            #loads the op2 as an h5 file to save memory
            #stores the result.element/data attributes in h5 format
        #load_as_h5_filename : default=None -> <op2 base>.h5
            #where the load_as_h5 scratch file goes (set as an attribute,
            #like load_as_h5); the file is overwritten
        build_dataframe : bool; default=False
            builds a pandas DataFrame for op2 objects
            None: True if in iPython, False otherwise
        skip_undefined_matrices : bool; default=False
             True : prevents matrix reading crashes
        encoding : str
            the unicode encoding (default=None; system default)

        """
        if op2_filename:
            check_path(op2_filename, name='op2_filename')
        mode = self.mode
        if build_dataframe is None:
            build_dataframe = False
            if ipython_info():
                build_dataframe = True

        if encoding is None:
            # worked on Python < 3.13
            # encoding = sys.getdefaultencoding()
            import locale
            encoding = locale.getpreferredencoding(False)
        self.encoding = encoding

        self.skip_undefined_matrices = skip_undefined_matrices
        assert self.ask in [True, False], self.ask
        self.is_vectorized = True
        self.log.debug(f'combine={combine}')
        self.log.debug('-------- reading op2 with read_mode=1 (array sizing) --------')
        self.read_mode = 1
        self._close_op2 = False

        load_as_h5 = False
        if hasattr(self, 'load_as_h5'):
            load_as_h5 = self.load_as_h5

        try:
            # get GUI object names, build objects, but don't read data
            table_names = OP2_Scalar.read_op2(self, op2_filename=op2_filename,
                                              load_as_h5=load_as_h5, mode=mode)
            self.table_names = table_names

            # TODO: stuff to figure out objects
            # TODO: stuff to show gui of table names
            # TODO: clear out objects the user doesn't want
            self._resolve_expected_times()
            self.read_mode = 2
            self._close_op2 = True
            self.log.debug('-------- reading op2 with read_mode=2 (array filling) --------')
            op2_reader = self.op2_reader
            _create_hdf5_info(self.op2_reader.h5_file, self)
            OP2_Scalar.read_op2(self, op2_filename=self.op2_filename, mode=mode)
        except FileNotFoundError:
            raise
        except Exception:
            OP2_Scalar.close_op2(self, force=True)
            raise
        self._finalize()
        op2_reader._create_objects_from_matrices()
        if build_dataframe:
            self.build_dataframe()
        self.combine_results(combine=combine)
        self.log.debug('finished reading op2')
        str(self.op2_results)
        if len(self.op2_results.thermal_load):
            self.app = 'HEAT'

    def _resolve_expected_times(self) -> None:
        """Map requested expected_times to the closest observed OP2 times/modes/freqs.

        If multiple requested values map to the same closest OP2 point, that
        point is kept once (yielding fewer points than requested).
        """
        seen_map = getattr(self, '_expected_times_seen', None)
        if not self.expected_times or not seen_map:
            return

        matched_indices: dict[tuple, set[int]] = {}
        for slot_key, obj_map in seen_map.items():
            isubcase = slot_key[2]
            if isubcase not in self.expected_times:
                continue
            req = np.asarray(self.expected_times[isubcase], dtype=float)
            if req.size == 0:
                continue
            slot_matched = matched_indices.setdefault(slot_key, set())
            for obj, gidx_times in obj_map.values():
                if not gidx_times:
                    continue
                seen_arr = np.asarray([t for _, t in gidx_times], dtype=float)
                matched_local = sorted({int(np.argmin(np.abs(seen_arr - t))) for t in req})
                n_seen = len(gidx_times)
                n_keep = len(matched_local)

                for local_i in matched_local:
                    slot_matched.add(gidx_times[local_i][0])

                if obj.ntimes == n_seen:
                    obj.ntimes = n_keep
                if len(obj._ntotals) == n_seen:
                    obj._ntotals = [obj._ntotals[i] for i in matched_local]
                    obj.ntotal = max(obj._ntotals)
                for attr in ('nelements', 'nnodes', '_nnodes'):
                    val = getattr(obj, attr, 0)
                    if isinstance(val, int) and val > 0 and n_seen > 0 and val % n_seen == 0:
                        setattr(obj, attr, (val // n_seen) * n_keep)
                for name in getattr(obj, 'data_names', []):
                    plural = name + 's'
                    for attr_name in (plural, name):
                        vals = getattr(obj, attr_name, None)
                        if isinstance(vals, list) and len(vals) == n_seen:
                            setattr(obj, attr_name, [vals[i] for i in matched_local])

        self._matched_time_indices = matched_indices
        self._matched_time_counters: dict[tuple, int] = {}

    def _finalize(self) -> None:
        """internal method"""
        if hasattr(self, 'subcase'):
            del self.subcase

        result_types = self.get_table_types()
        skip_results = (
            'params', 'gpdt', 'bgpdt', 'eqexin', 'psds', 'monitor1', 'monitor3',
            'cstm', 'trmbu', 'trmbd',
        )
        import getpass
        is_user = (getpass.getuser() == 'sdoyle')
        dev = (IS_CI or is_user)
        failed_classes_set = set()

        for result_type in result_types:
            if result_type in skip_results or result_type.startswith('responses.'):
                continue
            result = self.get_result(result_type)

            try:
                values = result.values()
            except AttributeError:
                self.log.error(f'result_type = {result_type}')
                raise
            if len(values) == 0:
                continue

            #print(result_type)
            for obj in values:
                if hasattr(obj, 'finalize'):
                    obj.finalize()
                elif hasattr(obj, 'tCode') and not obj.is_sort1:
                    raise RuntimeError('object has not implemented finalize\n%s' % (
                        ''.join(obj.get_stats())))
                if dev:
                    _check_result_slice(obj, self.log, failed_classes_set)

        self.del_structs()
        if len(failed_classes_set):
            failed_classes_list = list(failed_classes_set)
            failed_classes_list.sort()
            #raise RuntimeError(f'The following classes dont support slice_by_element_id/slice_by_node_id:\n - {failed_classes_list}')

    def build_dataframe(self) -> None:
        """
        Converts the OP2 objects into pandas DataFrames

        .. todo:: fix issues with:
         - RealDisplacementArray
         - RealPlateStressArray (???)
         - RealPlateStrainArray (???)
         - RealCompositePlateStrainArray (???)

        """
        import pandas
        #if pandas.__version__ >= '2.0.0':
            #raise NotImplementedError('pandas >= 2.0 is not supported')
        # TODO: sorter = uniques.argsort()
        #C:\Anaconda\lib\site-packages\pandas\core\algorithms.py:198:
        #    DeprecationWarning: unorderable dtypes;
        #    returning scalar but in the future this will be an error

        no_sort2_classes = ['RealEigenvalues', 'ComplexEigenvalues', 'BucklingEigenvalues']
        result_types = self.get_table_types()

        if len(self.matrices):
            for key, matrix in sorted(self.matrices.items()):
                if hasattr(matrix, 'build_dataframe'):
                    matrix.build_dataframe()
                else:
                    self.log.warning('pandas: build_dataframe is not supported for key=%s type=%s' % (
                        key, str(type(matrix))))
                    raise NotImplementedError()
                    #continue

        skip_pandas = (
            'params', 'gpdt', 'bgpdt', 'eqexin', 'grid_point_weight', 'psds',
            'monitor1', 'monitor3', 'superelement_tables',
            'cstm', 'trmbu', 'trmbd', 'vg_vf_response')
        for result_type in result_types:
            if result_type in skip_pandas or result_type.startswith('responses.'):
                #self.log.debug('skipping %s' % result_type)
                continue

            result = self.get_result(result_type)
            for obj in result.values():
                class_name = obj.__class__.__name__
                #print('working on %s' % class_name)
                obj.object_attributes()
                obj.object_methods()
                str(obj)
                obj.get_stats()

                if class_name in no_sort2_classes:
                    try:
                        obj.build_dataframe()
                        assert obj.data_frame is not None
                    except MemoryError:  # pragma: no cover
                        raise
                    except Exception:
                        self.log.error(obj)
                        self.log.error(f'build_dataframe is broken for {class_name}')
                        raise
                    continue
                if obj.is_sort2:
                    #self.log.warning(obj)
                    self.log.warning(f'build_dataframe is not supported for {class_name} - SORT2')
                    continue

                # SORT1
                try:
                    obj.build_dataframe()
                #except TypeError:
                    #self.log.error(obj)
                    #self.log.error('build_dataframe is broken with a TypeError for %s' % class_name)
                except MemoryError:  # pragma: no cover
                    raise
                except NotImplementedError:  # pragma: no cover
                    self.log.warning(obj)
                    self.log.warning(f'build_dataframe is broken for {class_name}')
                    raise
                except Exception:
                    self.log.error(obj)
                    self.log.error(f'build_dataframe is broken for {class_name}')
                    raise

    def read_h5(hdf5_filename: PathLike, combine: bool=True):
        """
        Loads an MSC-style h5 file into an OP2 object

        Parameters
        ----------
        hdf5_filename : str
            the path to the an hdf5 file
        combine : bool; default=True
            runs the combine routine

        """
        check_path(hdf5_filename, 'hdf5_filename')
        self.op2_filename = hdf5_filename

        self.log.info(f'hdf5_op2_filename = {hdf5_filename!r}')
        debug = False
        from tables import File
        with File(hdf5_filename, 'r') as h5_file:
            load_op2_from_hdf5_file(self, h5_file, self.log, debug=debug)
        self.combine_results(combine=combine)

    def load_hdf5_filename(self, hdf5_filename: PathLike,
                           combine: bool=True) -> None:
        """
        Loads a pyNastran-style h5 file into an OP2 object

        Parameters
        ----------
        hdf5_filename : str
            the path to the an hdf5 file
        combine : bool; default=True
            runs the combine routine

        """
        check_path(hdf5_filename, 'hdf5_filename')
        from pyNastran.op2.op2_interface.hdf5_interface import load_op2_from_hdf5_file
        from pyNastran.utils import h5_tables
        self.op2_filename = hdf5_filename

        self.log.info(f'hdf5_op2_filename = {hdf5_filename!r}')
        debug = False
        with h5_tables.File(hdf5_filename, 'r') as h5_file:
            load_op2_from_hdf5_file(self, h5_file, self.log, debug=debug)
        self.combine_results(combine=combine)

    def read_h5(self, h5_filename: H5File,
                nastran_format: str='msc',
                combine: bool=True) -> None:
        """doesn't support geometry - need a new h5 reader that goes to the OG-BDF class"""
        assert nastran_format == 'msc', 'this function is currently intended only for msc'
        from pyNastran.op2v.op2_interface.h5_pytables.h5_results import read_h5_result
        read_h5_result(self, h5_filename, root_path='/')

    def load_hdf5_file(self, h5_file: H5File, combine: bool=True) -> None:
        """
        Loads an h5 file object into an OP2 object

        Parameters
        ----------
        h5_file : H5File()
            an h5_tables.File object
        combine : bool; default=True
            runs the combine routine

        """
        from pyNastran.op2.op2_interface.hdf5_interface import load_op2_from_hdf5_file
        #self.op2_filename = hdf5_filename
        #self.log.info('hdf5_op2_filename = %r' % hdf5_filename)
        debug = False
        load_op2_from_hdf5_file(self, h5_file, self.log, debug=debug)
        self.combine_results(combine=combine)

    def export_hdf5_filename(self, hdf5_filename: PathLike) -> None:
        """
        Converts the OP2 objects into hdf5 object

        TODO: doesn't support:
          - BucklingEigenvalues

        """
        from pyNastran.op2.op2_interface.hdf5_interface import export_op2_to_hdf5_filename
        export_op2_to_hdf5_filename(hdf5_filename, self)

    def export_hdf5_file(self, hdf5_file: H5File, exporter=None) -> None:
        """
        Converts the OP2 objects into hdf5 object

        Parameters
        ----------
        hdf5_file : H5File()
            an h5_tables.File/Group object
        exporter : HDF5Exporter; default=None
            unused

        TODO: doesn't support:
          - BucklingEigenvalues

        """
        ## type (file, Any) -> None
        from pyNastran.op2.op2_interface.hdf5_interface import export_op2_to_hdf5_file
        export_op2_to_hdf5_file(hdf5_file, self)

    def combine_results(self, combine: bool=True) -> None:
        """
        we want the data to be in the same format and grouped by subcase, so
        we take

        .. code-block:: python

           stress = {
               # isubcase, analysis_code, sort_method, count, superelement_adaptivity_index, pval_step
               (1, 2, 1, 0, 'SUPERELEMENT 0', '') : result1,
               (1, 2, 1, 0, 'SUPERELEMENT 10', '') : result2,
               (1, 2, 1, 0, 'SUPERELEMENT 20', '') : result3,
               (2, 2, 1, 0, 'SUPERELEMENT 0', '') : result4,

           code = (isubcase, analysis_code, sort_method, count, ogs,
                   superelement_adaptivity_index, pval_step)
             }
        and convert it to:

        .. code-block:: python

           stress = {
               1 : result1 + result2 + results3,
               2 : result4,
           }

        """
        #self.log.info('---self.get_key_order()---')
        #for key in self.get_key_order(filter_keys=True):
            #self.log.info('  %s' % str(key))
        #self.get_key_order(filter_keys=True)

        self.combine = combine
        result_types = self.get_table_types()
        results_to_skip = (
            'bgpdt', 'gpdt', 'eqexin', 'grid_point_weight', 'psds',
            'monitor1', 'monitor3',
            'cstm', 'trmbu', 'trmbd',
            # keyed by control surface name (key[-1]=cs_name); including it
            # adds a 2nd key per subcase, which blocks combining everything
            'trim.hinge_moment_derivatives',
        )

        # set subcase_key
        for result_type in result_types:
            if result_type in results_to_skip or result_type.startswith('responses.'):
                continue
            result = self.get_result(result_type)
            try:
                case_keys = sorted(result.keys())
            except AttributeError:
                self.log.error(f'result_type = {result_type}')
                raise
            # unique_isubcases = []  # list[int]
            for case_key in case_keys:
                #print('case_key =', case_key)
                if isinstance(case_key, tuple):
                    if self.use_table_name_in_code:
                        isubcasei, analysis_codei, sort_methodi, counti, isuperelmemnt_adaptivity_index, pval_step, ogs, table_name = case_key
                        if ogs == 0:
                            value = (analysis_codei, sort_methodi, counti,
                                     isuperelmemnt_adaptivity_index, pval_step, table_name)
                        else:
                            value = (analysis_codei, sort_methodi, counti,
                                     isuperelmemnt_adaptivity_index, pval_step, ogs, table_name)
                    else:
                        isubcasei, analysis_codei, sort_methodi, counti, isuperelmemnt_adaptivity_index, pval_step, ogs = case_key
                        #isubcasei, analysis_codei, sort_methodi, counti, isuperelmemnt_adaptivity_index, table_name = case_key
                        if ogs == 0:
                            value = (analysis_codei, sort_methodi, counti,
                                     isuperelmemnt_adaptivity_index, pval_step)
                        else:
                            value = (analysis_codei, sort_methodi, counti,
                                     isuperelmemnt_adaptivity_index, pval_step, ogs)

                    isubcasei = int(isubcasei)
                    if value not in self.subcase_key[isubcasei]:
                        #print('isubcase=%s value=%s' % (isubcasei, value))
                        self.subcase_key[isubcasei].append(value)
                else:
                    #print('combine - case_key =', case_keys)
                    break

        if not combine:
            subcase_key2 = {}
            for key, value in self.subcase_key.items():
                subcase_key2[key] = value
            self.subcase_key = subcase_key2
            #print('self.subcase_key =', self.subcase_key)
            #print('skipping combine results')
            return
        del result, case_keys

        isubcases = np.unique(list(self.subcase_key.keys()))
        unique_isubcases = np.unique(isubcases)

        self.log.debug('combine_results')
        for result_type in result_types:
            if result_type in results_to_skip or result_type.startswith('responses.'):
                continue
            result = self.get_result(result_type)
            if len(result) == 0:
                continue
            for isubcase in unique_isubcases:
                try:
                    keys = self.subcase_key[isubcase]
                except TypeError:
                    print('isubcase =', isubcase)
                    print('isubcases =', isubcases)
                    print('self.subcase_key =', self.subcase_key)
                    raise

                #print('keys = %s' % keys)
                key0 = tuple([isubcase] + list(keys[0]))

                if len(key0) == 5:
                    # ogs is optional
                    isubcase, analysis_code, unused_sort_code, count, isuperelmemnt_adaptivity_index, pval_step = key0
                    key1 = (isubcase, analysis_code, 1, count, isuperelmemnt_adaptivity_index, pval_step)
                    key2 = (isubcase, analysis_code, 2, count, isuperelmemnt_adaptivity_index, pval_step)
                else:
                    if self.use_table_name_in_code:
                        isubcase, analysis_code, unused_sort_code, count, isuperelmemnt_adaptivity_index, pval_step, ogs, table_name = key0
                        key1 = (isubcase, analysis_code, 1, count, isuperelmemnt_adaptivity_index, pval_step, ogs, table_name)
                        key2 = (isubcase, analysis_code, 2, count, isuperelmemnt_adaptivity_index, pval_step, ogs, table_name)
                    else:
                        isubcase, analysis_code, unused_sort_code, count, isuperelmemnt_adaptivity_index, pval_step, ogs = key0
                        key1 = (isubcase, analysis_code, 1, count, isuperelmemnt_adaptivity_index, pval_step, ogs)
                        key2 = (isubcase, analysis_code, 2, count, isuperelmemnt_adaptivity_index, pval_step, ogs)

                #isubcase, analysis_code, sort_code, count, isuperelmemnt_adaptivity_index, table_name = key0
                #key1 = (isubcase, analysis_code, 1, count, isuperelmemnt_adaptivity_index, table_name)
                #key2 = (isubcase, analysis_code, 2, count, isuperelmemnt_adaptivity_index, table_name)
                if len(keys) == 1:
                    if key0 not in result:
                        continue
                    # rename the case since we have only one tuple for the result
                    # key0 = tuple([isubcase] + list(key0))
                    result[isubcase] = result[key0]
                    del result[key0]
                elif len(keys) == 2 and key1 in keys and key2 in keys:
                    # continue
                    #print('key0 =', result_type, key0)
                    # res0 = result[key0]

                    isubcase, analysis_code, unused_sort_code, count, isuperelmemnt_adaptivity_index = key0
                    #isubcase, analysis_code, sort_code, count, isuperelmemnt_adaptivity_index, table_name = key0
                    if not (key1 in result and key2 in result):
                        if key1 in result:
                            res1 = result[key1]
                            self.log.info("res=%s has a single case; trivial" %
                                          res1.__class__.__name__)
                            result[isubcase] = result[key1]
                            #print('del key1=%s' % str(key1))
                            del result[key1]
                        elif key2 in result:
                            res2 = result[key2]
                            self.log.info("res=%s has a single case; trivial" %
                                          res2.__class__.__name__)
                            result[isubcase] = result[key2]
                            #print('del key2=%s' % str(key2))
                            del result[key2]
                        continue

                    res1 = result[key1]
                    class_name = res1.__class__.__name__
                    if not hasattr(res1, 'combine'):
                        self.log.info(f'res={class_name} has no method combine')
                        continue

                    self.log.info(f'res={class_name} has combine')
                    res2 = result[key2]
                    del result[key1]
                    del result[key2]
                    res1.combine(res2)
                    result[isubcase] = res1
                     #print('r[isubcase] =', result[isubcase])
                else:
                    #self.log.info("continue")
                    continue
            setattr(self, result_type, result)
        #print('subcase_key =', self.subcase_key)

        subcase_key2 = {}
        not_results = (
            'eigenvalues', 'eigenvalues_fluid', 'params', 'gpdt', 'bgpdt',
            'eqexin', 'desvars', 'grid_point_weight', 'psds', 'monitor1', 'monitor3',
            'cstm', 'trmbu', 'trmbd',
        )
        for result_type in result_types:
            if result_type in not_results or result_type.startswith('responses.'):
                continue
            result = self.get_result(result_type)
            try:
                case_keys = list(result.keys())
            except AttributeError:
                self.log.error(f'result_type = {result_type}')
                raise

            # keys mix int subcases (static) and tuples (e.g. STATSUB preload + SOL 112)
            case_keys = sorted(case_keys, key=lambda key: key if isinstance(key, tuple) else (key,))

            if len(result) == 0:
                continue
            for isubcase in unique_isubcases:
                if isubcase not in subcase_key2:
                    subcase_key2[isubcase] = []

            for isubcase in unique_isubcases:
                for case_key in case_keys:
                    #print(f'isubcase={isubcase} case_key={case_key}')
                    assert not isinstance(case_key, str), result_type
                    if isinstance(case_key, integer_types):
                        if isubcase == case_key and (
                            #isinstance(subcase_key2[isubcase], integer_types) and
                            isinstance(case_key, integer_types) and
                            not _inlist(case_key, subcase_key2[isubcase])):
                            #case_key not in subcase_key2[isubcase]):
                            subcase_key2[isubcase] = [isubcase]
                        #else:
                            #print(f'duplicate: isubcase={isubcase}; case_key={case_key}')
                            #pass #  duplicate
                    else:
                        try:
                            subcasei = case_key[0]
                        except IndexError:
                            msg = 'case_key=%s; type(case_key)=%s; case_key[0] is not the subcase id' % (
                                case_key, type(case_key))
                            raise IndexError(msg)
                        #if not subcasei == isubcase:
                            #continue
                        subcase_key2s = list(subcase_key2)
                        is_new_key = _inlist_int_tuple(case_key, subcase_key2[subcasei])
                        if not is_new_key:
                            subcase_key2[isubcase].append(case_key)
        self.subcase_key = subcase_key2
        #print('subcase_key = %s' % self.subcase_key)

    def slice_data(self, slice_nodes: Optional[np.ndarray],
                   slice_elements: Optional[np.ndarray]) -> None:
        """
        removes specific nodes/elements from a result
        node/element ids not within the result slice of the object will be removed
        elemental results do not consider that nodes may be excluded
        TODO: very limited
        """
        if slice_nodes is None and slice_elements is None:
            return
        NODE_RESULTS = [
            'displacements', 'velocities', 'accelerations',
            'spc_forces', 'mpc_forces', 'eigenvectors',
        ]
        for table_type in NODE_RESULTS:
            res_dict = getattr(self, table_type)
            for key, res in res_dict.items():
                #print(''.join(res.get_stats()))
                # TODO: delete bad results
                ncommon = res.slice_data(slice_nodes)
                #print(''.join(res.get_stats()))
        del table_type

        op2_results = self.op2_results
        GROUP_NAMES = [
            'ato', 'crm', 'nrl', 'psd',
            'stress', 'strain', 'strain_energy',
        ]
        for group_name in GROUP_NAMES:
            group = getattr(self.op2_results, group_name)
            table_types = group.get_table_types(include_class=False)
            for table_type in table_types:
                if not hasattr(group, table_type):
                    continue
                res_dict = getattr(group, table_type)
                if len(res_dict) == 0:
                    continue
                for key, res in res_dict.items():
                    if not hasattr(res, 'slice_data'):
                        self.log.warning(f'skipping slice_data for {group_name}:{table_type}')
                        continue
                    # print(''.join(res.get_stats()))
                    # TODO: delete bad results
                    if table_type in NODE_RESULTS:
                        if slice_nodes is None:
                            continue
                        ncommon = res.slice_data(slice_nodes)
                    else:
                        if slice_elements is None:
                            continue
                        ncommon = res.slice_data(slice_elements)

    def get_key_order(self, filter_keys: bool=False) -> list[NastranKey]:
        """
        Returns
        -------
        keys3 : list[tuple[int, int, int, int, int, str, str]]
            the keys in order

            key: isubcase, analysis_code, sort_method, count, ogs, superelement_adaptivity_index, pval_step

            isubcase: int
               subcase id
            analysis_code: int (rough guess)
                1: statics
                2: modes
                5: freq
                6: transient
                8: post-buckling
                9: complex eigenvalues
                10: nonlinear statics
            sort_method: int
                0: SORT1; 1: SORT2
            count: int
                optimization flag; default = 0
            ogs: int
                default = 0
            superelement_adaptivity_index: str
                default = ''
            pval_step: str
                default = ''

        """
        keys = []
        table_types = self.get_table_types()
        skip_tables = ['gpdt', 'bgpdt', 'eqexin', 'grid_point_weight', 'psds',
                       'monitor1', 'monitor3', 'cstm', 'vg_vf_response']
        for table_type in sorted(table_types):
            if table_type in skip_tables or table_type.startswith('responses.'):
                continue
            result_type_dict = self.get_result(table_type)
            #if result_type_dict is None: # gpdt, eqexin
                #continue
            if len(result_type_dict) == 0:
                continue
            for key in result_type_dict:
                if isinstance(key, str):
                    if table_type not in ['eigenvalues', 'eigenvalues_fluid', 'params']:
                        self.log.warning(f'table_type = {table_type}')
                    continue
                if key not in keys:
                    keys.append(key)

        #print(self.get_op2_stats())
        #keys_order = []

        # subcase_ids = self.subcase_key.keys()

        #self.isubcase_name_map[self.isubcase] = [self.subtitle, self.analysis_code, self.label]
        #subcase_ids = list(self.isubcase_name_map.keys())
        #subcase_ids.sort()
        #print('subcase_ids =', subcase_ids)

        # isubcase, analysis_code, sort_method, count, ogs, superelement_adaptivity_index, pval_step
        #(1, 2, 1, 0, 0, 'SUPERELEMENT 0')  : result1

        isubcases = set()
        analysis_codes = set()
        sort_methods = set()
        counts = set()
        ogss = set()
        superelement_adaptivity_indexs = set()
        pval_steps = set()

        used_keys = set([])
        #print(f'keys_order = {keys}')
        for key in keys:
            try:
                len(key)  # vg_vf_response uses a single integer
            except TypeError:
                self.log.error('key = %s' % str(key))
                raise
            if len(key) == 6:
                isubcase, analysis_code, sort_method, count, superelement_adaptivity_index, pval_step = key
                ogs = 0
                used_key = (isubcase, analysis_code, sort_method, count, ogs, superelement_adaptivity_index, pval_step)
            elif len(key) == 7:
                isubcase, analysis_code, sort_method, count, ogs, superelement_adaptivity_index, pval_step = key
                used_key = key
            else:
                print('  %s' % str(key))
                raise RuntimeError(key)
                #isubcase, analysis_code, sort_method, count, ogs, superelement_adaptivity_index = key

            isubcases.add(isubcase)
            analysis_codes.add(analysis_code)
            sort_methods.add(sort_method)
            counts.add(count)
            ogss.add(ogs)
            superelement_adaptivity_indexs.add(superelement_adaptivity_index)
            pval_steps.add(pval_step)

            used_keys.add(used_key)

        isubcase_list = list(isubcases)
        analysis_code_list = list(analysis_codes)
        sort_method_list = list(sort_methods)
        count_list = list(counts)
        ogs_list = list(ogss)
        superelement_adaptivity_index_list = list(superelement_adaptivity_indexs)
        pval_step_list = list(pval_steps)

        isubcase_list.sort()
        analysis_code_list.sort()
        sort_method_list.sort()
        count_list.sort()
        ogs_list.sort()
        superelement_adaptivity_index_list.sort()
        pval_step_list.sort()

        keys3: list[NastranKey] = []
        for isubcase in isubcase_list:
            for count in count_list:
                for analysis_code in analysis_code_list:
                    for superelement_adaptivity_index in superelement_adaptivity_index_list:
                        for pval_step in pval_step_list:
                            for sort_method in sort_method_list:
                                for ogs in ogs_list:
                                    key = (isubcase, analysis_code, sort_method, count, ogs,  # ints
                                           superelement_adaptivity_index, pval_step)  # str
                                    if key not in keys3:
                                        #print('adding ', key)
                                        #assert key in used_keys, key
                                        keys3.append(key)
        if len(keys3) == 0:
            self.log.warning('No results...\n' + self.get_op2_stats(short=True))
        #assert len(keys3) > 0, keys3
        keys_out = _filter_keys(keys3, filter_keys=filter_keys)
        return keys_out

    def print_subcase_key(self) -> None:
        self.log.info('---self.subcase_key---')
        for isubcase, keys in sorted(self.subcase_key.items()):
            if len(keys) == 1:
                self.log.info(f'subcase_id={isubcase} : keys={keys}')
            else:
                self.log.info(f'subcase_id={isubcase}')
                for key in keys:
                    self.log.info('  %s' % str(key))
        #self.log.info('subcase_key = %s' % self.subcase_key)

    def transform_displacements_global_to_local(self, icd_transform: dict[int, np.ndarray],
                                                coords: dict[int, Any],
                                                cid_out: int,
                                                xyz_cid0: Optional[np.ndarray]=None,
                                                debug: bool=False) -> None:
        """
        Assuming you've called ``self.transform_displacement_to_global`` first,
        set:

        nnodes = xyz_cid0.shape[0]
        icd_transform = {
            0: np.arange(nnodes),
        }
        """
        if cid_out in {0, -1}:
            return
        disp_like_dicts = get_disp_like_dicts(self)
        for disp_like_dict in disp_like_dicts:
            if not disp_like_dict:
                continue
            #print('-----------')
            for subcase, result in disp_like_dict.items():
                if result.table_name in ['BOUGV1', 'BOPHIG', 'TOUGV1']:
                    continue
                self.log.debug(f'transforming {result.table_name}')
                transform_displacement_global_to_local(
                    subcase, result, icd_transform, coords, cid_out,
                    xyz_cid0, self.log, debug=debug)

    def transform_displacements_to_global(self, icd_transform: dict[int, np.ndarray],
                                          coords: dict[int, Any],
                                          xyz_cid0: Optional[np.ndarray]=None,
                                          debug: bool=False) -> None:
        """
        Transforms the ``data`` of displacement-like results into the
        global coordinate system for those nodes with different output
        coordinate systems. Takes indicies and transformation matricies
        for nodes with their output in coordinate systems other than the
        global.

        Used in combination with  ``BDF.get_displacement_index``

        Parameters
        ----------
        icd_transform : dict{int cid : int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``BDF.point_ids`` that their output (`CD`) in that
            coordinate system.
        coords : dict{int cid : Coord()}
            Dictionary of coordinate id to the coordinate object
            Use this if CD is only rectangular
            Use this if CD is not rectangular
        xyz_cid0 : (nnodes+nspoints, 3) float ndarray
            the nodes in the global frame
            Don't use this if CD is only rectangular
            Use this if CD is not rectangular
        debug : bool; default=False
            developer debug

        .. warning:: only works if all nodes are included...
                     ``test_pynastrangui isat_tran.dat isat_tran.op2 -f nastran``
        .. note:: Nastran has this concept of a basic (cid=0) and global (cid=cd)
                  coordinate system.  They occur at the same time.  Basic is for
                  positions/properties, while global is for result outputs.

                  pyNastran's OP2 interface uses:
                    - cd=0 for global frames
                    - cd>0 are local frames
                  pyNastran's BDF interface uses:
                    - cp=0 for global frames
                    - cp>0 are local frames

        """
        disp_like_dicts = get_disp_like_dicts(self)
        for disp_like_dict in disp_like_dicts:
            if not disp_like_dict:
                continue
            #print('-----------')
            for subcase, result in disp_like_dict.items():
                if result.table_name in ['BOUGV1', 'BOPHIG', 'TOUGV1']:
                    continue
                self.log.debug(f'transforming {result.table_name}')
                transform_displacement_to_global(
                    subcase, result, icd_transform, coords,
                    xyz_cid0, self.log, debug=debug)

    def transform_gpforce_to_global(self, nids_all, nids_transform, icd_transform, coords,
                                    xyz_cid0=None):
        """
        Transforms the ``data`` of GPFORCE results into the
        global coordinate system for those nodes with different output
        coordinate systems. Takes indicies and transformation matricies
        for nodes with their output in coordinate systems other than the
        global.

        Used in combination with ``BDF.get_displacement_index``

        Parameters
        ----------
        nids_all : ???
            ???
        nids_transform : dict{int cid : int ndarray nds}
            Dictionary from coordinate id to corresponding node ids.
        icd_transform : dict{int cid : int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``BDF.point_ids`` that their output (`CD`) in that
            coordinate system.
        coords : dict{int cid :Coord()}
            Dictionary of coordinate id to the coordinate object
            Use this if CD is only rectangular
            Use this if CD is not rectangular
        xyz_cid0 : ???
            required for cylindrical/spherical coordinate systems

        """
        disp_like_dicts = [
            # TODO: causes test_op2_solid_shell_bar_01_gpforce_xyz to fail
            #       even though it should be uncommented
            self.grid_point_forces,
        ]
        for disp_like_dict in disp_like_dicts:
            if not disp_like_dict:
                continue
            self.log.debug('-----------')
            for subcase, result in disp_like_dict.items():
                transform_gpforce_to_globali(subcase, result,
                                             nids_all, nids_transform,
                                             icd_transform, coords, xyz_cid0, self.log)
        self.log.debug('-----------')


def _inlist(case_key: int, keys: list[Any]) -> bool:
    """
    Fixes numpy deprecation warning

    case_key not in subcase_key2[isubcase])
    """
    if len(keys) == 0:
        return False
    assert isinstance(case_key, integer_types), case_key
    assert isinstance(keys, list), keys
    #print(type(case_key))
    found_case_key = False
    for key in keys:
        if isinstance(key, tuple):
            continue
        #print(case_key, key)
        if key == case_key:
            return True
    return found_case_key


def _inlist_int_tuple(case_key: int | tuple,
                      keys: list[Any]) -> bool:
    """
    Fixes numpy deprecation warning

    found_case_key = case_key not in subcase_key2[isubcase])
    """
    if len(keys) == 0:
        return False
    #assert isinstance(case_key, integer_types), case_key
    assert isinstance(keys, list), keys
    #print(type(case_key))
    found_case_key = False
    if isinstance(case_key, integer_types):
        for key in keys:
            if isinstance(key, tuple):
                continue
            if key == case_key:
                return True
    else:
        assert isinstance(case_key, tuple), case_key
        for key in keys:
            if isinstance(key, integer_types):
                continue
            if key == case_key:
                return True
    return found_case_key


def _filter_keys(keys: list, filter_keys: bool=True) -> list:
    """
    Reduce the number of case keys to simplify post-processing
    TODO: ignore SORT2 for now

    Parameters
    ----------
    keys : list
        all the keys to consider

    Returns
    -------
    keys_out : list
         a reduced set of keys; the max optimization id is kept

    >>> keys = [(1, 1, 1, 1,  0, '', ''),
                (1, 1, 1, 55, 0, '', ''), ]
    >>> keys_out = _filter_keys(keys)
    >>> keys_out
    [(1, 1, 1, 55, 0, '', '')]

    >>> keys2 = [(1, 2, 1, 0, 0, '', ''),
                 (1, 2, 2, 0, 0, '', ''),]
    >>> keys_out2 = _filter_keys(keys2)
    >>> keys_out2
    [(1, 2, 1, 0, 0, '', ''),
     (1, 2, 2, 0, 0, '', ''),]

    keys3 = [
        (1, 2, 1, 0, 0, '', ''),
       #(1, 2, 2, 0, 0, '', ''),
        (1, 2, 1, 0, 0, '', 'RANDOM  103'),
       #(1, 2, 2, 0, 0, '', 'RANDOM  103'),
        (1, 5, 1, 0, 0, '', ''),
       #(1, 5, 2, 0, 0, '', ''),
        (1, 5, 1, 0, 0, '', 'RANDOM  103'),
       #(1, 5, 2, 0, 0, '', 'RANDOM  103'),
        (3, 2, 1, 0, 0, '', ''),
       #(3, 2, 2, 0, 0, '', ''),
        (3, 2, 1, 0, 0, '', 'RANDOM  103'),
       #(3, 2, 2, 0, 0, '', 'RANDOM  103'),
        (3, 5, 1, 0, 0, '', ''),
       #(3, 5, 2, 0, 0, '', ''),
        (3, 5, 1, 0, 0, '', 'RANDOM  103'),
       #(3, 5, 2, 0, 0, '', 'RANDOM  103')]

    """
    if not filter_keys:
        return keys

    print(keys)
    keys_out = []
    flag_to_keys = defaultdict(list)

    # fill keys_to_flag
    for key in keys:
        assert isinstance(key, tuple), key
        (isubcase, analysis_code, sort_method, count, ogs,  # ints
         superelement_adaptivity_index, pval_step) = key
        flag = (isubcase, analysis_code, ogs, superelement_adaptivity_index, pval_step)
        flag_to_keys[flag].append(key)

    # reduce keys_to_flag
    for flag, flagged_keys in flag_to_keys.items():
        if len(flagged_keys) == 1:
            key0 = flagged_keys[0]
            keys_out.append(key0)
        else:
            flagged_keys_temp = defaultdict(list)
            for key in flagged_keys:
                (isubcase, analysis_code, sort_method, count, ogs,  # ints
                 superelement_adaptivity_index, pval_step) = key
                del isubcase, analysis_code, ogs, superelement_adaptivity_index, pval_step
                # sort_method, count
                flagged_keys_temp[count].append(key)
            flagged_keys_temp = dict(flagged_keys_temp)
            max_count = max(flagged_keys_temp)
            key_out = flagged_keys_temp[max_count]
            assert len(key_out) >= 1, key_out
            keys_out.extend(key_out)
    return keys_out


def read_op2(op2_filename: Optional[PathLike]=None,
             load_geometry: bool=False,
             combine: bool=True,
             subcases: Optional[list[int]]=None,
             exclude_results: Optional[list[str]]=None,
             include_results: Optional[list[str]]=None,
             log: Any=None,
             debug: Optional[bool]=True,
             build_dataframe: Optional[bool]=False,
             skip_undefined_matrices: bool=True,
             mode: Optional[str]=None,
             encoding: Optional[str]=None,
             method: Optional[str]=None) -> Any:
    """
    Creates the OP2 object without calling the OP2 class.

    Parameters
    ----------
    op2_filename : str (default=None -> popup)
        the op2_filename
    load_geometry: bool; default=False
        False: load results and matrices
        True: load geometry as well
    combine : bool; default=True
        True : objects are isubcase based
        False : objects are (isubcase, subtitle) based;
                will be used for superelements regardless of the option
    subcases : list[int, ...] / int; default=None->all subcases
        list of [subcase1_ID,subcase2_ID]
    exclude_results / include_results : list[str] / str; default=None
        a list of result types to exclude/include
        one of these must be None
    build_dataframe : bool; default=False
        builds a pandas DataFrame for op2 objects
        None: True if in iPython, False otherwise
    skip_undefined_matrices : bool; default=True
        True : prevents matrix reading crashes
    debug : bool/None; default=True
        used to set the logger if no logger is passed in
            True:  logs debug/info/warning/error messages
            False: logs info/warning/error messages
            None:  logs warning/error messages
    log : Log()
        a logging object to write debug messages to
        (.. seealso:: import logging)
    mode : str; default=None -> 'msc'
        the version of the Nastran you're using
        {nx, msc, autodesk, optistruct}
    encoding : str
        the unicode encoding (default=None; system default)
    method : str; default=None
        The reader implementation to use:
        - 'legacy' / None: Classic pyNastran OP2 reader (default)
        - 'mmap': High-performance memory-mapped reader (FastOP2)
        - 'auto': Attempts FastOP2 first; transparently falls back to legacy reader on unsupported formats
        - 'vectorized': Vectorized reader (pyNastran.op2v)

    Returns
    -------
    model : OP2()
        an OP2 object

    .. todo:: creates the OP2 object without all the read methods

    .. note :: this method will change in order to return an object that
               does not have so many methods

    """
    if op2_filename:
        check_path(op2_filename, name='op2_filename')
    assert isinstance(load_geometry, bool), load_geometry
    assert isinstance(skip_undefined_matrices, bool), skip_undefined_matrices

    # Determine reader method
    if method is None:
        if mode == 'fast':
            method = 'mmap'
            mode = None
        elif mode == 'auto':
            method = 'auto'
            mode = None

    valid_methods = (None, 'legacy', 'mmap', 'fast', 'auto', 'vectorized')
    if method not in valid_methods:
        raise ValueError(f"Invalid method={method!r}; expected one of {valid_methods}")

    if method in ('mmap', 'fast'):
        from pyNastran.op2.fast_op2 import FastOP2
        return FastOP2(op2_filename, subcases=subcases,
                       include_results=include_results,
                       exclude_results=exclude_results,
                       load_geometry=load_geometry)

    if method == 'auto':
        try:
            from pyNastran.op2.fast_op2 import FastOP2
            return FastOP2(op2_filename, subcases=subcases,
                           include_results=include_results,
                           exclude_results=exclude_results,
                           load_geometry=load_geometry)
        except Exception as e:
            if log is not None:
                log.info(f"FastOP2 bypassed, falling back to legacy OP2 reader: {e}")

    if method == 'vectorized':
        if load_geometry:
            from pyNastran.op2v.op2_geom import read_op2_geom as read_op2_geom_v
            return read_op2_geom_v(
                op2_filename=op2_filename, combine=combine, subcases=subcases,
                exclude_results=exclude_results, include_results=include_results,
                validate=True, xref=True,
                build_dataframe=build_dataframe,
                skip_undefined_matrices=skip_undefined_matrices,
                mode=mode or 'msc', log=log, debug=debug, encoding=encoding)
        from pyNastran.op2v.op2_geom import OP2 as OP2Vectorized
        model = OP2Vectorized(log=log, debug=debug, mode=mode)
        model.set_subcases(subcases)
        model.include_exclude_results(exclude_results=exclude_results,
                                      include_results=include_results)
        model.read_op2(op2_filename=op2_filename, build_dataframe=build_dataframe,
                       skip_undefined_matrices=skip_undefined_matrices, combine=combine,
                       encoding=encoding)
        return model

    if load_geometry:
        from pyNastran.op2.op2_geom import read_op2_geom
        model = read_op2_geom(
            op2_filename=op2_filename, combine=combine, subcases=subcases,
            exclude_results=exclude_results, include_results=include_results,
            validate=True, xref=True,
            build_dataframe=build_dataframe,
            skip_undefined_matrices=skip_undefined_matrices,
            mode=mode, log=log, debug=debug, encoding=encoding)
    else:
        model = OP2(log=log, debug=debug, mode=mode)
        model.set_subcases(subcases)
        model.include_exclude_results(exclude_results=exclude_results,
                                      include_results=include_results)

        model.read_op2(op2_filename=op2_filename, build_dataframe=build_dataframe,
                       skip_undefined_matrices=skip_undefined_matrices, combine=combine,
                       encoding=encoding)

    ## TODO: this will go away when OP2 is refactored
    ## TODO: many methods will be missing, but it's a start...
    ## doesn't support F06 writer
    #obj = Op2F06Attributes()
    #attr_names = object_attributes(obj, mode="public", keys_to_skip=None)
    #for attr_name in attr_names:
        #attr = getattr(model, attr_name)
        #setattr(obj, attr_name, attr)
    #obj.get_op2_stats()
    return model


def _create_hdf5_info(h5_file: H5File, op2_model: OP2) -> None:
    """exports the h5 info group"""
    load_as_h5 = False
    if hasattr(op2_model, 'load_as_h5'):
        load_as_h5 = op2_model.load_as_h5
    if not load_as_h5:
        return
    from pyNastran.op2.op2_interface.hdf5_interface import create_info_group
    create_info_group(h5_file, op2_model)


def _get_keys_to_skip(model: OP2) -> list[str]:
    stress = model.op2_results.stress
    strain = model.op2_results.strain
    force = model.op2_results.force
    strain_energy = model.op2_results.strain_energy
    my_keys_to_skip = [
        'object_methods', 'object_attributes',
    ] + stress.get_table_types(include_class=False) + \
        strain.get_table_types(include_class=False) + \
        force.get_table_types(include_class=False) + \
        strain_energy.get_table_types(include_class=False)
    assert isinstance(my_keys_to_skip, list), my_keys_to_skip
    return my_keys_to_skip


def get_disp_like_dicts(model: OP2) -> list[dict]:
    ato = model.op2_results.ato
    crm = model.op2_results.crm
    psd = model.op2_results.psd
    rms = model.op2_results.rms
    # no = model.op2_results.no
    absi = model.op2_results.abs
    nrl = model.op2_results.nrl
    srss = model.op2_results.srss
    disp_like_dicts = [
        # should NO results be transformed?
        # no.displacements, no.velocities, no.accelerations,
        # no.spc_forces, no.mpc_forces,

        model.displacements,
        ato.displacements, crm.displacements, psd.displacements, rms.displacements,
        # self.displacements_scaled,
        absi.displacements, nrl.displacements, srss.displacements,

        model.velocities,
        ato.velocities, crm.velocities, psd.velocities, rms.velocities,
        absi.velocities, nrl.velocities, srss.velocities,

        model.accelerations,
        ato.accelerations, crm.accelerations, psd.accelerations, rms.accelerations,
        absi.accelerations, nrl.accelerations, srss.accelerations,

        model.eigenvectors,
        model.op2_results.RADCONS.eigenvectors, model.op2_results.RADEFFM.eigenvectors,
        model.op2_results.RADEATC.eigenvectors, model.op2_results.ROUGV1.eigenvectors,

        model.spc_forces, ato.spc_forces, crm.spc_forces, psd.spc_forces, rms.spc_forces,
        absi.spc_forces, nrl.spc_forces, srss.spc_forces,

        model.mpc_forces, ato.mpc_forces, crm.mpc_forces, psd.mpc_forces, rms.mpc_forces,
        absi.mpc_forces, nrl.mpc_forces, srss.mpc_forces,

        # self.applied_loads,
        model.load_vectors,
    ]
    return disp_like_dicts

def _check_result_slice(result, log: SimpleLogger,
                        failed_classes_set: set[str]):
    class_name = result.__class__.__name__
    words = [
        'element', 'element_node', 'element_layer',
        'node_gridtype', 'node_element',
    ]
    skip_classes = [
        'dict',
        'CampbellData',
        'FlutterResponse',
        'GridPointWeight',
        'RealSolidCompositeStressArray',
        'RealSolidCompositeStrainArray',
        'SeparationDistanceArray',
        'TrimDerivatives', 'TrimVariables',
        'HingeMomentDerivatives',
        'ControlSurfacePositionHingeMoment',
        'AeroPressure', 'AeroForce',
        'AcousticResultArray', 'ContributionArray',  # frequency x id, not node/element
    ]
    skip_words = ['eigenvalues', #'mass', 'cddata_list',
    ]
    if hasattr(result, 'slice_by_element_id'):
        nelements = result.nelements
        eids = _get_eids(result)
        obj = result.slice_by_element_id(eids)
        obj_eids = _get_eids(obj)
        assert len(obj_eids) == len(eids), (eids, obj_eids)
        if obj.nelements != nelements:
            log.warning(f'{class_name} lost/gained elements old={nelements} -> new={obj.nelements}')
    elif hasattr(result, 'slice_by_node_id'):
        if hasattr(result, 'node') and not hasattr(result, 'node_gridtype'):
            # grid point stresses (OGS); node is (ntotal, )
            ids = np.unique(result.node)
            obj = result.slice_by_node_id(ids)
            assert obj.data.shape == result.data.shape, (obj.data.shape, result.data.shape)
        elif hasattr(result, 'node_gridtype'):
            ids = result.node_gridtype[:, 0]
            obj = result.slice_by_node_id(ids)
            assert len(result.node_gridtype) == len(ids), result
        else:
            # grid point forces; node_element is (ntimes, ntotal, 2) or (ntotal, 2)
            ids = np.unique(result.node_element[..., 0])
            obj = result.slice_by_node_id(ids)
            assert obj.data.shape == result.data.shape, (obj.data.shape, result.data.shape)
    elif any([hasattr(result, word) for word in skip_words]):
        return
    elif class_name in skip_classes:
        return
    elif any([hasattr(result, word) for word in words]):
        log.warning(f'{class_name} doesnt support slice_by_element_id/slice_by_node_id')
        failed_classes_set.add(class_name)
        return
    else:  # pragma: no cover
        raise NotImplementedError((class_name, result.get_stats()))
    obj.get_stats()


def _get_eids(result) -> np.ndarray:
    # TODO: what result has element=None?
    if getattr(result, 'element_node', None) is not None:
        eids = np.unique(result.element_node[:, 0])
    elif hasattr(result, 'element_layer'):
        # complex composites have element_node=None
        eids = np.unique(result.element_layer[:, 0])

    elif hasattr(result, 'element') and result.element is None:
        # TODO: RealPlateBilinearForceArray
        raise NotImplementedError(result.get_stats())

    elif hasattr(result, '_element_masks'):
        # real strain/kinetic energy; element is (ntimes, ntotal) and the
        # ids can vary by time, so use all times (not just itime=0) and
        # drop the total (eid=100000000) and padding
        element, is_element, unused_is_total = result._element_masks()
        eids = np.unique(element[is_element])
    elif hasattr(result, 'element') and result.element is not None:
        eids = result.element
        if eids.ndim == 2:
            # strain energy
            eids0 = eids[0, :]
            #print(f'eids(itime=0) = {eids0}')
            if isinstance(eids0[0], integer_types):
                # real strain energy ends with a total (eid=100000000);
                # complex strain energy doesn't
                itotals = np.where(eids0 == 100000000)[0]
                eids = eids0[:itotals[0]] if len(itotals) else eids0  # drop the total
                assert 100000000 not in eids, (itotals, eids0, eids)
            else:
                # string; buggy
                itotal = np.where(eids0 == '')[0][0]
                eids = eids0[:itotal] # drop the last id
                assert '' not in eids, (itotal, eids0, eids)
            eids = np.unique(eids)
        # TODO: what result needs this?
        #       probably RealStrainEnergyArray...moving to if check
        #
        # TODO: do I need a unique check for other types?
        #       RealCBeamForceArray? (it was a beam)
        #eids = np.unique(eids)
    else:  # pragma: no cover
        raise NotImplementedError(result)
    return eids
