"""
defines:
 - CalculatorObject

The Calculator makes new fringe results from existing ones, e.g.::

    sqrt(r3**2 + r4**2)       # r3/r4 = the fringe of result cases 3/4
    where(r12 > 0, r12, 0.)
    eid % 2                   # elemental
    x * 0.0254                # nodal

User variables (name = expression) can be created/edited/deleted and used
in other variables and in the result expression.  The new results go in a
'Calculator' folder of the Results sidebar.

Results can be aliased (named), so the math is readable.  An alias is a
case plus the sidebar settings (derivation, transform, nodal combine,
layers) it's read with; by default, the active sidebar settings are
captured, so the same case can be used with different settings::

    self.calculator_obj.add_alias(3, 'oxx')   # oxx = r3 [active settings]
    self.calculator_obj.add_alias(4, 'oyy')
    self.calculator_obj.add_alias(5, 'txy')
    self.calculator_obj.set_alias('vm_max', 6, settings={'min_max_method': 'Max'})
    self.calculator_obj.set_alias('vm_min', 6, settings={'min_max_method': 'Min'})

Settings a result doesn't use are ignored (e.g., a derivation on a
displacement).  r<icase> reads a result with its default settings.
Nodal and elemental values may not be mixed.

Scripting::

    self.calculator_obj.set_variable('vm', 'sqrt(oxx**2 - oxx*oyy + oyy**2 + 3*txy**2)')
    icase = self.calculator_obj.calculate('vm / 50000.', 'margin')
    self.calculator_obj.delete_variable('vm')

"""
from __future__ import annotations
import copy
from typing import Any, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.gui.qt_files.base_gui import BaseGui
from pyNastran.gui.gui_objects.gui_result import GuiResult, VectorGuiResult
from pyNastran.gui.gui_objects.face_result import FaceResult
from pyNastran.gui.gui_objects.vector_results import DispForceVectorResults
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults
from pyNastran.gui.gui_objects.force_results import ForceResults
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import PlateStrainStressResults
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import SolidStrainStressResults
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import CompositeStrainStressResults
from pyNastran.gui.gui_objects.displacements import (
    VectorTable, DisplacementResults as LegacyDisplacementResults,
    ForceTableResults, ElementalTableResults)
from pyNastran.gui.menus.calculator.calculator_utils import (
    RESULT_REGEX, ResultAlias, ResultSpec, VariableResolver, check_variable_name,
    filter_settings, finalize_result, get_input_names, parse_expression,
    settings_to_str, suggest_variable_name)
from pyNastran.gui.menus.calculator.calculator import CalculatorWindow
from pyNastran.utils.mathematics import get_abs_max
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

CALCULATOR_FOLDER = 'Calculator'


class CalculatorObject(BaseGui):
    """defines CalculatorObject"""
    def __init__(self, gui: MainWindow):
        """creates CalculatorObject"""
        super().__init__(gui)
        self._calculator_window_shown = False
        self._calculator_window = None

        # name -> expression; insertion ordered
        self.user_variables: dict[str, str] = {}
        # name -> (icase, sidebar settings); insertion ordered
        self.aliases: dict[str, ResultAlias] = {}
        # the last expression/name (so reopening the menu shows them)
        self.expression = ''
        self.result_name = 'result'
        # the sidebar folder's children list (to append later results)
        self._folder: Optional[list] = None

    def set_calculator_menu(self) -> None:
        """shows the Calculator menu"""
        gui: MainWindow = self.gui
        if not hasattr(gui, 'case_keys') or len(gui.case_keys) == 0:
            gui.log_error('No model has been loaded.')
            return
        if self._calculator_window_shown and self._calculator_window is not None:
            self._calculator_window.update_results()
            self._calculator_window.activateWindow()
            return
        data = {
            'font_size': self.settings.font_size,
            'form': gui.get_form(),
            'expression': self.expression,
            'name': self.result_name,
        }
        self._calculator_window = CalculatorWindow(data, self, win_parent=gui)
        self._calculator_window.show()
        self._calculator_window_shown = True

    def on_calculator_window_closed(self) -> None:
        """the menu was closed"""
        self._calculator_window_shown = False
        self._calculator_window = None

    #---------------------------------------------------------------------------
    # variables
    def set_variable(self, name: str, expression: str,
                     old_name: Optional[str]=None, show_msg: bool=True) -> None:
        """
        Creates/edits a user variable.

        Parameters
        ----------
        name : str
            the variable name (e.g., 'vm')
        expression : str
            the definition (e.g., 'sqrt(oxx**2 + oyy**2)')
        old_name : str; default=None
            rename an existing variable (keeps its position)

        Raises
        ------
        ValueError
            an invalid name/expression, a duplicate name, a circular
            definition, or an expression that fails to evaluate
        """
        name = name.strip()
        expression = expression.strip()
        check_variable_name(name)
        parse_expression(expression)
        if old_name is not None and old_name not in self.user_variables:
            raise ValueError(f'variable {old_name!r} does not exist')
        self._check_name_is_free(name, old_name)
        new_variables = _rename_insert(self.user_variables, name, expression, old_name)

        # evaluate it, so errors show up now (not when it's used)
        self._evaluate(name, user_variables=new_variables)
        self.user_variables = new_variables
        if show_msg:
            self.gui.log_command(f'self.calculator_obj.set_variable({name!r}, {expression!r}'
                                 + (f', old_name={old_name!r})' if old_name else ')'))

    def delete_variable(self, name: str, show_msg: bool=True) -> None:
        """deletes a user variable or result alias"""
        if name not in self.user_variables and name not in self.aliases:
            raise ValueError(f'variable {name!r} does not exist')
        users = self.get_variable_users(name)
        if users:
            raise ValueError(f'variable {name!r} is used by {users}')
        self.user_variables.pop(name, None)
        self.aliases.pop(name, None)
        if show_msg:
            self.gui.log_command(f'self.calculator_obj.delete_variable({name!r})')

    def get_variable_users(self, name: str) -> list[str]:
        """gets the user variables that use a variable/alias"""
        users = []
        for key, expression in self.user_variables.items():
            if key != name and name in get_input_names(parse_expression(expression)):
                users.append(key)
        return users

    def evaluate_variable(self, name: str) -> tuple[Any, str]:
        """gets the (value, location) of a user variable or result alias"""
        return self._evaluate(name)

    def _check_name_is_free(self, name: str, old_name: Optional[str]) -> None:
        """a variable/alias name must be unique across both"""
        if name == old_name:
            return
        if name in self.user_variables or name in self.aliases:
            raise ValueError(f'variable {name!r} already exists')
        if old_name is not None:
            users = self.get_variable_users(old_name)
            if users:
                raise ValueError(f'variable {old_name!r} is used by {users}; '
                                 'it cannot be renamed')

    #---------------------------------------------------------------------------
    # aliases
    def get_active_settings(self, icase: Optional[int]=None) -> dict[str, Any]:
        """
        Gets the active sidebar settings (derivation, transform, nodal
        combine, layers) of the last result shown.

        Parameters
        ----------
        icase : int; default=None
            the result the settings are for; methods_keys (the methods
            table rows) are dropped if it isn't the same type of result as
            the shown one

        Notes
        -----
        methods_keys depend on the result type (layers for plate stress,
        components for displacement), so a plate's [0, 1] would make a
        displacement TX/TY.
        """
        gui: MainWindow = self.gui
        settings = dict(getattr(gui, 'active_sidebar_kwargs', {}))
        if icase is not None and 'methods_keys' in settings:
            icase_active = getattr(gui, 'icase_fringe', None)
            active_obj = gui.result_cases[icase_active][0] if icase_active in gui.result_cases else None
            obj = gui.result_cases[icase][0]
            if type(obj) is not type(active_obj):
                del settings['methods_keys']
        return settings

    def set_alias(self, name: str, icase: int,
                  settings: Optional[dict[str, Any]]=None,
                  old_name: Optional[str]=None,
                  show_msg: bool=True) -> None:
        """
        Creates/edits a result alias: a name for a result case read with
        sidebar settings, so expressions read like math
        (``sqrt(oxx**2 + oyy**2)`` instead of ``sqrt(r12**2 + r13**2)``).

        Parameters
        ----------
        name : str
            the alias (e.g., 'oxx')
        icase : int
            the result case
        settings : dict[str, Any]; default=None
            the sidebar settings (min_max_method, transform, nodal_combine,
            methods_keys); None -> the active sidebar settings.  Settings the
            result doesn't use are dropped (e.g., a derivation on a
            displacement), so the same settings may be used for any result.
        old_name : str; default=None
            rename/edit an existing alias (keeps its position)

        Raises
        ------
        ValueError
            an invalid/duplicate name, an invalid case, or the result can't
            be read (e.g., no fringe)
        """
        gui: MainWindow = self.gui
        name = name.strip()
        check_variable_name(name)
        if old_name is not None and old_name not in self.aliases:
            raise ValueError(f'alias {old_name!r} does not exist')
        self._check_name_is_free(name, old_name)
        if icase not in gui.result_cases:
            raise ValueError(f'icase={icase} is not a result case')
        if settings is None:
            settings = self.get_active_settings(icase)
        obj, (i, resname) = gui.result_cases[icase]
        alias = ResultAlias(icase, filter_settings(obj, i, resname, settings))

        # read it, so errors show up now (not when it's used)
        self._run(lambda: self._read_result(alias.icase, alias.settings, name))
        self.aliases = _rename_insert(self.aliases, name, alias, old_name)
        if show_msg:
            gui.log_command(f'self.calculator_obj.set_alias({name!r}, {icase}, '
                            f'settings={alias.settings!r}'
                            + (f', old_name={old_name!r})' if old_name else ')'))

    def add_alias(self, icase: int, name: Optional[str]=None,
                  settings: Optional[dict[str, Any]]=None,
                  show_msg: bool=True) -> str:
        """
        Gets an alias of a result with the settings, creating one if needed.

        Parameters
        ----------
        icase : int
            the result case
        name : str; default=None
            the alias; None -> reuse an alias with the same case/settings or
            suggest one from the sidebar label (e.g., 'Max Principal' ->
            'max_principal'; the settings are added if the case already has
            an alias, e.g., 'von_mises_min')
        settings : dict[str, Any]; default=None
            the sidebar settings; None -> the active sidebar settings

        Returns
        -------
        name : str
            the alias
        """
        gui: MainWindow = self.gui
        if icase not in gui.result_cases:
            raise ValueError(f'icase={icase} is not a result case')
        if settings is None:
            settings = self.get_active_settings(icase)
        obj, (i, resname) = gui.result_cases[icase]
        settings = filter_settings(obj, i, resname, settings)
        for namei, alias in self.aliases.items():
            if alias.icase == icase and alias.settings == settings and name in (None, namei):
                return namei

        if name is None:
            label = self.get_case_label(icase)
            if any(alias.icase == icase for alias in self.aliases.values()):
                label = f'{label} {settings_to_str(settings)}'
            taken = set(self.user_variables) | set(self.aliases)
            name = suggest_variable_name(label, taken)
        self.set_alias(name, icase, settings, show_msg=show_msg)
        return name

    def get_case_aliases(self) -> dict[int, list[str]]:
        """gets {icase: [alias, ...]}"""
        case_aliases: dict[int, list[str]] = {}
        for name, alias in self.aliases.items():
            case_aliases.setdefault(alias.icase, []).append(name)
        return case_aliases

    def get_case_label(self, icase: int) -> str:
        """gets the sidebar label of a result case"""
        label = _find_form_label(self.gui.get_form(), icase)
        if label is None:
            obj, (unused_i, resname) = self.gui.result_cases[icase]
            label = getattr(obj, 'header', resname)
        return str(label)

    #---------------------------------------------------------------------------
    def get_base_variable(self, name: str,
                          fringe_only: bool=False) -> tuple[Any, Optional[str], Optional[ResultSpec]]:
        """
        Gets a result alias, a result with its default settings (r<icase>),
        or a model variable (x, y, z, nid, eid, pid, mid).

        Returns
        -------
        value : np.ndarray
            the underlying result array (1D scalar for GuiResult/model
            variables/explicit-settings aliases, or the full vector/table
            array for non-GuiResult objects)
        location : str
            'node', 'centroid'
        spec : ResultSpec
            type/shape/compatibility metadata for combining like results

        Raises
        ------
        KeyError
            unknown name
        ValueError
            the case has no usable data (e.g., a normal result)
        """
        gui: MainWindow = self.gui
        if name in self.aliases:
            alias = self.aliases[name]
            return self._read_result(alias.icase, alias.settings, name, fringe_only=fringe_only)
        match = RESULT_REGEX.match(name)
        if match:
            return self._read_result(int(match.group(1)), {}, name, fringe_only=fringe_only)

        if name in ('x', 'y', 'z'):
            xyz = gui.xyz_cid0
            arr = xyz[:, 'xyz'.index(name)].astype('float64')
            return arr, 'node', ResultSpec(kind='GuiResult', location='node', shape=arr.shape)
        if name == 'nid':
            arr = np.asarray(gui.node_ids)
            return arr, 'node', ResultSpec(kind='GuiResult', location='node', shape=arr.shape)
        if name == 'eid':
            arr = np.asarray(gui.element_ids)
            return arr, 'centroid', ResultSpec(kind='GuiResult', location='centroid', shape=arr.shape)
        if name in ('pid', 'mid'):
            result_name = 'PropertyID' if name == 'pid' else 'MaterialID'
            try:
                values = gui.find_result_by_name(result_name, restype='fringe')
            except RuntimeError:
                # the format has no property/material ids (e.g., stl)
                raise ValueError(f'{name}: the model has no {result_name} result') from None
            arr = np.asarray(values, dtype='float64')
            return arr, 'centroid', ResultSpec(kind='GuiResult', location='centroid', shape=arr.shape)
        raise KeyError(name)

    def _read_result(self, icase: int, settings: dict[str, Any],
                     label: str,
                     fringe_only: bool=False) -> tuple[np.ndarray, str, ResultSpec]:
        """
        Reads a result's array and compatibility specification.

        When explicit sidebar ``settings`` are provided on an alias, the
        reduced 1D scalar fringe is read with those settings (producing a
        ``GuiResult`` spec).  Otherwise, non-``GuiResult`` objects expose
        their native vector/table/layer array and a matching ``ResultSpec``
        so only like results with the same shape can be combined.

        Notes
        -----
        Sidebar settings are stored on the result object (shared by several
        cases), so callers must restore the active case (see ``_run``).
        """
        gui: MainWindow = self.gui
        if icase not in gui.result_cases:
            raise ValueError(f'{label}: icase={icase} is not a result case')
        obj, (i, resname) = gui.result_cases[icase]
        filtered = filter_settings(obj, i, resname, settings)

        # Explicit sidebar settings (or fringe_only) intentionally extract a 1D scalar fringe
        if filtered or fringe_only:
            _set_sidebar_args(obj, i, resname, filtered)
            try:
                fringe = obj.get_fringe_result(i, resname)
            except NotImplementedError as error:
                raise ValueError(f'{label}: icase={icase} has no fringe ({error})') from None
            if fringe is None:
                raise ValueError(f'{label}: icase={icase} ({resname!r}) has no fringe result')
            location = obj.get_location(i, resname)
            arr = np.array(fringe, copy=True)
            spec = ResultSpec(kind='GuiResult', location=location, shape=arr.shape)
            return arr, location, spec

        return _read_native_result(obj, i, resname, icase, label)

    def _restore_active_case(self) -> None:
        """puts the sidebar settings back on the shown fringe result"""
        gui: MainWindow = self.gui
        icase = getattr(gui, 'icase_fringe', None)
        if icase is None or icase not in gui.result_cases:
            return
        obj, (i, resname) = gui.result_cases[icase]
        settings = filter_settings(obj, i, resname, self.get_active_settings())
        _set_sidebar_args(obj, i, resname, settings)

    def _run(self, func):
        """runs func and restores the active result's sidebar settings"""
        try:
            return func()
        finally:
            self._restore_active_case()

    def _resolver(self, user_variables: Optional[dict[str, str]]=None,
                  fringe_only: bool=False) -> VariableResolver:
        if user_variables is None:
            user_variables = self.user_variables
        if fringe_only:
            return VariableResolver(
                lambda name: self.get_base_variable(name, fringe_only=True),
                user_variables)
        return VariableResolver(self.get_base_variable, user_variables)

    def _evaluate(self, name: str,
                  user_variables: Optional[dict[str, str]]=None) -> tuple[Any, str]:
        resolver = self._resolver(user_variables)
        return self._run(lambda: resolver.resolve(name))

    def _evaluate_expression(self, expression: str,
                             default_location: str='node',
                             fringe_only: bool=False
                             ) -> tuple[np.ndarray, str, Optional[ResultSpec]]:
        """evaluates and finalizes an expression, returning (array, location, spec)"""
        gui: MainWindow = self.gui
        resolver = self._resolver(fringe_only=fringe_only)
        value, location, spec = self._run(lambda: resolver.evaluate_with_spec(expression))
        nnodes = len(gui.node_ids)
        nelements = len(gui.element_ids)
        array, location = finalize_result(
            value, location, nnodes, nelements,
            default_location=default_location, spec=spec)
        if np.asarray(value).ndim == 0:
            spec = None
        return array, location, spec

    def preview(self, expression: str,
                default_location: str='node') -> tuple[np.ndarray, str]:
        """evaluates an expression without adding a result"""
        array, location, unused_spec = self._evaluate_expression(
            expression, default_location=default_location)
        return array, location

    def calculate(self, expression: str, name: str,
                  default_location: str='node',
                  data_format: Optional[str]=None,
                  show: bool=True, show_msg: bool=True,
                  fringe_only: bool=False) -> int:
        """
        Evaluates an expression and adds it to the Results sidebar.

        Parameters
        ----------
        expression : str
            e.g., 'sqrt(r3**2 + r4**2)'; may have 'name = expr' lines first
        name : str
            the result name/legend title
        default_location : str; default='node'
            the location when the expression only has constants
            ('node', 'centroid')
        data_format : str; default=None -> '%.2f' ('%i' for ints)
            the legend format
        show : bool; default=True
            show the new result

        Returns
        -------
        icase : int
            the new result case

        Raises
        ------
        ValueError
            an invalid expression/name, incompatible result types/shapes,
            or the result is the wrong size
        """
        gui: MainWindow = self.gui
        name = name.strip()
        if not name:
            raise ValueError('the result name is empty')
        array, location, spec = self._evaluate_expression(
            expression, default_location=default_location, fringe_only=fringe_only)
        if np.issubdtype(array.dtype, np.floating) and not np.isfinite(array).any():
            raise ValueError('the result is NaN/inf everywhere')

        res, case_key = _build_result_object(name, array, location, spec, data_format)
        icases = self._add_to_folder(name, res, case_key=case_key)
        icase = icases[0]
        self.expression = expression
        self.result_name = name
        if show:
            gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
        if show_msg:
            gui.log_command(f'self.calculator_obj.calculate({expression!r}, {name!r})')
        return icase

    def _add_to_folder(self, name: str, res: Any,
                       case_key: Optional[tuple[Any, Any]]=None) -> list[int]:
        """adds the result to the Calculator folder (created on first use)"""
        gui: MainWindow = self.gui
        form = gui.get_form()
        folder_exists = self._folder is not None and any(
            len(item) > 2 and item[0] == CALCULATOR_FOLDER and item[2] is self._folder for item in form)
        icases = gui.add_results([(CALCULATOR_FOLDER, [(name, res)])], update=False)
        if case_key is not None:
            gui.result_cases[icases[0]] = (res, case_key)
        if folder_exists:
            # move the new result into the existing folder
            new_folder = form.pop()
            self._folder.extend(new_folder[2])
        else:
            self._folder = form[-1][2]
        gui.res_widget.update_results(form, 'main')
        return icases


def _rename_insert(old: dict[str, Any], name: str, value: Any,
                   old_name: Optional[str]) -> dict[str, Any]:
    """adds/replaces name in a copy of old; a rename keeps the position"""
    new: dict[str, Any] = {}
    if old_name is None:
        new.update(old)
        new[name] = value
        return new
    for key, valuei in old.items():
        if key == old_name:
            new[name] = value
        else:
            new[key] = valuei
    return new


def _set_sidebar_args(obj: Any, i: Any, resname: Any, settings: dict[str, Any]) -> None:
    """applies sidebar settings ({} -> the defaults) to a result object"""
    try:
        obj.set_sidebar_args(i, resname, **settings)
    except NotImplementedError:
        # results without sidebar options (e.g., some vector results)
        pass


def _find_form_label(form: list, icase: int) -> Optional[str]:
    """finds the sidebar label of icase in the form ((label, icase/None, children))"""
    for item in form:
        label, icasei, children = item[0], item[1], item[2]
        if icasei == icase:
            return label
        if icasei is None:
            found = _find_form_label(children, icase)
            if found is not None:
                return found
    return None


def _ids_key(ids: np.ndarray) -> tuple[int, bytes]:
    """hashable exact-match key for an ID/index array"""
    arr = np.ascontiguousarray(ids)
    return (arr.shape, arr.dtype.str, arr.tobytes())


def _extract_stress_component(case: Any, itime: int, iresult: int | str,
                              imax: int, imin: int, label: str) -> np.ndarray:
    """extracts a single component column (or abs_principal) from an OP2 case"""
    if isinstance(iresult, int):
        return np.array(case.data[itime, :, iresult], copy=True)
    if iresult == 'abs_principal':
        omax = case.data[itime, :, imax]
        omin = case.data[itime, :, imin]
        return np.array(get_abs_max(omin, omax, dtype=omin.dtype), copy=True)
    raise ValueError(f'{label}: unsupported stress/strain result key {iresult!r}')


def _clone_case_single_time(case: Any, new_data: np.ndarray) -> Any:
    """shallow-copies an OP2 case object and replaces its data with a 1-step array"""
    new_case = copy.copy(case)
    new_case.data = new_data
    if hasattr(new_case, 'ntimes'):
        new_case.ntimes = 1
    if hasattr(new_case, '_times') and len(new_case._times) > 1:
        new_case._times = new_case._times[:1]
    return new_case


def _read_native_result(obj: Any, i: Any, resname: Any,
                        icase: int, label: str) -> tuple[np.ndarray, str, ResultSpec]:
    """
    Reads a result object's native data array and builds its ResultSpec so
    that only like results with matching shapes and IDs can be combined.
    """
    from pyNastran.converters.nastran.gui.result_objects.energy_results import (
        CentroidalNodalGuiResult)
    from pyNastran.converters.nastran.gui.result_objects.simple_table_results import (
        SimpleTableResults)
    from pyNastran.converters.nastran.gui.result_objects.layered_table_results import (
        LayeredTableResults)

    # Check specialized GuiResult subclasses before plain GuiResult
    if isinstance(obj, VectorGuiResult):
        arr = np.array(obj.vectors, copy=True)
        spec = ResultSpec(
            kind='VectorGuiResult',
            location=obj.location,
            shape=arr.shape,
            compat_key=(obj._deflects,),
            template=(obj, i, resname),
        )
        return arr, obj.location, spec

    if isinstance(obj, FaceResult):
        arr = np.array(obj.face_value, copy=True)
        spec = ResultSpec(
            kind='FaceResult',
            location='centroid',
            shape=arr.shape,
            compat_key=(_ids_key(obj.element_index), _ids_key(obj.face_centroid)),
            template=(obj, i, resname),
        )
        return arr, 'centroid', spec

    if isinstance(obj, GuiResult):
        _set_sidebar_args(obj, i, resname, {})
        fringe = obj.get_fringe_result(i, resname)
        if fringe is None:
            raise ValueError(f'{label}: icase={icase} ({resname!r}) has no fringe result')
        location = obj.get_location(i, resname)
        arr = np.array(fringe, copy=True)
        template = (obj, i, resname) if isinstance(obj, CentroidalNodalGuiResult) else None
        spec = ResultSpec(
            kind='GuiResult',
            location=location,
            shape=arr.shape,
            template=template,
        )
        return arr, location, spec

    if isinstance(obj, DispForceVectorResults):
        t0 = obj.t123_offset
        arr = np.array(obj.case.data[i, :, t0:t0 + 3], copy=True)
        nids = obj.case.node_gridtype[:, 0]
        spec = ResultSpec(
            kind=type(obj).__name__,
            location='node',
            shape=arr.shape,
            compat_key=(t0, obj.is_real, _ids_key(nids)),
            is_complex=obj.is_complex,
            template=(obj, i, resname),
        )
        return arr, 'node', spec

    if isinstance(obj, VectorTable):
        arr = np.array(obj.dxyz if obj.dim == 2 else obj.dxyz[i, :, :], copy=True)
        spec = ResultSpec(
            kind=type(obj).__name__,
            location=obj.location,
            shape=arr.shape,
            compat_key=(obj.is_real,),
            is_complex=obj.is_complex,
            template=(obj, i, resname),
        )
        return arr, obj.location, spec

    if isinstance(obj, SimpleTableResults):
        itime, imethod, unused_header = resname
        arr = np.array(obj.scalars[itime, :, imethod], copy=True)
        spec = ResultSpec(
            kind=type(obj).__name__,
            location=obj.location,
            shape=arr.shape,
            compat_key=(obj.eid_max, obj.is_real, _ids_key(obj.eids)),
            is_complex=obj.is_complex,
            template=(obj, i, resname),
        )
        return arr, obj.location, spec

    if isinstance(obj, LayeredTableResults):
        itime, ilayer, imethod, unused_header = resname
        arr = np.array(obj.scalars[itime, :, ilayer, imethod], copy=True)
        spec = ResultSpec(
            kind='LayeredTableResults',
            location='centroid',
            shape=arr.shape,
            compat_key=(obj.eid_max, obj.is_real, _ids_key(obj.eids)),
            is_complex=obj.is_complex,
            template=(obj, i, resname),
        )
        return arr, 'centroid', spec

    if isinstance(obj, PlateStrainStressResults):
        itime, iresult, unused_header = resname
        slices = [
            _extract_stress_component(case, itime, iresult, imax=5, imin=6, label=label)
            for case in obj.cases
        ]
        arr = np.concatenate(slices)
        compat_key = (
            obj.is_fiber_distance,
            obj.is_real,
            tuple((type(c).__name__, c.data.shape[1], _ids_key(c.element_node))
                  for c in obj.cases),
        )
        spec = ResultSpec(
            kind='PlateStrainStressResults',
            location='centroid',
            shape=arr.shape,
            compat_key=compat_key,
            is_complex=obj.is_complex,
            template=(obj, i, resname),
        )
        return arr, 'centroid', spec

    if isinstance(obj, SolidStrainStressResults):
        itime, iresult, unused_header = resname
        slices = [
            _extract_stress_component(case, itime, iresult, imax=6, imin=8, label=label)
            for case in obj.cases
        ]
        arr = np.concatenate(slices)
        compat_key = (
            obj.is_real,
            tuple((type(c).__name__, c.data.shape[1], _ids_key(c.element_node))
                  for c in obj.cases),
        )
        spec = ResultSpec(
            kind='SolidStrainStressResults',
            location='centroid',
            shape=arr.shape,
            compat_key=compat_key,
            is_complex=obj.is_complex,
            template=(obj, i, resname),
        )
        return arr, 'centroid', spec

    if isinstance(obj, CompositeStrainStressResults):
        itime, iresult, unused_header = resname
        arr = _extract_stress_component(obj.case, itime, iresult, imax=6, imin=7, label=label)
        compat_key = (
            obj.is_real,
            type(obj.case).__name__,
            obj.case.data.shape[1],
            _ids_key(obj.case.element_layer),
        )
        spec = ResultSpec(
            kind='CompositeStrainStressResults',
            location='centroid',
            shape=arr.shape,
            compat_key=compat_key,
            is_complex=obj.is_complex,
            template=(obj, i, resname),
        )
        return arr, 'centroid', spec

    # Fallback for other GuiResultCommon subclasses: isolate by class name & shape
    _set_sidebar_args(obj, i, resname, {})
    try:
        fringe = obj.get_fringe_result(i, resname)
    except NotImplementedError as error:
        raise ValueError(f'{label}: icase={icase} has no fringe ({error})') from None
    if fringe is None:
        raise ValueError(f'{label}: icase={icase} ({resname!r}) has no fringe result')
    location = obj.get_location(i, resname)
    arr = np.array(fringe, copy=True)
    spec = ResultSpec(kind=type(obj).__name__, location=location, shape=arr.shape)
    return arr, location, spec


def _build_result_object(name: str, array: np.ndarray, location: str,
                         spec: Optional[ResultSpec],
                         data_format: Optional[str]
                         ) -> tuple[Any, Optional[tuple[Any, Any]]]:
    """
    Constructs the GUI result object matching ``spec`` and returns
    ``(result_obj, case_key)`` where ``case_key`` overrides the default
    ``(subcase_id, name)`` tuple in ``gui.result_cases`` when needed.
    """
    subcase_id = 0
    if spec is None or spec.template is None:
        res = GuiResult(subcase_id, name, name, location, array,
                        data_format=data_format, colormap='',
                        uname='Calculator')
        return res, None

    from pyNastran.converters.nastran.gui.result_objects.energy_results import (
        CentroidalNodalGuiResult)
    from pyNastran.converters.nastran.gui.result_objects.simple_table_results import (
        SimpleTableResults)
    from pyNastran.converters.nastran.gui.result_objects.layered_table_results import (
        LayeredTableResults)

    obj, unused_i, resname = spec.template

    if isinstance(obj, CentroidalNodalGuiResult) and location == 'centroid':
        res = CentroidalNodalGuiResult(
            subcase_id, header=name, title=name, scalar=array,
            element_id=obj.element_id, node_id=obj.node_id,
            geometry=obj.geometry,
            data_format=data_format or obj.data_format_default,
            colormap=obj.colormap_default, uname='Calculator')
        return res, None

    if isinstance(obj, VectorGuiResult):
        res = VectorGuiResult(
            subcase_id, header=name, title=name, location=obj.location,
            vectors=array, scalar=None, xyz=obj.xyz, deflects=obj._deflects,
            data_format=data_format, colormap=obj.colormap_default,
            uname='Calculator')
        return res, None

    if isinstance(obj, FaceResult):
        res = FaceResult(
            subcase_id, header=name, title=name, nelements=len(obj.scalar),
            element_index=obj.element_index, face_xyz=obj.face_xyz,
            face_nnodes=obj.face_nnodes, face_centroid=obj.face_centroid,
            face_value=array.astype('float32'), face_vector=obj.face_vector,
            face_outward=obj.face_outward,
            data_format=data_format, uname='Calculator')
        return res, None

    if isinstance(obj, DisplacementResults):
        ncols = obj.case.data.shape[2]
        new_data = np.zeros((1, array.shape[0], ncols), dtype=array.dtype)
        t0 = obj.t123_offset
        new_data[0, :, t0:t0 + 3] = array
        new_case = _clone_case_single_time(obj.case, new_data)
        res = DisplacementResults(
            subcase_id=subcase_id,
            node_id=obj.node_id,
            xyz=obj.xyz,
            dxyz=new_case,
            title=name,
            t123_offset=t0,
            dim_max=obj.dim_max,
            data_format=data_format or obj.data_format,
            colormap=obj.colormap_default,
            uname='Calculator',
            coords=obj.coords,
        )
        return res, (0, name)

    if isinstance(obj, ForceResults):
        ncols = obj.case.data.shape[2]
        new_data = np.zeros((1, array.shape[0], ncols), dtype=array.dtype)
        t0 = obj.t123_offset
        new_data[0, :, t0:t0 + 3] = array
        new_case = _clone_case_single_time(obj.case, new_data)
        res = ForceResults(
            subcase_id=subcase_id,
            node_id=obj.node_id,
            xyz=obj.xyz,
            case=new_case,
            title=name,
            t123_offset=t0,
            methods_txyz_rxyz=list(obj.methods_txyz_rxyz),
            index_to_base_title_annotation=copy.deepcopy(obj.index_to_base_title_annotation),
            dim_max=obj.dim_max,
            data_format=data_format or obj.data_format,
            colormap=obj.colormap_default,
            uname='Calculator',
            coords=obj.coords,
        )
        return res, (0, name)

    if isinstance(obj, LegacyDisplacementResults):
        fmt = data_format or (obj.data_formats_default[0] if obj.data_formats_default else '%g')
        scale = obj.scales_default[0] if obj.scales_default else 1.0
        res = LegacyDisplacementResults(
            subcase_id, [name], [name], obj.xyz, array, None, [scale],
            data_formats=[fmt], colormap=obj.colormap_default,
            set_max_min=True, uname='Calculator')
        return res, (0, name)

    if isinstance(obj, ForceTableResults):
        fmt = data_format or (obj.data_formats_default[0] if obj.data_formats_default else '%g')
        scale = obj.scales_default[0] if obj.scales_default else 1.0
        res = ForceTableResults(
            subcase_id, [name], [name], array, None, [scale],
            data_formats=[fmt], colormap=obj.colormap_default,
            set_max_min=True, uname='Calculator')
        return res, (0, name)

    if isinstance(obj, ElementalTableResults):
        fmt = data_format or (obj.data_formats_default[0] if obj.data_formats_default else '%g')
        scale = obj.scales_default[0] if obj.scales_default else 1.0
        res = ElementalTableResults(
            subcase_id, [name], [name], array, None, [scale],
            data_formats=[fmt], colormap=obj.colormap_default,
            set_max_min=True, uname='Calculator')
        return res, (0, name)

    if isinstance(obj, SimpleTableResults):
        fmt = data_format or (obj.data_formats[0] if obj.data_formats else '%g')
        scalars_out = array[np.newaxis, :, np.newaxis]
        res = SimpleTableResults(
            subcase_id, [name], obj.eids, obj.eid_max, scalars_out, [name],
            data_format=fmt, colormap=obj.colormap_default,
            location=obj.location, uname='Calculator')
        return res, (0, (0, 0, name))

    if isinstance(obj, LayeredTableResults):
        fmt = data_format or (obj.data_formats[0] if obj.data_formats else '%.3f')
        scalars_out = array[np.newaxis, :, np.newaxis, np.newaxis]
        res = LayeredTableResults(
            subcase_id, [name], obj.eids, obj.eid_max, scalars_out, [name],
            data_formats=[fmt], colormap=obj.colormap_default,
            uname='Calculator')
        return res, (0, (0, 0, 0, name))

    if isinstance(obj, PlateStrainStressResults):
        itime = resname[0]
        iresult_out = 7  # non-transformable scalar/invariant slot
        new_cases = []
        offset = 0
        for case in obj.cases:
            nrows = case.data.shape[1]
            new_data = np.zeros((1, nrows, case.data.shape[2]), dtype=array.dtype)
            new_data[0, :, 0] = case.data[itime, :, 0]  # preserve fiber distance/curvature
            new_data[0, :, iresult_out] = array[offset:offset + nrows]
            offset += nrows
            new_cases.append(_clone_case_single_time(case, new_data))
        new_result = dict(obj.result)
        new_result[iresult_out] = (name, name)
        res = PlateStrainStressResults(
            subcase_id=subcase_id,
            model=obj.model,
            node_id=obj.node_id,
            element_id=obj.element_id,
            cases=new_cases,
            result=new_result,
            title=name,
            is_fiber_distance=obj.is_fiber_distance,
            data_format=data_format or obj.data_format,
            colormap=obj.colormap_default,
            uname='Calculator',
            geometry=obj.geometry,
        )
        return res, (0, (0, iresult_out, name))

    if isinstance(obj, SolidStrainStressResults):
        iresult_out = 9  # non-transformable scalar/invariant slot
        new_cases = []
        offset = 0
        for case in obj.cases:
            nrows = case.data.shape[1]
            new_data = np.zeros((1, nrows, case.data.shape[2]), dtype=array.dtype)
            new_data[0, :, iresult_out] = array[offset:offset + nrows]
            offset += nrows
            new_cases.append(_clone_case_single_time(case, new_data))
        new_result_dict = dict(obj.result_dict)
        new_result_dict[iresult_out] = (name, name)
        res = SolidStrainStressResults(
            subcase_id=subcase_id,
            model=obj.model,
            node_id=obj.node_id,
            element_id=obj.element_id,
            cases=new_cases,
            result_dict=new_result_dict,
            title=name,
            data_format=data_format or obj.data_format,
            colormap=obj.colormap_default,
            uname='Calculator',
            geometry=obj.geometry,
        )
        return res, (0, (0, iresult_out, name))

    if isinstance(obj, CompositeStrainStressResults):
        iresult_out = 8  # non-transformable scalar/invariant slot
        nrows = obj.case.data.shape[1]
        new_data = np.zeros((1, nrows, obj.case.data.shape[2]), dtype=array.dtype)
        new_data[0, :, iresult_out] = array
        new_case = _clone_case_single_time(obj.case, new_data)
        new_result = dict(obj.result)
        new_result[iresult_out] = name
        res = CompositeStrainStressResults(
            subcase_id=subcase_id,
            model=obj.model,
            element_id=obj.element_id,
            case=new_case,
            result=new_result,
            title=name,
            data_format=data_format or obj.data_format,
            colormap=obj.colormap_default,
            uname='Calculator',
            geometry=obj.geometry,
        )
        return res, (0, (0, iresult_out, name))

    res = GuiResult(subcase_id, name, name, location, array,
                    data_format=data_format, colormap='',
                    uname='Calculator')
    return res, None
