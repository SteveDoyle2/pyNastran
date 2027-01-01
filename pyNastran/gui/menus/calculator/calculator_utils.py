"""
defines:
 - parse_expression(expression)
 - get_input_names(tree)
 - evaluate_tree(tree, variables)
 - VariableResolver
 - check_variable_name(name)

A safe numpy calculator for the GUI Calculator menu.  It's Qt/vtk free, so
it can be tested and scripted on its own.

Expressions are a restricted subset of Python:
 - numbers, + - * / // % ** (unary + -), comparisons, & | ^ ~
 - calls to the whitelisted functions in ``FUNCTIONS`` (e.g., sqrt(r3))
 - names: results (r12 = result case 12), x/y/z/nid (nodal), eid
   (elemental), user variables, and the constants in ``CONSTANTS``
 - optional assignment lines before the final expression::

       a = r3 ** 2
       b = r4 ** 2
       sqrt(a + b)

Attribute access, subscripts, strings, lambdas, imports, comprehensions,
etc. are rejected, so an expression can't run arbitrary code.
"""
from __future__ import annotations
import ast
import keyword
import re
from dataclasses import dataclass, field
from typing import Any, Callable, Optional

import numpy as np

# (function, one line description)
FUNCTION_DOCS: dict[str, tuple[Callable, str]] = {
    # basic
    'abs': (np.abs, 'absolute value; magnitude of a complex value'),
    'sqrt': (np.sqrt, 'square root'),
    'power': (np.power, 'power(a, b) = a ** b'),
    'exp': (np.exp, 'natural exponential'),
    'exp10': (lambda a: np.power(10., a), '10 ** a'),
    'log': (np.log, 'natural logarithm'),
    'log10': (np.log10, 'base 10 logarithm'),
    'sign': (np.sign, '-1, 0, 1'),
    'floor': (np.floor, 'round down'),
    'ceil': (np.ceil, 'round up'),
    'round': (np.round, 'round(a, ndecimals=0)'),
    'hypot': (np.hypot, 'hypot(a, b) = sqrt(a**2 + b**2)'),
    'norm3': (lambda a, b, c: np.sqrt(a**2 + b**2 + c**2), 'norm3(a, b, c) = sqrt(a**2 + b**2 + c**2)'),
    # trig
    'sin': (np.sin, 'sine (radians)'),
    'cos': (np.cos, 'cosine (radians)'),
    'tan': (np.tan, 'tangent (radians)'),
    'arcsin': (np.arcsin, 'arcsine (radians)'),
    'arccos': (np.arccos, 'arccosine (radians)'),
    'arctan': (np.arctan, 'arctangent (radians)'),
    'arctan2': (np.arctan2, 'arctan2(y, x) (radians)'),
    'sinh': (np.sinh, 'hyperbolic sine'),
    'cosh': (np.cosh, 'hyperbolic cosine'),
    'tanh': (np.tanh, 'hyperbolic tangent'),
    'degrees': (np.degrees, 'radians to degrees'),
    'radians': (np.radians, 'degrees to radians'),
    # element-wise selection
    'minimum': (np.minimum, 'element-wise minimum(a, b)'),
    'maximum': (np.maximum, 'element-wise maximum(a, b)'),
    'clip': (np.clip, 'clip(a, amin, amax)'),
    'where': (np.where, 'where(condition, a, b)'),
    'isnan': (np.isnan, 'True where a is NaN'),
    'nan_to_num': (np.nan_to_num, 'replace NaN with 0 (and inf with large numbers)'),
    # complex
    'real': (np.real, 'real part'),
    'imag': (np.imag, 'imaginary part'),
    'angle': (lambda a: np.angle(a, deg=True), 'phase angle (degrees)'),
    'conj': (np.conj, 'complex conjugate'),
    # reductions (return a single value, which is broadcast to every node/element)
    'min': (np.nanmin, 'minimum of all values (ignores NaN)'),
    'max': (np.nanmax, 'maximum of all values (ignores NaN)'),
    'mean': (np.nanmean, 'mean of all values (ignores NaN)'),
    'std': (np.nanstd, 'standard deviation of all values (ignores NaN)'),
    'sum': (np.nansum, 'sum of all values (ignores NaN)'),
}
FUNCTIONS: dict[str, Callable] = {name: func for name, (func, unused_doc) in FUNCTION_DOCS.items()}

CONSTANTS: dict[str, float] = {
    'pi': np.pi,
    'e': np.e,
    'nan': np.nan,
    'inf': np.inf,
}

# built-in model variables -> location
MODEL_VARIABLES: dict[str, tuple[str, str]] = {
    'x': ('node', 'nodal x coordinate (global)'),
    'y': ('node', 'nodal y coordinate (global)'),
    'z': ('node', 'nodal z coordinate (global)'),
    'nid': ('node', 'node id'),
    'eid': ('centroid', 'element id'),
    'pid': ('centroid', 'property id (the PropertyID result)'),
    'mid': ('centroid', 'material id (the MaterialID result)'),
}
RESULT_REGEX = re.compile(r'^r(\d+)$')

# the sidebar settings a result alias stores (see ResultsSidebar)
#  - min_max_method : the derivation (e.g., 'Absolute Max', 'Max', 'Min')
#  - transform : the coordinate system (e.g., 'Material')
#  - nodal_combine : 'Centroid' (elemental) or an averaging (nodal)
#  - methods_keys : the selected methods rows (e.g., layers/plies)
SETTING_KEYS = ('min_max_method', 'transform', 'nodal_combine', 'methods_keys')


@dataclass
class ResultAlias:
    """
    A named result: the case and the sidebar settings it's read with.

    Parameters
    ----------
    icase : int
        the result case
    settings : dict[str, Any]
        the sidebar settings (see SETTING_KEYS); the ones a result doesn't
        use are ignored, and {} is the result's default
    """
    icase: int
    settings: dict[str, Any] = field(default_factory=dict)

    def __str__(self) -> str:
        settings_str = settings_to_str(self.settings)
        return f'r{self.icase} [{settings_str}]' if settings_str else f'r{self.icase}'


def settings_to_str(settings: dict[str, Any]) -> str:
    """
    Formats sidebar settings, e.g., 'Absolute Max, Material, Centroid, methods=[0, 1]'.
    Blank values are skipped; {} -> ''.
    """
    words = []
    for key in SETTING_KEYS:
        value = settings.get(key)
        if value in (None, '', []):
            continue
        words.append(f'methods={list(value)}' if key == 'methods_keys' else str(value))
    return ', '.join(words)


def filter_settings(obj: Any, i: Any, resname: Any,
                    settings: dict[str, Any]) -> dict[str, Any]:
    """
    Keeps the sidebar settings a result supports.  The same settings may be
    passed to every result (e.g., stress and displacement); the ones a
    result doesn't use are dropped.

    Parameters
    ----------
    obj : GuiResultCommon-like
        the result object
    i, resname : Any
        the case keys (``gui.result_cases[icase] = (obj, (i, resname))``)
    settings : dict[str, Any]
        the sidebar settings (see SETTING_KEYS)

    Returns
    -------
    settings : dict[str, Any]
        the supported settings

    Notes
    -----
    A value is kept only if it's one of the result's options (e.g., a
    'Max' derivation is dropped for a result that only has 'Absolute Max').
    """
    def options(method_name: str) -> Any:
        try:
            return getattr(obj, method_name)(i, resname)[1]
        except (AttributeError, NotImplementedError):
            # results without the sidebar option (e.g., GuiResult)
            return []

    filtered: dict[str, Any] = {}
    min_max_method = settings.get('min_max_method')
    if min_max_method:
        derivation_dict = options('has_derivation_transform')
        if isinstance(derivation_dict, dict) and min_max_method in derivation_dict.get('derivation', []):
            filtered['min_max_method'] = min_max_method

    transform = settings.get('transform')
    if transform and transform in options('has_coord_transform'):
        filtered['transform'] = transform

    nodal_combine = settings.get('nodal_combine')
    if nodal_combine and nodal_combine in options('has_nodal_combine_transform'):
        filtered['nodal_combine'] = nodal_combine

    methods_keys = settings.get('methods_keys')
    if methods_keys:
        try:
            has_methods = obj.has_methods_table(i, resname)
        except (AttributeError, NotImplementedError):
            # results without a methods table
            has_methods = False
        if has_methods:
            filtered['methods_keys'] = list(methods_keys)
    return filtered

_ALLOWED_NODES = (
    ast.Module, ast.Expr, ast.Assign, ast.Expression,
    ast.BinOp, ast.UnaryOp, ast.Compare, ast.Call,
    ast.Name, ast.Load, ast.Store, ast.Constant,
    # operators
    ast.Add, ast.Sub, ast.Mult, ast.Div, ast.FloorDiv, ast.Mod, ast.Pow,
    ast.USub, ast.UAdd, ast.Invert,
    ast.BitAnd, ast.BitOr, ast.BitXor,
    ast.Eq, ast.NotEq, ast.Lt, ast.LtE, ast.Gt, ast.GtE,
)

_OPERATOR_HINTS: dict[type[ast.AST], str] = {
    ast.Pow: '** = exponent',
    ast.BitXor: '^ = bitwise xor',
    ast.BitAnd: '& = bitwise/boolean and',
    ast.BitOr: '| = bitwise/boolean or',
    ast.Invert: '~ = bitwise/boolean not',
    ast.FloorDiv: '// = floor division',
    ast.Mod: '% = modulo',
}

_SYNTAX_HINTS: tuple[tuple[str, str], ...] = (
    ('&&', 'use & for element-wise and'),
    ('||', 'use | for element-wise or'),
    ('~=', 'use != for not equal'),
)


def _format_operator_hints(tree: ast.Module) -> str:
    """
    Describes non-obvious operators used in ``tree`` (for error messages),
    e.g., ``^ = bitwise xor, ** = exponent``.
    """
    used_types = {type(node) for node in ast.walk(tree)}
    hints = [desc for op_type, desc in _OPERATOR_HINTS.items() if op_type in used_types]
    if ast.BitXor in used_types and ast.Pow not in used_types:
        # users who write a^2 usually meant a**2
        hints.append('** = exponent')
    if (ast.BitAnd in used_types or ast.BitOr in used_types) and ast.Compare in used_types:
        hints.append('parenthesize comparisons around &/|, e.g., (a > 0) & (b > 0)')
    elif any(isinstance(node, ast.Compare) and len(node.ops) > 1 for node in ast.walk(tree)):
        hints.append('chained comparisons need parentheses and &, e.g., (a < b) & (b < c)')
    return ', '.join(hints)


def check_variable_name(name: str) -> None:
    """
    Checks that a user variable name is valid.

    Raises
    ------
    ValueError
        the name isn't an identifier, is a Python keyword, or collides with
        a function, constant, model variable (x, y, z, nid, eid, pid, mid) or a
        result name (r0, r1, ...)
    """
    if not name.isidentifier() or keyword.iskeyword(name):
        raise ValueError(f'variable name={name!r} is not a valid name (e.g., stress_ratio)')
    if name.startswith('_'):
        raise ValueError(f'variable name={name!r} may not start with an underscore')
    if name in FUNCTIONS:
        raise ValueError(f'variable name={name!r} is a function')
    if name in CONSTANTS:
        raise ValueError(f'variable name={name!r} is a constant')
    if name in MODEL_VARIABLES:
        raise ValueError(f'variable name={name!r} is a model variable')
    if RESULT_REGEX.match(name):
        raise ValueError(f'variable name={name!r} is reserved for results (r<icase>)')


def is_valid_variable_name(name: str) -> bool:
    """True if check_variable_name passes"""
    try:
        check_variable_name(name)
    except ValueError:
        return False
    return True


def suggest_variable_name(label: str, existing: set[str] | dict[str, Any]) -> str:
    """
    Suggests an alias name for a result from its sidebar label.

    Parameters
    ----------
    label : str
        the sidebar label (e.g., 'oxx', 'Max Principal', 'von Mises (psi)')
    existing : set[str] / dict[str, Any]
        names that are taken (e.g., the user variables)

    Returns
    -------
    name : str
        a valid, unused variable name (e.g., 'oxx', 'max_principal',
        'von_mises_psi'); 'oxx_2' if 'oxx' is taken

    Notes
    -----
    Reserved names get a 'res_' prefix (e.g., 'x' -> 'res_x').
    """
    name = re.sub(r'[^0-9a-zA-Z]+', '_', label.strip()).strip('_').lower()
    if not name:
        name = 'res'
    if name[0].isdigit() or not is_valid_variable_name(name):
        name = f'res_{name}'
    base = name
    i = 2
    while name in existing or not is_valid_variable_name(name):
        name = f'{base}_{i}'
        i += 1
    return name


def parse_expression(expression: str) -> ast.Module:
    """
    Parses and validates an expression.

    Parameters
    ----------
    expression : str
        zero or more ``name = expr`` lines followed by a final expression

    Returns
    -------
    tree : ast.Module
        the validated tree

    Raises
    ------
    ValueError
        a syntax error, a disallowed construct (attributes, strings,
        subscripts, ...), an unknown function, or a bad assignment
    """
    expression = expression.strip()
    if not expression:
        raise ValueError('the expression is empty')
    try:
        tree = ast.parse(expression, mode='exec')
    except SyntaxError as error:
        hints = [hint for token, hint in _SYNTAX_HINTS if token in expression]
        suffix = f' ({", ".join(hints)})' if hints else ''
        raise ValueError(f'invalid syntax: {error.msg} (line {error.lineno}){suffix}') from None

    for node in ast.walk(tree):
        if not isinstance(node, _ALLOWED_NODES):
            if isinstance(node, ast.BoolOp):
                raise ValueError("'and'/'or' are not allowed; use & / | with parentheses, "
                                 'e.g., (a > 0) & (b > 0)')
            if isinstance(node, ast.Not):
                raise ValueError("'not' is not allowed; use ~ for element-wise not, e.g., ~(a > 0)")
            raise ValueError(f'{type(node).__name__!r} is not allowed in a calculator expression')
        if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float, complex)):
            raise ValueError(f'constant={node.value!r} is not allowed; only numbers are supported')
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name):
                raise ValueError('only simple function calls are allowed (e.g., sqrt(r1))')
            if node.func.id not in FUNCTIONS:
                raise ValueError(f'function={node.func.id!r} is not supported; '
                                 f'allowed={sorted(FUNCTIONS)}')
            if node.keywords:
                raise ValueError(f'keyword arguments are not supported in {node.func.id}()')

    body = tree.body
    if not body or not isinstance(body[-1], ast.Expr):
        raise ValueError('the last line must be an expression (e.g., sqrt(a))')
    for stmt in body[:-1]:
        if not isinstance(stmt, ast.Assign):
            raise ValueError('only "name = expression" lines may come before the final expression')
        if len(stmt.targets) != 1 or not isinstance(stmt.targets[0], ast.Name):
            raise ValueError('assignments must be to a single name (e.g., a = r1 * 2)')
        check_variable_name(stmt.targets[0].id)
    return tree


def get_input_names(tree: ast.Module) -> list[str]:
    """
    Gets the names an expression reads that it doesn't define itself
    (results, model variables, user variables), in first-use order.
    Functions and constants are excluded.
    """
    local_names: set[str] = set()
    names: list[str] = []
    for stmt in tree.body:
        value = stmt.value
        for node in ast.walk(value):
            if not isinstance(node, ast.Name):
                continue
            name = node.id
            is_func = any(isinstance(call, ast.Call) and call.func is node
                          for call in ast.walk(value))
            if is_func or name in local_names or name in CONSTANTS or name in names:
                continue
            names.append(name)
        if isinstance(stmt, ast.Assign):
            local_names.add(stmt.targets[0].id)
    return names


def evaluate_tree(tree: ast.Module, variables: dict[str, Any]) -> Any:
    """
    Evaluates a tree from ``parse_expression``.

    Parameters
    ----------
    tree : ast.Module
        the validated tree
    variables : dict[name] = value
        the input values (arrays/scalars); see ``get_input_names``

    Returns
    -------
    value : np.ndarray / scalar
        the value of the final expression

    Notes
    -----
    The tree was whitelisted by ``parse_expression`` (no attributes, no
    dunder access), and builtins are disabled, so ``eval`` is safe here.
    """
    namespace: dict[str, Any] = {'__builtins__': {}}
    namespace.update(CONSTANTS)
    namespace.update(FUNCTIONS)
    namespace.update(variables)

    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        for stmt in tree.body[:-1]:
            code = compile(ast.Expression(stmt.value), '<calculator>', 'eval')
            namespace[stmt.targets[0].id] = eval(code, namespace)
        code = compile(ast.Expression(tree.body[-1].value), '<calculator>', 'eval')
        value = eval(code, namespace)
    return value


def combine_locations(locations: dict[str, Optional[str]]) -> Optional[str]:
    """
    Combines the locations of the inputs of an expression.

    Parameters
    ----------
    locations : dict[name] = location
        location : 'node', 'centroid', None (a scalar; goes anywhere)

    Returns
    -------
    location : str / None
        'node', 'centroid', None (all scalars)

    Raises
    ------
    ValueError
        nodal and elemental inputs are mixed
    """
    nodal = [name for name, loc in locations.items() if loc == 'node']
    elemental = [name for name, loc in locations.items() if loc == 'centroid']
    if nodal and elemental:
        raise ValueError(f'nodal {nodal} and elemental {elemental} values '
                         'may not be mixed in one expression')
    if nodal:
        return 'node'
    if elemental:
        return 'centroid'
    return None


@dataclass(frozen=True)
class ResultSpec:
    """
    Describes the type, location, shape, and compatibility key of a result
    array in a calculator expression.

    Two non-scalar results may be combined only if they have the same
    ``kind``, ``location``, ``shape``, and ``compat_key``.  Pure scalars
    have ``spec=None`` and may be combined with any result.
    """
    kind: str
    location: Optional[str]
    shape: tuple[int, ...]
    compat_key: tuple[Any, ...] = ()
    is_complex: bool = False
    template: Any = field(default=None, repr=False, compare=False)


def combine_result_specs(specs: dict[str, Optional[ResultSpec]]) -> Optional[ResultSpec]:
    """
    Checks that all non-scalar inputs in an expression are compatible
    (like result types with the same location, shape, and structural IDs).

    Parameters
    ----------
    specs : dict[name] = ResultSpec | None
        None denotes a pure scalar/constant (compatible with any result).

    Returns
    -------
    spec : ResultSpec | None
        the combined result specification, or None if all inputs are scalars

    Raises
    ------
    ValueError
        incompatible result types, mixed locations, mismatched shapes, or
        mismatched structural keys (e.g., different node/element sets or
        vector offsets)
    """
    non_scalar = [(name, spec) for name, spec in specs.items() if spec is not None]
    if not non_scalar:
        return None
    first_name, first = non_scalar[0]
    for name, spec in non_scalar[1:]:
        if spec.kind != first.kind:
            raise ValueError(
                f'cannot combine incompatible result types: '
                f'{first_name!r} ({first.kind}) and {name!r} ({spec.kind})')
        if spec.location != first.location:
            raise ValueError(
                f'nodal and elemental values may not be mixed: '
                f'{first_name!r} ({first.location}) and {name!r} ({spec.location})')
        if spec.shape != first.shape:
            raise ValueError(
                f'cannot combine results with different shapes: '
                f'{first_name!r} {first.shape} and {name!r} {spec.shape}')
        if spec.compat_key != first.compat_key:
            raise ValueError(
                f'cannot combine incompatible {first.kind} results: '
                f'{first_name!r} and {name!r} have mismatched components, '
                'types, or node/element IDs')
    return first


class VariableResolver:
    """
    Resolves the inputs of an expression: results, model variables and
    user variables (which may use other user variables).

    Parameters
    ----------
    get_base_variable : Callable[[str], (value, location) | (value, location, spec)]
        returns a result (r12) or model variable (x, y, z, nid, eid, pid, mid),
        its location ('node'/'centroid'), and optionally its ResultSpec;
        raises KeyError if it's unknown
    user_variables : dict[name] = expression
        the user variables
    """
    def __init__(self, get_base_variable: Callable[[str], tuple[Any, ...]],
                 user_variables: dict[str, str]):
        self.get_base_variable = get_base_variable
        self.user_variables = user_variables
        self.values: dict[str, Any] = {}
        self.locations: dict[str, Optional[str]] = {}
        self.specs: dict[str, Optional[ResultSpec]] = {}

    def resolve_with_spec(self, name: str,
                          stack: tuple[str, ...]=()
                          ) -> tuple[Any, Optional[str], Optional[ResultSpec]]:
        """gets the (value, location, spec) of a name"""
        if name in self.values:
            return self.values[name], self.locations[name], self.specs[name]
        if name in stack:
            cycle = ' -> '.join(stack[stack.index(name):] + (name,))
            raise ValueError(f'circular variable definition: {cycle}')

        if name in self.user_variables:
            expression = self.user_variables[name]
            try:
                value, location, spec = self.evaluate_with_spec(expression, stack + (name,))
            except ValueError as error:
                raise ValueError(f'variable {name!r}: {error}') from None
        else:
            try:
                result = self.get_base_variable(name)
            except KeyError:
                raise ValueError(f'{name!r} is not defined; use r<icase>, x, y, z, nid, '
                                 'eid, or a user variable') from None
            if len(result) == 3:
                value, location, spec = result
            else:
                value, location = result
                array = np.asarray(value)
                if location is not None and array.ndim > 0:
                    spec = ResultSpec(kind='GuiResult', location=location, shape=array.shape)
                else:
                    spec = None
        self.values[name] = value
        self.locations[name] = location
        self.specs[name] = spec
        return value, location, spec

    def resolve(self, name: str, stack: tuple[str, ...]=()) -> tuple[Any, Optional[str]]:
        """gets the (value, location) of a name"""
        value, location, unused_spec = self.resolve_with_spec(name, stack)
        return value, location

    def evaluate_with_spec(self, expression: str,
                           stack: tuple[str, ...]=()
                           ) -> tuple[Any, Optional[str], Optional[ResultSpec]]:
        """evaluates an expression; returns (value, location, spec)"""
        tree = parse_expression(expression)
        names = get_input_names(tree)
        variables: dict[str, Any] = {}
        locations: dict[str, Optional[str]] = {}
        specs: dict[str, Optional[ResultSpec]] = {}
        for name in names:
            variables[name], locations[name], specs[name] = self.resolve_with_spec(name, stack)
        spec = combine_result_specs(specs)
        location = combine_locations(locations)
        try:
            value = evaluate_tree(tree, variables)
        except (TypeError, ValueError, ZeroDivisionError, OverflowError) as error:
            # numpy shape mismatches, bad argument counts, ...
            hints = _format_operator_hints(tree)
            suffix = f' ({hints})' if hints else ''
            raise ValueError(f'{type(error).__name__}: {error}{suffix}') from None
        array = np.asarray(value)
        if array.ndim == 0:
            # scalar reductions (e.g., max(r1)) produce a pure scalar
            spec = None
            location = None
        elif spec is not None and array.shape != spec.shape:
            raise ValueError(
                f'the result has shape={array.shape}; expected {spec.shape} '
                f'for a {spec.kind} result')
        return value, location, spec

    def evaluate(self, expression: str,
                 stack: tuple[str, ...]=()) -> tuple[Any, Optional[str]]:
        """evaluates an expression; returns (value, location)"""
        value, location, unused_spec = self.evaluate_with_spec(expression, stack)
        return value, location


def finalize_result(value: Any, location: Optional[str],
                    nnodes: int, nelements: int,
                    default_location: str='node',
                    spec: Optional[ResultSpec]=None) -> tuple[np.ndarray, str]:
    """
    Converts an evaluated value into a GUI result array.

    Parameters
    ----------
    value : np.ndarray / scalar
        the evaluated expression
    location : str / None
        'node', 'centroid', None (only scalars were used)
    nnodes / nelements : int
        the model size
    default_location : str; default='node'
        the location to use when location is None
    spec : ResultSpec | None; default=None
        the result specification when evaluating non-GuiResult objects

    Returns
    -------
    array : ndarray
        float64 (bool -> int32, int -> int64 for GuiResult; float64/complex128
        for non-GuiResult objects)
    location : str
        'node', 'centroid'

    Raises
    ------
    ValueError
        a complex result (use abs/real/imag/angle) or the wrong size/shape
    """
    if location is None:
        location = spec.location if (spec is not None and spec.location is not None) else default_location
    array = np.asarray(value)

    if spec is not None and spec.kind != 'GuiResult' and array.ndim > 0:
        if np.iscomplexobj(array):
            if not spec.is_complex:
                raise ValueError('the result is complex; use abs(), real(), imag() or angle()')
            array = array.astype('complex128')
        elif array.dtype.kind in 'biuf':
            array = array.astype('float64')
        else:
            raise ValueError(f'the result has an unsupported dtype={array.dtype}')
        if array.shape != spec.shape:
            raise ValueError(
                f'the result has shape={array.shape}; expected {spec.shape} '
                f'for a {spec.kind} result')
        return array, location

    nvalues = nnodes if location == 'node' else nelements
    if np.iscomplexobj(array):
        raise ValueError('the result is complex; use abs(), real(), imag() or angle()')
    if array.dtype.kind == 'b':
        array = array.astype('int32')
    elif array.dtype.kind in 'iu':
        array = array.astype('int64')
    elif array.dtype.kind == 'f':
        array = array.astype('float64')
    else:
        raise ValueError(f'the result has an unsupported dtype={array.dtype}')

    if array.ndim == 0:
        array = np.full(nvalues, array[()], dtype=array.dtype)
    if array.ndim != 1 or array.size != nvalues:
        raise ValueError(f'the result has shape={array.shape}; expected ({nvalues},) '
                         f'for a {location} result')
    return array, location
