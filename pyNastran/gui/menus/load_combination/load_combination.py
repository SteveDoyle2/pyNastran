"""
Linear load case combination of static subcases (nastran and nastranv).

defines:
 - get_results_filenames(gui)
 - get_results_filename(gui)
 - get_file_labels(filenames)
 - read_static_subcases(op2_filename, log)
 - validate_file_name(name)
 - default_file_names(labels)
 - parse_equation(equation, subcases, file_names)
 - default_title(factors, nfiles, file_names)
 - expand_factors(factors, generated)
 - check_matching_results(models, factors)
 - combine_into_gui(gui, models, factors, subcase_id, title)
 - read_combinations_csv(filename) / write_combinations_csv(filename, combinations)
 - read_combinations_json(filename) / write_combinations_json(filename, combinations, file_names)
 - GeneratedCase
 - LoadCombinationWindow

+--------------------------------------------------------------------+
| Results: wing.op2, wing_revb.op2                                   |
| +----------------------------------------------------------------+ |
| | Name  | File / Equation        | Subcase | Title      | Factor | |
| | file1 | wing.op2               |    1    | 1G         |  1.5   | |
| | file1 | wing.op2               |    2    | GUST       |        | |
| | file2 | wing_revb.op2          |    1    | 1G         | -1     | |
| | gen   | Generated 3 = 2*file1:sc1 | 3    | 2*sc1      |        | |
| +----------------------------------------------------------------+ |
| New Subcase ID: [4]                                                |
| Equation:       [1.5*file1:sc1 - file2:sc1]                        |
| Title:          [optional (defaults to equation)]                  |
| [Load CSV/JSON...] [Save CSV/JSON...]           [Combine] [Close]  |
+--------------------------------------------------------------------+

The rows are every real, static subcase of every loaded OP2 (the geometry
OP2 and each results file), so two files can both have a subcase 1; a row
is keyed by (file label, subcase id).  Each file has a short, editable,
lowercased, unique ``Name`` (defaulting to ``file1``, ``file2``, ...), and
each combination is added as a ``Generated <id>`` row (name ``gen``) so it
can be used in later combinations.

Factors are driven purely by the ``Equation`` box (e.g. ``10*sc1`` or
``1.5*file1:sc1 - 0.5*file2:sc1``).  CSV and JSON combination files can be
dragged and dropped onto the dialog, loaded, or saved from the dialog.
"""
from __future__ import annotations
import copy
import csv
import json
import os
import re
from dataclasses import dataclass
from typing import Any, Iterable, Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QFileDialog, QLabel, QLineEdit, QPushButton, QSpinBox,
    QTableWidget, QTableWidgetItem, QGridLayout, QHBoxLayout, QVBoxLayout,
    QHeaderView)

from pyNastran.femutils.utils import ElementRowMap, is_monotonic
from pyNastran.op2.op2 import OP2
from pyNastran.op2.tools.solution_combination import multi_combine
from pyNastran.gui.gui_objects.gui_result import GuiResult, GridPointForceResult
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults
from pyNastran.gui.gui_objects.force_results import ForceResults
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import PlateStrainStressResults
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import SolidStrainStressResults
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import CompositeStrainStressResults
from pyNastran.gui.gui_objects.displacements import (
    DisplacementResults as LegacyDisplacementResults, ForceTableResults)
from pyNastran.converters.nastran.gui.result_objects.simple_table_results import (
    SimpleTableResults, PlateForceTableResults)
from pyNastran.converters.nastran.gui.result_objects.layered_table_results import (
    LayeredTableResults)
from pyNastran.converters.nastran.gui.result_objects.energy_results import (
    CentroidalNodalGuiResult)
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.gui.main_window import MainWindow

#: tables that aren't results (combine() skips most of these too)
SKIP_TABLES = {'gpdt', 'bgpdt', 'eqexin', 'grid_point_weight', 'psds',
               'monitor1', 'monitor3', 'cstm', 'params', 'eigenvalues'}
#: top-level sidebar folders that are not load-case result files
SKIP_FORM_FOLDERS = {'Geometry', 'Model', 'Calculator'}
#: supported result file extensions
RESULTS_EXTENSIONS = ('.op2', '.h5', '.nod', '.neu')
#: pattern for 'Subcase <id>; <subtitle>' sidebar folders
_SUBCASE_RE = re.compile(r'^Subcase\s+(\d+)(?:\s*;\s*(.*))?$')
#: the source (File / Equation) of a combination is 'Generated <subcase_id>'
GENERATED = 'Generated'
#: reserved short name for generated subcases
GENERATED_NAME = 'gen'
#: valid lowercased file short name pattern
_NAME_RE = re.compile(r'^[a-z][a-z0-9_]*$')
#: valid subcase token pattern (after lowercasing)
_SC_RE = re.compile(r'^sc(\d+)$')
#: equation tokenizer
_TOKEN_RE = re.compile(
    r'\s*(?:'
    r'(?P<NUMBER>(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)'
    r'|(?P<IDENT>[a-zA-Z_][a-zA-Z0-9_:]*)'
    r'|(?P<OP>[+\-*/()])'
    r'|(?P<BAD>.)'
    r')'
)
#: (file label or 'Generated <id>', subcase id)
RowKey = tuple[str, int]

NAME, SOURCE, SUBCASE, TITLE, FACTOR = range(5)
HEADERS = ['Name', 'File / Equation', 'Subcase', 'Title', 'Factor']


@dataclass
class GeneratedCase:
    """a combination made by the dialog"""
    #: the subtitle/label of the combined subcase
    title: str
    #: the equation the user entered (may reference other generated cases)
    equation: str
    #: (file label, subcase id) -> factor; generated cases expanded
    factors: dict[RowKey, float]


@dataclass
class CombinationSpec:
    """a load combination entry for CSV/JSON import/export"""
    subcase_id: Optional[int]
    title: str
    equation: str


@dataclass
class LoadedSubcase:
    """a real, static subcase already loaded in the GUI (from op2, h5, nod, ...)"""
    #: file label (e.g. 'wing.op2', 'wing.op2 (2)', 'results.h5', 'case1.nod')
    source: str
    #: integer subcase id (1 for single-case files like .nod)
    subcase_id: int
    #: subtitle / description shown in the dialog
    title: str
    #: the sidebar form subtree under this subcase
    form_tree: list
    #: relative sidebar path -> icase in gui.result_cases
    entries: dict[tuple[str, ...], int]
    #: full filename if known, else the label
    filename: str = ''


def get_results_filenames(gui: MainWindow) -> list[str]:
    """the loaded result files: an OP2/H5 geometry file, then the results files (load order)"""
    filenames = []
    abs_filenames = set()
    for filename in [gui.infile_name, *gui.results_filenames, gui.out_filename]:
        if not (isinstance(filename, str) and filename.lower().endswith(RESULTS_EXTENSIONS)):
            continue
        abs_filename = os.path.normcase(os.path.abspath(filename))
        if abs_filename not in abs_filenames:
            abs_filenames.add(abs_filename)
            filenames.append(filename)
    return filenames


def get_results_filename(gui: MainWindow) -> Optional[str]:
    """the latest loaded OP2 (the last results file, else an OP2 geometry file)"""
    filenames = get_results_filenames(gui)
    return filenames[-1] if filenames else None


def get_file_labels(filenames: list[str]) -> dict[str, str]:
    """
    label -> filename; the label is the base name, with ' (2)', ' (3)', ...
    for files in different folders with the same name
    """
    labels = {}
    for filename in filenames:
        label = os.path.basename(filename)
        i = 2
        while label in labels:
            label = f'{os.path.basename(filename)} ({i})'
            i += 1
        labels[label] = filename
    return labels


def validate_file_name(name: str) -> str:
    """
    Normalizes and validates a file short name (lowercased, identifier-like,
    not reserved).
    """
    norm = name.strip().lower()
    if not norm:
        raise ValueError('file name cannot be empty')
    if norm == GENERATED_NAME:
        raise ValueError(f'file name {norm!r} is reserved for generated subcases')
    if not _NAME_RE.match(norm):
        raise ValueError(
            f'invalid file name {name!r}; must start with a letter and contain '
            f'only letters, digits, and underscores')
    return norm


def default_file_names(labels: Iterable[str],
                       existing: Optional[dict[str, str]]=None) -> dict[str, str]:
    """
    Assigns unique lowercased short names (``file1``, ``file2``, ...) to each
    file label, preserving valid unique names from ``existing``.
    """
    existing = existing or {}
    names: dict[str, str] = {}
    used: set[str] = {GENERATED_NAME}
    for label in labels:
        prev = existing.get(label)
        if prev is not None:
            try:
                norm = validate_file_name(prev)
            except ValueError:
                norm = ''
            if norm and norm not in used:
                names[label] = norm
                used.add(norm)
                continue
        i = 1
        while f'file{i}' in used:
            i += 1
        name = f'file{i}'
        names[label] = name
        used.add(name)
    return names


def read_static_subcases(op2_filename: str,
                         log: SimpleLogger) -> tuple[OP2, dict[int, str]]:
    """
    Reads an OP2 and gets its real, static subcases

    Returns
    -------
    model : OP2
        read with combine=True (keys are subcase ids)
    subcases : dict[int, str]
        subcase id -> 'subtitle; label'
    """
    model = OP2(log=log, debug=None)
    model.read_op2(op2_filename, combine=True, build_dataframe=False)
    subcases = {}
    for table_name in model.get_table_types():
        if table_name in SKIP_TABLES or table_name.startswith('responses.'):
            continue
        res_dict = model.get_result(table_name)
        if not isinstance(res_dict, dict):
            continue
        for key, obj in res_dict.items():
            data = getattr(obj, 'data', None)
            if (isinstance(key, str) or not isinstance(data, np.ndarray) or
                    getattr(obj, 'analysis_code', None) != 1 or np.iscomplexobj(data)):
                continue
            subcase_id = int(key)
            if subcase_id not in subcases:
                words = [str(getattr(obj, name, '')).strip() for name in ('subtitle', 'label')]
                subcases[subcase_id] = '; '.join(word for word in words if word)
    return model, dict(sorted(subcases.items()))


def _short_name(key: RowKey, nfiles: int,
                file_names: Optional[dict[str, str]]=None) -> str:
    """
    ('Generated 4', 4) -> 'gen:sc4'
    ('wing.op2', 1) -> 'file1:sc1' (using file_names, or 'sc1' if nfiles <= 1 and no file_names)
    """
    source, subcase_id = key
    if source.startswith(f'{GENERATED} '):
        return f'{GENERATED_NAME}:sc{subcase_id}'
    if file_names is not None and source in file_names:
        return f'{file_names[source].lower()}:sc{subcase_id}'
    if nfiles <= 1:
        return f'sc{subcase_id}'
    stem = re.sub(r'\.op2\b', '', source, flags=re.IGNORECASE).lower()
    return f'{stem}:sc{subcase_id}'


def default_title(factors: dict[RowKey, float], nfiles: int=1,
                  file_names: Optional[dict[str, str]]=None) -> str:
    """
    {('a.op2', 1): 1.5, ('a.op2', 2): 1.0} with file_names={'a.op2': 'file1'}
    -> '1.5*file1:sc1 + 1*file1:sc2'
    """
    return ' + '.join(f'{factor:g}*{_short_name(key, nfiles, file_names)}'
                      for key, factor in factors.items())


def parse_equation(equation: str,
                   subcases: Iterable[RowKey],
                   file_names: dict[str, str]) -> dict[RowKey, float]:
    """
    Parses a linear combination equation into ``{row_key: factor}``.

    References are lowercased and must be unique:
     - ``file1:sc1`` (or ``gen:sc2`` for generated cases)
     - ``sc1`` is allowed only when a single file is loaded; when multiple
       files are loaded, the ``<name>:`` prefix is required.

    Supports ``+``, ``-``, unary ``+``/``-``, scalar ``*`` and ``/``, and
    parentheses. Zero-factor terms are dropped.
    """
    # Validate file names are lowercased and unique
    norm_names: dict[str, str] = {}
    used_names: set[str] = set()
    for label, name in file_names.items():
        norm = validate_file_name(name)
        if norm in used_names:
            raise ValueError(f'duplicate file name {norm!r}; file names must be unique')
        used_names.add(norm)
        norm_names[label] = norm

    qualified: dict[tuple[str, int], RowKey] = {}
    by_subcase: dict[int, list[tuple[str, RowKey]]] = {}
    available_names: set[str] = set()
    for key in subcases:
        source, subcase_id = key
        if source.startswith(f'{GENERATED} '):
            stem = GENERATED_NAME
        else:
            if source not in norm_names:
                raise ValueError(f'missing file name for {source!r}')
            stem = norm_names[source]
        available_names.add(stem)
        qkey = (stem, int(subcase_id))
        if qkey in qualified:
            raise ValueError(f'duplicate subcase reference {stem}:sc{subcase_id}')
        qualified[qkey] = key
        by_subcase.setdefault(int(subcase_id), []).append((stem, key))

    text = equation.strip()
    if not text:
        raise ValueError('no subcases with a nonzero factor were selected')

    tokens: list[tuple[str, str]] = []
    pos = 0
    while pos < len(text):
        match = _TOKEN_RE.match(text, pos)
        assert match is not None
        pos = match.end()
        kind = match.lastgroup
        value = match.group(kind)
        if kind == 'BAD':
            raise ValueError(f'unexpected character {value!r} in equation {equation!r}')
        tokens.append((kind, value.lower() if kind == 'IDENT' else value))

    def _resolve_ref(token: str) -> RowKey:
        avail = ', '.join(f'{stem}:sc{sc}' for stem, sc in qualified)
        if ':' in token:
            parts = token.split(':')
            if len(parts) != 2 or not parts[0] or not parts[1]:
                raise ValueError(
                    f'invalid reference {token!r}; expected "<name>:sc<id>" or "sc<id>"')
            stem, sc_part = parts
            sc_match = _SC_RE.match(sc_part)
            if not sc_match:
                raise ValueError(
                    f'invalid subcase {token!r}; expected "<name>:sc<id>" (e.g. file1:sc1)')
            sc_id = int(sc_match.group(1))
            if stem not in available_names:
                names_str = ', '.join(sorted(available_names))
                raise ValueError(f'unknown file name {stem!r}; available: {names_str}')
            if (stem, sc_id) not in qualified:
                raise ValueError(f'unknown subcase {token!r}; available: {avail}')
            return qualified[(stem, sc_id)]

        sc_match = _SC_RE.match(token)
        if not sc_match:
            raise ValueError(
                f'invalid reference {token!r}; expected "sc<id>" or "<name>:sc<id>"')
        sc_id = int(sc_match.group(1))
        matches = by_subcase.get(sc_id, [])
        if len(norm_names) > 1:
            if matches:
                choices = ', '.join(f'{stem}:sc{sc_id}' for stem, _key in matches)
                raise ValueError(
                    f'file prefix is required when multiple files are loaded for {token!r}; '
                    f'use {choices}')
            raise ValueError(
                f'file prefix is required when multiple files are loaded for {token!r}; '
                f'available: {avail}')
        if not matches:
            raise ValueError(f'unknown subcase {token!r}; available: {avail}')
        if len(matches) > 1:
            choices = ', '.join(f'{stem}:sc{sc_id}' for stem, _key in matches)
            raise ValueError(
                f'ambiguous subcase {token!r}; specify one of: {choices}')
        return matches[0][1]

    # Linear value: (scalar, {RowKey: coeff})
    LinVal = tuple[float, dict[RowKey, float]]
    idx = 0

    def _peek() -> Optional[tuple[str, str]]:
        return tokens[idx] if idx < len(tokens) else None

    def _consume() -> tuple[str, str]:
        nonlocal idx
        tok = tokens[idx]
        idx += 1
        return tok

    def _add(a: LinVal, b: LinVal, sign: float=1.0) -> LinVal:
        terms = dict(a[1])
        for k, v in b[1].items():
            terms[k] = terms.get(k, 0.0) + sign * v
        return (a[0] + sign * b[0], terms)

    def _mul(a: LinVal, b: LinVal) -> LinVal:
        if a[1] and b[1]:
            raise ValueError('nonlinear multiplication of subcases is not supported')
        if b[1]:
            a, b = b, a
        scalar = b[0]
        return (a[0] * scalar, {k: v * scalar for k, v in a[1].items()})

    def _div(a: LinVal, b: LinVal) -> LinVal:
        if b[1]:
            raise ValueError('division by a subcase is not supported')
        if b[0] == 0.0:
            raise ValueError('division by zero in equation')
        scalar = b[0]
        return (a[0] / scalar, {k: v / scalar for k, v in a[1].items()})

    def _parse_expr() -> LinVal:
        val = _parse_term()
        while True:
            tok = _peek()
            if tok is not None and tok[0] == 'OP' and tok[1] in ('+', '-'):
                _consume()
                rhs = _parse_term()
                val = _add(val, rhs, 1.0 if tok[1] == '+' else -1.0)
            else:
                break
        return val

    def _parse_term() -> LinVal:
        val = _parse_unary()
        while True:
            tok = _peek()
            if tok is not None and tok[0] == 'OP' and tok[1] in ('*', '/'):
                _consume()
                rhs = _parse_unary()
                val = _mul(val, rhs) if tok[1] == '*' else _div(val, rhs)
            else:
                break
        return val

    def _parse_unary() -> LinVal:
        tok = _peek()
        if tok is not None and tok[0] == 'OP' and tok[1] in ('+', '-'):
            _consume()
            val = _parse_unary()
            if tok[1] == '-':
                return (-val[0], {k: -v for k, v in val[1].items()})
            return val
        return _parse_primary()

    def _parse_primary() -> LinVal:
        tok = _peek()
        if tok is None:
            raise ValueError(f'unexpected end of equation {equation!r}')
        kind, value = tok
        if kind == 'NUMBER':
            _consume()
            return (float(value), {})
        if kind == 'IDENT':
            _consume()
            return (0.0, {_resolve_ref(value): 1.0})
        if kind == 'OP' and value == '(':
            _consume()
            val = _parse_expr()
            end_tok = _peek()
            if end_tok is None or end_tok != ('OP', ')'):
                raise ValueError(f'missing closing parenthesis in equation {equation!r}')
            _consume()
            return val
        raise ValueError(f'unexpected token {value!r} in equation {equation!r}')

    scalar, terms = _parse_expr()
    if idx < len(tokens):
        raise ValueError(f'unexpected token {tokens[idx][1]!r} in equation {equation!r}')
    if scalar != 0.0:
        raise ValueError('equation cannot have a standalone constant term')
    return {k: v for k, v in terms.items() if v != 0.0}


def read_combinations_csv(filename: str) -> tuple[dict[str, str], list[CombinationSpec]]:
    """
    Reads load combinations from a CSV file with columns
    ``subcase_id`` (optional), ``title`` (optional), and ``equation``.
    """
    specs: list[CombinationSpec] = []
    with open(filename, 'r', encoding='utf-8-sig', newline='') as csvfile:
        lines = [line for line in csvfile if line.strip() and not line.lstrip().startswith('#')]
    if not lines:
        raise ValueError(f'CSV file {filename!r} is empty')
    reader = csv.DictReader(lines)
    if reader.fieldnames is None:
        raise ValueError(f'CSV file {filename!r} has no header')
    headers = {h.strip().lower(): h for h in reader.fieldnames if h is not None}
    eq_col = headers.get('equation') or headers.get('eq')
    if eq_col is None:
        raise ValueError(f'CSV file {filename!r} is missing an "equation" column')
    id_col = headers.get('subcase_id') or headers.get('subcase') or headers.get('id')
    title_col = headers.get('title') or headers.get('name')

    for irow, row in enumerate(reader, start=2):
        equation = (row.get(eq_col) or '').strip()
        if not equation:
            continue
        raw_id = (row.get(id_col) or '').strip() if id_col else ''
        if raw_id:
            try:
                subcase_id: Optional[int] = int(raw_id)
            except ValueError:
                raise ValueError(f'{filename} row {irow}: subcase_id={raw_id!r} is not an integer')
        else:
            subcase_id = None
        title = (row.get(title_col) or '').strip() if title_col else ''
        specs.append(CombinationSpec(subcase_id=subcase_id, title=title, equation=equation))
    if not specs:
        raise ValueError(f'CSV file {filename!r} has no combinations')
    return {}, specs


def write_combinations_csv(filename: str, combinations: Iterable[CombinationSpec]) -> None:
    """Writes load combinations to a CSV file."""
    with open(filename, 'w', encoding='utf-8', newline='') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(['subcase_id', 'title', 'equation'])
        for spec in combinations:
            writer.writerow([
                '' if spec.subcase_id is None else spec.subcase_id,
                spec.title,
                spec.equation,
            ])


def read_combinations_json(filename: str) -> tuple[dict[str, str], list[CombinationSpec]]:
    """
    Reads load combinations from a JSON file.

    Accepts:
     - ``{"files": {"file1": "a.op2"}, "combinations": [{"subcase_id": 2, "title": "...", "equation": "..."}]}``
     - ``[{"subcase_id": 2, "title": "...", "equation": "..."}, ...]``
     - ``{"subcase_id": 2, "title": "...", "equation": "..."}``
    """
    with open(filename, 'r', encoding='utf-8') as jsonfile:
        data = json.load(jsonfile)

    files_map: dict[str, str] = {}
    if isinstance(data, dict) and 'combinations' in data:
        raw_files = data.get('files', {})
        if not isinstance(raw_files, dict):
            raise ValueError('"files" in JSON must be an object mapping name -> filename')
        for name, label in raw_files.items():
            files_map[validate_file_name(str(name))] = str(label)
        items = data['combinations']
    elif isinstance(data, list):
        items = data
    elif isinstance(data, dict) and 'equation' in data:
        items = [data]
    else:
        raise ValueError(
            f'JSON file {filename!r} must contain "combinations" or a list of combination objects')

    if not isinstance(items, list) or not items:
        raise ValueError(f'JSON file {filename!r} has no combinations')

    specs: list[CombinationSpec] = []
    for i, item in enumerate(items, start=1):
        if not isinstance(item, dict):
            raise ValueError(f'{filename} entry {i}: expected an object')
        equation = str(item.get('equation', '')).strip()
        if not equation:
            raise ValueError(f'{filename} entry {i}: missing "equation"')
        raw_id = item.get('subcase_id')
        if raw_id is None or raw_id == '':
            subcase_id: Optional[int] = None
        else:
            try:
                subcase_id = int(raw_id)
            except (TypeError, ValueError):
                raise ValueError(f'{filename} entry {i}: subcase_id={raw_id!r} is not an integer')
        title = str(item.get('title', '') or '').strip()
        specs.append(CombinationSpec(subcase_id=subcase_id, title=title, equation=equation))
    return files_map, specs


def write_combinations_json(filename: str,
                            combinations: Iterable[CombinationSpec],
                            file_names: Optional[dict[str, str]]=None) -> None:
    """
    Writes load combinations to a JSON file.

    ``file_names`` maps ``file_label -> short_name`` and is written as
    ``{"files": {short_name: file_label}, "combinations": [...]}``.
    """
    payload = {
        'files': {name: label for label, name in (file_names or {}).items()},
        'combinations': [
            {
                'subcase_id': spec.subcase_id,
                'title': spec.title,
                'equation': spec.equation,
            }
            for spec in combinations
        ],
    }
    with open(filename, 'w', encoding='utf-8') as jsonfile:
        json.dump(payload, jsonfile, indent=2)
        jsonfile.write('\n')


def expand_factors(factors: dict[RowKey, float],
                   generated: dict[int, GeneratedCase]) -> dict[RowKey, float]:
    """
    Replaces the generated cases by their file subcases (they're linear)

    {('Generated 4', 4): 2.0, ('a.op2', 1): 1.0} with G4 = 1.5*file1:sc1 + 1*file1:sc2
    -> {('a.op2', 1): 4.0, ('a.op2', 2): 2.0}; 0.0 factors are dropped
    """
    expanded: dict[RowKey, float] = {}
    for key, factor in factors.items():
        source, subcase_id = key
        if source.startswith(f'{GENERATED} '):
            items = [(keyi, factor * factori)
                     for keyi, factori in generated[subcase_id].factors.items()]
        else:
            items = [(key, factor)]
        for keyi, factori in items:
            expanded[keyi] = expanded.get(keyi, 0.0) + factori
    return {key: factor for key, factor in expanded.items() if factor != 0.0}


#: the row ids of a result table (the first one it has)
ROW_ID_NAMES = ('node_gridtype', 'element_node', 'element_layer', 'element')


def check_matching_results(models: dict[str, OP2], factors: dict[RowKey, float]) -> None:
    """
    Checks that the results of the selected subcases can be summed row for row

    Raises
    ------
    ValueError
        a table's nodes/elements (or shape) differ between the subcases; e.g.,
        "mismatched results: displacements of b.op2 subcase 1 (120 rows) doesn't
        match a.op2 subcase 1 (121 rows)"

    Notes
    -----
    Tables with ``linear_combination_from_tables`` (grid point forces, strain
    energy) align their own rows, so they aren't checked.
    """
    keys = list(factors)
    source0, subcase0 = keys[0]
    model0 = models[source0]
    for table_name in model0.get_table_types():
        if table_name in SKIP_TABLES or table_name.startswith('responses.'):
            continue
        res_dict0 = model0.get_result(table_name)
        if not isinstance(res_dict0, dict) or subcase0 not in res_dict0:
            continue
        obj0 = res_dict0[subcase0]
        data0 = getattr(obj0, 'data', None)
        if not isinstance(data0, np.ndarray) or hasattr(obj0, 'linear_combination_from_tables'):
            continue
        ids0 = next((getattr(obj0, name) for name in ROW_ID_NAMES
                     if isinstance(getattr(obj0, name, None), np.ndarray)), None)
        name0 = f'{source0} subcase {subcase0}'
        for source, subcase in keys[1:]:
            name = f'{source} subcase {subcase}'
            res_dict = models[source].get_result(table_name)
            if not isinstance(res_dict, dict) or subcase not in res_dict:
                raise ValueError(f'mismatched results: {table_name} is in {name0}, but not {name}')
            obj = res_dict[subcase]
            data = obj.data
            ids = None if ids0 is None else next(
                (getattr(obj, name_id) for name_id in ROW_ID_NAMES
                 if isinstance(getattr(obj, name_id, None), np.ndarray)), None)
            if data.shape != data0.shape:
                raise ValueError(
                    f'mismatched results: {table_name} of {name} has shape={data.shape}; '
                    f'{name0} has shape={data0.shape}')
            if ids0 is not None and (ids is None or not np.array_equal(ids, ids0)):
                raise ValueError(
                    f'mismatched results: {table_name} of {name} has different '
                    f'nodes/elements than {name0}')


def _collect_form_entries(tree: list,
                          prefix: tuple[str, ...]=()) -> dict[tuple[str, ...], int]:
    """Collects ``{relative_path: icase}`` for all leaf cases in a sidebar form subtree."""
    entries: dict[tuple[str, ...], int] = {}
    for item in tree:
        label, icase, children = item[0], item[1], item[2]
        path = prefix + (str(label),)
        if icase is not None:
            entries[path] = int(icase)
        elif children:
            entries.update(_collect_form_entries(children, path))
    return entries


def _is_static_real_subcase(result_cases: dict[int, Any],
                            entries: dict[tuple[str, ...], int]) -> bool:
    """Returns True if every result in ``entries`` is real and static (single-step)."""
    if not entries:
        return False
    seen_ids: set[int] = set()
    for icase in entries.values():
        if icase not in result_cases:
            continue
        obj, _key = result_cases[icase]
        obj_id = id(obj)
        if obj_id in seen_ids:
            continue
        seen_ids.add(obj_id)

        if getattr(obj, 'is_complex', False):
            return False

        # OP2-backed single-case objects (DisplacementResults2, ForceResults2, CompositeStrainStressResults2)
        case = getattr(obj, 'case', None)
        if case is not None:
            analysis_code = getattr(case, 'analysis_code', None)
            if analysis_code is not None and analysis_code != 1:
                return False
            data = getattr(case, 'data', None)
            if isinstance(data, np.ndarray) and (np.iscomplexobj(data) or data.shape[0] != 1):
                return False

        # OP2-backed multi-case objects (PlateStrainStressResults2, SolidStrainStressResults2)
        cases_list = getattr(obj, 'cases', None)
        if isinstance(cases_list, list) and cases_list:
            for casei in cases_list:
                analysis_code = getattr(casei, 'analysis_code', None)
                if analysis_code is not None and analysis_code != 1:
                    return False
                data = getattr(casei, 'data', None)
                if isinstance(data, np.ndarray) and (np.iscomplexobj(data) or data.shape[0] != 1):
                    return False

        # GridPointForceResult
        gpf = getattr(obj, 'gpforce_array', None)
        if gpf is not None:
            analysis_code = getattr(gpf, 'analysis_code', None)
            if analysis_code is not None and analysis_code != 1:
                return False
            data = getattr(gpf, 'data', None)
            if isinstance(data, np.ndarray) and (np.iscomplexobj(data) or data.shape[0] != 1):
                return False

        # SimpleTableResults / PlateForceTableResults / LayeredTableResults
        scalars = getattr(obj, 'scalars', None)
        if isinstance(scalars, np.ndarray):
            if np.iscomplexobj(scalars) or (scalars.ndim >= 3 and scalars.shape[0] != 1):
                return False

        # GuiResult / CentroidalNodalGuiResult
        if isinstance(obj, GuiResult):
            if obj.scalar is None or np.iscomplexobj(obj.scalar):
                return False
    return True


def _unique_label(base: str, used: set[str]) -> str:
    """Disambiguates duplicate basenames like ``get_file_labels``: 'a.op2', 'a.op2 (2)', ..."""
    label = base
    i = 2
    while label in used:
        label = f'{base} ({i})'
        i += 1
    used.add(label)
    return label


def extract_loaded_subcases(gui: MainWindow) -> tuple[dict[str, str], dict[RowKey, LoadedSubcase]]:
    """
    Discovers all real, static subcases already loaded in the GUI from
    ``gui.get_form()``, ``gui.result_cases``, and ``gui.results_filenames``
    without re-reading any files from disk.

    Works natively for ``.op2``, ``.h5``, ``.nod``, ``.neu``, and in-memory
    ``OP2`` objects because they all populate the same GUI result objects.

    Returns
    -------
    file_paths : dict[str, str]
        file label -> full path (or label if loaded in-memory)
    loaded : dict[RowKey, LoadedSubcase]
        ``(file_label, subcase_id) -> LoadedSubcase``
    """
    form = gui.get_form() or []
    result_cases = gui.result_cases
    # Map normalized basename -> queue of loaded full paths (in load order)
    paths_by_base: dict[str, list[str]] = {}
    for fname in get_results_filenames(gui):
        base_key = os.path.normcase(os.path.basename(fname))
        paths_by_base.setdefault(base_key, []).append(fname)

    file_paths: dict[str, str] = {}
    loaded: dict[RowKey, LoadedSubcase] = {}
    used_labels: set[str] = set()

    for top_item in form:
        if len(top_item) < 3:
            continue
        folder_name, folder_icase, children = top_item[0], top_item[1], top_item[2]
        if folder_icase is not None or not children:
            continue
        folder_str = str(folder_name)
        if folder_str in SKIP_FORM_FOLDERS or folder_str.startswith(f'{GENERATED} '):
            continue

        is_results_folder = folder_str.endswith('-Results')
        base_raw = folder_str[:-len('-Results')] if is_results_folder else os.path.basename(folder_str)
        base_key = os.path.normcase(base_raw)
        path_queue = paths_by_base.get(base_key)
        if path_queue:
            filepath = path_queue.pop(0)
        elif is_results_folder and base_key in {'results', 'op2'}:
            # e.g., nastranv H5 loader didn't set model.h5_filename -> folder is 'results-Results'
            fallback_queue = next((q for q in paths_by_base.values() if q), None)
            if fallback_queue:
                filepath = fallback_queue.pop(0)
                base_raw = os.path.basename(filepath)
            else:
                filepath = folder_str
        else:
            filepath = folder_str

        if is_results_folder:
            subcase_items: list[tuple[int, str, list, dict[tuple[str, ...], int]]] = []
            for child in children:
                if len(child) < 3 or child[1] is not None or not child[2]:
                    continue
                match = _SUBCASE_RE.match(str(child[0]).strip())
                if not match:
                    continue
                subcase_id = int(match.group(1))
                subtitle = (match.group(2) or '').strip()
                entries = _collect_form_entries(child[2])
                if _is_static_real_subcase(result_cases, entries):
                    subcase_items.append((subcase_id, subtitle, child[2], entries))
            if not subcase_items:
                continue
            label = _unique_label(base_raw, used_labels)
            file_paths[label] = filepath
            for subcase_id, subtitle, child_tree, entries in subcase_items:
                loaded[(label, subcase_id)] = LoadedSubcase(
                    source=label,
                    subcase_id=subcase_id,
                    title=subtitle,
                    form_tree=child_tree,
                    entries=entries,
                    filename=filepath,
                )
        else:
            # Direct result folder (e.g., Patran .nod or custom nodal/elemental results)
            entries = _collect_form_entries(children)
            if not _is_static_real_subcase(result_cases, entries):
                continue
            label = _unique_label(base_raw, used_labels)
            file_paths[label] = filepath
            loaded[(label, 1)] = LoadedSubcase(
                source=label,
                subcase_id=1,
                title='',
                form_tree=children,
                entries=entries,
                filename=filepath,
            )

    return file_paths, loaded


def _check_matching_op2_table(table_label: str, name0: str, case0: Any,
                              name: str, case: Any) -> None:
    """Checks that two OP2 result tables have matching shape and row IDs."""
    if type(case) is not type(case0):
        raise ValueError(
            f'mismatched results: {table_label} of {name} has type={type(case).__name__}; '
            f'{name0} has type={type(case0).__name__}')
    if hasattr(case0, 'linear_combination_from_tables'):
        return
    data0 = getattr(case0, 'data', None)
    data = getattr(case, 'data', None)
    if isinstance(data0, np.ndarray) and isinstance(data, np.ndarray):
        if data.shape != data0.shape:
            raise ValueError(
                f'mismatched results: {table_label} of {name} has shape={data.shape}; '
                f'{name0} has shape={data0.shape}')
    ids0 = next((getattr(case0, attr) for attr in ROW_ID_NAMES
                 if isinstance(getattr(case0, attr, None), np.ndarray)), None)
    if ids0 is not None:
        ids = next((getattr(case, attr) for attr in ROW_ID_NAMES
                    if isinstance(getattr(case, attr, None), np.ndarray)), None)
        if ids is None or not np.array_equal(ids, ids0):
            raise ValueError(
                f'mismatched results: {table_label} of {name} has different '
                f'nodes/elements than {name0}')


def _validate_gui_objects_match(path_str: str, names: list[str], objs: list[Any]) -> None:
    """Checks that corresponding GUI result objects across subcases can be combined."""
    obj0 = objs[0]
    name0 = names[0]
    for name, obj in zip(names[1:], objs[1:]):
        if type(obj) is not type(obj0):
            raise ValueError(
                f'mismatched results: {path_str} of {name} has type={type(obj).__name__}; '
                f'{name0} has type={type(obj0).__name__}')
        if isinstance(obj0, (DisplacementResults, ForceResults)):
            if obj.t123_offset != obj0.t123_offset:
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has t123_offset={obj.t123_offset}; '
                    f'{name0} has t123_offset={obj0.t123_offset}')
            _check_matching_op2_table(path_str, name0, obj0.case, name, obj.case)
        elif isinstance(obj0, (PlateStrainStressResults, SolidStrainStressResults)):
            if len(obj.cases) != len(obj0.cases):
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has {len(obj.cases)} element tables; '
                    f'{name0} has {len(obj0.cases)}')
            for case0, casei in zip(obj0.cases, obj.cases):
                _check_matching_op2_table(path_str, name0, case0, name, casei)
        elif isinstance(obj0, CompositeStrainStressResults):
            _check_matching_op2_table(path_str, name0, obj0.case, name, obj.case)
        elif isinstance(obj0, GridPointForceResult):
            _check_matching_op2_table(path_str, name0, obj0.gpforce_array, name, obj.gpforce_array)
        elif isinstance(obj0, (PlateForceTableResults, SimpleTableResults, LayeredTableResults)):
            if obj.scalars.shape != obj0.scalars.shape:
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has shape={obj.scalars.shape}; '
                    f'{name0} has shape={obj0.scalars.shape}')
            if not np.array_equal(obj.eids, obj0.eids):
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has different '
                    f'nodes/elements than {name0}')
            if list(obj.methods) != list(obj0.methods):
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has different methods than {name0}')
        elif isinstance(obj0, CentroidalNodalGuiResult):
            if obj.scalar.shape != obj0.scalar.shape:
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has shape={obj.scalar.shape}; '
                    f'{name0} has shape={obj0.scalar.shape}')
            if not np.array_equal(obj.element_id, obj0.element_id):
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has different '
                    f'nodes/elements than {name0}')
        elif isinstance(obj0, GuiResult):
            if obj.location != obj0.location:
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has location={obj.location!r}; '
                    f'{name0} has location={obj0.location!r}')
            if obj.scalar.shape != obj0.scalar.shape:
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has shape={obj.scalar.shape}; '
                    f'{name0} has shape={obj0.scalar.shape}')
        elif isinstance(obj0, (LegacyDisplacementResults, ForceTableResults)):
            if obj.dxyz.shape != obj0.dxyz.shape:
                raise ValueError(
                    f'mismatched results: {path_str} of {name} has shape={obj.dxyz.shape}; '
                    f'{name0} has shape={obj0.dxyz.shape}')


def check_matching_gui_subcases(gui: MainWindow,
                                loaded_subcases: dict[RowKey, LoadedSubcase],
                                factors: dict[RowKey, float]) -> None:
    """
    Checks that the already-loaded GUI results of the selected subcases can be
    linearly combined without re-reading files from disk.
    """
    keys = list(factors)
    key0 = keys[0]
    subcase0 = loaded_subcases[key0]
    names = [f'{source} subcase {sc}' for source, sc in keys]
    name0 = names[0]
    result_cases = gui.result_cases

    checked_obj_ids: set[int] = set()
    for path, icase0 in subcase0.entries.items():
        path_str = '/'.join(path)
        obj0 = result_cases[icase0][0]
        objs = [obj0]
        for key, name in zip(keys[1:], names[1:]):
            subcasei = loaded_subcases[key]
            if path not in subcasei.entries:
                raise ValueError(
                    f'mismatched results: {path_str} is in {name0}, but not {name}')
            objs.append(result_cases[subcasei.entries[path]][0])
        if id(obj0) in checked_obj_ids:
            continue
        checked_obj_ids.add(id(obj0))
        _validate_gui_objects_match(path_str, names, objs)


def _combine_op2_table(cases: list[Any], factors_list: list[float],
                       title: str,
                       combined_cases: dict[int, Any]) -> Any:
    """Linearly combines OP2 table objects and recomputes derived components."""
    base_id = id(cases[0])
    if base_id in combined_cases:
        return combined_cases[base_id]
    case_new = copy.deepcopy(cases[0])
    case_new.subtitle = title
    case_new.label = title
    with np.errstate(under='ignore'):
        if hasattr(case_new, 'linear_combination_from_tables'):
            case_new.linear_combination_from_tables(cases, factors_list, update=False)
        else:
            case_new.linear_combination(0.0, update=False)
            for casei, factor in zip(cases, factors_list):
                case_new.linear_combination(factor, casei.data, update=False)
        if hasattr(case_new, 'update_data_components'):
            case_new.update_data_components()
    combined_cases[base_id] = case_new
    return case_new


def _element_rows_for(element_id: np.ndarray) -> Optional[ElementRowMap]:
    """Returns an ElementRowMap when element_id is unsorted (nastranv), else None."""
    if len(element_id) == 0 or is_monotonic(element_id, is_strict=True):
        return None
    return ElementRowMap(element_id)


def _combine_gui_object(objs: list[Any], factors_list: list[float],
                        subcase_id: int, title: str,
                        combined_cases: dict[int, Any]) -> Any:
    """Builds a new GUI result object of the same type from linearly combined inputs."""
    base = objs[0]

    if isinstance(base, DisplacementResults):
        case_new = _combine_op2_table(
            [o.case for o in objs], factors_list, title, combined_cases)
        return DisplacementResults(
            subcase_id,
            base.node_id,
            base.xyz,
            case_new,
            title=base._title,
            t123_offset=base.t123_offset,
            dim_max=base.dim_max,
            data_format=base.data_format_default,
            is_variable_data_format=base.is_variable_data_format,
            nlabels=base.nlabels,
            labelsize=base.labelsize,
            ncolors=base.ncolors,
            colormap=base.colormap_default,
            set_max_min=False,
            linked_scale_factor=base.linked_scale_factor,
            uname=base.uname,
            coords=base.coords,
        )

    if isinstance(base, ForceResults):
        case_new = _combine_op2_table(
            [o.case for o in objs], factors_list, title, combined_cases)
        return ForceResults(
            subcase_id,
            base.node_id,
            base.xyz,
            case_new,
            title=base._title,
            t123_offset=base.t123_offset,
            methods_txyz_rxyz=list(base.methods_txyz_rxyz),
            index_to_base_title_annotation=copy.deepcopy(base.index_to_base_title_annotation),
            dim_max=base.dim_max,
            data_format=base.data_format_default,
            is_variable_data_format=base.is_variable_data_format,
            nlabels=base.nlabels,
            labelsize=base.labelsize,
            ncolors=base.ncolors,
            colormap=base.colormap_default,
            set_max_min=False,
            uname=base.uname,
            coords=base.coords,
        )

    if isinstance(base, PlateStrainStressResults):
        new_cases = [
            _combine_op2_table([o.cases[j] for o in objs], factors_list, title, combined_cases)
            for j in range(len(base.cases))
        ]
        return PlateStrainStressResults(
            subcase_id,
            base.model,
            base.node_id,
            base.element_id,
            new_cases,
            copy.deepcopy(base.result),
            title='',
            is_fiber_distance=base.is_fiber_distance,
            data_format=base.data_format_default,
            is_variable_data_format=base.is_variable_data_format,
            nlabels=base.nlabels,
            labelsize=base.labelsize,
            ncolors=base.ncolors,
            colormap=base.colormap_default,
            set_max_min=False,
            uname=base.uname,
            geometry=base.geometry,
            element_rows=_element_rows_for(base.element_id),
        )

    if isinstance(base, SolidStrainStressResults):
        new_cases = [
            _combine_op2_table([o.cases[j] for o in objs], factors_list, title, combined_cases)
            for j in range(len(base.cases))
        ]
        return SolidStrainStressResults(
            subcase_id,
            base.model,
            base.node_id,
            base.element_id,
            new_cases,
            copy.deepcopy(base.result_dict),
            title='',
            data_format=base.data_format_default,
            is_variable_data_format=base.is_variable_data_format,
            nlabels=base.nlabels,
            labelsize=base.labelsize,
            ncolors=base.ncolors,
            colormap=base.colormap_default,
            set_max_min=False,
            uname=base.uname,
            geometry=base.geometry,
            element_rows=_element_rows_for(base.element_id),
        )

    if isinstance(base, CompositeStrainStressResults):
        new_case = _combine_op2_table(
            [o.case for o in objs], factors_list, title, combined_cases)
        return CompositeStrainStressResults(
            subcase_id,
            base.model,
            base.element_id,
            new_case,
            copy.deepcopy(base.result),
            title='',
            data_format=base.data_format_default,
            is_variable_data_format=base.is_variable_data_format,
            nlabels=base.nlabels,
            labelsize=base.labelsize,
            ncolors=base.ncolors,
            colormap=base.colormap_default,
            set_max_min=False,
            uname=base.uname,
            geometry=base.geometry,
            element_rows=_element_rows_for(base.element_id),
        )

    if isinstance(base, GridPointForceResult):
        new_gpf = _combine_op2_table(
            [o.gpforce_array for o in objs], factors_list, title, combined_cases)
        return GridPointForceResult(
            subcase_id, base.header, base.title, new_gpf, base.nnodes, uname=base.uname)

    if isinstance(base, PlateForceTableResults):
        with np.errstate(under='ignore'):
            new_scalars = np.zeros(base.scalars.shape, dtype=np.result_type(base.scalars.dtype, np.float64))
            for obj, factor in zip(objs, factors_list):
                new_scalars += factor * obj.scalars
            new_scalars = new_scalars.astype(base.scalars.dtype, copy=False)
        data_format = base.data_formats_default[0] if base.data_formats_default else '%g'
        new_obj = PlateForceTableResults(
            subcase_id,
            list(base.headers_default),
            base.eids.copy(),
            base.eid_max,
            new_scalars,
            list(base.methods),
            base.element_id.copy(),
            base.element_ncorner.copy(),
            geometry=base.geometry,
            data_format=data_format,
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            location=base.location,
            set_max_min=False,
            uname=base.uname,
        )
        new_obj.finalize()
        return new_obj

    if isinstance(base, SimpleTableResults):
        with np.errstate(under='ignore'):
            new_scalars = np.zeros(base.scalars.shape, dtype=np.result_type(base.scalars.dtype, np.float64))
            for obj, factor in zip(objs, factors_list):
                new_scalars += factor * obj.scalars
            new_scalars = new_scalars.astype(base.scalars.dtype, copy=False)
        data_format = base.data_formats_default[0] if base.data_formats_default else '%g'
        new_obj = SimpleTableResults(
            subcase_id,
            list(base.headers_default),
            base.eids.copy(),
            base.eid_max,
            new_scalars,
            list(base.methods),
            data_format=data_format,
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            location=base.location,
            set_max_min=False,
            uname=base.uname,
        )
        new_obj.finalize()
        return new_obj

    if isinstance(base, LayeredTableResults):
        with np.errstate(under='ignore'):
            new_scalars = np.zeros(base.scalars.shape, dtype=np.result_type(base.scalars.dtype, np.float64))
            for obj, factor in zip(objs, factors_list):
                new_scalars += factor * obj.scalars
            new_scalars = new_scalars.astype(base.scalars.dtype, copy=False)
        new_obj = LayeredTableResults(
            subcase_id,
            list(base.headers_default),
            base.eids.copy(),
            base.eid_max,
            new_scalars,
            list(base.methods),
            data_formats=list(base.data_formats_default) if base.data_formats_default else None,
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            set_max_min=False,
            uname=base.uname,
        )
        new_obj.finalize()
        return new_obj

    if isinstance(base, CentroidalNodalGuiResult):
        with np.errstate(under='ignore'):
            new_scalar = np.zeros(base.scalar.shape, dtype=np.result_type(base.scalar.dtype, np.float64))
            for obj, factor in zip(objs, factors_list):
                new_scalar += factor * obj.scalar
            new_scalar = new_scalar.astype(base.scalar.dtype, copy=False)
        return CentroidalNodalGuiResult(
            subcase_id,
            base._base_header,
            base.title_default,
            new_scalar,
            base.element_id.copy(),
            node_id=base.node_id.copy(),
            geometry=base.geometry,
            data_format=base.data_format_default,
            mask_value=getattr(base, 'mask_value', None),
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            uname=base.uname,
        )

    if isinstance(base, GuiResult):
        with np.errstate(under='ignore'):
            new_scalar = np.zeros(base.scalar.shape, dtype=np.result_type(base.scalar.dtype, np.float64))
            for obj, factor in zip(objs, factors_list):
                new_scalar += factor * obj.scalar
            new_scalar = new_scalar.astype(base.scalar.dtype, copy=False)
        return GuiResult(
            subcase_id,
            base.header,
            base.title_default,
            base.location,
            new_scalar,
            mask_value=getattr(base, 'mask_value', None),
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            data_format=base.data_format_default,
            uname=base.uname,
        )

    if isinstance(base, LegacyDisplacementResults):
        with np.errstate(under='ignore'):
            new_dxyz = np.zeros(base.dxyz.shape, dtype=np.result_type(base.dxyz.dtype, np.float64))
            for obj, factor in zip(objs, factors_list):
                new_dxyz += factor * obj.dxyz
        return LegacyDisplacementResults(
            subcase_id,
            list(base.titles_default),
            list(base.headers_default),
            base.xyz,
            new_dxyz,
            scalar=None,
            scales=list(base.scales_default),
            data_formats=list(base.data_formats_default),
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            set_max_min=True,
            uname=base.uname,
        )

    if isinstance(base, ForceTableResults):
        with np.errstate(under='ignore'):
            new_dxyz = np.zeros(base.dxyz.shape, dtype=np.result_type(base.dxyz.dtype, np.float64))
            for obj, factor in zip(objs, factors_list):
                new_dxyz += factor * obj.dxyz
        return ForceTableResults(
            subcase_id,
            list(base.titles_default),
            list(base.headers_default),
            new_dxyz,
            scalar=None,
            scales=list(base.scales_default),
            data_formats=list(base.data_formats_default),
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            set_max_min=True,
            uname=base.uname,
        )

    raise ValueError(f'unsupported result object type for combination: {type(base).__name__}')


def combine_gui_subcases(gui: MainWindow,
                         loaded_subcases: dict[RowKey, LoadedSubcase],
                         factors: dict[RowKey, float],
                         subcase_id: int,
                         title: str='') -> list[int]:
    """
    Combines already-loaded static GUI subcases (from ``.op2``, ``.h5``,
    ``.nod``, ``.neu``, or in-memory ``OP2``s) without re-reading files from
    disk, and appends the combined subcase to the GUI sidebar.

    Returns
    -------
    added_icases : list[int]
        the newly registered ``icase`` ids in ``gui.result_cases``
    """
    factors = {(str(source), int(isubcase)): float(value)
               for (source, isubcase), value in factors.items() if value != 0.0}
    if not factors:
        raise ValueError('no subcases with a nonzero factor were selected')
    for key in factors:
        if key not in loaded_subcases:
            raise ValueError(
                f'{key!r} is not a loaded static subcase; expected one of {list(loaded_subcases)}')
    used_ids = {sc_id for _src, sc_id in loaded_subcases}
    if subcase_id in used_ids:
        raise ValueError(f'subcase_id={subcase_id} is already loaded')
    if not title:
        nfiles = len({src for src, _sc in loaded_subcases})
        title = default_title(factors, nfiles=nfiles)

    check_matching_gui_subcases(gui, loaded_subcases, factors)

    keys = list(factors)
    factors_list = [factors[k] for k in keys]
    subcase0 = loaded_subcases[keys[0]]
    result_cases = gui.result_cases

    combined_objs: dict[int, Any] = {}
    combined_cases: dict[int, Any] = {}
    added_icases: list[int] = []
    next_icase = max(max(result_cases, default=-1) + 1, len(gui.case_keys))

    def _build_tree(tree: list, prefix: tuple[str, ...]=()) -> list:
        nonlocal next_icase
        new_tree = []
        for item in tree:
            label, icase0, children = item[0], item[1], item[2]
            path = prefix + (str(label),)
            if icase0 is not None:
                obj0, case_key0 = result_cases[int(icase0)]
                obj0_id = id(obj0)
                if obj0_id not in combined_objs:
                    objs = [result_cases[loaded_subcases[k].entries[path]][0] for k in keys]
                    combined_objs[obj0_id] = _combine_gui_object(
                        objs, factors_list, subcase_id, title, combined_cases)
                new_obj = combined_objs[obj0_id]
                new_icase = next_icase
                next_icase += 1
                gui.case_keys.append(new_icase)
                result_cases[new_icase] = (new_obj, copy.deepcopy(case_key0))
                gui.label_actors[new_icase] = []
                gui.label_ids[new_icase] = set()
                gui.ncases += 1
                added_icases.append(new_icase)
                new_tree.append((label, new_icase, []))
            elif children:
                sub = _build_tree(children, path)
                if sub:
                    new_tree.append((label, None, sub))
        return new_tree

    new_form_tree = _build_tree(subcase0.form_tree)
    subcase_header = f'Subcase {subcase_id}; {title}'.rstrip('; ')
    top_label = f'{GENERATED} {subcase_id}: {title}-Results'
    form = gui.get_form() or []
    form.append((top_label, None, [(subcase_header, None, new_form_tree)]))
    gui.isubcase_name_map[subcase_id] = [title, title]
    gui.res_widget.set_case_keys(gui.case_keys)
    gui.res_widget.update_results(form, gui.name)
    gui.log_info(f'loaded combination subcase={subcase_id}: {title}')
    return added_icases


def combine_into_gui(gui: MainWindow, models: dict[str, OP2],
                     factors: dict[RowKey, float],
                     subcase_id: int, title: str='') -> OP2:
    """
    Combines static subcases (of one or more OP2s) and loads the
    combination into the GUI

    Parameters
    ----------
    models : dict[str, OP2]
        file label -> model from ``read_static_subcases``
    factors : dict[(str, int), float]
        (file label, subcase id) -> factor; 0.0 factors are dropped; use
        ``expand_factors`` for generated cases
    subcase_id : int
        the combination's subcase id; must not be in any of the OP2s
    title : str; default='' -> '1.5*sc1 + 1*sc2'
        the combination's subtitle/label

    Returns
    -------
    combined : OP2
        the combined subcase (what was loaded)
    """
    factors = {(str(source), int(isubcase)): float(value)
               for (source, isubcase), value in factors.items() if value != 0.0}
    if not factors:
        raise ValueError('no subcases with a nonzero factor were selected')
    for source, _isubcase in factors:
        if source not in models:
            raise ValueError(f'{source!r} is not a loaded OP2; expected one of {list(models)}')
    for label, model in models.items():
        if subcase_id in model.isubcase_name_map:
            raise ValueError(f'subcase_id={subcase_id} is already in {label}')
    if not title:
        title = default_title(factors, nfiles=len(models))
    check_matching_results(models, factors)

    # multi_combine takes the result tables from the first model
    subcases_factors: dict[str, tuple[list[int], list[float]]] = {}
    for (source, isubcase), factor in factors.items():
        subcases, factors_list = subcases_factors.setdefault(source, ([], []))
        subcases.append(isubcase)
        factors_list.append(factor)
    models_used = {source: models[source] for source in subcases_factors}
    model0 = next(iter(models_used.values()))
    mode = getattr(model0, '_nastran_format', None) or 'nx'
    combination = (subcase_id, title,
                   [(source, subcases, factors_list)
                    for source, (subcases, factors_list) in subcases_factors.items()])
    combined, unused_icombination = multi_combine(
        models_used, '', [combination], gui.log, mode=mode, revision='',
        write_op2=False, stop_on_failure=False)
    combined.set_revision_from_model(model0)
    combined.op2_filename = f'{GENERATED} {subcase_id}: {title}'
    for table_name in combined.get_table_types():
        res_dict = combined.get_result(table_name)
        if isinstance(res_dict, dict) and subcase_id in res_dict:
            obj = res_dict[subcase_id]
            obj.label = title
            combined.isubcase_name_map[subcase_id] = [title, '', 1, title]

    model_obj = getattr(getattr(gui, 'load_actions', None), 'model_objs', {}).get('main')
    if gui.format == 'nastranv':
        model_obj.load_op2_results(combined)
    else:
        _to_tuple_keys(combined)
        if model_obj is not None and hasattr(model_obj, 'load_nastran_results'):
            model_obj.load_nastran_results(combined)
        else:
            gui.load_nastran_results(combined)
    gui.log_info(f'loaded combination subcase={subcase_id}: {title}')
    return combined


def _to_tuple_keys(model: OP2) -> None:
    """
    Re-keys the results like ``read_op2(combine=False)``:
    1 -> (1, analysis_code, sort_method, count=0, ogs=0, superelement_adaptivity_index, pval_step)
    """
    for table_name in model.get_table_types():
        res_dict = model.get_result(table_name)
        if not isinstance(res_dict, dict):
            continue
        for key in [key for key in res_dict if not isinstance(key, (tuple, str))]:
            obj = res_dict.pop(key)
            new_key = (int(key), obj.analysis_code, getattr(obj, 'sort_method', 1), 0, 0,
                       getattr(obj, 'superelement_adaptivity_index', ''),
                       getattr(obj, 'pval_step', ''))
            res_dict[new_key] = obj


class LoadCombinationWindow(QDialog):
    """the Load Combination dialog (non-modal)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Load Case Combination')
        self.setAcceptDrops(True)
        #: (file label, subcase id) -> LoadedSubcase (from gui.get_form / result_cases)
        self.loaded_subcases: dict[RowKey, LoadedSubcase] = {}
        #: file label -> full path (or label for in-memory models)
        self.file_paths: dict[str, str] = {}
        #: file label -> lowercased unique short name (e.g. 'file1')
        self.file_names: dict[str, str] = {}
        #: the rows: (file label or 'Generated <id>', subcase id) -> title
        self.subcases: dict[RowKey, str] = {}
        #: subcase id -> combination made by this dialog
        self.generated: dict[int, GeneratedCase] = {}
        self._updating_table = False

        self.file_label = QLabel('', self)
        self.file_label.setWordWrap(True)
        self.table = QTableWidget(0, len(HEADERS), self)
        self.table.setHorizontalHeaderLabels(HEADERS)
        self.table.setAcceptDrops(False)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(NAME, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(SOURCE, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(SUBCASE, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(TITLE, QHeaderView.Stretch)
        header.setSectionResizeMode(FACTOR, QHeaderView.ResizeToContents)
        self.table.verticalHeader().setVisible(False)
        self.subcase_spin = QSpinBox(self)
        self.subcase_spin.setRange(1, 99_999_999)
        self.equation_edit = QLineEdit(self)
        self.equation_edit.setPlaceholderText('e.g. 10*sc1 or 1.5*file1:sc1 - 0.5*file2:sc1')
        self.title_edit = QLineEdit(self)
        self.title_edit.setPlaceholderText('optional (defaults to equation)')
        self.load_button = QPushButton('Load CSV/JSON...', self)
        self.save_button = QPushButton('Save CSV/JSON...', self)
        self.combine_button = QPushButton('Combine', self)
        self.close_button = QPushButton('Close', self)

        grid = QGridLayout()
        grid.addWidget(QLabel('New Subcase ID:', self), 0, 0)
        grid.addWidget(self.subcase_spin, 0, 1)
        grid.addWidget(QLabel('Equation:', self), 1, 0)
        grid.addWidget(self.equation_edit, 1, 1)
        grid.addWidget(QLabel('Title:', self), 2, 0)
        grid.addWidget(self.title_edit, 2, 1)
        buttons = QHBoxLayout()
        buttons.addWidget(self.load_button)
        buttons.addWidget(self.save_button)
        buttons.addStretch()
        buttons.addWidget(self.combine_button)
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addWidget(self.file_label)
        vbox.addWidget(self.table, stretch=1)
        vbox.addLayout(grid)
        vbox.addLayout(buttons)
        self.resize(760, 400)

        self.table.itemChanged.connect(self._on_table_item_changed)
        self.equation_edit.textChanged.connect(self._update_factor_preview)
        self.load_button.clicked.connect(self.on_load_file)
        self.save_button.clicked.connect(self.on_save_file)
        self.combine_button.clicked.connect(self.on_combine)
        self.close_button.clicked.connect(self.close)

    def dragEnterEvent(self, event) -> None:
        """Accepts dragged .csv / .json combination files."""
        if event.mimeData().hasUrls():
            for url in event.mimeData().urls():
                if url.isLocalFile() and url.toLocalFile().lower().endswith(('.csv', '.json')):
                    event.acceptProposedAction()
                    return
        event.ignore()

    def dropEvent(self, event) -> None:
        """Loads dropped .csv / .json combination files."""
        if not event.mimeData().hasUrls():
            event.ignore()
            return
        handled = False
        for url in event.mimeData().urls():
            if not url.isLocalFile():
                continue
            path = url.toLocalFile()
            if path.lower().endswith(('.csv', '.json')):
                self.load_combinations_file(path)
                handled = True
        if handled:
            event.acceptProposedAction()
        else:
            event.ignore()

    def update_results(self) -> bool:
        """
        Refreshes the available static subcases directly from ``gui.get_form()``
        and ``gui.result_cases`` (no files are re-read from disk).
        Returns False if no static results are loaded.
        """
        gui = self.gui
        file_paths, loaded = extract_loaded_subcases(gui)
        if not loaded:
            gui.log_error('load results (.op2, .h5, .nod) with static subcases first')
            return False

        old_keys = list(self.loaded_subcases)
        new_keys = list(loaded)
        is_changed = (
            old_keys != new_keys or
            list(file_paths) != list(self.file_paths) or
            any(self.loaded_subcases[k].entries != loaded[k].entries for k in new_keys)
        )
        self.file_paths = file_paths
        self.loaded_subcases = loaded
        self.file_names = default_file_names(file_paths, existing=self.file_names)

        # a generated case of a file that's not loaded anymore can't be made
        for subcase_id, case in list(self.generated.items()):
            if any(source not in file_paths for source, _isubcase in case.factors):
                del self.generated[subcase_id]
                is_changed = True

        if is_changed:
            subcases = {key: sc.title for key, sc in loaded.items()}
            for subcase_id, case in self.generated.items():
                subcases[(f'{GENERATED} {subcase_id}', subcase_id)] = case.title
            self._fill_table(subcases)
        self.file_label.setText('Results: ' + ', '.join(file_paths.values()))
        return True

    def _used_subcase_ids(self) -> set[int]:
        """the subcase ids in the loaded files and the generated ones"""
        used = set(self.generated)
        used.update(isubcase for _source, isubcase in self.loaded_subcases)
        used.update(isubcase for _source, isubcase in self.subcases)
        return used

    def _fill_table(self, subcases: dict[RowKey, str]) -> None:
        """fills the table with Name, File/Equation, Subcase, Title, and read-only Factor"""
        self._updating_table = True
        try:
            self.subcases = subcases
            self.table.setRowCount(len(subcases))
            for irow, ((source, subcase_id), title) in enumerate(subcases.items()):
                if source.startswith(f'{GENERATED} '):
                    case = self.generated[subcase_id]
                    name_item = QTableWidgetItem(GENERATED_NAME)
                    name_item.setFlags(Qt.ItemIsEnabled)
                    source_text = f'{source} = {case.equation}'
                    tooltip = default_title(
                        case.factors, nfiles=len(self.file_paths), file_names=self.file_names)
                else:
                    name_item = QTableWidgetItem(self.file_names[source])
                    name_item.setFlags(Qt.ItemIsEditable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                    source_text = source
                    tooltip = str(self.file_paths.get(source, source))
                source_item = QTableWidgetItem(source_text)
                source_item.setFlags(Qt.ItemIsEnabled)
                source_item.setToolTip(tooltip)
                subcase = QTableWidgetItem(str(subcase_id))
                subcase.setFlags(Qt.ItemIsEnabled)
                title_item = QTableWidgetItem(title)
                title_item.setFlags(Qt.ItemIsEnabled)
                factor_item = QTableWidgetItem('')
                factor_item.setFlags(Qt.ItemIsEnabled)
                self.table.setItem(irow, NAME, name_item)
                self.table.setItem(irow, SOURCE, source_item)
                self.table.setItem(irow, SUBCASE, subcase)
                self.table.setItem(irow, TITLE, title_item)
                self.table.setItem(irow, FACTOR, factor_item)
            self.subcase_spin.setValue(max(self._used_subcase_ids(), default=0) + 1)
        finally:
            self._updating_table = False
        self._update_factor_preview()

    def set_file_name(self, label: str, new_name: str) -> None:
        """
        Renames a loaded file's short name (lowercased, unique) and updates
        all rows belonging to that file.
        """
        if label not in self.file_names:
            raise ValueError(f'{label!r} is not a loaded OP2')
        norm = validate_file_name(new_name)
        for other_label, other_name in self.file_names.items():
            if other_label != label and other_name == norm:
                raise ValueError(f'file name {norm!r} is already used by {other_label}')
        self.file_names[label] = norm
        self._updating_table = True
        try:
            for irow, (source, _subcase_id) in enumerate(self.subcases):
                if source == label:
                    item = self.table.item(irow, NAME)
                    if item is not None:
                        item.setText(norm)
        finally:
            self._updating_table = False
        self._update_factor_preview()

    def _on_table_item_changed(self, item: QTableWidgetItem) -> None:
        """Handles edits to the Name column: lowercases, checks uniqueness, syncs rows."""
        if self._updating_table or item.column() != NAME:
            return
        irow = item.row()
        keys = list(self.subcases)
        if irow < 0 or irow >= len(keys):
            return
        source, _subcase_id = keys[irow]
        if source.startswith(f'{GENERATED} '):
            return
        try:
            self.set_file_name(source, item.text())
        except ValueError as error:
            self.gui.log_error(str(error))
            self._updating_table = True
            try:
                item.setText(self.file_names[source])
            finally:
                self._updating_table = False

    def _update_factor_preview(self) -> None:
        """Updates the read-only Factor column from the current equation."""
        equation = self.equation_edit.text().strip()
        factors: dict[RowKey, float] = {}
        error_msg = ''
        if equation:
            try:
                factors = parse_equation(equation, self.subcases, self.file_names)
            except ValueError as error:
                error_msg = str(error)

        if error_msg:
            self.equation_edit.setStyleSheet('QLineEdit { border: 1px solid #cc3333; }')
            self.equation_edit.setToolTip(error_msg)
        else:
            self.equation_edit.setStyleSheet('')
            self.equation_edit.setToolTip('')

        self._updating_table = True
        try:
            for irow, key in enumerate(self.subcases):
                item = self.table.item(irow, FACTOR)
                if item is not None:
                    factor = factors.get(key, 0.0)
                    item.setText(f'{factor:g}' if factor != 0.0 else '')
        finally:
            self._updating_table = False

    def set_equation(self, equation: str) -> None:
        """Sets the equation box (and updates the Factor column preview)."""
        self.equation_edit.setText(equation)
        self._update_factor_preview()

    def get_factors(self) -> dict[RowKey, float]:
        """Parses the equation box into ``{row_key: factor}``."""
        return parse_equation(self.equation_edit.text(), self.subcases, self.file_names)

    def combine_equation(self, equation: str,
                         subcase_id: Optional[int]=None,
                         title: str='') -> bool:
        """Combines using the given equation string; returns True if it worked."""
        gui = self.gui
        if not self.update_results():
            return False
        if subcase_id is None:
            subcase_id = max(self._used_subcase_ids(), default=0) + 1
        eq_clean = equation.strip()
        try:
            factors = parse_equation(eq_clean, self.subcases, self.file_names)
            if not factors:
                raise ValueError('no subcases with a nonzero factor were selected')
            if subcase_id in self.generated:
                raise ValueError(f'subcase_id={subcase_id} is already {GENERATED} {subcase_id}')
            file_factors = expand_factors(factors, self.generated)
            norm_eq = default_title(
                factors, nfiles=len(self.file_paths), file_names=self.file_names)
            use_title = title.strip() or norm_eq
            combine_gui_subcases(gui, self.loaded_subcases, file_factors, subcase_id, use_title)
        except (ValueError, RuntimeError, AssertionError) as error:
            gui.log_error(str(error))
            return False

        self.generated[subcase_id] = GeneratedCase(
            title=use_title, equation=norm_eq, factors=file_factors)
        subcases = dict(self.subcases)
        subcases[(f'{GENERATED} {subcase_id}', subcase_id)] = use_title
        self._fill_table(subcases)
        return True

    def on_combine(self) -> bool:
        """combines the current equation; returns True if it worked"""
        return self.combine_equation(
            self.equation_edit.text(),
            subcase_id=self.subcase_spin.value(),
            title=self.title_edit.text(),
        )

    def _apply_json_file_names(self, files_map: dict[str, str]) -> None:
        """Applies file short names from a JSON file when labels match loaded OP2s."""
        if not files_map:
            return
        label_to_new: dict[str, str] = {}
        for name, label in files_map.items():
            if label in self.file_names:
                label_to_new[label] = name
            else:
                base = os.path.basename(label)
                if base in self.file_names and base not in label_to_new:
                    label_to_new[base] = name
        if not label_to_new:
            return
        # Apply atomically if all resulting names are unique
        proposed = dict(self.file_names)
        proposed.update(label_to_new)
        if len(set(proposed.values())) != len(proposed):
            return
        self.file_names = proposed
        self._fill_table(self.subcases)

    def load_combinations_file(self, filename: str) -> int:
        """
        Loads and applies combinations from a ``.csv`` or ``.json`` file.
        Returns the number of combinations successfully added.
        """
        gui = self.gui
        if not self.update_results():
            return 0
        ext = os.path.splitext(filename)[1].lower()
        try:
            if ext == '.csv':
                files_map, specs = read_combinations_csv(filename)
            elif ext == '.json':
                files_map, specs = read_combinations_json(filename)
            else:
                raise ValueError(f'unsupported file type {ext!r}; expected .csv or .json')
        except (OSError, ValueError, json.JSONDecodeError) as error:
            gui.log_error(f'failed to read {filename}: {error}')
            return 0

        self._apply_json_file_names(files_map)
        nloaded = 0
        for spec in specs:
            self.equation_edit.setText(spec.equation)
            self.title_edit.setText(spec.title)
            if spec.subcase_id is not None:
                self.subcase_spin.setValue(spec.subcase_id)
            if not self.combine_equation(spec.equation, subcase_id=spec.subcase_id,
                                         title=spec.title):
                break
            nloaded += 1
        if nloaded:
            gui.log_info(f'loaded {nloaded} combination(s) from {filename}')
        return nloaded

    def save_combinations_file(self, filename: str) -> bool:
        """
        Writes the generated combinations (or the current equation if none
        have been generated yet) to a ``.csv`` or ``.json`` file.
        """
        gui = self.gui
        specs = [
            CombinationSpec(subcase_id=subcase_id, title=case.title, equation=case.equation)
            for subcase_id, case in self.generated.items()
        ]
        if not specs:
            eq = self.equation_edit.text().strip()
            if not eq:
                gui.log_error('nothing to save: combine a load case or enter an equation first')
                return False
            specs = [CombinationSpec(
                subcase_id=self.subcase_spin.value(),
                title=self.title_edit.text().strip(),
                equation=eq,
            )]

        ext = os.path.splitext(filename)[1].lower()
        try:
            if ext == '.json':
                write_combinations_json(filename, specs, file_names=self.file_names)
            elif ext == '.csv':
                write_combinations_csv(filename, specs)
            else:
                raise ValueError(f'unsupported file type {ext!r}; expected .csv or .json')
        except (OSError, ValueError) as error:
            gui.log_error(f'failed to save {filename}: {error}')
            return False
        gui.log_info(f'saved {len(specs)} combination(s) to {filename}')
        return True

    def on_load_file(self) -> None:
        """Opens a file dialog to load combinations from CSV or JSON."""
        filename, _filt = QFileDialog.getOpenFileName(
            self, 'Load Combinations', '',
            'Combination Files (*.csv *.json);;CSV (*.csv);;JSON (*.json)')
        if filename:
            self.load_combinations_file(filename)

    def on_save_file(self) -> None:
        """Opens a file dialog to save combinations to CSV or JSON."""
        filename, selected_filter = QFileDialog.getSaveFileName(
            self, 'Save Combinations', '',
            'CSV (*.csv);;JSON (*.json)')
        if not filename:
            return
        if not os.path.splitext(filename)[1]:
            filename += '.json' if 'JSON' in selected_filter else '.csv'
        self.save_combinations_file(filename)
