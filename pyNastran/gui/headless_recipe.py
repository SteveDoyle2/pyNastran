"""
Recipes (JSON files of headless pictures) and watching files for changes,
so the same set of pictures can be remade for every revision of a model
(see ``headless.py``).

A recipe::

    {
      "input": "model.bdf",            # relative to the recipe's folder
      "results": "model.op2",          # optional
      "results_b": "rev_b.op2",        # optional; for "diff" cases
      "custom_results": [{"filename": "allowables.csv", "location": "centroid"}],
      "size": [1600, 1000],
      "output_dir": "pictures",        # relative to the recipe's folder; default: cwd
      "cases": {                       # derived cases, usable by name below
        "vm_env": {"envelope": "absmax", "cases": "von Mises; Plate Stress"},
        "ms": {"calc": "allow / (1.5 * vm) - 1", "title": "MS",
               "variables": {"allow": "allowable", "vm": "von Mises; Subcase 1"}},
        "dz": {"diff": "Displacement T_XYZ; Subcase 1", "relative": false}
      },
      "defaults": {"views": ["iso"], "colormap": "jet"},   # save_views keywords
      "shots": [
        {"output": "geom.png", "icase": null, "views": ["iso", "+z"]},
        {"output": "vm.png", "icase": "vm_env", "show_min_max": true},
        {"output": "vm_gov.png", "icase": "vm_env:controlling"},
        {"output": "ply1.png", "icase": "Stress 11; Composite",
         "result_options": {"layers": [1, 2], "derivation": "Max"}},
        {"output": "modes.png", "cases": "Eigenvector", "title": "{legend}; {label}"},
        {"output": "tiles.png", "tiles": [{"icase": 5}, {"icase": 9}], "ncols": 2}
      ],
      "queries": [                     # numbers, written as JSON next to the images
        {"output": "probe.json", "probe": {"icase": "vm_env", "element_ids": "100:110"}},
        {"output": "stats.json", "stats": {"icase": "ms", "property_ids": [10, 11],
                                           "clip": ["y>0"]}},
        {"output": "governs.json", "envelope_summary": {"envelope": "vm_env"}},
        {"output": "cases.json", "list_cases": {"contains": "Stress"}}
      ]
    }

A shot is ``save_views`` keywords plus 'output' (the image), 'cases' (one
picture per case, see ``headless.save_cases``), or 'tiles' (see
``headless.save_tiles``; with 'ncols', 'tile_size').  A case anywhere in the
recipe is an icase, case text (``find_case``), or a name from "cases"
('<envelope name>:controlling' is the controlling-case fringe).

A query is 'output' (a .json file) plus one of (see ``QUERY_KEYS``):

- probe : ``probe_case`` values at node_ids / element_ids / xyz points
- stats : ``case_stats`` over element_ids / property_ids / clip planes
- envelope_summary : ``envelope_summary`` (which case governs how much);
  'envelope' (a name from "cases") or 'cases' + 'mode'
- list_cases : ``get_case_info`` of every case ('contains' filters by text)

Ids are a list or Patran syntax ('100:110,120').  A recipe needs 'shots',
'queries', or both.

Notes
-----
JSON has no comments: the '#' notes above are for reading only.
"""
from __future__ import annotations
import os
import sys
import json
import time
import inspect
from typing import Any, Callable, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.bdf.patran_utils.colon_syntax import parse_patran_syntax
from pyNastran.gui.headless import (
    create_headless_gui, load_model, load_results, load_custom_results, save_views,
    save_cases, save_tiles)
from pyNastran.gui.headless_cases import (
    ENVELOPE_MODES, find_case, find_cases, match_case, envelope_case,
    calculator_case, difference_case, probe_case, case_stats, envelope_summary,
    get_case_info)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

# the top-level recipe keys
RECIPE_KEYS = ('input', 'results', 'results_b', 'format', 'custom_results', 'size',
               'output_dir', 'cases', 'defaults', 'shots', 'queries')
# the save_views keywords a shot may use
SAVE_VIEWS_KEYS = tuple(name for name in inspect.signature(save_views).parameters
                        if name not in {'gui', 'png_filename'})
# the shot keys that aren't save_views keywords
SHOT_KEYS = ('output', 'cases', 'tiles', 'ncols', 'tile_size')
# the derived case types (one per "cases" entry)
DERIVED_KEYS = {
    'envelope': ('envelope', 'cases', 'title', 'controlling_by'),
    'calc': ('calc', 'title', 'variables', 'location', 'data_format'),
    'diff': ('diff', 'relative', 'title', 'data_format'),
}
# the case keywords in a shot that are resolved through the derived names
CASE_KEYWORDS = ('icase', 'icase_disp', 'icase_vector')
# {query type: its keys} (one type per "queries" entry, plus 'output')
QUERY_KEYS = {
    'probe': ('icase', 'node_ids', 'element_ids', 'xyz', 'nnearest'),
    'stats': ('icase', 'element_ids', 'property_ids', 'clip', 'percentiles', 'top'),
    'envelope_summary': ('envelope', 'cases', 'mode', 'element_ids', 'by'),
    'list_cases': ('contains',),
}


def read_recipe(recipe: str | os.PathLike | dict[str, Any]) -> tuple[dict[str, Any], str]:
    """
    Reads and checks a recipe.

    Parameters
    ----------
    recipe : str / PathLike / dict
        a JSON file or the recipe dict

    Returns
    -------
    recipe : dict
        the checked recipe
    dirname : str
        the folder the recipe's paths are relative to (the JSON's folder;
        the current folder for a dict)

    Raises
    ------
    ValueError
        an unknown key, no shots, or a shot/derived case that is malformed
    """
    if isinstance(recipe, dict):
        dirname = os.getcwd()
    else:
        dirname = os.path.dirname(os.path.abspath(recipe))
        with open(recipe, 'r', encoding='utf-8') as json_file:
            recipe = json.load(json_file)
    if not isinstance(recipe, dict):
        raise ValueError('the recipe must be a JSON object')
    bad = sorted(set(recipe) - set(RECIPE_KEYS))
    if bad:
        raise ValueError(f'recipe keys {bad} not in {RECIPE_KEYS}')
    shots = recipe.get('shots', [])
    queries = recipe.get('queries', [])
    if not isinstance(shots, list) or not isinstance(queries, list):
        raise ValueError("the recipe's 'shots' and 'queries' must be lists")
    if not shots and not queries:
        raise ValueError("the recipe needs a 'shots' or 'queries' list")

    for name, derived in recipe.get('cases', {}).items():
        kinds = [kind for kind in DERIVED_KEYS if kind in derived]
        if len(kinds) != 1:
            raise ValueError(f'case {name!r} needs one of {list(DERIVED_KEYS)}; got {sorted(derived)}')
        bad = sorted(set(derived) - set(DERIVED_KEYS[kinds[0]]))
        if bad:
            raise ValueError(f'case {name!r} ({kinds[0]}) keys {bad} not in {DERIVED_KEYS[kinds[0]]}')
        if kinds[0] == 'envelope':
            if derived['envelope'] not in ENVELOPE_MODES:
                raise ValueError(f"case {name!r}: envelope={derived['envelope']!r} "
                                 f'not in {ENVELOPE_MODES}')
            if 'cases' not in derived:
                raise ValueError(f"case {name!r}: an envelope needs 'cases'")
        if ':' in name:
            raise ValueError(f"case name {name!r} may not have a ':'")

    allowed = set(SAVE_VIEWS_KEYS) | set(SHOT_KEYS)
    for ishot, shot in enumerate(shots):
        bad = sorted(set(shot) - allowed)
        if bad:
            raise ValueError(f'shot {ishot} keys {bad} are not save_views keywords or {SHOT_KEYS}')
        if 'output' not in shot:
            raise ValueError(f"shot {ishot} needs an 'output' image")
        if 'cases' in shot and 'tiles' in shot:
            raise ValueError(f"shot {ishot}: use 'cases' or 'tiles', not both")
        if 'cases' in shot and 'icase' in shot:
            raise ValueError(f"shot {ishot}: use 'cases' or 'icase', not both")
    bad = sorted(set(recipe.get('defaults', {})) - set(SAVE_VIEWS_KEYS))
    if bad:
        raise ValueError(f'defaults keys {bad} are not save_views keywords')
    _check_queries(queries, recipe.get('cases', {}))
    return recipe, dirname


def _check_queries(queries: list[dict[str, Any]], derived: dict[str, dict[str, Any]]) -> None:
    """checks the recipe's "queries" (see ``QUERY_KEYS``)"""
    for iquery, query in enumerate(queries):
        if not isinstance(query, dict) or 'output' not in query:
            raise ValueError(f"query {iquery} needs an 'output' .json file")
        kinds = [kind for kind in QUERY_KEYS if kind in query]
        bad = sorted(set(query) - set(QUERY_KEYS) - {'output'})
        if len(kinds) != 1 or bad:
            raise ValueError(f'query {iquery} needs one of {list(QUERY_KEYS)} '
                             f"(and 'output'); got {sorted(query)}")
        kind = kinds[0]
        options = query[kind]
        if not isinstance(options, dict):
            raise ValueError(f'query {iquery}: {kind} must be a dict of {QUERY_KEYS[kind]}')
        bad = sorted(set(options) - set(QUERY_KEYS[kind]))
        if bad:
            raise ValueError(f'query {iquery} ({kind}) keys {bad} not in {QUERY_KEYS[kind]}')
        if kind in ('probe', 'stats') and 'icase' not in options:
            raise ValueError(f"query {iquery} ({kind}) needs an 'icase'")
        if kind == 'probe' and not any(key in options for key in
                                       ('node_ids', 'element_ids', 'xyz')):
            raise ValueError(f"query {iquery} (probe) needs node_ids, element_ids, or xyz")
        if kind == 'envelope_summary':
            if ('envelope' in options) == ('cases' in options):
                raise ValueError(f"query {iquery} (envelope_summary) needs 'envelope' "
                                 "(a name from 'cases') or 'cases', not both")
            name = options.get('envelope')
            if name is not None and 'envelope' not in derived.get(name, {}):
                raise ValueError(f'query {iquery}: {name!r} is not an envelope in the '
                                 "recipe's 'cases'")
            if options.get('mode', 'absmax') not in ENVELOPE_MODES:
                raise ValueError(f"query {iquery}: mode={options['mode']!r} not in "
                                 f'{ENVELOPE_MODES}')


def _resolve(dirname: str, filename: Optional[str]) -> Optional[str]:
    """a recipe path relative to the recipe's folder"""
    if filename is None:
        return None
    return filename if os.path.isabs(filename) else os.path.join(dirname, filename)


def _case(gui: MainWindow, case: Any, names: dict[str, int]) -> Any:
    """a recipe case (derived name, icase, or case text) -> icase"""
    if isinstance(case, str) and case in names:
        return names[case]
    if case is None:
        return None
    return find_case(gui, case)


def _query_ids(ids: Optional[str | list[int]]) -> Optional[np.ndarray]:
    """a query's ids: a list or Patran syntax ('100:110,120')"""
    if ids is None:
        return None
    if isinstance(ids, str):
        return parse_patran_syntax(ids.replace(',', ' '))
    return np.asarray(ids, dtype='int64')


def _json_default(value: Any) -> Any:
    """json.dump fallback for numpy scalars/arrays"""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f'{type(value).__name__} is not JSON serializable')


def run_query(gui: MainWindow, query: dict[str, Any], names: dict[str, int],
              derived: Optional[dict[str, dict[str, Any]]]=None) -> dict[str, Any]:
    """
    Runs one recipe query (see the module docstring).

    Parameters
    ----------
    query : dict
        {'output': ..., <kind>: {options}}; kind is one of ``QUERY_KEYS``
    names : dict[str, int]
        the derived case names (``add_derived_cases``)
    derived : dict[name, dict]; default=None
        the recipe's "cases" (for envelope_summary 'envelope')

    Returns
    -------
    out : dict
        {'query': kind, ...}; probe/stats add 'icase' and 'case' (the
        results-sidebar path), then 'rows' (probe), 'stats', or 'rows'
        (envelope_summary), or 'cases' (list_cases: {icase: info})
    """
    kind = next(kind for kind in QUERY_KEYS if kind in query)
    options = query[kind]
    out: dict[str, Any] = {'query': kind}
    if kind in ('probe', 'stats'):
        icase = _case(gui, options['icase'], names)
        icase = find_case(gui, icase)
        info = get_case_info(gui)[icase]
        out['icase'] = icase
        out['case'] = info['path'] or info['title']
        if kind == 'probe':
            xyz = options.get('xyz')
            out['rows'] = probe_case(
                gui, icase, node_ids=_query_ids(options.get('node_ids')),
                element_ids=_query_ids(options.get('element_ids')),
                xyz=None if xyz is None else np.atleast_2d(np.asarray(xyz, dtype='float64')),
                nnearest=options.get('nnearest', 1))
        else:
            kwargs = {key: options[key] for key in ('top',) if key in options}
            if 'percentiles' in options:
                kwargs['percentiles'] = tuple(options['percentiles'])
            out['stats'] = case_stats(
                gui, icase, element_ids=_query_ids(options.get('element_ids')),
                property_ids=_query_ids(options.get('property_ids')),
                clips=options.get('clip'), **kwargs)
    elif kind == 'envelope_summary':
        if 'envelope' in options:
            envelope = (derived or {})[options['envelope']]
            spec, mode = envelope['cases'], envelope['envelope']
        else:
            spec, mode = options['cases'], options.get('mode', 'absmax')
        icases = (find_cases(gui, spec) if isinstance(spec, str) else
                  [_case(gui, case, names) for case in spec])
        out['mode'] = mode
        out['rows'] = envelope_summary(
            gui, icases, mode=mode, element_ids=_query_ids(options.get('element_ids')),
            by=options.get('by', 'auto'))
    else:
        contains = options.get('contains', '').lower()
        out['cases'] = {
            icase: info for icase, info in get_case_info(gui).items()
            if contains in (info['path'] or info['title'] or '').lower()}
    return out


def add_derived_cases(gui: MainWindow, derived: dict[str, dict[str, Any]],
                      icases_b: Optional[list[int]]=None) -> dict[str, int]:
    """
    Adds the recipe's derived cases (envelope, calculator, difference).

    Parameters
    ----------
    derived : dict[name, dict]
        the recipe's "cases"; later ones may use earlier names
    icases_b : list[int]; default=None
        the cases of the second results file (for 'diff')

    Returns
    -------
    names : dict[str, int]
        {name: icase}; an envelope also adds '<name>:controlling'
    """
    names: dict[str, int] = {}
    for name, options in derived.items():
        title = options.get('title', name)
        if 'envelope' in options:
            spec = options['cases']
            icases = (find_cases(gui, spec) if isinstance(spec, str) else
                      [_case(gui, case, names) for case in spec])
            icase, icase_controlling = envelope_case(
                gui, icases, mode=options['envelope'], title=title,
                controlling_by=options.get('controlling_by', 'auto'))
            names[name] = icase
            names[f'{name}:controlling'] = icase_controlling
        elif 'calc' in options:
            variables = {key: _case(gui, case, names)
                         for key, case in options.get('variables', {}).items()}
            names[name] = calculator_case(
                gui, options['calc'], title, variables=variables,
                default_location=options.get('location', 'node'),
                data_format=options.get('data_format'))
        else:
            if not icases_b:
                raise ValueError(f"case {name!r}: 'diff' needs the recipe's 'results_b'")
            set_b = set(icases_b)
            icases_a = [icase for icase in gui.result_cases if icase not in set_b]
            icase_a = find_case(gui, options['diff'], icases=icases_a)
            icase_b = match_case(gui, icase_a, icases_b)
            names[name] = difference_case(
                gui, icase_a, icase_b, title=options.get('title'),
                relative=options.get('relative', False),
                data_format=options.get('data_format'))
    return names


def run_recipe(recipe: str | os.PathLike | dict[str, Any],
               input_filename: Optional[str]=None,
               results_filename: Optional[str]=None,
               output_dir: Optional[str]=None,
               gui: Optional[MainWindow]=None,
               quiet: bool=True,
               load: bool=True) -> list[str]:
    """
    Makes every picture of a recipe (see the module docstring).

    Parameters
    ----------
    recipe : str / PathLike / dict
        the JSON recipe (or its dict)
    input_filename / results_filename : str; default=None -> the recipe's
        the model/results to use instead of the recipe's (e.g., rev B), so
        one recipe makes the same pictures for each revision
    output_dir : str; default=None -> the recipe's output_dir (else cwd)
        the folder for the images
    gui : MainWindow; default=None -> a new headless GUI
        an existing GUI (its model is replaced)
    quiet : bool; default=True
        False: print each image
    load : bool; default=True
        False: ``gui`` already has input_filename/results_filename loaded
        (e.g., a cached GUI), so they aren't loaded again; results_b and
        custom_results are still loaded on top

    Returns
    -------
    filenames : list[str]
        the images and query .json files that were written

    Notes
    -----
    Everything is checked before the model is loaded (keys, shot keywords,
    query keys), so a typo fails fast; case text is checked when it's used.
    """
    recipe, dirname = read_recipe(recipe)
    if not load and gui is None:
        raise ValueError('load=False needs a gui with the model loaded')
    if input_filename is None:
        input_filename = _resolve(dirname, recipe.get('input'))
        if results_filename is None:
            results_filename = _resolve(dirname, recipe.get('results'))
    if input_filename is None:
        raise ValueError("the recipe has no 'input'; pass input_filename")
    if output_dir is None:
        output_dir = _resolve(dirname, recipe.get('output_dir')) or os.getcwd()
    os.makedirs(output_dir, exist_ok=True)

    width, height = recipe.get('size', [1600, 1000])
    if gui is None:
        gui = create_headless_gui(width, height)
    else:
        gui.render_window.SetSize(width, height)
    if load:
        load_model(gui, input_filename, output_filename=results_filename,
                   input_format=recipe.get('format'))
    icases_b = None
    if recipe.get('results_b') is not None:
        icases_b = load_results(gui, _resolve(dirname, recipe['results_b']))
    for custom in recipe.get('custom_results', []):
        load_custom_results(gui, _resolve(dirname, custom['filename']),
                            custom.get('location', 'centroid'))
    names = add_derived_cases(gui, recipe.get('cases', {}), icases_b=icases_b)

    defaults = recipe.get('defaults', {})
    filenames: list[str] = []
    for shot in recipe.get('shots', []):
        options = {**defaults, **shot}
        output = os.path.join(output_dir, options.pop('output'))
        for key in CASE_KEYWORDS:
            if key in options:
                options[key] = _case(gui, options[key], names)
        if 'cases' in options:
            spec = options.pop('cases')
            cases = spec if isinstance(spec, str) else [_case(gui, case, names) for case in spec]
            title = options.pop('title', '{path}')
            filenames.extend(save_cases(gui, output, cases, title=title, **options))
        elif 'tiles' in options:
            tiles = [{key: (_case(gui, value, names) if key in CASE_KEYWORDS else value)
                      for key, value in tile.items()} for tile in options.pop('tiles')]
            tile_width, tile_height = options.pop('tile_size', [800, 500])
            filenames.append(save_tiles(gui, output, tiles, ncols=options.pop('ncols', 2),
                                        width=tile_width, height=tile_height, **options))
        else:
            filenames.extend(save_views(gui, output, **options))
    for query in recipe.get('queries', []):
        output = os.path.join(output_dir, query['output'])
        out = run_query(gui, query, names, derived=recipe.get('cases', {}))
        with open(output, 'w', encoding='utf-8') as json_file:
            json.dump(out, json_file, indent=2, default=_json_default)
        filenames.append(output)
    if not quiet:
        for filename in filenames:
            print(f'wrote {filename}')
    return filenames


def recipe_files(recipe: str | os.PathLike, input_filename: Optional[str]=None,
                 results_filename: Optional[str]=None) -> list[str]:
    """
    The files a recipe reads (to watch): the recipe, the model, the results
    (results_b), and the custom results CSVs.

    Parameters
    ----------
    input_filename / results_filename : str; default=None -> the recipe's
        see ``run_recipe``
    """
    recipe_dict, dirname = read_recipe(recipe)
    if input_filename is None:
        input_filename = _resolve(dirname, recipe_dict.get('input'))
        if results_filename is None:
            results_filename = _resolve(dirname, recipe_dict.get('results'))
    filenames = [str(recipe), input_filename, results_filename,
                 _resolve(dirname, recipe_dict.get('results_b'))]
    filenames.extend(_resolve(dirname, custom['filename'])
                     for custom in recipe_dict.get('custom_results', []))
    return [filename for filename in filenames if filename is not None]


def _file_signature(filenames: list[str]) -> tuple[Optional[tuple[float, int]], ...]:
    """(mtime, size) of each file (None if it doesn't exist)"""
    signature = []
    for filename in filenames:
        try:
            stat = os.stat(filename)
        except FileNotFoundError:
            signature.append(None)
        else:
            signature.append((stat.st_mtime, stat.st_size))
    return tuple(signature)


def watch_files(filenames: list[str], func: Callable[[], Any],
                interval: float=2.0, max_runs: Optional[int]=None,
                sleep: Callable[[float], None]=time.sleep) -> int:
    """
    Runs func now and again every time one of the files changes (e.g.,
    remake the pictures when Nastran rewrites the op2).

    Parameters
    ----------
    filenames : list[str]
        the files to watch (missing files are watched for creation)
    func : callable
        the work (e.g., a ``run_recipe`` call); an exception is printed and
        the watch goes on, so a half-written op2 doesn't end it
    interval : float; default=2.0
        seconds between checks
    max_runs : int; default=None -> until Ctrl+C
        stop after this many runs (e.g., for tests)
    sleep : callable; default=time.sleep
        the wait function

    Returns
    -------
    nruns : int
        the number of times func ran

    Notes
    -----
    A file counts as changed once its (mtime, size) differs from the last
    run and then holds still for one interval, so func doesn't run while
    Nastran is still writing.
    """
    if interval <= 0.:
        raise ValueError(f'interval={interval} must be > 0')
    nruns = 0
    last = _file_signature(filenames)
    try:
        while True:
            try:
                func()
            except Exception as error:  # the watch keeps going on any failure (e.g., a partial op2)
                print(f'watch: run failed: {type(error).__name__}: {error}', file=sys.stderr)
            nruns += 1
            if max_runs is not None and nruns >= max_runs:
                return nruns
            print(f'watch: waiting for changes to {filenames} (Ctrl+C to stop)', file=sys.stderr)
            while True:
                sleep(interval)
                current = _file_signature(filenames)
                if current == last:
                    continue
                # wait for the writer to finish
                sleep(interval)
                if _file_signature(filenames) == current:
                    last = current
                    break
    except KeyboardInterrupt:
        return nruns
