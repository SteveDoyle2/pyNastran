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
        {"output": "vm.png", "icase": "vm_env", "groups": ["skin"], "show_min_max": true},
        {"output": "vm_gov.png", "icase": "vm_env:controlling"},
        {"output": "ply1.png", "icase": "Stress 11; Composite",
         "result_options": {"layers": [1, 2], "derivation": "Max"}},
        {"output": "modes.png", "cases": "Eigenvector", "title": "{legend}; {label}"},
        {"output": "tiles.png", "tiles": [{"icase": 5}, {"icase": 9}], "ncols": 2}
      ],
      "queries": [                     # numbers, written as JSON next to the images
        {"output": "probe.json", "probe": {"icase": "vm_env", "group": "hotspot"}},
        {"output": "stats.json", "stats": {"icase": "ms", "group": "skin",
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
    UNDEFORMED_ACTOR, create_headless_gui, load_model, load_results, load_custom_results,
    save_views, save_cases, save_tiles)
from pyNastran.gui.headless_cases import (
    ENVELOPE_MODES, find_case, find_cases, match_case, envelope_case,
    calculator_case, difference_case, probe_case, case_stats, envelope_summary,
    get_case_info, get_property_element_ids)
from pyNastran.gui.headless_view import get_camera
from pyNastran.gui.utils.colormaps import colormap_keys

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

# the top-level recipe keys
RECIPE_KEYS = ('input', 'results', 'results_b', 'format', 'custom_results', 'size',
               'output_dir', 'groups', 'cases', 'defaults', 'shots', 'queries')
# the keys of each top-level "groups" entry
GROUP_KEYS = ('element_ids', 'property_ids')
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
    'probe': ('icase', 'node_ids', 'element_ids', 'group', 'xyz', 'nnearest', 'transform'),
    'stats': ('icase', 'element_ids', 'property_ids', 'group', 'clip', 'percentiles', 'top', 'transform'),
    'envelope_summary': ('envelope', 'cases', 'mode', 'element_ids', 'group', 'by'),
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

    recipe_groups = recipe.get('groups', {})
    _check_groups(recipe_groups)
    group_names = set(recipe_groups)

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
        _check_shot_groups(shot, group_names, f'shot {ishot}')
    defaults = recipe.get('defaults', {})
    bad = sorted(set(defaults) - set(SAVE_VIEWS_KEYS))
    if bad:
        raise ValueError(f'defaults keys {bad} are not save_views keywords')
    _check_shot_groups(defaults, group_names, 'defaults')
    _check_queries(queries, recipe.get('cases', {}), group_names)
    return recipe, dirname


def _check_groups(groups: Any) -> None:
    """checks the recipe's top-level "groups" (see ``GROUP_KEYS``)"""
    if not isinstance(groups, dict):
        raise ValueError("the recipe's 'groups' must be a dict of {name: {element_ids / property_ids}}")
    for name, spec in groups.items():
        if not isinstance(spec, dict):
            raise ValueError(f'group {name!r} must be a dict of {GROUP_KEYS}')
        bad = sorted(set(spec) - set(GROUP_KEYS))
        if bad:
            raise ValueError(f'group {name!r} keys {bad} not in {GROUP_KEYS}')
        if not any(spec.get(key) is not None for key in GROUP_KEYS):
            raise ValueError(f'group {name!r} needs element_ids or property_ids')


def _check_shot_groups(options: dict[str, Any], group_names: set[str], where: str) -> None:
    """checks 'groups' (and explode.by) references in a shot or defaults"""
    if 'groups' in options and options['groups'] is not None:
        spec = options['groups']
        if isinstance(spec, str):
            if spec not in group_names:
                raise ValueError(f'{where}: group {spec!r} is not in the recipe\'s \'groups\'')
        elif isinstance(spec, list):
            for item in spec:
                if not isinstance(item, str) or item not in group_names:
                    raise ValueError(f'{where}: group {item!r} is not in the recipe\'s \'groups\'')
        elif not isinstance(spec, dict):
            raise ValueError(f"{where}: 'groups' must be a group name, list of names, or {{name: ids}}")
    explode = options.get('explode')
    if isinstance(explode, dict) and isinstance(explode.get('by'), list):
        for item in explode['by']:
            if not isinstance(item, str) or item not in group_names:
                raise ValueError(f'{where}: explode group {item!r} is not in the recipe\'s \'groups\'')


def _check_queries(queries: list[dict[str, Any]], derived: dict[str, dict[str, Any]],
                   group_names: Optional[set[str]]=None) -> None:
    """checks the recipe's "queries" (see ``QUERY_KEYS``)"""
    group_names = group_names or set()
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
        if options.get('group') is not None:
            group_name = options['group']
            if group_name not in group_names:
                raise ValueError(f"query {iquery} ({kind}): group {group_name!r} is not in the "
                                 "recipe's 'groups'")
            conflict = [key for key in ('element_ids', 'property_ids')
                        if options.get(key) is not None]
            if conflict:
                raise ValueError(f"query {iquery} ({kind}): use 'group' or {conflict}, not both")
        if kind in ('probe', 'stats') and 'icase' not in options:
            raise ValueError(f"query {iquery} ({kind}) needs an 'icase'")
        if kind == 'probe' and not any(key in options for key in
                                       ('node_ids', 'element_ids', 'group', 'xyz')):
            raise ValueError(f"query {iquery} (probe) needs node_ids, element_ids, group, or xyz")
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


def resolve_recipe_groups(gui: MainWindow,
                          recipe_groups: dict[str, dict[str, Any]]) -> dict[str, np.ndarray]:
    """
    Resolves the recipe's top-level "groups" into ``{name: element_ids}``.
    """
    resolved: dict[str, np.ndarray] = {}
    for name, spec in recipe_groups.items():
        parts = []
        if spec.get('element_ids') is not None:
            parts.append(_query_ids(spec['element_ids']))
        if spec.get('property_ids') is not None:
            pids = _query_ids(spec['property_ids'])
            parts.append(get_property_element_ids(gui, pids))
        if len(parts) == 1:
            resolved[name] = np.asarray(parts[0], dtype='int64')
        else:
            resolved[name] = np.unique(np.concatenate(parts)).astype('int64')
    return resolved


def _resolve_shot_groups(options: dict[str, Any], groups: dict[str, np.ndarray]) -> None:
    """replaces group names in a shot's 'groups' / 'explode.by' with {name: element_ids}"""
    if 'groups' in options and options['groups'] is not None:
        spec = options['groups']
        if isinstance(spec, str):
            options['groups'] = {spec: groups[spec]}
        elif isinstance(spec, list):
            options['groups'] = {name: groups[name] for name in spec}
        elif isinstance(spec, dict):
            options['groups'] = {name: _query_ids(ids) for name, ids in spec.items()}
    explode = options.get('explode')
    if isinstance(explode, dict) and isinstance(explode.get('by'), list):
        options['explode'] = {**explode, 'by': {name: groups[name] for name in explode['by']}}


def run_query(gui: MainWindow, query: dict[str, Any], names: dict[str, int],
              derived: Optional[dict[str, dict[str, Any]]]=None,
              groups: Optional[dict[str, np.ndarray]]=None) -> dict[str, Any]:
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
    groups : dict[name, ndarray]; default=None
        the resolved top-level "groups" (``resolve_recipe_groups``)

    Returns
    -------
    out : dict
        {'query': kind, ...}; probe/stats add 'icase' and 'case' (the
        results-sidebar path), then 'rows' (probe), 'stats', or 'rows'
        (envelope_summary), or 'cases' (list_cases: {icase: info})
    """
    kind = next(kind for kind in QUERY_KEYS if kind in query)
    options = query[kind]
    group_eids = (groups[options['group']]
                  if options.get('group') is not None and groups is not None else None)
    out: dict[str, Any] = {'query': kind}
    if kind in ('probe', 'stats'):
        icase = _case(gui, options['icase'], names)
        icase = find_case(gui, icase)
        info = get_case_info(gui)[icase]
        out['icase'] = icase
        out['case'] = info['path'] or info['title']
        eids = group_eids if group_eids is not None else _query_ids(options.get('element_ids'))
        if kind == 'probe':
            xyz = options.get('xyz')
            out['rows'] = probe_case(
                gui, icase, node_ids=_query_ids(options.get('node_ids')),
                element_ids=eids,
                xyz=None if xyz is None else np.atleast_2d(np.asarray(xyz, dtype='float64')),
                nnearest=options.get('nnearest', 1),
                transform=options.get('transform'))
        else:
            kwargs = {key: options[key] for key in ('top', 'transform') if key in options}
            if 'percentiles' in options:
                kwargs['percentiles'] = tuple(options['percentiles'])
            out['stats'] = case_stats(
                gui, icase, element_ids=eids,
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
        eids = group_eids if group_eids is not None else _query_ids(options.get('element_ids'))
        out['mode'] = mode
        out['rows'] = envelope_summary(
            gui, icases, mode=mode, element_ids=eids,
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
    groups = resolve_recipe_groups(gui, recipe.get('groups', {}))

    defaults = recipe.get('defaults', {})
    filenames: list[str] = []
    for shot in recipe.get('shots', []):
        options = {**defaults, **shot}
        output = os.path.join(output_dir, options.pop('output'))
        for key in CASE_KEYWORDS:
            if key in options:
                options[key] = _case(gui, options[key], names)
        _resolve_shot_groups(options, groups)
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
        out = run_query(gui, query, names, derived=recipe.get('cases', {}), groups=groups)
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


def _relpath(filename: str, base_dir: Optional[str], relative_paths: bool) -> str:
    """returns filename relative to base_dir when possible (for portable recipes)"""
    if not relative_paths or base_dir is None:
        return str(filename)
    try:
        return os.path.relpath(os.path.abspath(filename), base_dir)
    except ValueError:
        # Windows: paths on different drives
        return os.path.abspath(filename)


def _case_spec(gui: MainWindow, icase: int) -> int | str:
    """picks a portable case string (path or title) when unique, else the int icase"""
    info = get_case_info(gui).get(icase)
    if info is not None:
        for text in (info.get('path'), info.get('title')):
            if not text:
                continue
            try:
                if find_case(gui, text) == icase:
                    return text
            except ValueError:
                pass
    return int(icase)


def export_recipe(gui: MainWindow, json_filename: Optional[str | os.PathLike]=None,
                  output: str='view.png', relative_paths: bool=True) -> dict[str, Any]:
    """
    Captures the current GUI state (files, window size, camera, active
    result/legend settings, visible group, display options, and clipping)
    as a headless JSON recipe dict, and optionally writes it to disk.

    Parameters
    ----------
    gui : MainWindow
        a GUI with a loaded model
    json_filename : str / PathLike; default=None
        if provided, writes the recipe JSON to this file
    output : str; default='view.png'
        the shot's output image filename inside the recipe
    relative_paths : bool; default=True
        write input/results paths relative to json_filename's folder when possible

    Returns
    -------
    recipe : dict[str, Any]
        a validated recipe dict runnable with ``run_recipe``
    """
    base_dir = (os.path.dirname(os.path.abspath(json_filename))
                if json_filename is not None else None)
    recipe: dict[str, Any] = {}
    if getattr(gui, 'infile_name', None):
        recipe['input'] = _relpath(gui.infile_name, base_dir, relative_paths)
    if (getattr(gui, 'out_filename', None) and
            gui.out_filename != getattr(gui, 'infile_name', None)):
        recipe['results'] = _relpath(gui.out_filename, base_dir, relative_paths)
    if getattr(gui, 'format', None):
        recipe['format'] = str(gui.format)

    width, height = gui.render_window.GetSize()
    if width > 0 and height > 0:
        recipe['size'] = [int(width), int(height)]

    shot: dict[str, Any] = {
        'output': str(output),
        'camera': get_camera(gui),
    }

    icase_fringe = getattr(gui, 'icase_fringe', None)
    if icase_fringe is not None and icase_fringe in gui.result_cases:
        shot['icase'] = _case_spec(gui, icase_fringe)
        obj, (i, resname) = gui.result_cases[icase_fringe]
        min_val, max_val = obj.get_min_max(i, resname)
        if min_val is not None and np.isfinite(min_val):
            shot['min_value'] = float(min_val)
        if max_val is not None and np.isfinite(max_val):
            shot['max_value'] = float(max_val)
        data_format = obj.get_data_format(i, resname)
        if data_format:
            shot['data_format'] = str(data_format)
        nlabels, labelsize, ncolors, colormap = obj.get_nlabels_labelsize_ncolors_colormap(i, resname)
        if nlabels is not None and int(nlabels) >= 1:
            shot['nlabels'] = int(nlabels)
        if labelsize is not None and int(labelsize) >= 1:
            shot['labelsize'] = int(labelsize)
        if ncolors is not None and int(ncolors) >= 1:
            shot['ncolors'] = int(ncolors)
        if colormap in colormap_keys:
            shot['colormap'] = str(colormap)
        has_coord, transforms = obj.has_coord_transform(i, resname)
        active_transform = getattr(obj, 'transform', None)
        if has_coord and transforms and active_transform in transforms and active_transform != transforms[0]:
            shot['result_options'] = {'transform': str(active_transform)}
    else:
        icase_fringe = None
        shot['icase'] = None

    icase_disp = getattr(gui, 'icase_disp', None)
    if icase_disp is not None and icase_disp in gui.result_cases:
        if icase_disp != icase_fringe:
            shot['icase_disp'] = _case_spec(gui, icase_disp)
        objd, (id_, rname) = gui.result_cases[icase_disp]
        scale = objd.get_scale(id_, rname)
        if scale is not None and np.isfinite(scale):
            shot['deflection_scale'] = float(scale)

    icase_vector = getattr(gui, 'icase_vector', None)
    if icase_vector is not None and icase_vector in gui.result_cases:
        shot['icase_vector'] = _case_spec(gui, icase_vector)
        objv, (iv, vname) = gui.result_cases[icase_vector]
        vscale = objv.get_scale(iv, vname)
        if vscale is not None and np.isfinite(vscale) and float(vscale) > 0.:
            shot['arrow_scale'] = float(vscale)

    settings = gui.settings
    shot['background'] = [float(c) for c in settings.background_color]
    shot['edges'] = bool(settings.is_edges_visible)
    shot['lighting'] = str(settings.lighting)
    shot['parallel_projection'] = bool(gui.rend.GetActiveCamera().GetParallelProjection())
    if icase_fringe is not None:
        shot['legend_horizontal'] = bool(settings.is_horizontal_scalar_bar)
        shot['legend_reverse'] = not bool(gui.legend_obj.is_low_to_high)
        shot['discrete_colors'] = bool(settings.is_discrete_colors)
        if settings.use_above_range_color:
            shot['above_color'] = [float(c) for c in settings.above_range_color]
        if settings.use_below_range_color:
            shot['below_color'] = [float(c) for c in settings.below_range_color]

    if (UNDEFORMED_ACTOR in gui.geometry_actors and
            gui.geometry_actors[UNDEFORMED_ACTOR].GetVisibility()):
        shot['undeformed'] = True

    group_active = getattr(gui, 'group_active', 'main')
    if group_active != 'main' and group_active in getattr(gui, 'groups', {}):
        group_eids = np.asarray(gui.groups[group_active].element_ids, dtype='int64')
        all_eids = getattr(gui, 'element_ids', None)
        if len(group_eids) > 0 and (all_eids is None or len(group_eids) < len(all_eids)):
            recipe['groups'] = {group_active: {'element_ids': group_eids.tolist()}}
            shot['groups'] = [group_active]

    clipping_obj = getattr(gui, 'clipping_obj', None)
    if clipping_obj is not None and clipping_obj.enabled:
        if clipping_obj.clips:
            shot['clip'] = list(clipping_obj.clips)
        if clipping_obj.box is not None:
            shot['clip_box'] = [float(v) for v in clipping_obj.box]
        if clipping_obj.box_axes is not None:
            shot['clip_box_axes'] = np.asarray(clipping_obj.box_axes, dtype='float64').tolist()
        if clipping_obj.box_origin is not None:
            shot['clip_box_origin'] = [float(v) for v in clipping_obj.box_origin]
        shot['clip_mode'] = str(clipping_obj.mode)
        shot['show_clip_outlines'] = bool(clipping_obj.show_outlines)

    recipe['shots'] = [shot]
    read_recipe(recipe)
    if json_filename is not None:
        out_dir = os.path.dirname(os.path.abspath(json_filename))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        with open(json_filename, 'w', encoding='utf-8') as json_file:
            json.dump(recipe, json_file, indent=2, default=_json_default)
            json_file.write('\n')
    return recipe
