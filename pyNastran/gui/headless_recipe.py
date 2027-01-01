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
from pyNastran.gui.gui_objects.settings import NAN_COLOR, NAN_OPACITY
from pyNastran.gui.headless import (
    DISALLOWED_SPLIT_PANE_KEYS, IMAGE_WRITERS, UNDEFORMED_ACTOR,
    _normalize_split_panes, case_title, create_headless_gui, load_model,
    load_results, load_custom_results, save_views, save_cases, save_tiles,
    save_split_view, validate_save_views_args)
from pyNastran.gui.headless_animation import ANIMATION_EXTENSIONS
from pyNastran.gui.headless_cases import (
    CONTROLLING_BY, ENVELOPE_MODES, HOTSPOT_CLUSTER_MODES, HOTSPOT_MODES,
    controlling_labels, find_case, find_cases, find_hotspots,
    match_case, envelope_case, calculator_case, difference_case, probe_case,
    case_stats, envelope_summary, get_case_info, get_property_element_ids,
    result_options)
from pyNastran.gui.headless_section_cut import (
    section_cut_loads, section_cut_result, validate_section_cut_options)
from pyNastran.gui.headless_view import get_camera
from pyNastran.gui.menus.clipping.clip_utils import parse_clip
from pyNastran.gui.utils.colormaps import colormap_keys
from pyNastran.gui.utils.group_utils import (
    GROUP_KEYS, validate_group_spec, resolve_group_specs)
from pyNastran.gui.utils.path_probe import PATH_MODES, probe_path

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

# the top-level recipe keys
RECIPE_KEYS = ('input', 'results', 'results_b', 'format', 'custom_results', 'size',
               'output_dir', 'groups', 'cases', 'defaults', 'shots', 'queries')
# the save_views keywords a shot may use
SAVE_VIEWS_KEYS = tuple(name for name in inspect.signature(save_views).parameters
                        if name not in {'gui', 'png_filename'})
# the shot keys that aren't save_views keywords
SHOT_KEYS = ('output', 'cases', 'tiles', 'ncols', 'tile_size', 'split_view')
# keys inside a shot's 'split_view' dict
SPLIT_VIEW_KEYS = ('layout', 'panes', 'sync_cameras', 'pane_size', 'padding')
# save_views keywords disallowed in save_tiles
DISALLOWED_TILE_KEYS = (
    'png_filename', 'width', 'height', 'animation',
    'groups', 'groups_by_property', 'group_property_ids',
)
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
    'section_cut_loads': (
        'icase', 'p1', 'p2', 'p3', 'zaxis', 'method',
        'cid_p1', 'cid_p2', 'cid_p3', 'cid_zaxis',
        'nplanes', 'stations', 'station_location', 'element_ids', 'group',
        'itime', 'nodes_tol',
        'length_scale', 'length_unit', 'force_scale', 'force_unit',
        'moment_scale', 'moment_unit', 'csv_filename', 'plot_filename',
    ),
    'section_cut_result': (
        'icase', 'p1', 'p2', 'zaxis', 'method',
        'cid_p1', 'cid_p2', 'cid_zaxis',
        'cut_type', 'ytol', 'plane_atol', 'csv_filename', 'plot_filename',
    ),
    'path_probe': (
        'icase', 'start', 'end', 'mode', 'projection_dir', 'npoints',
        'start_is_node', 'end_is_node', 'csv_filename', 'plot_filename',
    ),
    'hotspots': (
        'icase', 'n_hotspots', 'mode', 'cluster_by', 'radius', 'radius_fraction',
        'threshold', 'threshold_fraction', 'element_ids', 'property_ids', 'group',
        'clip', 'max_member_ids',
    ),
}


def _check_positive_int_pair(value: Any, name: str) -> None:
    """checks that ``value`` is a 2-tuple/list of positive ints"""
    if (not isinstance(value, (list, tuple)) or len(value) != 2 or
            any(isinstance(v, bool) or not isinstance(v, int) or v < 1 for v in value)):
        raise ValueError(f'{name}={value!r} must be a 2-element list of positive ints')


def _check_query_ids(ids: Any, where: str, key: str) -> None:
    """statically checks a query ID list or Patran syntax string"""
    if ids is None:
        return
    if isinstance(ids, str):
        if not ids.replace(',', ' ').strip():
            raise ValueError(f'{where}: {key} must not be empty')
    elif not isinstance(ids, (list, tuple, np.ndarray)):
        raise ValueError(f'{where}: {key}={ids!r} must be a list of ints or Patran syntax string')
    try:
        _query_ids(ids)
    except Exception as exc:
        raise ValueError(f'{where}: invalid {key}={ids!r}: {exc}') from exc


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
    if recipe.get('size') is not None:
        _check_positive_int_pair(recipe['size'], 'size')
    if recipe.get('custom_results') is not None:
        custom_results = recipe['custom_results']
        if not isinstance(custom_results, list):
            raise ValueError("the recipe's 'custom_results' must be a list of dicts")
        for icustom, custom in enumerate(custom_results):
            if not isinstance(custom, dict):
                raise ValueError(f'custom_results[{icustom}] must be a dict')
            bad = sorted(set(custom) - {'filename', 'location'})
            if bad:
                raise ValueError(
                    f"custom_results[{icustom}] keys {bad} not in ('filename', 'location')")
            if not isinstance(custom.get('filename'), str) or not custom['filename'].strip():
                raise ValueError(f"custom_results[{icustom}] needs a non-empty 'filename'")
            loc = custom.get('location', 'centroid')
            if loc not in {'node', 'centroid'}:
                raise ValueError(
                    f"custom_results[{icustom}]: location={loc!r}; use 'node' or 'centroid'")

    shots = recipe.get('shots', [])
    queries = recipe.get('queries', [])
    if not isinstance(shots, list) or not isinstance(queries, list):
        raise ValueError("the recipe's 'shots' and 'queries' must be lists")
    if not shots and not queries:
        raise ValueError("the recipe needs a 'shots' or 'queries' list")

    recipe_groups = recipe.get('groups', {})
    _check_groups(recipe_groups)
    group_names = set(recipe_groups)

    recipe_cases = recipe.get('cases', {})
    if not isinstance(recipe_cases, dict):
        raise ValueError("the recipe's 'cases' must be a dict")
    for name, derived in recipe_cases.items():
        if not isinstance(derived, dict):
            raise ValueError(f'case {name!r} must be a dict')
        kinds = [kind for kind in DERIVED_KEYS if kind in derived]
        if len(kinds) != 1:
            raise ValueError(f'case {name!r} needs one of {list(DERIVED_KEYS)}; got {sorted(derived)}')
        kind = kinds[0]
        bad = sorted(set(derived) - set(DERIVED_KEYS[kind]))
        if bad:
            raise ValueError(f'case {name!r} ({kind}) keys {bad} not in {DERIVED_KEYS[kind]}')
        if kind == 'envelope':
            if derived['envelope'] not in ENVELOPE_MODES:
                raise ValueError(f"case {name!r}: envelope={derived['envelope']!r} "
                                 f'not in {ENVELOPE_MODES}')
            if 'cases' not in derived:
                raise ValueError(f"case {name!r}: an envelope needs 'cases'")
            ctrl_by = derived.get('controlling_by', 'auto')
            if ctrl_by not in CONTROLLING_BY:
                raise ValueError(
                    f"case {name!r}: controlling_by={ctrl_by!r} not in {CONTROLLING_BY}")
        elif kind == 'calc':
            if 'variables' in derived and not isinstance(derived['variables'], dict):
                raise ValueError(f"case {name!r}: 'variables' must be a dict")
            loc = derived.get('location')
            if loc not in {None, 'node', 'centroid'}:
                raise ValueError(
                    f"case {name!r}: location={loc!r}; use 'node' or 'centroid'")
        if ':' in name:
            raise ValueError(f"case name {name!r} may not have a ':'")

    defaults = recipe.get('defaults', {})
    if not isinstance(defaults, dict):
        raise ValueError("the recipe's 'defaults' must be a dict")
    bad = sorted(set(defaults) - set(SAVE_VIEWS_KEYS))
    if bad:
        raise ValueError(f'defaults keys {bad} are not save_views keywords')
    _check_shot_groups(defaults, group_names, 'defaults')

    allowed = set(SAVE_VIEWS_KEYS) | set(SHOT_KEYS)
    for ishot, shot in enumerate(shots):
        if not isinstance(shot, dict):
            raise ValueError(f'shot {ishot} must be a dict')
        bad = sorted(set(shot) - allowed)
        if bad:
            raise ValueError(f'shot {ishot} keys {bad} are not save_views keywords or {SHOT_KEYS}')
        if 'output' not in shot or not isinstance(shot['output'], str) or not shot['output'].strip():
            raise ValueError(f"shot {ishot} needs an 'output' image")
        where = f"shot {ishot} ({shot['output']!r})"
        if sum(key in shot for key in ('cases', 'tiles', 'split_view')) > 1:
            raise ValueError(f"{where}: use at most one of 'cases', 'tiles', or 'split_view'")
        if 'cases' in shot and 'icase' in shot:
            raise ValueError(f"{where}: use 'cases' or 'icase', not both")
        if 'cases' in shot and 'icase' in defaults:
            raise ValueError(f"{where}: 'cases' cannot be used with 'icase' in defaults")
        if 'tiles' not in shot and ('ncols' in shot or 'tile_size' in shot):
            raise ValueError(f"{where}: 'ncols'/'tile_size' require 'tiles'")
        _check_shot_groups(shot, group_names, where)
        if 'tiles' in shot:
            _check_tiles_shot(shot, defaults, group_names, where)
        if 'split_view' in shot:
            _check_split_view_shot(shot, defaults, group_names, where)

    _check_queries(queries, recipe_cases, group_names)
    return recipe, dirname


def _check_tiles_shot(shot: dict[str, Any], defaults: dict[str, Any],
                      group_names: set[str], where: str) -> None:
    """statically checks a 'tiles' shot and its tiles"""
    tiles = shot['tiles']
    if not isinstance(tiles, list) or not tiles:
        raise ValueError(f"{where}: 'tiles' must be a non-empty list of dicts")
    ncols = shot.get('ncols', 2)
    if isinstance(ncols, bool) or not isinstance(ncols, int) or ncols < 1:
        raise ValueError(f'{where}: ncols={ncols!r} must be an int >= 1')
    if 'tile_size' in shot and shot['tile_size'] is not None:
        _check_positive_int_pair(shot['tile_size'], f'{where}: tile_size')
    ext = os.path.splitext(shot['output'])[1].lower()
    if ext not in IMAGE_WRITERS:
        raise ValueError(f"{where}: output={shot['output']!r}; use {list(IMAGE_WRITERS)}")
    shared = {**defaults, **{k: v for k, v in shot.items() if k not in SHOT_KEYS}}
    for key in DISALLOWED_TILE_KEYS:
        if key in shared:
            raise ValueError(f'{where}: {key!r} is not allowed in tiles (one image per tile)')
    for itile, tile in enumerate(tiles):
        tile_where = f'{where} tile {itile}'
        if not isinstance(tile, dict):
            raise ValueError(f'{tile_where} must be a dict')
        bad = sorted(set(tile) - set(SAVE_VIEWS_KEYS))
        if bad:
            raise ValueError(f'{tile_where} keys {bad} are not save_views keywords')
        for key in DISALLOWED_TILE_KEYS:
            if key in tile:
                raise ValueError(f'{tile_where}: {key!r} is not allowed in tiles (one image per tile)')
        merged = {**shared, **tile}
        views = merged.get('views')
        if views is not None and len(views) != 1:
            raise ValueError(f'{tile_where} has views={views}; a tile is one view')
        _check_shot_groups(tile, group_names, tile_where)


def _check_split_view_shot(shot: dict[str, Any], defaults: dict[str, Any],
                           group_names: set[str], where: str) -> None:
    """statically checks a 'split_view' shot and its panes"""
    sv = shot['split_view']
    if not isinstance(sv, dict):
        raise ValueError(f"{where}: 'split_view' must be a dict of {SPLIT_VIEW_KEYS}")
    bad = sorted(set(sv) - set(SPLIT_VIEW_KEYS))
    if bad:
        raise ValueError(f"{where}: split_view keys {bad} not in {SPLIT_VIEW_KEYS}")
    if 'panes' not in sv:
        raise ValueError(f"{where}: split_view requires 'panes'")
    layout = sv.get('layout', '2v')
    _mode, pane_map = _normalize_split_panes(layout, sv['panes'])
    if 'sync_cameras' in sv and not isinstance(sv['sync_cameras'], bool):
        raise ValueError(f"{where}: split_view sync_cameras={sv['sync_cameras']!r} must be a bool")
    if 'pane_size' in sv and sv['pane_size'] is not None:
        _check_positive_int_pair(sv['pane_size'], f'{where}: split_view.pane_size')
    if 'padding' in sv and sv['padding'] is not None:
        pad = sv['padding']
        if isinstance(pad, bool) or not isinstance(pad, int) or pad < 0:
            raise ValueError(f'{where}: split_view padding={pad!r} must be an int >= 0')

    shared = {**defaults, **{k: v for k, v in shot.items() if k not in SHOT_KEYS}}
    for key in DISALLOWED_SPLIT_PANE_KEYS:
        if key in shared:
            raise ValueError(
                f'{where}: {key!r} is not allowed in split_view (one view per pane)')
    is_animated = (
        shared.get('animation') is not None or
        any(pane.get('animation') is not None for pane in pane_map.values())
    )
    ext = os.path.splitext(shot['output'])[1].lower()
    if is_animated:
        if ext not in ANIMATION_EXTENSIONS:
            raise ValueError(
                f"{where}: output={shot['output']!r}; animated split_view requires "
                f'{list(ANIMATION_EXTENSIONS)}')
    elif ext not in IMAGE_WRITERS:
        raise ValueError(f"{where}: output={shot['output']!r}; use {list(IMAGE_WRITERS)}")

    for vid, pane in pane_map.items():
        pane_where = f'{where} pane {vid}'
        bad_pane = sorted(set(pane) - set(SAVE_VIEWS_KEYS))
        if bad_pane:
            raise ValueError(f'{pane_where} keys {bad_pane} are not save_views keywords')
        for key in DISALLOWED_SPLIT_PANE_KEYS:
            if key in pane:
                raise ValueError(
                    f'{pane_where}: {key!r} is not allowed in split_view (one view per pane)')
        merged = {**shared, **pane}
        views = merged.get('views')
        if views is not None and len(views) != 1:
            raise ValueError(f'{pane_where} has views={views}; a pane is one view')
        _check_shot_groups(pane, group_names, pane_where)


def _check_groups(groups: Any) -> None:
    """checks the recipe's top-level "groups" (see ``GROUP_KEYS``)"""
    if not isinstance(groups, dict):
        raise ValueError(f"the recipe's 'groups' must be a dict of {{name: spec}} using {GROUP_KEYS}")
    group_names = set(groups)
    for name, spec in groups.items():
        validate_group_spec(spec, group_names=group_names, where=f'groups[{name!r}]')


def _check_shot_groups(options: dict[str, Any], group_names: set[str], where: str) -> None:
    """checks 'groups', 'explode.by', and 'animation.by' references in a shot or defaults"""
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
    animation = options.get('animation')
    if isinstance(animation, dict) and isinstance(animation.get('by'), list):
        for item in animation['by']:
            if not isinstance(item, str) or item not in group_names:
                raise ValueError(
                    f"{where}: animation explode group {item!r} is not in the recipe's 'groups'")


def _check_queries(queries: list[dict[str, Any]], derived: dict[str, dict[str, Any]],
                   group_names: Optional[set[str]]=None) -> None:
    """checks the recipe's "queries" (see ``QUERY_KEYS``)"""
    group_names = group_names or set()
    for iquery, query in enumerate(queries):
        if not isinstance(query, dict) or 'output' not in query:
            raise ValueError(f"query {iquery} needs an 'output' .json file")
        where = f"query {iquery} ({query['output']!r})"
        kinds = [kind for kind in QUERY_KEYS if kind in query]
        bad = sorted(set(query) - set(QUERY_KEYS) - {'output'})
        if len(kinds) != 1 or bad:
            raise ValueError(f'{where} needs one of {list(QUERY_KEYS)} '
                             f"(and 'output'); got {sorted(query)}")
        kind = kinds[0]
        options = query[kind]
        if not isinstance(options, dict):
            raise ValueError(f'{where}: {kind} must be a dict of {QUERY_KEYS[kind]}')
        bad = sorted(set(options) - set(QUERY_KEYS[kind]))
        if bad:
            raise ValueError(f'{where} ({kind}) keys {bad} not in {QUERY_KEYS[kind]}')
        if options.get('group') is not None:
            group_name = options['group']
            if group_name not in group_names:
                raise ValueError(f"{where} ({kind}): group {group_name!r} is not in the "
                                 "recipe's 'groups'")
            conflict = [key for key in ('element_ids', 'property_ids')
                        if options.get(key) is not None]
            if conflict:
                raise ValueError(f"{where} ({kind}): use 'group' or {conflict}, not both")
        if kind in ('probe', 'stats') and 'icase' not in options:
            raise ValueError(f"{where} ({kind}) needs an 'icase'")
        if kind == 'probe':
            if not any(key in options for key in ('node_ids', 'element_ids', 'group', 'xyz')):
                raise ValueError(f'{where} (probe) needs node_ids, element_ids, group, or xyz')
            _check_query_ids(options.get('node_ids'), f'{where} (probe)', 'node_ids')
            _check_query_ids(options.get('element_ids'), f'{where} (probe)', 'element_ids')
            if options.get('xyz') is not None:
                try:
                    xyz_arr = np.atleast_2d(np.asarray(options['xyz'], dtype='float64'))
                except (TypeError, ValueError) as exc:
                    raise ValueError(f'{where} (probe): invalid xyz={options["xyz"]!r}') from exc
                if xyz_arr.ndim != 2 or xyz_arr.shape[1] != 3 or not np.all(np.isfinite(xyz_arr)):
                    raise ValueError(
                        f'{where} (probe): xyz must be finite (npoints, 3); shape={xyz_arr.shape}')
            if 'nnearest' in options:
                nnearest = options['nnearest']
                if isinstance(nnearest, bool) or not isinstance(nnearest, int) or nnearest < 1:
                    raise ValueError(f'{where} (probe): nnearest={nnearest!r} must be an int >= 1')
        elif kind == 'stats':
            _check_query_ids(options.get('element_ids'), f'{where} (stats)', 'element_ids')
            _check_query_ids(options.get('property_ids'), f'{where} (stats)', 'property_ids')
            if options.get('clip') is not None:
                clips = options['clip']
                if not isinstance(clips, (list, tuple)):
                    raise ValueError(f'{where} (stats): clip must be a list of clip strings')
                for clipi in clips:
                    parse_clip(clipi)
            if 'top' in options:
                top = options['top']
                if isinstance(top, bool) or not isinstance(top, int) or top < 1:
                    raise ValueError(f'{where} (stats): top={top!r} must be an int >= 1')
        elif kind == 'envelope_summary':
            if ('envelope' in options) == ('cases' in options):
                raise ValueError(f"{where} (envelope_summary) needs 'envelope' "
                                 "(a name from 'cases') or 'cases', not both")
            name = options.get('envelope')
            if name is not None and 'envelope' not in derived.get(name, {}):
                raise ValueError(f'{where}: {name!r} is not an envelope in the '
                                 "recipe's 'cases'")
            if options.get('mode', 'absmax') not in ENVELOPE_MODES:
                raise ValueError(f"{where}: mode={options['mode']!r} not in "
                                 f'{ENVELOPE_MODES}')
            if options.get('by', 'auto') not in CONTROLLING_BY:
                raise ValueError(
                    f"{where}: by={options['by']!r} not in {CONTROLLING_BY}")
            _check_query_ids(options.get('element_ids'), f'{where} (envelope_summary)', 'element_ids')
        elif kind == 'section_cut_loads':
            if 'p1' not in options or 'p2' not in options:
                raise ValueError(f"{where} (section_cut_loads) requires 'p1' and 'p2'")
            _check_query_ids(options.get('element_ids'), f'{where} (section_cut_loads)', 'element_ids')
            vkeys = (
                'p1', 'p2', 'p3', 'zaxis', 'method',
                'cid_p1', 'cid_p2', 'cid_p3', 'cid_zaxis',
                'nplanes', 'stations', 'station_location',
                'itime', 'nodes_tol', 'length_scale', 'force_scale', 'moment_scale',
            )
            validate_section_cut_options(
                where=f'{where} (section_cut_loads)',
                **{k: options[k] for k in vkeys if k in options},
            )
        elif kind == 'section_cut_result':
            if 'icase' not in options:
                raise ValueError(f"{where} (section_cut_result) needs an 'icase'")
            if 'p1' not in options or 'p2' not in options:
                raise ValueError(f"{where} (section_cut_result) requires 'p1' and 'p2'")
            vkeys = (
                'p1', 'p2', 'zaxis', 'method',
                'cid_p1', 'cid_p2', 'cid_zaxis',
                'cut_type', 'ytol', 'plane_atol',
            )
            validate_section_cut_options(
                where=f'{where} (section_cut_result)',
                **{k: options[k] for k in vkeys if k in options},
            )
        elif kind == 'path_probe':
            if options.get('start') is None or options.get('end') is None:
                raise ValueError(f"{where} (path_probe) requires 'start' and 'end'")
            mode = options.get('mode', '3d_geodesic')
            if not isinstance(mode, str) or mode.strip().lower() not in PATH_MODES:
                raise ValueError(f'{where} (path_probe): mode={mode!r} not in {PATH_MODES}')
            if 'npoints' in options:
                npoints = options['npoints']
                if isinstance(npoints, bool) or not isinstance(npoints, int) or npoints < 2:
                    raise ValueError(
                        f'{where} (path_probe): npoints={npoints!r} must be an int >= 2')
        elif kind == 'hotspots':
            if 'icase' not in options:
                raise ValueError(f"{where} (hotspots) requires 'icase'")
            mode = options.get('mode', 'abs')
            if mode not in HOTSPOT_MODES:
                raise ValueError(f'{where} (hotspots): mode={mode!r} not in {HOTSPOT_MODES}')
            cluster_by = options.get('cluster_by', 'radius')
            if cluster_by not in HOTSPOT_CLUSTER_MODES:
                raise ValueError(
                    f'{where} (hotspots): cluster_by={cluster_by!r} not in {HOTSPOT_CLUSTER_MODES}')
            if 'n_hotspots' in options:
                nh = options['n_hotspots']
                if isinstance(nh, bool) or not isinstance(nh, int) or nh < 1:
                    raise ValueError(
                        f'{where} (hotspots): n_hotspots={nh!r} must be an int >= 1')
            for clipi in options.get('clip') or []:
                parse_clip(clipi)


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
    return resolve_group_specs(gui, recipe_groups)


def _resolve_shot_groups(options: dict[str, Any], groups: dict[str, np.ndarray]) -> None:
    """replaces group names in a shot's 'groups' / 'explode.by' / 'animation.by' with {name: element_ids}"""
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
    animation = options.get('animation')
    if isinstance(animation, dict) and isinstance(animation.get('by'), list):
        options['animation'] = {**animation, 'by': {name: groups[name] for name in animation['by']}}


def _resolve_animation_cases(gui: MainWindow, options: dict[str, Any],
                             names: dict[str, int]) -> None:
    """resolves derived case names in animation['icase_disp_end' / 'icase_fringe_end']"""
    animation = options.get('animation')
    if not isinstance(animation, dict):
        return
    updated = None
    for key in ('icase_disp_end', 'icase_fringe_end'):
        if key in animation and animation[key] is not None:
            if updated is None:
                updated = dict(animation)
            updated[key] = _case(gui, animation[key], names)
    if updated is not None:
        options['animation'] = updated


def run_query(gui: MainWindow, query: dict[str, Any], names: dict[str, int],
              derived: Optional[dict[str, dict[str, Any]]]=None,
              groups: Optional[dict[str, np.ndarray]]=None,
              output_dir: Optional[str]=None) -> dict[str, Any]:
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
    elif kind == 'section_cut_loads':
        kwargs = dict(options)
        kwargs.pop('group', None)
        if kwargs.get('icase') is not None:
            kwargs['icase'] = _case(gui, kwargs['icase'], names)
        eids = group_eids if group_eids is not None else _query_ids(options.get('element_ids'))
        if eids is not None:
            kwargs['element_ids'] = eids
        else:
            kwargs.pop('element_ids', None)
        for fkey in ('csv_filename', 'plot_filename'):
            if kwargs.get(fkey) is not None and output_dir is not None:
                kwargs[fkey] = _resolve(output_dir, kwargs[fkey])
        out.update(section_cut_loads(gui, **kwargs))
    elif kind == 'section_cut_result':
        kwargs = dict(options)
        kwargs['icase'] = _case(gui, kwargs['icase'], names)
        for fkey in ('csv_filename', 'plot_filename'):
            if kwargs.get(fkey) is not None and output_dir is not None:
                kwargs[fkey] = _resolve(output_dir, kwargs[fkey])
        out.update(section_cut_result(gui, **kwargs))
    elif kind == 'path_probe':
        kwargs = dict(options)
        if kwargs.get('icase') is not None:
            kwargs['icase'] = _case(gui, kwargs['icase'], names)
        for fkey in ('csv_filename', 'plot_filename'):
            if kwargs.get(fkey) is not None and output_dir is not None:
                kwargs[fkey] = _resolve(output_dir, kwargs[fkey])
        out.update(probe_path(gui, **kwargs))
    elif kind == 'hotspots':
        icase = find_case(gui, _case(gui, options['icase'], names))
        eids = group_eids if group_eids is not None else _query_ids(options.get('element_ids'))
        pids = _query_ids(options.get('property_ids'))
        hs_kwargs = {
            k: options[k] for k in (
                'n_hotspots', 'mode', 'cluster_by', 'radius', 'radius_fraction',
                'threshold', 'threshold_fraction', 'max_member_ids')
            if k in options
        }
        out.update(find_hotspots(
            gui, icase,
            element_ids=eids,
            property_ids=None if pids is None else pids.tolist(),
            clips=options.get('clip'),
            **hs_kwargs,
        ))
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


def validate_recipe_execution(
    gui: MainWindow,
    recipe: dict[str, Any],
    dirname: str,
    output_dir: str,
    names: dict[str, int],
    groups: dict[str, np.ndarray],
    envelopes: Optional[dict[str, dict[str, Any]]]=None,
) -> None:
    """
    Validates every shot (normal, ``cases``, ``tiles``) and every query against
    the loaded model/results BEFORE rendering any image or writing any file.
    """
    defaults = recipe.get('defaults', {})
    derived = recipe.get('cases', {}) if envelopes is None else envelopes

    for ishot, shot in enumerate(recipe.get('shots', [])):
        where = f"shot {ishot} ({shot['output']!r})"
        try:
            options = {**defaults, **shot}
            output = os.path.join(output_dir, options.pop('output'))
            for key in CASE_KEYWORDS:
                if key in options:
                    options[key] = _case(gui, options[key], names)
            _resolve_shot_groups(options, groups)
            _resolve_animation_cases(gui, options, names)
            if 'cases' in options:
                spec = options.pop('cases')
                cases = (spec if isinstance(spec, str) else
                         [_case(gui, case, names) for case in spec])
                icases = find_cases(gui, cases)
                title = options.pop('title', '{path}')
                if title is not None:
                    case_title(gui, icases[0], title)
                base, ext = os.path.splitext(output)
                for icase in icases:
                    titlei = None if title is None else case_title(gui, icase, title)
                    validate_save_views_args(
                        gui, f'{base}_case{icase}{ext}', icase=icase, title=titlei, **options)
            elif 'tiles' in options:
                tiles = options.pop('tiles')
                tile_width, tile_height = options.pop('tile_size', [800, 500])
                ncols = options.pop('ncols', 2)
                if ncols < 1:
                    raise ValueError(f'ncols={ncols} must be >= 1')
                ext = os.path.splitext(output)[1].lower()
                if ext not in IMAGE_WRITERS:
                    raise ValueError(f'png_filename={output!r}; use {list(IMAGE_WRITERS)}')
                for key in DISALLOWED_TILE_KEYS:
                    if key in options or any(key in tile for tile in tiles):
                        raise ValueError(f'{key!r} is not allowed in save_tiles (one image per tile)')
                for itile, tile in enumerate(tiles):
                    tile_where = f'{where} tile {itile}'
                    try:
                        tile_opts = {**options, **tile}
                        for key in CASE_KEYWORDS:
                            if key in tile_opts:
                                tile_opts[key] = _case(gui, tile_opts[key], names)
                        _resolve_shot_groups(tile_opts, groups)
                        _resolve_animation_cases(gui, tile_opts, names)
                        views = tile_opts.get('views')
                        if views is not None and len(views) != 1:
                            raise ValueError(f'views={views}; a tile is one view')
                        validate_save_views_args(
                            gui, f'tile_{itile}.png',
                            width=tile_width, height=tile_height, **tile_opts)
                    except ValueError as exc:
                        raise ValueError(f'{tile_where}: {exc}') from exc
            elif 'split_view' in options:
                sv = options.pop('split_view')
                mode, pane_map = _normalize_split_panes(sv.get('layout', '2v'), sv['panes'])
                pane_width, pane_height = sv.get('pane_size') or [800, 500]
                top_anim = options.get('animation')
                is_animated = (
                    top_anim is not None or
                    any(pane.get('animation') is not None for pane in pane_map.values())
                )
                ext = os.path.splitext(output)[1].lower()
                if is_animated:
                    if ext not in ANIMATION_EXTENSIONS:
                        raise ValueError(
                            f'png_filename={output!r}; animated split_view requires '
                            f'{list(ANIMATION_EXTENSIONS)}')
                elif ext not in IMAGE_WRITERS:
                    raise ValueError(f'png_filename={output!r}; use {list(IMAGE_WRITERS)}')
                for key in DISALLOWED_SPLIT_PANE_KEYS:
                    if key in options or any(key in pane for pane in pane_map.values()):
                        raise ValueError(
                            f'{key!r} is not allowed in save_split_view (one view per pane)')
                for vid, pane in pane_map.items():
                    pane_where = f'{where} pane {vid}'
                    try:
                        pane_opts = {**options, **pane}
                        if is_animated:
                            pane_anim = {**(top_anim or {}), **(pane.get('animation') or {})}
                            pane_opts['animation'] = pane_anim
                        for key in CASE_KEYWORDS:
                            if key in pane_opts:
                                pane_opts[key] = _case(gui, pane_opts[key], names)
                        _resolve_shot_groups(pane_opts, groups)
                        _resolve_animation_cases(gui, pane_opts, names)
                        views = pane_opts.get('views')
                        if views is not None and len(views) != 1:
                            raise ValueError(f'views={views}; a pane is one view')
                        dummy_out = f'pane_{vid}{ext}' if is_animated else f'pane_{vid}.png'
                        validate_save_views_args(
                            gui, dummy_out, width=pane_width, height=pane_height, **pane_opts)
                    except ValueError as exc:
                        raise ValueError(f'{pane_where}: {exc}') from exc
            else:
                validate_save_views_args(gui, output, **options)
        except ValueError as exc:
            if str(exc).startswith(where):
                raise
            raise ValueError(f'{where}: {exc}') from exc

    for iquery, query in enumerate(recipe.get('queries', [])):
        where = f"query {iquery} ({query['output']!r})"
        try:
            kind = next(k for k in QUERY_KEYS if k in query)
            options = query[kind]
            if kind in ('probe', 'stats'):
                icase = _case(gui, options['icase'], names)
                icase = find_case(gui, icase)
                transform = options.get('transform')
                if transform is not None:
                    result_options(gui, icase, transform=transform)
                obj, (i, resname) = gui.result_cases[icase]
                location = obj.get_location(i, resname)
                if location not in {'node', 'centroid'}:
                    raise ValueError(
                        f"icase={icase} is at location={location!r}; "
                        "only 'node' and 'centroid' results have values")
                fringe, _ = obj.get_fringe_vector_result(i, resname)
                if fringe is None:
                    raise ValueError(f'icase={icase} does not have a fringe result')
                if kind == 'probe':
                    node_ids = _query_ids(options.get('node_ids'))
                    if node_ids is not None and len(node_ids) and location != 'node':
                        raise ValueError(
                            f'icase={icase} is a centroidal (element) result; '
                            'use element_ids or xyz')
                else:
                    if options.get('property_ids') is not None:
                        try:
                            gui.find_result_by_name('PropertyID', restype='fringe')
                        except RuntimeError:
                            raise ValueError("the model has no 'PropertyID' result") from None
            elif kind == 'envelope_summary':
                if 'envelope' in options:
                    envelope = derived[options['envelope']]
                    spec = envelope['cases']
                else:
                    spec = options['cases']
                icases = (find_cases(gui, spec) if isinstance(spec, str) else
                          [_case(gui, case, names) for case in spec])
                if not icases:
                    raise ValueError('icases is empty')
                locations = set()
                for icase in icases:
                    icase_int = find_case(gui, icase)
                    obj, (i, resname) = gui.result_cases[icase_int]
                    loc = obj.get_location(i, resname)
                    if loc not in {'node', 'centroid'}:
                        raise ValueError(
                            f"icase={icase_int} is at location={loc!r}; "
                            "only 'node' and 'centroid' results have values")
                    fringe, _ = obj.get_fringe_vector_result(i, resname)
                    if fringe is None:
                        raise ValueError(f'icase={icase_int} does not have a fringe result')
                    locations.add(loc)
                if len(locations) > 1:
                    raise ValueError(
                        f'the cases are at different locations {sorted(locations)}; '
                        'use all nodal or all centroidal cases')
                controlling_labels(gui, icases, by=options.get('by', 'auto'))
            elif kind in ('section_cut_loads', 'section_cut_result'):
                if kind == 'section_cut_result' or options.get('icase') is not None:
                    icase = _case(gui, options['icase'], names)
                    find_case(gui, icase)
                raw_model = getattr(gui, 'model', None)
                if raw_model is None and isinstance(getattr(gui, 'models', None), dict):
                    raw_model = (gui.models.get(getattr(gui, 'name', 'main')) or
                                 gui.models.get('main'))
                if raw_model is None or not hasattr(raw_model, 'coords'):
                    raise ValueError(f'{kind} requires a loaded Nastran BDF model')
                for cname in ('cid_p1', 'cid_p2', 'cid_p3', 'cid_zaxis'):
                    cid = options.get(cname, 0)
                    if cid not in raw_model.coords:
                        raise ValueError(
                            f'{kind}: {cname}={cid} not in model.coords '
                            f'({sorted(raw_model.coords)})')
            elif kind == 'path_probe':
                if options.get('icase') is not None:
                    icase = _case(gui, options['icase'], names)
                    find_case(gui, icase)
            elif kind == 'hotspots':
                icase = _case(gui, options['icase'], names)
                find_case(gui, icase)
        except ValueError as exc:
            raise ValueError(f'{where}: {exc}') from exc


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
    Everything is checked upfront: static schema and file existence before
    loading the model, and every shot/tile/query against the loaded cases
    and actors before rendering shot 0 or writing any output file.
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

    # Check all referenced input files before spending time loading a large model
    if load:
        if isinstance(input_filename, (str, os.PathLike)) and not os.path.exists(input_filename):
            raise FileNotFoundError(input_filename)
        if results_filename is not None and not os.path.exists(results_filename):
            raise FileNotFoundError(results_filename)
    results_b_path = _resolve(dirname, recipe.get('results_b'))
    if results_b_path is not None and not os.path.exists(results_b_path):
        raise FileNotFoundError(results_b_path)
    for custom in recipe.get('custom_results', []):
        custom_path = _resolve(dirname, custom['filename'])
        if not os.path.exists(custom_path):
            raise FileNotFoundError(custom_path)

    width, height = recipe.get('size', [1600, 1000])
    if gui is None:
        gui = create_headless_gui(width, height)
    else:
        gui.render_window.SetSize(width, height)
    if load:
        load_model(gui, input_filename, output_filename=results_filename,
                   input_format=recipe.get('format'))
    icases_b = None
    if results_b_path is not None:
        icases_b = load_results(gui, results_b_path)
    for custom in recipe.get('custom_results', []):
        load_custom_results(gui, _resolve(dirname, custom['filename']),
                            custom.get('location', 'centroid'))
    names = add_derived_cases(gui, recipe.get('cases', {}), icases_b=icases_b)
    groups = resolve_recipe_groups(gui, recipe.get('groups', {}))

    # Validate every shot, tile, and query before rendering or writing any file
    validate_recipe_execution(
        gui, recipe, dirname, output_dir, names, groups, envelopes=recipe.get('cases', {}))

    os.makedirs(output_dir, exist_ok=True)
    defaults = recipe.get('defaults', {})
    filenames: list[str] = []
    for shot in recipe.get('shots', []):
        options = {**defaults, **shot}
        output = os.path.join(output_dir, options.pop('output'))
        for key in CASE_KEYWORDS:
            if key in options:
                options[key] = _case(gui, options[key], names)
        _resolve_shot_groups(options, groups)
        _resolve_animation_cases(gui, options, names)
        if options.get('export_3d_filename') is not None:
            options['export_3d_filename'] = _resolve(output_dir, options['export_3d_filename'])
        if options.get('path_probes'):
            resolved_probes = []
            for pp in options['path_probes']:
                pp_copy = dict(pp)
                for fkey in ('csv_filename', 'plot_filename'):
                    if pp_copy.get(fkey) is not None:
                        pp_copy[fkey] = _resolve(output_dir, pp_copy[fkey])
                resolved_probes.append(pp_copy)
            options['path_probes'] = resolved_probes
        if 'cases' in options:
            spec = options.pop('cases')
            cases = spec if isinstance(spec, str) else [_case(gui, case, names) for case in spec]
            title = options.pop('title', '{path}')
            filenames.extend(save_cases(gui, output, cases, title=title, **options))
        elif 'tiles' in options:
            tiles = []
            for tile in options.pop('tiles'):
                tile_copy = {key: (_case(gui, value, names) if key in CASE_KEYWORDS else value)
                             for key, value in tile.items()}
                _resolve_shot_groups(tile_copy, groups)
                _resolve_animation_cases(gui, tile_copy, names)
                tiles.append(tile_copy)
            tile_width, tile_height = options.pop('tile_size', [800, 500])
            filenames.append(save_tiles(gui, output, tiles, ncols=options.pop('ncols', 2),
                                        width=tile_width, height=tile_height, **options))
        elif 'split_view' in options:
            sv = options.pop('split_view')
            mode, pane_map = _normalize_split_panes(sv.get('layout', '2v'), sv['panes'])
            resolved_panes: dict[int, dict[str, Any]] = {}
            for vid, pane in pane_map.items():
                pane_copy = {key: (_case(gui, value, names) if key in CASE_KEYWORDS else value)
                             for key, value in pane.items()}
                _resolve_shot_groups(pane_copy, groups)
                _resolve_animation_cases(gui, pane_copy, names)
                resolved_panes[vid] = pane_copy
            pane_width, pane_height = sv.get('pane_size') or [800, 500]
            sv_kwargs: dict[str, Any] = {
                'layout': mode,
                'width': pane_width,
                'height': pane_height,
                'sync_cameras': bool(sv.get('sync_cameras', False)),
            }
            if sv.get('padding') is not None:
                sv_kwargs['padding'] = sv['padding']
            if 'animation' in options:
                sv_kwargs['animation'] = options.pop('animation')
            filenames.append(save_split_view(gui, output, resolved_panes, **sv_kwargs, **options))
        else:
            filenames.extend(save_views(gui, output, **options))
    for query in recipe.get('queries', []):
        output = os.path.join(output_dir, query['output'])
        out = run_query(gui, query, names, derived=recipe.get('cases', {}),
                        groups=groups, output_dir=output_dir)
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
        res_opts: dict[str, Any] = {}
        has_coord, transforms = obj.has_coord_transform(i, resname)
        active_transform = getattr(obj, 'transform', None)
        if has_coord and transforms and active_transform in transforms and active_transform != transforms[0]:
            res_opts['transform'] = str(active_transform)
        has_combine, combines = obj.has_nodal_combine_transform(i, resname)
        active_combine = getattr(obj, 'nodal_combine', None)
        if has_combine and combines and active_combine in combines and active_combine != combines[0]:
            res_opts['nodal_combine'] = str(active_combine)
        has_domain, domains = obj.has_averaging_domain(i, resname)
        active_domain = obj.get_averaging_domain(i, resname)
        if has_domain and domains and active_domain in domains and active_domain != domains[0]:
            res_opts['averaging_domain'] = str(active_domain)
        has_avg_method, avg_methods = obj.has_averaging_method(i, resname)
        active_avg_method = obj.get_averaging_method(i, resname)
        if has_avg_method and avg_methods and active_avg_method in avg_methods and active_avg_method != avg_methods[0]:
            res_opts['averaging_method'] = str(active_avg_method)
        if res_opts:
            shot['result_options'] = res_opts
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
    if getattr(settings, 'show_ruler', False):
        shot['ruler'] = True
        ruler_units = getattr(settings, 'ruler_units', '')
        if ruler_units:
            shot['ruler_units'] = str(ruler_units)
    if icase_fringe is not None:
        shot['legend_horizontal'] = bool(settings.is_horizontal_scalar_bar)
        shot['legend_reverse'] = not bool(gui.legend_obj.is_low_to_high)
        shot['discrete_colors'] = bool(settings.is_discrete_colors)
        if settings.use_above_range_color:
            shot['above_color'] = [float(c) for c in settings.above_range_color]
        if settings.use_below_range_color:
            shot['below_color'] = [float(c) for c in settings.below_range_color]
        if getattr(settings, 'threshold_min', None) is not None:
            shot['threshold_min'] = float(settings.threshold_min)
        if getattr(settings, 'threshold_max', None) is not None:
            shot['threshold_max'] = float(settings.threshold_max)
        nan_color = tuple(float(c) for c in getattr(settings, 'nan_color', NAN_COLOR))
        if nan_color != tuple(float(c) for c in NAN_COLOR):
            shot['nan_color'] = list(nan_color)
        nan_opacity = float(getattr(settings, 'nan_opacity', NAN_OPACITY))
        if not np.isclose(nan_opacity, float(NAN_OPACITY)):
            shot['nan_opacity'] = nan_opacity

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
