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
      ]
    }

A shot is ``save_views`` keywords plus 'output' (the image), 'cases' (one
picture per case, see ``headless.save_cases``), or 'tiles' (see
``headless.save_tiles``; with 'ncols', 'tile_size').  A case anywhere in the
recipe is an icase, case text (``find_case``), or a name from "cases"
('<envelope name>:controlling' is the controlling-case fringe).
"""
from __future__ import annotations
import os
import sys
import json
import time
import inspect
from typing import Any, Callable, Optional, TYPE_CHECKING

from pyNastran.gui.headless import (
    create_headless_gui, load_model, load_results, load_custom_results, save_views,
    save_cases, save_tiles)
from pyNastran.gui.headless_cases import (
    ENVELOPE_MODES, find_case, find_cases, match_case, envelope_case,
    calculator_case, difference_case)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

# the top-level recipe keys
RECIPE_KEYS = ('input', 'results', 'results_b', 'format', 'custom_results', 'size',
               'output_dir', 'cases', 'defaults', 'shots')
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
    shots = recipe.get('shots')
    if not shots or not isinstance(shots, list):
        raise ValueError("the recipe needs a 'shots' list")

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
    return recipe, dirname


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
               quiet: bool=True) -> list[str]:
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

    Returns
    -------
    filenames : list[str]
        the images that were written

    Notes
    -----
    Everything is checked before the model is loaded (keys, shot keywords),
    so a typo fails fast; case text is checked when it's used.
    """
    recipe, dirname = read_recipe(recipe)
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
    for shot in recipe['shots']:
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
