"""
Headless (no window) screenshots of models using the pyNastran GUI.

The real :class:`pyNastran.gui.main_window.MainWindow` (which includes
``NastranIO`` and every other format) is built on Qt's ``offscreen``
platform, so geometry/results are loaded with exactly the same code as
the interactive GUI.

Example
-------
>>> from pyNastran.gui.headless import take_screenshots
>>> take_screenshots('bwb_saero.bdf', 'bwb.png', views=['iso', '+z'])
['bwb_iso.png', 'bwb_+z.png']

Load once, then make as many pictures as you want without rebuilding
the GUI or reloading the model:

>>> from pyNastran.gui.headless import create_headless_gui, load_model, save_views
>>> gui = create_headless_gui()
>>> load_model(gui, 'bwb_saero.bdf', 'bwb_saero.op2')
>>> save_views(gui, 'geom.png', views=['iso', '+z'], icase=None)  # no fringe
>>> save_views(gui, 'disp.png', icase=12, show_min_max=True, opacity={'caero': 0.3})

Difference of two runs (Result Calculator; see ``headless_cases``):

>>> icases_b = load_results(gui, 'bwb_saero_rev_b.op2')
>>> icase_a = find_case(gui, 'Displacement T_XYZ; Subcase 1', icases=range(icases_b[0]))
>>> icase_diff = difference_case(gui, icase_a, match_case(gui, icase_a, icases_b))
>>> save_views(gui, 'diff.png', icase=icase_diff)

Command line::

    python -m pyNastran.gui.headless bwb_saero.bdf -o bwb.png --view=iso,+z,-y
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --list_cases
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case 12 --min_max
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case "Displacement T_XYZ; Subcase 1" --scale 50 --min 0 --max 2 --above_color 1 0 1
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case 78 --highlight_nodes 10:20 --highlight_elements 100:110
    python -m pyNastran.gui.headless bwb_saero.bdf --opacity 0.3 --opacity caero=0.5
    python -m pyNastran.gui.headless bwb_saero.bdf --group skin=1:5000 --group_pid spar=10,11
    python -m pyNastran.gui.headless bwb_saero.bdf --groups_by_property
    python -m pyNastran.gui.headless model.h5               # pyNastran BDF h5, fluent h5, or MSC h5
    python -m pyNastran.gui.headless bwb_saero.bdf --view=-y --save_camera cam.json
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case 12 --camera cam.json --clip "y>0" --clip "z<50"
    python -m pyNastran.gui.headless solid.bdf --clip_box 0,10,-5,5,0,2 --clip_box_rotate 0,0,1,30 --clip_mode elements
    python -m pyNastran.gui.headless solid.bdf --clip_box 0,10,-5,5,0,2 --clip_box_angles 0,0,30 --clip_box_pivot model
    python -m pyNastran.gui.headless bwb_saero.bdf --highlight_elements 100:110 --highlight_color 0 1 0
    python -m pyNastran.gui.headless bwb_saero.bdf --view=1:-2:0.5                      # a direction to the camera
    python -m pyNastran.gui.headless bwb_saero.bdf --camera cam.json --fit_camera --groups_by_property
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case 12 --disp_case 3 --undeformed --title "pullup" --legend_horizontal --parallel
    python -m pyNastran.gui.headless model.bdf modes.op2 --case 5 --gif --anim_time 2 --anim_fps 15
    python -m pyNastran.gui.headless model.bdf --explode material --explode_factor 0.3 --free_edges --coords all
    python -m pyNastran.gui.headless model.bdf model.op2 --envelope absmax --envelope_cases 10:20 --min_max
    python -m pyNastran.gui.headless model.bdf rev_a.op2 --results_b rev_b.op2 --diff --case "von Mises; Subcase 1"
    python -m pyNastran.gui.headless model.bdf model.op2 --calc "sqrt(r12**2 + r13**2)" --calc_name resultant
    python -m pyNastran.gui.headless model.bdf --bcs all --bc_subcase 1 --view=-y
    python -m pyNastran.gui.headless model.bdf --group fitting=100:140 --label_ids both
    python -m pyNastran.gui.headless model.bdf --shell_normals
    python -m pyNastran.gui.headless model.bdf modes.op2 --tile_cases 5:8 --ncols 2 --tile_size 800 500
    python -m pyNastran.gui.headless model.bdf model.op2 --case 12 --probe_nodes 10:20 --probe_xyz 0,0,0 > probe.json
    python -m pyNastran.gui.headless model.bdf model.op2 --case 12 --stats --group_pid spar=10,11 --clip "y>0"
    python -m pyNastran.gui.headless model.bdf model.op2 --case "Displacement T_XYZ" --transform 5 --component Tx   # radial (cid 5 cylindrical)
    python -m pyNastran.gui.headless model.bdf model.op2 --case "Stress 11; Composite" --layer 1:10,12 --derivation Max
    python -m pyNastran.gui.headless model.bdf modes.op2 --cases Eigenvector --cases_title "{legend}; {label}" --camera cam.json
    python -m pyNastran.gui.headless model.bdf model.op2 --envelope absmax --envelope_cases "von Mises; Plate" --envelope_controlling
    python -m pyNastran.gui.headless model.bdf model.op2 --custom_results centroid:allow.csv --calc "r200 / (1.5 * r150) - 1" --calc_name MS
    python -m pyNastran.gui.headless --recipe report.json                      # see headless_recipe
    python -m pyNastran.gui.headless rev_b.bdf rev_b.op2 --recipe report.json --output_dir rev_b
    python -m pyNastran.gui.headless --recipe report.json --watch              # remake when the op2 changes

In-memory models (no file) work too:

>>> load_model(gui, model)  # BDF -> 'nastran'; vectorized BDF -> 'nastran3'

"""
from __future__ import annotations
import os
import sys
import argparse
import json
import contextlib
import tempfile
from typing import Any, Callable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.vtkCommonDataModel import vtkImageData
from vtkmodules.vtkRenderingCore import vtkDataSetMapper, vtkProp, vtkTextActor
from vtkmodules.vtkFiltersCore import vtkImageAppend
from vtkmodules.vtkImagingCore import vtkImageExtractComponents
from vtkmodules.vtkImagingSources import vtkImageCanvasSource2D
from vtkmodules.vtkIOImage import (
    vtkPNGReader, vtkPNGWriter, vtkJPEGWriter, vtkBMPWriter, vtkTIFFWriter)
from vtkmodules.vtkFiltersGeneral import vtkShrinkFilter

from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.patran_utils.colon_syntax import parse_patran_syntax
from pyNastran.gui.arg_handling import determine_format, get_inputs
from pyNastran.gui.gui_objects.settings import NASTRAN_BOOL_KEYS
from pyNastran.gui.gui_objects.coord_properties import CoordProperties
from pyNastran.gui.utils.colormaps import colormap_keys
from pyNastran.gui.utils.vtk.point_scaling import (
    COLOR_SCALES, SCALE_NAMES, is_point_scaled, point_scaling_options, set_point_scaling,
    validate_scale)
from pyNastran.gui.utils.vtk.lighting import LIGHTING_MODES
from pyNastran.gui.menus.clipping.clip_utils import (
    CLIP_MODES, parse_clip, box_clips, check_box, rotate_box, euler_rotations)
from pyNastran.gui.headless_cases import (
    ENVELOPE_MODES, CONTROLLING_BY, find_case, find_cases, get_case_info, get_case_titles,
    get_current_fringe_case, get_group_cells, get_id_groups, get_property_element_ids,
    probe_case, case_stats, envelope_case, envelope_summary, controlling_labels, match_case,
    calculator_case, difference_case, add_fringe_case, shell_normal_check)
from pyNastran.gui.headless_cases import result_options as result_options_kwargs
from pyNastran.gui.headless_view import (
    RENDER_QUALITIES, VIEWS, _actor_labels, _sanitize, _view_name, get_group_bounds,
    hide_actors, load_camera, parse_view, read_camera, save_camera, set_opacity,
    set_render_quality, set_view)
from pyNastran.gui.headless_draw import (
    HIGHLIGHT_NAME, MAX_EXPLODE_GROUPS, AUTO_LABEL_MODES, BOUNDARY_CONDITIONS,
    draw_boundary_conditions, draw_exploded, draw_free_edges, draw_labels,
    draw_load_arrows, draw_patches, draw_spheres, highlight_ids, label_region, mark_min_max,
    show_coords)
from pyNastran.gui.headless_animation import (
    ANIMATION_DEFAULTS, ANIMATION_PROFILES, _check_animation, _save_animation)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


# save_views(icase=CURRENT_CASE): keep the fringe the GUI shows
CURRENT_CASE = 'current'
# save_views(result_options=...) keys (see headless_cases.result_options)
RESULT_OPTION_KEYS = ('transform', 'methods', 'layers', 'derivation', 'nodal_combine')
# save_views(undeformed=...): the undeformed copy of the model and its look
UNDEFORMED_ACTOR = 'main_copy'
UNDEFORMED_DEFAULTS: dict[str, Any] = {
    'color': (0.5, 0.5, 0.5), 'opacity': 0.6, 'wireframe': True, 'line_width': 1.,
}
# save_views(title=...) caption actor of each GUI (id(gui) -> actor)
_TITLE_ACTORS: dict[int, vtkTextActor] = {}
# save_tiles image writers by extension
IMAGE_WRITERS: dict[str, type] = {
    '.png': vtkPNGWriter, '.jpg': vtkJPEGWriter, '.jpeg': vtkJPEGWriter,
    '.bmp': vtkBMPWriter, '.tif': vtkTIFFWriter, '.tiff': vtkTIFFWriter,
}
# save_views(explode=...) options (see draw_exploded)
#   by : 'property', 'material', or {group name: element ids}
EXPLODE_DEFAULTS: dict[str, Any] = {
    'by': 'property', 'factor': 0.5, 'axis': None, 'labels': True,
    'max_groups': MAX_EXPLODE_GROUPS,
}


def create_headless_gui(width: int=1600, height: int=1000,
                        load_all_results: bool=True,
                        default_settings: bool=False) -> MainWindow:
    """
    Creates a hidden pyNastran GUI that renders offscreen.

    Parameters
    ----------
    width / height : int
        the render window size in pixels
    load_all_results : bool; default=True
        True : load every Nastran result type in the results file
        False : use the user's saved GUI settings (Preferences -> Nastran),
                which can turn off stress, strain, force, SPC force, ...
    default_settings : bool; default=False
        False : load the user's saved GUI settings (~/pyNastranGUI.json)
        True : ignore them and use the defaults (e.g., for tests, so the
               result doesn't depend on Preferences such as disabled
               formats, colors, or the font size)

    Returns
    -------
    gui : MainWindow
        the (never shown) GUI

    Notes
    -----
    - ``QT_QPA_PLATFORM`` must be set before the ``QApplication`` is created,
      so if one already exists (e.g., you're inside the GUI), it is reused
      as-is.
    - On Windows, ``QVTKRenderWindowInteractor`` switches VTK to offscreen
      rendering when the Qt platform is ``offscreen``.
    - The window is never closed, so the user's GUI settings are loaded
      (colors, etc.), but never saved.  Likewise, the persistent plugins
      (``Module.persistent``) get their saved data, but it's only written
      by ``gui.save_plugin_states()``.
    - The saved settings include which Nastran result types are loaded, so
      a results file can silently show only displacements (e.g., stress was
      turned off in the interactive GUI).  ``load_all_results=True`` turns
      them all back on for this GUI only.

    """
    os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
    # function-level imports: pyNastran.gui.matplotlib_backend reads
    # QT_QPA_PLATFORM at import time, so it must be set first
    from qtpy.QtWidgets import QApplication
    from pyNastran.gui.main_window import MainWindow

    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv[:1])

    inputs = get_inputs(argv=[])
    inputs['is_gui'] = False
    settings_dir = None
    if default_settings:
        # a settings file that doesn't exist -> defaults; anything saved
        # goes to the temporary directory, not the user's settings
        settings_dir = tempfile.TemporaryDirectory()
        inputs['settings_filename'] = os.path.join(settings_dir.name, 'pyNastranGUI.json')
    gui = MainWindow(inputs)
    if load_all_results:
        _turn_on_nastran_results(gui.settings.nastran_settings)
    gui.render_window.SetSize(width, height)
    # holds a reference, so the QApplication isn't garbage collected
    gui._headless_app = app
    # holds the default settings directory (None -> the user's settings);
    # deleted with the gui
    gui._headless_settings_dir = settings_dir
    return gui


def _turn_on_nastran_results(nastran_settings: Any) -> None:
    """
    Loads every Nastran result type (displacement ... strain energy).

    Notes
    -----
    The result flags are the ``NASTRAN_BOOL_KEYS`` from 'nastran_displacement'
    on (the earlier ones are geometry options); the loader reads the short
    names (e.g., ``nastran_settings.stress``).  They already exist, so no
    attributes are created.
    """
    istart = NASTRAN_BOOL_KEYS.index('nastran_displacement')
    for key in NASTRAN_BOOL_KEYS[istart:]:
        name = key.split('_', 1)[1]  # nastran_stress -> stress
        assert hasattr(nastran_settings, name), name
        setattr(nastran_settings, name, True)


def _set_legend_text_contrast(gui: MainWindow) -> None:
    """
    Makes the legend text black on light backgrounds and white on dark ones.

    Notes
    -----
    The GUI legend text is always white (with a shadow), so it's unreadable
    on a white background.  For a gradient, the bottom color is used.
    """
    red, green, blue = gui.rend.GetBackground()
    luminance = 0.299 * red + 0.587 * green + 0.114 * blue
    is_light = luminance > 0.5
    color = (0., 0., 0.) if is_light else (1., 1., 1.)
    scalar_bar = gui.scalar_bar_actor
    for prop in (scalar_bar.GetTitleTextProperty(), scalar_bar.GetLabelTextProperty()):
        prop.SetColor(*color)
        prop.SetShadow(not is_light)


def load_model(gui: MainWindow, input_filename: str | Any,
               output_filename: Optional[str]=None,
               input_format: Optional[str]=None) -> str:
    """
    Loads a model (and optionally results) into a (headless) GUI.

    Parameters
    ----------
    gui : MainWindow
        from ``create_headless_gui``
    input_filename : str or model object
        str : the geometry file (e.g., a bdf)
        model : an in-memory model, so nothing is written to disk; e.g., a
            ``pyNastran.bdf.bdf.BDF`` (format 'nastran') or a vectorized
            ``pyNastran.dev.bdf_vectorized3.bdf.BDF`` (format 'nastran3',
            call ``model.setup()`` first); other formats need input_format
    output_filename : str; default=None
        the results file (e.g., an op2)
    input_format : str; default=None
        the GUI format (nastran, cart3d, stl, ...)
        None : guess from the extensions like pyNastranGUI (.bdf/.op2 -> nastran,
               .h5 -> its format tag: nastran (pyNastran BDF/OP2), fluent, or
               nastran3 (MSC h5); .obj -> obj); use 'nastran' for a pickled .obj

    Returns
    -------
    input_format : str
        the format that was used

    Notes
    -----
    Loading is the slow part; call ``save_views`` as many times as you
    want afterwards (different views, cases, groups, opacity) without
    reloading.
    """
    is_file = isinstance(input_filename, (str, os.PathLike))
    if is_file and not os.path.exists(input_filename):
        raise FileNotFoundError(input_filename)
    if output_filename is not None and not os.path.exists(output_filename):
        raise FileNotFoundError(output_filename)

    if input_format is None and is_file:
        output_filenames = [] if output_filename is None else [output_filename]
        input_format = determine_format(str(input_filename), output_filenames)
    elif input_format is None:
        input_format = _model_format(input_filename)
    if is_file:
        input_filename = str(input_filename)

    is_failed = gui.on_load_geometry(input_filename, geometry_format=input_format,
                                     stop_on_failure=True)
    if is_failed:
        raise RuntimeError(f'failed to load {input_filename!r} (format={input_format!r})')
    if output_filename is not None:
        gui.on_load_results(output_filename)
    return input_format


def load_results(gui: MainWindow, results_filename: str) -> list[int]:
    """
    Loads another results file onto the loaded model (e.g., rev B of a run).

    Parameters
    ----------
    gui : MainWindow
        from ``create_headless_gui``; ``load_model`` must have been called
    results_filename : str
        the results file (e.g., an op2) of the same model

    Returns
    -------
    icases : list[int]
        the cases the file added (sorted); use them with
        ``find_case(..., icases=)`` to pick a case from this file, and with
        ``difference_case``

    Notes
    -----
    The cases are appended to the ones already loaded; nothing is replaced.
    The results are mapped by node/element id onto the loaded geometry, so
    ids the geometry doesn't have are dropped and missing ones are NaN.
    With two or more results files, ``get_case_info`` paths start with the
    '<file>-Results' root, so case text can name the file.
    """
    if not os.path.exists(results_filename):
        raise FileNotFoundError(results_filename)
    if gui.format is None:
        raise RuntimeError('load a model (load_model) before load_results')
    icases0 = set(gui.result_cases)
    gui.on_load_results(str(results_filename))
    icases = sorted(set(gui.result_cases) - icases0)
    if not icases:
        raise RuntimeError(f'no result cases were loaded from {results_filename!r}')
    return icases


def _bdf_model(gui: MainWindow) -> BDF:
    """the Nastran deck of the loaded model (``gui.model``)"""
    model = getattr(gui, 'model', None)
    if not isinstance(model, BDF):
        raise ValueError('boundary_conditions need a Nastran model loaded with the '
                         f"'nastran' format (gui.model is {type(model).__name__})")
    return model


def _model_format(model: Any) -> str:
    """
    Gets the GUI format of an in-memory model ('nastran' or 'nastran3')

    Notes
    -----
    The vectorized BDF is identified by its module, so the GUI doesn't
    import the dev package.
    """
    if isinstance(model, BDF):
        return 'nastran'
    if type(model).__module__.startswith('pyNastran.dev.bdf_vectorized3') and hasattr(model, 'grid'):
        return 'nastran3'
    raise ValueError(f'input_format is required for a {type(model).__name__} object')


def _get_actor_state(gui: MainWindow
                     ) -> dict[str, tuple[Optional[float], bool, list[tuple[vtkProp, bool]]]]:
    """
    gets {actor_name: (opacity, is_visible, [(label, is_visible), ...])} for
    the geometry actors (and their labels)

    Notes
    -----
    Some actors (e.g., coordinate systems; vtkAxesActor) have no
    property, so their opacity is None.
    """
    state = {}
    for name, actor in gui.geometry_actors.items():
        opacity = actor.GetProperty().GetOpacity() if hasattr(actor, 'GetProperty') else None
        labels = [(label, bool(label.GetVisibility())) for label in _actor_labels(gui, name)]
        state[name] = (opacity, bool(actor.GetVisibility()), labels)
    return state


def _set_actor_state(gui: MainWindow,
                     state: dict[str, tuple[Optional[float], bool, list[tuple[vtkProp, bool]]]]
                     ) -> None:
    """restores the state from ``_get_actor_state``"""
    for name, (opacity, is_visible, labels) in state.items():
        if name not in gui.geometry_actors:
            continue
        for label, is_label_visible in labels:
            label.SetVisibility(is_label_visible)
        actor = gui.geometry_actors[name]
        actor.SetVisibility(is_visible)
        geometry_property = gui.geometry_properties.get(name)
        if geometry_property is not None:
            geometry_property.is_visible = is_visible
        if opacity is None:
            continue
        prop = actor.GetProperty()
        prop.SetOpacity(opacity)
        prop.Modified()
        if geometry_property is not None and hasattr(geometry_property, 'opacity'):
            geometry_property.opacity = opacity


def save_views(gui: MainWindow,
               png_filename: str,
               views: Optional[list[str]]=None,
               icase: Optional[int | str]=CURRENT_CASE,
               zoom: float=1.0,
               width: Optional[int]=None, height: Optional[int]=None,
               magnify: int=1,
               background: Optional[tuple[float, float, float]]=None,
               show_text: bool=False,
               opacity: Optional[float | dict[str, float]]=None,
               show_min_max: bool=False,
               groups: Optional[dict[str, np.ndarray]]=None,
               groups_by_property: bool=False,
               group_property_ids: Optional[dict[str, np.ndarray]]=None,
               hidden_actors: Optional[list[str]]=None,
               min_value: Optional[float]=None,
               max_value: Optional[float]=None,
               colormap: Optional[str]=None,
               nlabels: Optional[int]=None,
               ncolors: Optional[int]=None,
               labelsize: Optional[int]=None,
               data_format: Optional[str]=None,
               icase_disp: Optional[int | str]=None,
               deflection_scale: Optional[float]=None,
               icase_vector: Optional[int | str]=None,
               arrow_scale: Optional[float]=None,
               highlight_node_ids: Optional[np.ndarray]=None,
               highlight_element_ids: Optional[np.ndarray]=None,
               highlight_labels: bool=True,
               highlight_color: tuple[float, float, float]=(1., 0., 1.),
               load_arrows: Optional[list[dict[str, Any]]]=None,
               load_arrow_length: Optional[float]=None,
               patches: Optional[list[dict[str, Any]]]=None,
               spheres: Optional[list[dict[str, Any]]]=None,
               point_scales: Optional[dict[str, Any]]=None,
               labels: Optional[list[dict[str, Any]]]=None,
               free_edges: bool=False,
               coords: Optional[list[int] | str]=None,
               label_ids: Optional[str]=None,
               max_auto_labels: int=200,
               boundary_conditions: Optional[list[str]]=None,
               bc_subcase_id: Optional[int]=None,
               animation: Optional[dict[str, Any]]=None,
               undeformed: bool | dict[str, Any]=False,
               explode: Optional[dict[str, Any]]=None,
               title: Optional[str]=None,
               title_size: int=18,
               legend_title: Optional[str]=None,
               legend_horizontal: Optional[bool]=None,
               legend_reverse: Optional[bool]=None,
               edges: Optional[bool]=None,
               line_width: Optional[float]=None,
               shrink: Optional[float]=None,
               roll: float=0.,
               parallel_projection: Optional[bool]=None,
               above_color: Optional[tuple[float, float, float]]=None,
               below_color: Optional[tuple[float, float, float]]=None,
               camera: Optional[str | dict[str, Any]]=None,
               fit_camera: bool=False,
               save_camera_filename: Optional[str]=None,
               clip: Optional[list[str]]=None,
               clip_box: Optional[list[float] | np.ndarray]=None,
               clip_box_axes: Optional[np.ndarray]=None,
               clip_box_origin: Optional[np.ndarray]=None,
               clip_box_rotations: Optional[list[tuple[list[float], float]]]=None,
               clip_box_pivot: str | list[float] | np.ndarray='box',
               clip_mode: str='cut',
               show_clip_outlines: bool=True,
               quality: str='normal',
               jpeg_quality: Optional[int]=None,
               lighting: Optional[str]=None,
               discrete_colors: Optional[bool]=None,
               legend_text_size: Optional[int]=None,
               result_options: Optional[dict[str, Any]]=None) -> list[str]:
    """
    Saves a picture per view (and group) of the model already loaded in ``gui``.

    Parameters
    ----------
    gui : MainWindow
        a GUI with a model (see ``create_headless_gui`` and ``load_model``)
    png_filename : str
        the output image (.png, .jpg, .tif, .bmp, .ps); for multiple views,
        the view is appended (e.g., model.png -> model_iso.png, model_+z.png)
    views : list[str or (dx, dy, dz)]; default=None -> ['iso']
        the camera views: names in ``VIEWS`` or directions from the model
        to the camera, e.g. '1:-2:0.5' (see ``parse_view``)
    icase : int or str; default='current'
        'current' : the fringe the GUI shows (plain geometry if none)
        None : plain geometry (no fringe, legend, or text)
        int : the result case to plot (see ``get_case_titles``)
        str : the case text, e.g. 'von Mises; Subcase 2' (see ``find_case``)
    zoom : float; default=1.0
        zoom after fitting the model (>1 is closer; the fit is conservative);
        also applies to ``camera``
    width / height : int; default=None -> current size
        the image size in pixels (before magnification)
    magnify : int; default=1
        image resolution multiplier
    background : (r, g, b) floats in [0, 1]; default=None
        None : keep the current background (the user's saved GUI
        background, or the last one set)
        The default (near white) surface color washes out against a white
        background in head-on views (e.g., +z), so pick a darker one there.
        The legend text is black or white, whichever contrasts.
    show_text : bool; default=False
        show the corner text (max/min/subcase); only used when icase is set
    opacity : float or dict[str, float]; default=None -> current
        float : the main model's opacity (1.0 is solid)
        dict : {actor_name: opacity}; e.g., {'main': 0.3, 'caero': 0.5}
    show_min_max : bool; default=False
        label the min/max locations of icase (within the shown group)
    groups : dict[str, (neids, ) int ndarray]; default=None
        {name: element_ids}; one image per group (and view), named
        <png_base>_<group>[_<view>].<ext>; the camera fits the group
    groups_by_property : bool; default=False
        adds a group per property id (Nastran), named 'property <pid>'
    group_property_ids : dict[str, (npids, ) int ndarray]; default=None
        {name: property_ids}; like groups, but by property (Nastran)
    hidden_actors : list[str]; default=None
        actors to hide (e.g., ['caero']; see ``gui.geometry_actors``)
    min_value / max_value : float; default=None -> the result's range
        the legend range of icase; values outside it are clipped to the end
        colors (use the same range to compare pictures), unless
        above_color/below_color are set
    colormap : str; default=None -> current
        the legend colormap (see ``pyNastran.gui.utils.colormaps.colormap_keys``;
        e.g., 'jet', 'viridis', 'patran_jet')
    nlabels / ncolors / labelsize : int; default=None -> current
        the number of legend labels / colors, and the label text size
    data_format : str; default=None -> current
        the legend value format (e.g., '%.3f', '%.2e')
    icase_disp : int or str; default=None
        a displacement-like case that deflects the model (e.g., to fringe
        stress on the deformed shape); a displacement icase already
        deflects the model
    deflection_scale : float; default=None -> the GUI's auto scale
        the true scale factor of the deflection (1.0 is the actual
        deflection); applies to icase_disp, else to icase
    icase_vector : int or str; default=None
        a 3-component case drawn as arrows (e.g., SPC forces)
    arrow_scale : float; default=None -> the GUI's auto scale
        the arrow scale factor of icase_vector
    highlight_node_ids / highlight_element_ids : (n, ) int ndarray; default=None
        nodes/elements to highlight (see ``highlight_ids``); e.g., hot spots
        from a max search or the singular grids of a run
    highlight_labels : bool; default=True
        label the highlighted ids (with the icase value, when it's at that
        location); at most 50 labels each
    highlight_color : (r, g, b) floats in [0, 1]; default=magenta
        the highlight color
    load_arrows : list[dict]; default=None
        force/moment arrows, e.g. a section cut resultant (see
        ``draw_load_arrows``)
    load_arrow_length : float; default=None -> 15% of the model size
        the length of the largest force (and moment) arrow
    patches : list[dict]; default=None
        flat colored polygons drawn for this call (e.g., aero boxes colored
        by spline); each {'corners', 'color', 'opacity', 'label'} (see
        ``draw_patches``)
    spheres : list[dict]; default=None
        spheres drawn for this call (e.g., CONM2s sized by mass); each
        {'xyz', 'radius', 'color', 'opacity', 'label'} (see ``draw_spheres``)
    point_scales : dict[str, str | callable | dict]; default=None
        point actors drawn as spheres sized (and colored) by a per-point
        value for this call (see ``set_point_scaling``), e.g. {'conm2':
        'linear'} (radius ~ mass), {'conm2': {'scale': 'power:0.5', 'size':
        0.05, 'min_size': 0.2}}, or {'conm2': {'value': {101: 0.3, 102: 0.9},
        'scale': 'constant', 'color': 'value', 'colormap': 'viridis'}}
        (scales: linear, sqrt, cbrt, square, log, rank, constant, range,
        power:P, expr:EXPR, or a function); an actor that wasn't scaled
        before goes back to points afterwards
    labels : list[dict]; default=None
        text labels for this call, each {'xyz', 'text', 'color'} (see
        ``draw_labels``)
    above_color / below_color : (r, g, b) floats in [0, 1]; default=None
        the color of values above max_value / below min_value (a swatch is
        added to the legend), e.g. above_color=(1, 0, 1) with
        max_value=allowable shows what exceeds it; None clips to the end
        color.  Requires icase.
    camera : str or dict; default=None
        a ``save_camera`` json file (or its dict) used instead of views
        (one image per group), so pictures of different runs line up
        exactly; a hand-written dict only needs position, focal_point,
        and view_up (see ``read_camera``)
    fit_camera : bool; default=False
        False : use the camera as saved (the same framing for every group)
        True : keep the camera's direction/view up/projection, but fit each
        group (or what's left after clip), like ``views`` do
    save_camera_filename : str; default=None
        writes the camera of the first image to a json file (see ``camera``)
    clip : list[str]; default=None
        section planes, e.g. ['x>100'] or ['0,0,0,0,1,0'] (see ``parse_clip``);
        the view fits what's left
    clip_box : (xmin, xmax, ymin, ymax, zmin, zmax); default=None
        keep the inside of this box (in the box frame); its outline is drawn
    clip_box_axes : (3, 3) float ndarray; default=None -> global axes
        the columns are the box x, y, z axes (a rotation matrix; see
        ``clip_utils.rotation_matrix`` / ``clip_utils.rotate_box``)
    clip_box_origin : (3, ) float ndarray; default=None -> (0, 0, 0)
        the box frame origin
    clip_box_rotations : list[(axis, angle)]; default=None
        an easier way to rotate clip_box (global bounds): rotations in
        degrees about global axes through clip_box_pivot, applied in order;
        the Clipping menu's Rotate X/Y/Z are ``euler_rotations([rx, ry, rz])``;
        can't be combined with clip_box_axes/clip_box_origin
    clip_box_pivot : str / (3, ) float ndarray; default='box'
        what clip_box_rotations turn about (like the menu's Rotate About):
        'box' : the box center (it turns in place)
        'model' : the middle of the model bounds (the box orbits it)
        (x, y, z) : a point
    clip_mode : str; default='cut'
        'cut' : slice through the elements
        'elements' : show the main model's elements with a centroid on the
        kept sides (whole elements, so solid faces inside the model show)
    show_clip_outlines : bool; default=True
        draw the orange outlines of the clip planes and box (they clip either way)
    quality : str; default='normal'
        the render preset (see ``set_render_quality``/``RENDER_QUALITIES``):
        'draft' (fast, small; no anti-aliasing, JPEG quality 75),
        'normal' (the GUI's settings), or 'high' (8x multisampling,
        magnify >= 2); restored after the call
    jpeg_quality : int; default=None -> the preset's (95 for 'normal')
        the quality in [0, 100] of .jpg/.jpeg images
    lighting : str; default=None -> the GUI's (settings.lighting)
        'shaded' (headlight; shows the shape, but darkens a fringe on angled
        faces), 'auto' (flat when a fringe is shown, so the image colors
        match the legend; shaded otherwise), or 'flat' (exact colors);
        restored after the call
    discrete_colors : bool; default=None -> the GUI's (settings.is_discrete_colors)
        True: the fringe and legend are ncolors constant bands (default
        nlabels-1, so the labels are on the band edges); False: a smooth
        blend; restored after the call
    legend_text_size : int; default=None -> the GUI's (settings.legend_text_size)
        the legend label font size in pixels before magnify (the title is
        25% bigger); 0 fits the text to the legend bar; ``labelsize``
        overrides it for this result; restored after the call

    free_edges : bool; default=False
        draw the free edges of the model in red (``draw_free_edges``)
    coords : list[int] or 'all'; default=None
        show these coordinate system triads (``show_coords``)
    label_ids : str; default=None
        'nodes', 'elements', or 'both': label every id (and the icase value)
        in each image's region (the group and the clip side) when it holds
        at most max_auto_labels of them (``label_region``)
    max_auto_labels : int; default=200
        the largest region label_ids labels; bigger regions get none (a
        warning is logged)
    boundary_conditions : list[str]; default=None
        draw 'spc', 'suport', 'rbe', 'conm2' from the Nastran deck
        (``gui.model``; ``draw_boundary_conditions``): SPC/SUPORT grids
        labeled with their DOFs, RBE lines, CONM2 points
    bc_subcase_id : int; default=None
        the subcase whose SPC=/SUPORT1= sets are drawn (None: every set
        used in case control)
    animation : dict; default=None
        write an animated .gif per view/group instead of an image (the
        png_filename extension becomes .gif); the deflection is icase_disp
        (or icase, if it is a displacement) at deflection_scale (default: the
        case's).  Options (``ANIMATION_DEFAULTS``): profile, time, fps,
        nrepeat, phase (complex), animate_fringe, and for time steps
        icase_disp_end, icase_fringe_end, delta.  Needs imageio.
    undeformed : bool or dict; default=False
        draw the undeformed shape (the 'main_copy' actor) behind a deflected
        one: True, or {'color': (r, g, b), 'opacity': float, 'wireframe':
        bool, 'line_width': float} (``UNDEFORMED_DEFAULTS``: gray wireframe)
    explode : dict; default=None
        an exploded view: the element groups moved apart with the fringe
        (``draw_exploded``; 'main' is hidden).  Options (``EXPLODE_DEFAULTS``):
        by ('property', 'material', or {name: element ids}), factor (0.5),
        axis (None: out from the center; (x, y, z): stacked along it),
        labels (True), max_groups.  'main', the other model actors (masses,
        aero, rbes), and the GUI's Min/Max markers are hidden.  Not with
        groups or clip; show_min_max labels and highlights stay on the
        assembled model
    title : str; default=None
        caption text on each image: top left (bottom center with a
        horizontal legend)
    title_size : int; default=18
        caption font size in pixels (before magnify)
    legend_title : str; default=None -> the result's
        the legend title of icase
    legend_horizontal : bool; default=None -> the GUI's setting
        True: the legend runs along the bottom; False: up the right side
    legend_reverse : bool; default=None -> False
        True: flip the colormap (high values get the low-end color)
    edges : bool; default=None -> the GUI's setting
        draw the element edges (black)
    line_width : float; default=None -> the GUI's
        line width in pixels of the main model (edges, bars, wireframe)
    shrink : float; default=None (no shrink)
        draw each element shrunk about its centroid by this factor in
        (0, 1], e.g. 0.8, so the elements (and missing ones) stand apart;
        the fringe, groups, clips, highlighted elements, and exploded
        pieces shrink with them
    roll : float; default=0.
        degrees to turn the camera about its view direction after the view
        (or camera) is set
    parallel_projection : bool; default=None -> the camera's
        True: orthographic (no perspective; equal lengths look equal);
        False: perspective
    result_options : dict; default=None -> the result's defaults
        the results-sidebar options of icase (``headless_cases.result_options``):
        {'transform': 5 or 'Coord 5'/'Global'/'Material',
         'methods': ['Tx'] (components) or ['Top'] (plate layers),
         'layers': [1, 2, 3] (composite ply ids; missing plies are skipped),
         'derivation': 'Max', 'nodal_combine': 'Mean'};
        e.g. the radial deflection is {'transform': <cylindrical cid>,
        'methods': ['Tx']}; the options are reset after the call

    Returns
    -------
    png_filenames : list[str]
        the images (or gifs) that were written

    Notes
    -----
    The GUI is left as it was found (actor opacity/visibility, all elements
    shown, no min/max or highlight labels, legend range/colormap/scales),
    so it can be reused for the next call; only the background, result case
    (and its deflection/arrows), and camera persist until the next call.
    """
    if views is None:
        views = ['iso']
    for view in views:
        parse_view(view)
    if quality not in RENDER_QUALITIES:
        raise ValueError(f'quality={quality!r} not in {list(RENDER_QUALITIES)}')
    if jpeg_quality is not None and not 0 <= jpeg_quality <= 100:
        raise ValueError(f'jpeg_quality={jpeg_quality} is not in [0, 100]')
    if lighting is not None and lighting not in LIGHTING_MODES:
        raise ValueError(f'lighting={lighting!r} not in {list(LIGHTING_MODES)}')
    if legend_text_size is not None and not 0 <= legend_text_size <= 72:
        raise ValueError(f'legend_text_size={legend_text_size} is not in [0, 72]')
    if camera is not None:
        if views != ['iso']:
            raise ValueError(f'use camera or views={views}, not both')
        # read once, so a bad camera fails before the GUI changes
        camera = read_camera(camera)
    elif fit_camera:
        raise ValueError('fit_camera=True requires camera')
    for clipi in clip or []:
        parse_clip(clipi)
    if clip_mode not in CLIP_MODES:
        raise ValueError(f'clip_mode={clip_mode!r} must be in {CLIP_MODES}')
    # the planes that cut the model (for fitting the view)
    all_clips = list(clip or [])
    if clip_box_rotations:
        if clip_box is None:
            raise ValueError('clip_box_rotations requires clip_box')
        if clip_box_axes is not None or clip_box_origin is not None:
            raise ValueError('use clip_box_rotations or clip_box_axes/clip_box_origin, not both')
        pivot = _clip_box_pivot(gui, clip_box_pivot)
        clip_box, clip_box_axes, clip_box_origin = rotate_box(
            clip_box, clip_box_rotations, pivot=pivot)
    if clip_box is not None:
        clip_box, clip_box_axes, clip_box_origin = check_box(
            clip_box, clip_box_axes, clip_box_origin)
        all_clips.extend(box_clips(clip_box, clip_box_axes, clip_box_origin))
    is_clipped = bool(clip) or clip_box is not None
    if isinstance(icase, str) and icase == CURRENT_CASE:
        icase = get_current_fringe_case(gui)
    if show_min_max and icase is None:
        raise ValueError('show_min_max=True requires icase')
    # check everything before changing the GUI, so a bad input leaves it usable
    icase, icase_disp, icase_vector = _check_result_inputs(
        gui, icase, icase_disp, deflection_scale, icase_vector, arrow_scale,
        min_value, max_value, colormap, nlabels, ncolors, labelsize, data_format)
    sidebar_kwargs = _check_result_options(gui, icase, result_options)
    undeformed_options = _check_undeformed(gui, undeformed)
    explode_options = _check_explode(gui, explode, groups, groups_by_property,
                                     group_property_ids, clip, clip_box)
    if legend_title is not None or legend_reverse is not None:
        if icase is None:
            raise ValueError('legend_title/legend_reverse require icase')
    if line_width is not None and not line_width > 0.:
        raise ValueError(f'line_width={line_width} must be > 0')
    if shrink is not None and not 0. < shrink <= 1.:
        raise ValueError(f'shrink={shrink} must be in (0, 1]')
    if not np.isfinite(roll):
        raise ValueError(f'roll={roll} must be finite')
    animation_kwargs = None
    if animation is not None:
        animation_kwargs = _check_animation(gui, animation, icase, icase_disp, deflection_scale)
    if label_ids is not None and label_ids not in AUTO_LABEL_MODES:
        raise ValueError(f'label_ids={label_ids!r} not in {AUTO_LABEL_MODES}')
    if boundary_conditions:
        bad = [kind for kind in boundary_conditions if kind not in BOUNDARY_CONDITIONS]
        if bad:
            raise ValueError(f'boundary_conditions={bad} not in {BOUNDARY_CONDITIONS}')
        _bdf_model(gui)
    if coords is not None and not isinstance(coords, str):
        coords = [int(cid) for cid in coords]
        missing = [cid for cid in coords if cid not in gui.axes]
        if missing:
            raise ValueError(f'coords={missing} are not in the model')
    for name, color in (('above_color', above_color), ('below_color', below_color)):
        if color is None:
            continue
        if icase is None:
            raise ValueError(f'{name} requires icase (the fringe result)')
        if len(color) != 3 or not all(0. <= float(value) <= 1. for value in color):
            raise ValueError(f'{name}={color!r} must be 3 floats in [0, 1]')
    if width is not None or height is not None:
        width0, height0 = gui.render_window.GetSize()
        gui.render_window.SetSize(width0 if width is None else width,
                                  height0 if height is None else height)

    if background is not None:
        gui.settings.set_gradient_background(use_gradient_background=False, render=False)
        gui.settings.set_background_color(tuple(background), render=False, quiet=True)
    _set_legend_text_contrast(gui)

    # resets the deflection/arrows of an earlier call
    gui.on_clear_results(show_msg=False)
    if icase is None:
        gui.hide_legend()
        gui.turn_corner_text_off()
    else:
        gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
        gui.show_legend()
        if show_text:
            gui.turn_corner_text_on()
        else:
            gui.turn_corner_text_off()

    # the legend/scale settings are stored on the result objects; they're
    # restored at the end, so they only apply to this call
    restore: list[tuple[Any, ...]] = []
    clipping_obj = gui.clipping_obj
    # the GUI's own clipping (replaced by clip/clip_box for these images)
    clip_state0 = (clipping_obj.clips, clipping_obj.enabled, clipping_obj.mode,
                   clipping_obj.box, clipping_obj.box_axes, clipping_obj.box_origin,
                   clipping_obj.show_outlines)
    actor_state = _get_actor_state(gui)
    # point actors scaled for this call only (put back to points afterwards)
    unscale_names: list[str] = []
    groups2: dict[str, np.ndarray] = {}
    try:
        settings = gui.settings
        if discrete_colors is not None:
            restore.append((settings.set_discrete_colors, settings.is_discrete_colors, False))
            settings.set_discrete_colors(discrete_colors, render=False)
        if legend_text_size is not None:
            restore.append((settings.set_legend_text_size, settings.legend_text_size, False))
            settings.set_legend_text_size(legend_text_size, render=False)
        if sidebar_kwargs:
            _apply_sidebar_options(gui, restore, icase, sidebar_kwargs)
        _apply_result_settings(
            gui, restore, icase, icase_disp, deflection_scale, icase_vector, arrow_scale,
            min_value, max_value, colormap, nlabels, ncolors, labelsize, data_format)
        _apply_legend_options(gui, restore, icase, legend_title,
                              legend_horizontal, legend_reverse)
        _set_out_of_range_colors(gui, restore, above_color, below_color)
        _apply_display_options(gui, restore, edges, line_width, parallel_projection)
        if undeformed_options is not None:
            _show_undeformed(gui, restore, undeformed_options)
        if title:
            _add_title(gui, title, title_size)
        if highlight_node_ids is not None or highlight_element_ids is not None:
            highlight_ids(
                gui, node_ids=highlight_node_ids, element_ids=highlight_element_ids,
                color=highlight_color, label=highlight_labels, icase=icase,
                name=HIGHLIGHT_NAME)
        if load_arrows:
            draw_load_arrows(gui, load_arrows, length=load_arrow_length, name=HIGHLIGHT_NAME)
        if patches:
            draw_patches(gui, patches, name=HIGHLIGHT_NAME)
        if spheres:
            draw_spheres(gui, spheres, name=HIGHLIGHT_NAME)
        for name, options in (point_scales or {}).items():
            options = point_scaling_options(options)
            if not is_point_scaled(gui, name):
                unscale_names.append(name)
            set_point_scaling(gui, name, render=False, **options)
        if labels:
            draw_labels(gui, labels, name=HIGHLIGHT_NAME)
        if free_edges:
            draw_free_edges(gui, name=HIGHLIGHT_NAME)
        if coords is not None:
            show_coords(gui, coords)
        if boundary_conditions:
            draw_boundary_conditions(gui, _bdf_model(gui), show=boundary_conditions,
                                     subcase_id=bc_subcase_id, name=HIGHLIGHT_NAME)
        if is_clipped:
            clipping_obj.set_outline_visibility(
                show_clip_outlines, render=False, show_log=False)
            clipping_obj.set_clip_planes(
                list(clip or []), mode=clip_mode, box=clip_box,
                box_axes=clip_box_axes, box_origin=clip_box_origin,
                render=False, show_log=False)

        if groups is not None:
            groups2.update(groups)
        if group_property_ids is not None:
            for name, property_ids in group_property_ids.items():
                groups2[name] = get_property_element_ids(gui, property_ids)
        if groups_by_property:
            pids = gui.find_result_by_name('PropertyID', restype='fringe')
            for pid in np.unique(pids):
                groups2[f'property {pid}'] = gui.element_ids[pids == pid]

        if opacity is not None:
            set_opacity(gui, opacity)
        if hidden_actors:
            hide_actors(gui, hidden_actors)
        # after set_opacity, so the preset caps its depth peels
        preset = set_render_quality(gui, quality, restore)
        if lighting is not None:
            restore.append((gui.settings.set_lighting, gui.settings.lighting, False))
            gui.settings.set_lighting(lighting, render=False)
        explode_bounds = None
        if explode_options is not None:
            # after the lighting/quality, so the pieces copy the final look
            explode_info = draw_exploded(gui, name=HIGHLIGHT_NAME, **explode_options)
            explode_bounds = explode_info['bounds']
            # the pieces replace the model; the other actors (masses, aero,
            # rbes, ...) would sit at the assembled positions
            hide_actors(gui, [actor_name for actor_name in gui.geometry_actors
                              if actor_name not in gui.geometry_properties or
                              not isinstance(gui.geometry_properties[actor_name],
                                             CoordProperties)])
            # the GUI's Min/Max markers are on the assembled model
            for marker in gui.min_max_actors:
                restore.append((marker.SetVisibility, marker.GetVisibility()))
                marker.VisibilityOff()
        png_filenames = _save_group_views(gui, png_filename, views, groups2, icase,
                                          zoom, max(magnify, preset.get('magnify', 1)),
                                          roll,
                                          show_min_max,
                                          camera=camera, fit_camera=fit_camera, clips=all_clips,
                                          save_camera_filename=save_camera_filename,
                                          jpeg_quality=(preset.get('jpeg_quality')
                                                        if jpeg_quality is None
                                                        else jpeg_quality),
                                          animation_kwargs=animation_kwargs,
                                          fit_bounds=explode_bounds,
                                          shrink=shrink,
                                          label_ids=label_ids,
                                          max_auto_labels=max_auto_labels)
    finally:
        # leave the GUI reusable
        gui.mark_actions.clear_highlight(f'{HIGHLIGHT_NAME}$', render=False)
        _remove_title(gui)
        if is_clipped:
            clips0, enabled0, mode0, box0, box_axes0, box_origin0, show_outline0 = clip_state0
            clipping_obj.set_outline_visibility(show_outline0, render=False, show_log=False)
            clipping_obj.set_clip_planes(
                clips0, mode=mode0, enabled=enabled0, box=box0,
                box_axes=box_axes0, box_origin=box_origin0,
                render=False, show_log=False)
        for setter, *args in reversed(restore):
            setter(*args)
        _set_actor_state(gui, actor_state)
        for name in unscale_names:
            set_point_scaling(gui, name, scale=None, render=False)
        if groups2:
            gui.show_eids(gui.element_ids)
    return png_filenames


def _clip_box_pivot(gui: MainWindow,
                    pivot: str | list[float] | np.ndarray) -> Optional[np.ndarray]:
    """the clip box rotation point (None: the box center)"""
    if isinstance(pivot, str):
        if pivot == 'box':
            return None
        if pivot == 'model':
            bounds = gui.clipping_obj.get_model_bounds()
            return (bounds[0::2] + bounds[1::2]) / 2
        raise ValueError(f"clip_box_pivot={pivot!r} must be 'box', 'model', or (x, y, z)")
    pivot = np.asarray(pivot, dtype='float64').ravel()
    if pivot.shape != (3, ):
        raise ValueError(f"clip_box_pivot={pivot.tolist()} must be 'box', 'model', or (x, y, z)")
    return pivot


def _check_result_inputs(gui: MainWindow,
                         icase: Optional[int | str],
                         icase_disp: Optional[int | str],
                         deflection_scale: Optional[float],
                         icase_vector: Optional[int | str],
                         arrow_scale: Optional[float],
                         min_value: Optional[float], max_value: Optional[float],
                         colormap: Optional[str],
                         nlabels: Optional[int], ncolors: Optional[int],
                         labelsize: Optional[int],
                         data_format: Optional[str],
                         ) -> tuple[Optional[int], Optional[int], Optional[int]]:
    """
    Resolves the case text to icase numbers and checks the legend/scale inputs.

    Returns
    -------
    icase, icase_disp, icase_vector : int or None
        the resolved result cases
    """
    icase = None if icase is None else find_case(gui, icase)
    icase_disp = None if icase_disp is None else find_case(gui, icase_disp)
    icase_vector = None if icase_vector is None else find_case(gui, icase_vector)
    is_info = icase_disp is not None or icase_vector is not None or deflection_scale is not None
    info = get_case_info(gui) if is_info else {}
    if icase_disp is not None and not info[icase_disp]['is_displacement']:
        raise ValueError(f'icase_disp={icase_disp} ({info[icase_disp]["title"]!r}) '
                         'is not a displacement-like (deflecting nodal vector) result')
    if icase_vector is not None and not info[icase_vector]['is_vector']:
        raise ValueError(f'icase_vector={icase_vector} ({info[icase_vector]["title"]!r}) '
                         'is not a 3-component vector result')
    if deflection_scale is not None:
        if icase_disp is None and (icase is None or not info[icase]['is_displacement']):
            raise ValueError('deflection_scale requires icase_disp or a displacement icase')
        if not np.isfinite(deflection_scale):
            raise ValueError(f'deflection_scale={deflection_scale} must be finite')
    if arrow_scale is not None:
        if icase_vector is None:
            raise ValueError('arrow_scale requires icase_vector')
        if not np.isfinite(arrow_scale) or arrow_scale <= 0.:
            raise ValueError(f'arrow_scale={arrow_scale} must be > 0')

    legend = {'min_value': min_value, 'max_value': max_value, 'colormap': colormap,
              'nlabels': nlabels, 'ncolors': ncolors, 'labelsize': labelsize,
              'data_format': data_format}
    used = [name for name, value in legend.items() if value is not None]
    if used and icase is None:
        raise ValueError(f'{used} require icase (the fringe result)')
    if min_value is not None and max_value is not None and min_value > max_value:
        raise ValueError(f'min_value={min_value} > max_value={max_value}')
    if colormap is not None and colormap not in colormap_keys:
        raise ValueError(f'colormap={colormap!r} not in {colormap_keys}')
    for name, value in (('nlabels', nlabels), ('ncolors', ncolors), ('labelsize', labelsize)):
        if value is not None and value < 1:
            raise ValueError(f'{name}={value} must be >= 1')
    if data_format is not None:
        try:
            data_format % 1.0
        except (TypeError, ValueError):
            raise ValueError(f'data_format={data_format!r} is not a %-format (e.g., %.3f)') from None
    return icase, icase_disp, icase_vector


def _check_result_options(gui: MainWindow, icase: Optional[int],
                          options: Optional[dict[str, Any]]) -> dict[str, Any]:
    """checks save_views(result_options=...) -> the set_sidebar_args keywords"""
    if not options:
        return {}
    if icase is None:
        raise ValueError('result_options requires icase (the fringe result)')
    bad = sorted(set(options) - set(RESULT_OPTION_KEYS))
    if bad:
        raise ValueError(f'result_options keys {bad} not in {RESULT_OPTION_KEYS}')
    return result_options_kwargs(gui, icase, **options)


def _apply_sidebar_options(gui: MainWindow, restore: list[tuple[Any, ...]],
                           icase: int, sidebar_kwargs: dict[str, Any]) -> None:
    """
    Sets the results-sidebar options (transform, layers, ...) of the shown
    fringe and redraws it; the defaults are put back by ``restore``.

    Notes
    -----
    The options live on the result object, which several cases share
    (e.g., every layer of a composite result), so they're reset to the
    defaults afterwards like the sidebar does when a case is picked.
    """
    obj, (i, resname) = gui.result_cases[icase]
    restore.append((obj.set_sidebar_args, i, resname))
    restore.append((setattr, gui, 'active_sidebar_kwargs', dict(gui.active_sidebar_kwargs)))
    obj.set_sidebar_args(i, resname, **sidebar_kwargs)
    gui.active_sidebar_kwargs = dict(sidebar_kwargs)
    gui.on_fringe(icase, update_legend_window=False, show_msg=False)


def _apply_result_settings(gui: MainWindow,
                           restore: list[tuple[Any, ...]],
                           icase: Optional[int],
                           icase_disp: Optional[int],
                           deflection_scale: Optional[float],
                           icase_vector: Optional[int],
                           arrow_scale: Optional[float],
                           min_value: Optional[float], max_value: Optional[float],
                           colormap: Optional[str],
                           nlabels: Optional[int], ncolors: Optional[int],
                           labelsize: Optional[int],
                           data_format: Optional[str]) -> None:
    """
    Applies the legend, deflection, and arrow settings to the shown results.

    Parameters
    ----------
    restore : list[(setter, *args)]
        appended to with the calls that undo the changes (run in reverse)
    other parameters
        see ``save_views`` (already checked by ``_check_result_inputs``)

    Notes
    -----
    - The settings live on the result objects (the legend menu changes the
      same values), so ``on_fringe``/``on_disp``/``on_vector`` pick them up.
    - Some result classes (e.g., DisplacementResults2) share
      nlabels/ncolors/colormap across all of their cases, so those are
      restored too.
    """
    legend_values = (min_value, max_value, colormap, nlabels, ncolors, labelsize, data_format)
    if icase is not None and any(value is not None for value in legend_values):
        obj, (i, resname) = gui.result_cases[icase]
        min0, max0 = obj.get_min_max(i, resname)
        format0 = obj.get_data_format(i, resname)
        colors0 = obj.get_nlabels_labelsize_ncolors_colormap(i, resname)
        restore.append((obj.set_min_max, i, resname, min0, max0))
        restore.append((obj.set_data_format, i, resname, format0))
        restore.append((obj.set_nlabels_labelsize_ncolors_colormap, i, resname, *colors0))

        nlabels0, labelsize0, ncolors0, colormap0 = colors0
        obj.set_min_max(i, resname,
                        min0 if min_value is None else min_value,
                        max0 if max_value is None else max_value)
        if data_format is not None:
            obj.set_data_format(i, resname, data_format)
        obj.set_nlabels_labelsize_ncolors_colormap(
            i, resname,
            nlabels0 if nlabels is None else nlabels,
            labelsize0 if labelsize is None else labelsize,
            ncolors0 if ncolors is None else ncolors,
            colormap0 if colormap is None else colormap)
        gui.on_fringe(icase, update_legend_window=False, show_msg=False)

    if icase_disp is None and deflection_scale is not None:
        icase_disp = icase  # the fringe case deflects (checked)
    if icase_disp is not None:
        if deflection_scale is not None:
            objd, (i, resname) = gui.result_cases[icase_disp]
            restore.append((objd.set_scale, i, resname, objd.get_scale(i, resname)))
            objd.set_scale(i, resname, float(deflection_scale))
        gui.on_disp(icase_disp, apply_fringe=False, update_legend_window=False,
                    show_msg=False, stop_on_failure=True)

    if icase_vector is not None:
        if arrow_scale is not None:
            objv, (i, resname) = gui.result_cases[icase_vector]
            restore.append((objv.set_scale, i, resname, objv.get_scale(i, resname)))
            objv.set_scale(i, resname, float(arrow_scale))
        gui.on_vector(icase_vector, apply_fringe=False, update_legend_window=False,
                      show_msg=False, stop_on_failure=True)


def _set_out_of_range_colors(gui: MainWindow, restore: list[tuple[Any, ...]],
                             above_color: Optional[tuple[float, float, float]],
                             below_color: Optional[tuple[float, float, float]]) -> None:
    """
    Colors values above/below the legend range and adds legend swatches.

    Notes
    -----
    Uses the same settings as the GUI legend menu
    (``Settings.set_out_of_range_colors``); None leaves that side as is.
    The call that undoes this is appended to ``restore``.
    """
    if above_color is None and below_color is None:
        return
    settings = gui.settings
    state0 = (settings.use_above_range_color, settings.above_range_color,
              settings.use_below_range_color, settings.below_range_color)
    restore.append((settings.set_out_of_range_colors, *state0, False, True))
    settings.set_out_of_range_colors(
        state0[0] if above_color is None else True,
        state0[1] if above_color is None else above_color,
        state0[2] if below_color is None else True,
        state0[3] if below_color is None else below_color,
        render=False, quiet=True)


def _save_group_views(gui: MainWindow, png_filename: str,
                      views: list[str | tuple[float, float, float]],
                      groups: dict[str, np.ndarray], icase: Optional[int],
                      zoom: float, magnify: int, roll: float, show_min_max: bool,
                      camera: Optional[dict[str, Any]]=None,
                      fit_camera: bool=False,
                      clips: Optional[list[str]]=None,
                      save_camera_filename: Optional[str]=None,
                      jpeg_quality: Optional[int]=None,
                      animation_kwargs: Optional[dict[str, Any]]=None,
                      fit_bounds: Optional[tuple[float, ...]]=None,
                      shrink: Optional[float]=None,
                      label_ids: Optional[str]=None,
                      max_auto_labels: int=200) -> list[str]:
    """
    writes one image per group (None is the full model) and view
    (camera: one image per group with that camera); animation_kwargs: a gif
    (``_check_animation``) instead of an image; fit_bounds: what the full
    model view fits (e.g., an exploded view) instead of the main grid;
    shrink: ``_shrink_mapper`` on the main model (and the highlighted
    elements / exploded pieces) for the images; label_ids: ``label_region``
    per group (and clip side)
    """
    is_shrunk = shrink is not None and shrink < 1.
    if is_shrunk:
        # highlights/exploded pieces are removed after save_views, so they
        # don't need to be put back
        for actor in gui.mark_actions.highlights.get(HIGHLIGHT_NAME, []):
            mapper = actor.GetMapper() if hasattr(actor, 'GetMapper') else None
            if isinstance(mapper, vtkDataSetMapper):
                _shrink_mapper(mapper, shrink)
    if camera is not None:
        views = ['camera']
    group_names: list[Optional[str]] = list(groups) if groups else [None]
    base, ext = os.path.splitext(png_filename)
    if animation_kwargs is not None:
        ext = '.gif'
    elif not ext:
        ext = '.png'
    png_filenames = []
    for group_name in group_names:
        if group_name is None:
            icells = None
            bounds = get_group_bounds(gui, None, clips) if clips else None
            if fit_bounds is not None:
                bounds = fit_bounds
            if bounds is None and fit_camera:
                bounds = gui.grid.GetBounds()
            group_base = base
        else:
            icells = get_group_cells(gui, groups[group_name])
            if len(icells) == 0:
                gui.log.warning(f'group={group_name!r} has no elements in the model; skipping')
                continue
            gui.show_eids(gui.element_ids[icells])
            bounds = get_group_bounds(gui, icells, clips)
            group_base = f'{base}_{_sanitize(group_name)}'

        marker_actors = mark_min_max(gui, icase, icells=icells) if show_min_max else []
        if label_ids is not None:
            label_actors, unused_info = label_region(
                gui, label_ids, icells=icells, clips=clips,
                icase=icase if isinstance(icase, int) else None, max_labels=max_auto_labels)
            marker_actors += label_actors
        # after show_eids, which sets the main mapper's input
        unshrink = _shrink_mapper(gui.grid_mapper, shrink) if is_shrunk else None
        try:
            for view in views:
                if camera is not None:
                    load_camera(gui, camera, bounds=bounds if fit_camera else None, zoom=zoom)
                    if roll:
                        gui.rend.GetActiveCamera().Roll(roll)
                else:
                    set_view(gui, view, zoom=zoom, bounds=bounds, roll=roll)
                if save_camera_filename is not None and not png_filenames:
                    save_camera(gui, save_camera_filename)
                png_filenamei = (f'{group_base}{ext}' if len(views) == 1 else
                                 f'{group_base}_{_view_name(view)}{ext}')
                if animation_kwargs is None:
                    gui.on_take_screenshot(png_filenamei, magnify=magnify, show_msg=False,
                                           jpeg_quality=jpeg_quality)
                else:
                    _save_animation(gui, png_filenamei, animation_kwargs, magnify)
                png_filenames.append(png_filenamei)
        finally:
            for actor in marker_actors:
                gui.rend.RemoveActor(actor)
            if unshrink is not None:
                unshrink()
    return png_filenames


def _shrink_mapper(mapper: vtkDataSetMapper, factor: float) -> Optional[Callable[[], None]]:
    """
    Puts a vtkShrinkFilter in front of a mapper.

    Returns
    -------
    unshrink : callable or None
        reconnects the mapper to its old input (None: the mapper had none)

    Notes
    -----
    The filter wraps the mapper's current input connection (SetInputData
    also makes one), so the full grid, a group's extraction, and the
    clipping menu's CPU cut all work.  The shrunk cells keep the point and
    cell data, so the fringe is unchanged; each cell gets its own points.
    """
    if mapper.GetNumberOfInputConnections(0) == 0:
        return None
    port = mapper.GetInputConnection(0, 0)
    shrink_filter = vtkShrinkFilter()
    shrink_filter.SetShrinkFactor(float(factor))
    shrink_filter.SetInputConnection(port)
    mapper.SetInputConnection(shrink_filter.GetOutputPort())

    def unshrink() -> None:
        mapper.SetInputConnection(port)
    return unshrink


def _check_undeformed(gui: MainWindow,
                      undeformed: bool | dict[str, Any] | None) -> Optional[dict[str, Any]]:
    """checks save_views(undeformed=...); None: not drawn"""
    if undeformed is None or undeformed is False:
        return None
    if UNDEFORMED_ACTOR not in gui.geometry_actors:
        raise ValueError(f'undeformed needs the {UNDEFORMED_ACTOR!r} actor (a copy of the '
                         'undeformed model; the Nastran reader makes it)')
    options = dict(UNDEFORMED_DEFAULTS)
    if isinstance(undeformed, dict):
        unknown = sorted(set(undeformed) - set(UNDEFORMED_DEFAULTS))
        if unknown:
            raise ValueError(f'undeformed keys {unknown} not in {list(UNDEFORMED_DEFAULTS)}')
        options.update(undeformed)
    elif undeformed is not True:
        raise ValueError(f'undeformed={undeformed!r}; use True or a dict')
    color = tuple(float(value) for value in options['color'])
    if len(color) != 3 or not all(0. <= value <= 1. for value in color):
        raise ValueError(f"undeformed color={options['color']!r} must be 3 floats in [0, 1]")
    if not 0. <= float(options['opacity']) <= 1.:
        raise ValueError(f"undeformed opacity={options['opacity']} must be in [0, 1]")
    if not float(options['line_width']) > 0.:
        raise ValueError(f"undeformed line_width={options['line_width']} must be > 0")
    options['color'] = color
    return options


def _check_explode(gui: MainWindow, explode: Optional[dict[str, Any]],
                   groups: Optional[dict[str, np.ndarray]], groups_by_property: bool,
                   group_property_ids: Optional[dict[str, np.ndarray]],
                   clip: Optional[list[str]],
                   clip_box: Optional[list[float] | np.ndarray]) -> Optional[dict[str, Any]]:
    """checks save_views(explode=...) -> draw_exploded keywords (None: not exploded)"""
    if explode is None:
        return None
    unknown = sorted(set(explode) - set(EXPLODE_DEFAULTS))
    if unknown:
        raise ValueError(f'explode keys {unknown} not in {list(EXPLODE_DEFAULTS)}')
    if groups or groups_by_property or group_property_ids:
        raise ValueError('explode can not be used with groups (it draws its own)')
    if clip or clip_box is not None:
        raise ValueError("explode can not be used with clip/clip_box (they don't cut the pieces)")
    options = {**EXPLODE_DEFAULTS, **explode}
    by = options.pop('by')
    if isinstance(by, str):
        id_groups = get_id_groups(gui, by)
    elif isinstance(by, dict):
        id_groups = {str(key): np.asarray(value, dtype='int64') for key, value in by.items()}
    else:
        raise ValueError(f"explode by={by!r}; use 'property', 'material', or {{name: ids}}")
    if not id_groups:
        raise ValueError('explode has no groups')
    if len(id_groups) > int(options['max_groups']):
        raise ValueError(f"explode has {len(id_groups)} groups > max_groups={options['max_groups']}")
    factor = float(options['factor'])
    if not np.isfinite(factor) or factor < 0.:
        raise ValueError(f'explode factor={factor} must be >= 0')
    options['groups'] = id_groups
    options['factor'] = factor
    return options


def _show_undeformed(gui: MainWindow, restore: list[tuple[Any, ...]],
                     options: dict[str, Any]) -> None:
    """
    Shows the undeformed copy of the model ('main_copy').

    Notes
    -----
    'main_copy' is a deep copy of the grid made when the model is loaded,
    so deflections don't move it.  It has every element (groups don't
    change it).  Its visibility is put back by ``_set_actor_state``; the
    calls that undo the property changes are appended to ``restore``.
    """
    actor = gui.geometry_actors[UNDEFORMED_ACTOR]
    prop = actor.GetProperty()
    restore.append((prop.SetColor, *prop.GetColor()))
    restore.append((prop.SetOpacity, prop.GetOpacity()))
    restore.append((prop.SetRepresentation, prop.GetRepresentation()))
    restore.append((prop.SetLineWidth, prop.GetLineWidth()))
    restore.append((prop.SetLighting, prop.GetLighting()))
    prop.SetColor(*options['color'])
    prop.SetOpacity(float(options['opacity']))
    if options['wireframe']:
        prop.SetRepresentationToWireframe()
    else:
        prop.SetRepresentationToSurface()
    prop.SetLineWidth(float(options['line_width']))
    prop.SetLighting(False)
    actor.VisibilityOn()


def _apply_legend_options(gui: MainWindow, restore: list[tuple[Any, ...]],
                          icase: Optional[int], legend_title: Optional[str],
                          legend_horizontal: Optional[bool],
                          legend_reverse: Optional[bool]) -> None:
    """
    Applies save_views' legend title/orientation/flip (the legend menu's
    Title, Horizontal/Vertical, and Low -> High).

    Notes
    -----
    The orientation is a GUI setting and the flip lives on the legend menu
    object, so they apply to every result until restored; the title lives
    on the result.  The fringe is redrawn so they take effect.
    """
    if legend_title is None and legend_horizontal is None and legend_reverse is None:
        return
    if legend_horizontal is not None:
        settings = gui.settings
        restore.append((setattr, settings, 'is_horizontal_scalar_bar',
                        settings.is_horizontal_scalar_bar))
        settings.is_horizontal_scalar_bar = bool(legend_horizontal)
    if legend_reverse is not None:
        legend_obj = gui.legend_obj
        restore.append((setattr, legend_obj, 'is_low_to_high', legend_obj.is_low_to_high))
        legend_obj.is_low_to_high = not legend_reverse
    if legend_title is not None:
        obj, (i, resname) = gui.result_cases[icase]
        restore.append((obj.set_legend_title, i, resname, obj.get_legend_title(i, resname)))
        obj.set_legend_title(i, resname, legend_title)
    if icase is not None:
        gui.on_fringe(icase, update_legend_window=False, show_msg=False)


def _apply_display_options(gui: MainWindow, restore: list[tuple[Any, ...]],
                           edges: Optional[bool], line_width: Optional[float],
                           parallel_projection: Optional[bool]) -> None:
    """applies save_views' edges/line_width/parallel_projection (undone by ``restore``)"""
    if edges is not None:
        restore.append((gui.on_set_edge_visibility, gui.settings.is_edges_visible, False))
        gui.on_set_edge_visibility(bool(edges), render=False)
    if line_width is not None:
        for actor in (gui.geom_actor, gui.edge_actor):
            prop = actor.GetProperty()
            restore.append((prop.SetLineWidth, prop.GetLineWidth()))
            prop.SetLineWidth(float(line_width))
    if parallel_projection is not None:
        camera = gui.rend.GetActiveCamera()
        restore.append((camera.SetParallelProjection, camera.GetParallelProjection()))
        camera.SetParallelProjection(bool(parallel_projection))


def _add_title(gui: MainWindow, title: str, size: int) -> None:
    """
    A caption out of the legend's way (removed by ``_remove_title``).

    Notes
    -----
    A vertical legend is on the right with its title at the top right, so
    the caption goes top left; a horizontal legend runs across the top, so
    the caption goes bottom center.
    """
    _remove_title(gui)
    actor = vtkTextActor()
    actor.SetInput(title)
    prop = actor.GetTextProperty()
    prop.SetFontSize(int(size))
    prop.BoldOn()
    is_top_legend = gui.scalar_bar.is_shown and gui.settings.is_horizontal_scalar_bar
    if is_top_legend:
        prop.SetJustificationToCentered()
        prop.SetVerticalJustificationToBottom()
        xy = (0.5, 0.015)
    else:
        prop.SetJustificationToLeft()
        prop.SetVerticalJustificationToTop()
        xy = (0.015, 0.985)
    # the same color as the legend text (black on light backgrounds)
    legend_prop = gui.scalar_bar_actor.GetTitleTextProperty()
    prop.SetColor(*legend_prop.GetColor())
    prop.SetShadow(legend_prop.GetShadow())
    coordinate = actor.GetPositionCoordinate()
    coordinate.SetCoordinateSystemToNormalizedViewport()
    coordinate.SetValue(*xy)
    actor.PickableOff()
    gui.rend.AddViewProp(actor)  # AddActor2D was removed in VTK 9.7
    _TITLE_ACTORS[id(gui)] = actor


def _remove_title(gui: MainWindow) -> None:
    """removes the ``_add_title`` caption"""
    actor = _TITLE_ACTORS.pop(id(gui), None)
    if actor is not None:
        gui.rend.RemoveViewProp(actor)


def save_tiles(gui: MainWindow, png_filename: str, tiles: list[dict[str, Any]],
               ncols: int=2, width: int=800, height: int=500,
               padding: int=4, background: tuple[float, float, float]=(1., 1., 1.),
               **kwargs: Any) -> str:
    """
    Saves several pictures tiled into one image (e.g., views or cases side
    by side), each with its own title and legend.

    Parameters
    ----------
    png_filename : str
        the tiled image (.png, .jpg/.jpeg, .bmp, .tif)
    tiles : list[dict]
        one ``save_views`` keyword dict per tile, e.g.
        [{'icase': 5, 'title': 'mode 1'}, {'icase': 9, 'title': 'mode 2'}];
        each must make one image (one view, no groups); 'title' is the
        caption
    ncols : int; default=2
        tiles per row (rows fill left to right, top to bottom)
    width / height : int; default=800/500
        the size of each tile in pixels (before magnify)
    padding : int; default=4
        gap between tiles in pixels
    background : (r, g, b) in [0, 1]; default=white
        the gap color
    **kwargs
        ``save_views`` keywords shared by every tile (a tile overrides them),
        e.g. views=['iso'], min_value/max_value for one legend range

    Returns
    -------
    png_filename : str
        the tiled image

    Notes
    -----
    Each tile is rendered with ``save_views`` to a temporary PNG and the
    PNGs are joined with VTK, so the tiles can mix cases, views, cameras,
    clips, and deflections.  Give the tiles the same min_value/max_value
    to compare their colors.
    """
    if not tiles:
        raise ValueError('tiles is empty')
    if ncols < 1 or padding < 0:
        raise ValueError(f'ncols={ncols} must be >= 1 and padding={padding} >= 0')
    for key in ('png_filename', 'width', 'height', 'animation', 'groups',
                'groups_by_property', 'group_property_ids'):
        if key in kwargs or any(key in tile for tile in tiles):
            raise ValueError(f'{key!r} is not allowed in save_tiles (one image per tile)')
    ext = os.path.splitext(png_filename)[1].lower()
    if ext not in IMAGE_WRITERS:
        raise ValueError(f'png_filename={png_filename!r}; use {list(IMAGE_WRITERS)}')
    background = tuple(float(value) for value in background)

    tile_filenames = []
    dirname = tempfile.mkdtemp()
    try:
        for itile, tile in enumerate(tiles):
            options = {**kwargs, **tile}
            views = options.get('views')
            if views is not None and len(views) != 1:
                raise ValueError(f'tile {itile} has views={views}; a tile is one view')
            tile_filename = os.path.join(dirname, f'tile_{itile}.png')
            filenames = save_views(gui, tile_filename, width=width, height=height, **options)
            assert len(filenames) == 1, filenames
            tile_filenames.append(filenames[0])
        _join_images(tile_filenames, png_filename, ncols, padding, background)
    finally:
        for filename in tile_filenames:
            if os.path.exists(filename):
                os.remove(filename)
        os.rmdir(dirname)
    return png_filename


def case_title(gui: MainWindow, icase: int, title_format: str) -> str:
    """
    Fills a title template from a case's metadata.

    Parameters
    ----------
    icase : int
        the case
    title_format : str
        a ``str.format`` template with {title}, {path}, {icase}, {subcase},
        {subtitle}, {label}, {legend} (the legend title), e.g.
        '{path}' or 'rev B: {legend} ({label})'

    Returns
    -------
    title : str
    """
    info = get_case_info(gui)[icase]
    obj, (i, resname) = gui.result_cases[icase]
    try:
        legend = obj.get_legend_title(i, resname)
    except NotImplementedError:
        # e.g., results without a legend title
        legend = info['title']
    values = {'title': info['title'], 'path': info['path'], 'icase': icase,
              'subcase': info['subcase_id'], 'subtitle': info['subtitle'],
              'label': info['label'], 'legend': legend}
    try:
        return title_format.format(**values)
    except (KeyError, IndexError) as error:
        raise ValueError(f'title_format={title_format!r} has an unknown field {error}; '
                         f'use {sorted(values)}') from None


def save_cases(gui: MainWindow, png_filename: str, cases: str | list[int | str],
               title: Optional[str]='{path}', **kwargs: Any) -> list[str]:
    """
    Saves the same picture (camera, legend, clips, groups, ...) for each of
    several cases, e.g. every mode or a result in every subcase.

    Parameters
    ----------
    png_filename : str
        the output image; '_case<icase>' is added for each case (and the
        view/group suffixes of ``save_views``), e.g. modes.png ->
        modes_case12.png
    cases : str or list[int or str]
        the cases (see ``headless_cases.find_cases``): Patran syntax of icases
        ('12:20'), case text that may match several cases ('Eigenvector',
        'von Mises; Composite'), or a list
    title : str; default='{path}'
        the caption template (see ``case_title``), e.g. '{legend}; {label}'
        (the label has the mode frequency/load step); None for no title
    **kwargs
        ``save_views`` keywords used for every case (not icase/title)

    Returns
    -------
    png_filenames : list[str]
        the images that were written, in case order

    Notes
    -----
    Use the same min_value/max_value (or a camera from ``save_camera``) to
    compare the pictures.
    """
    for key in ('icase', 'title'):
        if key in kwargs:
            raise ValueError(f'{key!r} is set by save_cases (use cases/title)')
    icases = find_cases(gui, cases)
    if title is not None:
        # check the template before rendering anything
        case_title(gui, icases[0], title)
    base, ext = os.path.splitext(png_filename)
    filenames = []
    for icase in icases:
        titlei = None if title is None else case_title(gui, icase, title)
        filenames.extend(save_views(gui, f'{base}_case{icase}{ext}', icase=icase,
                                    title=titlei, **kwargs))
    return filenames


def load_custom_results(gui: MainWindow, csv_filename: str, location: str) -> list[int]:
    """
    Loads a CSV of node or element values as fringe cases (the GUI's
    File > Load Custom Results), e.g. allowables or margins from another tool.

    Parameters
    ----------
    csv_filename : str
        a delimited text file; the first column is the node/element id and
        a '#' header names the other columns, e.g.::

            # eid, allowable, margin
            1, 40000., 0.2
    location : str
        'node' or 'centroid'

    Returns
    -------
    icases : list[int]
        the new cases, one per column including the id column ('index');
        use them (or their column names with ``find_case``) in
        ``calculator_case``

    Notes
    -----
    The rows are matched to the model by id; missing ids are NaN.
    """
    if location not in {'node', 'centroid'}:
        raise ValueError(f"location={location!r}; use 'node' or 'centroid'")
    if not os.path.exists(csv_filename):
        raise FileNotFoundError(csv_filename)
    icases0 = set(gui.result_cases)
    restype = 'node' if location == 'node' else 'element'
    gui.load_actions.on_load_custom_results(str(csv_filename), restype=restype,
                                            stop_on_failure=True)
    icases = sorted(set(gui.result_cases) - icases0)
    if not icases:
        raise RuntimeError(f'no result cases were loaded from {csv_filename!r}')
    return icases


def _join_images(filenames: list[str], out_filename: str, ncols: int, padding: int,
                 background: tuple[float, float, float]) -> None:
    """
    Joins same-format PNGs into a grid (row 0 on top) with vtkImageAppend.

    Notes
    -----
    VTK images start at the bottom-left, so the rows are stacked bottom-up.
    Every tile is padded to the largest tile size (magnify can differ).
    """
    images = []
    for filename in filenames:
        reader = vtkPNGReader()
        reader.SetFileName(filename)
        reader.Update()
        image = vtkImageData()
        image.DeepCopy(reader.GetOutput())
        images.append(image)
    ncomponents = max(image.GetNumberOfScalarComponents() for image in images)
    nx = max(image.GetDimensions()[0] for image in images) + padding
    ny = max(image.GetDimensions()[1] for image in images) + padding
    fill = [255. * value for value in background] + [255.]

    def pad(image: vtkImageData) -> vtkImageData:
        """centers an image in an nx x ny tile of the background color"""
        dims = image.GetDimensions()
        x0 = (nx - dims[0]) // 2
        y0 = (ny - dims[1]) // 2
        canvas = vtkImageCanvasSource2D()
        canvas.SetScalarTypeToUnsignedChar()
        canvas.SetNumberOfScalarComponents(ncomponents)
        canvas.SetExtent(0, nx - 1, 0, ny - 1, 0, 0)
        canvas.SetDrawColor(*fill[:ncomponents])
        canvas.FillBox(0, nx - 1, 0, ny - 1)
        if image.GetNumberOfScalarComponents() != ncomponents:
            # RGB -> RGBA (the tiles all come from the same window, so rare)
            extract = vtkImageExtractComponents()
            extract.SetInputData(image)
            extract.SetComponents(0, 1, 2)
            extract.Update()
            image = extract.GetOutput()
        canvas.DrawImage(x0, y0, image)
        canvas.Update()
        out = vtkImageData()
        out.DeepCopy(canvas.GetOutput())
        return out

    padded = [pad(image) for image in images]
    nrows = (len(padded) + ncols - 1) // ncols
    blank = vtkImageCanvasSource2D()
    blank.SetScalarTypeToUnsignedChar()
    blank.SetNumberOfScalarComponents(ncomponents)
    blank.SetExtent(0, nx - 1, 0, ny - 1, 0, 0)
    blank.SetDrawColor(*fill[:ncomponents])
    blank.FillBox(0, nx - 1, 0, ny - 1)
    blank.Update()

    rows = vtkImageAppend()
    rows.SetAppendAxis(1)
    for irow in reversed(range(nrows)):
        row = vtkImageAppend()
        row.SetAppendAxis(0)
        for icol in range(ncols):
            itile = irow * ncols + icol
            row.AddInputData(padded[itile] if itile < len(padded) else blank.GetOutput())
        row.Update()
        row_image = vtkImageData()
        row_image.DeepCopy(row.GetOutput())
        rows.AddInputData(row_image)
    rows.Update()

    writer = IMAGE_WRITERS[os.path.splitext(out_filename)[1].lower()]()
    writer.SetFileName(out_filename)
    if ncomponents == 4 and not isinstance(writer, vtkPNGWriter):
        # JPEG/BMP have no alpha
        extract = vtkImageExtractComponents()
        extract.SetInputConnection(rows.GetOutputPort())
        extract.SetComponents(0, 1, 2)
        writer.SetInputConnection(extract.GetOutputPort())
    else:
        writer.SetInputConnection(rows.GetOutputPort())
    writer.Write()


def take_screenshots(input_filename: str | Any,
                     png_filename: str,
                     output_filename: Optional[str]=None,
                     input_format: Optional[str]=None,
                     views: Optional[list[str]]=None,
                     icase: Optional[int | str]=None,
                     zoom: float=1.0,
                     width: int=1600, height: int=1000,
                     magnify: int=1,
                     background: Optional[tuple[float, float, float]]=None,
                     show_text: bool=False,
                     opacity: Optional[float | dict[str, float]]=None,
                     show_min_max: bool=False,
                     groups: Optional[dict[str, np.ndarray]]=None,
                     groups_by_property: bool=False,
                     group_property_ids: Optional[dict[str, np.ndarray]]=None,
                     hidden_actors: Optional[list[str]]=None,
                     gui: Optional[MainWindow]=None,
                     **kwargs: Any) -> list[str]:
    """
    Loads a model (and optionally results) and saves a picture per view.

    ``load_model`` + ``save_views`` in one call; see them for the
    parameters.  To make more pictures of the same model without
    reloading it, call ``save_views`` on the returned/passed ``gui``.

    Parameters
    ----------
    input_filename / output_filename / input_format
        see ``load_model`` (input_filename may be a model object)
    width / height : int; default=1600/1000
        the image size in pixels (before magnification)
    gui : MainWindow; default=None
        reuse an existing (headless) GUI; the model is reloaded
    kwargs : dict
        more ``save_views`` arguments (legend range/colormap, icase_disp,
        deflection_scale, icase_vector, arrow_scale, highlights, camera,
        clip, clip_box, clip_box_axes, clip_box_origin, clip_box_rotations,
        clip_box_pivot, clip_mode, show_clip_outlines)
    other parameters
        see ``save_views``

    Returns
    -------
    png_filenames : list[str]
        the images that were written

    """
    if views is None:
        views = ['iso']
    for view in views:
        parse_view(view)
    if show_min_max and icase is None:
        raise ValueError('show_min_max=True requires icase')

    if gui is None:
        gui = create_headless_gui(width=width, height=height)
    load_model(gui, input_filename, output_filename=output_filename,
               input_format=input_format)
    return save_views(
        gui, png_filename, views=views, icase=icase, zoom=zoom,
        width=width, height=height, magnify=magnify, background=background,
        show_text=show_text, opacity=opacity, show_min_max=show_min_max,
        groups=groups, groups_by_property=groups_by_property,
        group_property_ids=group_property_ids, hidden_actors=hidden_actors,
        **kwargs)


def _float_list(nvalues: int) -> Callable[[str], list[float]]:
    """an argparse type for 'a,b,c' with nvalues floats"""
    def parse(text: str) -> list[float]:
        try:
            values = [float(value) for value in text.split(',')]
        except ValueError:
            raise argparse.ArgumentTypeError(f'{text!r} must be {nvalues} comma-separated floats')
        if len(values) != nvalues:
            raise argparse.ArgumentTypeError(f'{text!r} must be {nvalues} comma-separated floats')
        return values
    return parse


def _clip_box_kwargs(args: argparse.Namespace) -> dict[str, Any]:
    """
    the save_views clip box arguments from --clip_box, --clip_box_angles,
    --clip_box_rotate, and --clip_box_pivot
    """
    is_rotated = bool(args.clip_box_rotate) or args.clip_box_angles is not None
    if args.clip_box is None:
        if is_rotated or args.clip_box_pivot != 'box':
            raise ValueError('--clip_box_angles/--clip_box_rotate/--clip_box_pivot '
                             'require --clip_box')
        return {}
    if args.clip_box_rotate and args.clip_box_angles is not None:
        raise ValueError('use --clip_box_angles or --clip_box_rotate, not both')
    if args.clip_box_angles is not None:
        rotations = euler_rotations(args.clip_box_angles)
    else:
        rotations = [(values[:3], values[3]) for values in args.clip_box_rotate or []]
    pivot: str | list[float] = args.clip_box_pivot
    if pivot not in ('box', 'model'):
        pivot = _float_list(3)(pivot)
    return {'clip_box': args.clip_box, 'clip_box_rotations': rotations,
            'clip_box_pivot': pivot}


def _parse_opacity(opacity_strs: Optional[list[str]]) -> Optional[dict[str, float]]:
    """parses ['0.3', 'caero=0.5'] into {'main': 0.3, 'caero': 0.5}"""
    if not opacity_strs:
        return None
    opacity = {}
    for opacity_str in opacity_strs:
        name, sep, value = opacity_str.rpartition('=')
        opacity[name if sep else 'main'] = float(value)
    return opacity


def parse_groups(group_strs: Optional[list[str]]) -> Optional[dict[str, np.ndarray]]:
    """parses ['skin=1:5000,6000'] into {'skin': array([1, ..., 5000, 6000])}"""
    if not group_strs:
        return None
    groups = {}
    for group_str in group_strs:
        name, sep, ids_str = group_str.partition('=')
        if not sep:
            raise ValueError(f'group={group_str!r} must be NAME=IDS (e.g., skin=1:5000,6000)')
        groups[name] = parse_patran_syntax(ids_str.replace(',', ' '))
    return groups


def _case_type(value: str) -> int | str:
    """argparse type: an icase number or the case text"""
    return int(value) if value.strip().lstrip('-').isdigit() else value


def _parse_ids(ids_str: Optional[str]) -> Optional[np.ndarray]:
    """parses '10:20,35' (Patran syntax) into ids"""
    if not ids_str:
        return None
    return parse_patran_syntax(ids_str.replace(',', ' '))


def _read_point_values(csv_filename: str) -> tuple[dict[int, float], dict[int, float]]:
    """
    Reads 'id,value[,color]' rows (a header row and '#' comments are skipped)

    Returns
    -------
    values : dict[int, float]
        {id: value}
    colors : dict[int, float]
        {id: color value}; empty without a third column
    """
    values = {}
    colors = {}
    with open(csv_filename, 'r', encoding='utf-8') as csv_file:
        for iline, line in enumerate(csv_file):
            line = line.split('#')[0].strip()
            if not line:
                continue
            fields = [field.strip() for field in line.replace(';', ',').split(',')]
            try:
                key = int(fields[0])
                vals = [float(field) for field in fields[1:3]]
            except ValueError:
                if iline == 0:
                    continue  # a header
                raise ValueError(f'{csv_filename}: line {iline + 1} {line!r} is not id,value[,color]')
            if not vals:
                raise ValueError(f'{csv_filename}: line {iline + 1} {line!r} has no value')
            values[key] = vals[0]
            if len(vals) > 1:
                colors[key] = vals[1]
    if not values:
        raise ValueError(f'{csv_filename} has no id,value rows')
    if colors and len(colors) != len(values):
        raise ValueError(f'{csv_filename}: the color column must be on every row or none')
    return values, colors


def _parse_point_scales(scale_strs: Optional[list[str]],
                        args: Optional[argparse.Namespace]=None) -> Optional[dict[str, dict]]:
    """
    parses ['cbrt', 'conm2=log'] into {'conm2': {'scale': 'cbrt'}, ...}; no
    name -> 'conm2'; the --point_* options apply to every actor
    """
    if not scale_strs:
        if args is not None and _has_point_options(args):
            raise ValueError('the --point_* options need --point_scale')
        return None
    point_scales = {}
    for scale_str in scale_strs:
        # the name is before the first '=' (an 'expr:' scale may contain '=')
        name, sep, scale = scale_str.partition('=')
        if not sep or ':' in name or not name.isidentifier():
            name, scale = 'conm2', scale_str
        try:
            validate_scale(scale)
        except ValueError as error:
            raise ValueError(f'point_scale={scale_str!r}: {error}') from error
        point_scales[name] = {'scale': scale}
    if args is None:
        return point_scales
    options = {}
    if args.point_size is not None:
        options['size'] = args.point_size
    if args.point_min_size is not None:
        options['min_size'] = args.point_min_size
    if args.point_value_range is not None:
        options['value_range'] = tuple(args.point_value_range)
    if args.point_values is not None:
        values, colors = _read_point_values(args.point_values)
        options['value'] = values
        if colors:
            options['color'] = colors
    if args.point_color is not None:
        if args.point_color == 'value':
            options['color'] = 'value'
        elif args.point_color == 'none':
            options.pop('color', None)
    if args.point_colormap is not None:
        options['colormap'] = args.point_colormap
    if args.point_color_range is not None:
        options['color_range'] = tuple(args.point_color_range)
    if args.point_color_scale is not None:
        options['color_scale'] = args.point_color_scale
    if args.point_legend_title is not None:
        options['legend_title'] = args.point_legend_title
    if args.no_point_legend:
        options['show_legend'] = False
    for name in point_scales:
        point_scales[name].update(options)
        point_scales[name] = point_scaling_options(point_scales[name])
    return point_scales


def _has_point_options(args: argparse.Namespace) -> bool:
    """were any --point_* options (other than --point_scale) used"""
    return any(getattr(args, key) is not None for key in (
        'point_size', 'point_min_size', 'point_value_range', 'point_values', 'point_color',
        'point_colormap', 'point_color_range', 'point_color_scale',
        'point_legend_title')) or args.no_point_legend


def _parse_bcs(bcs_str: Optional[str]) -> Optional[list[str]]:
    """'all' or 'spc,rbe' -> the save_views boundary_conditions"""
    if not bcs_str:
        return None
    if bcs_str == 'all':
        return list(BOUNDARY_CONDITIONS)
    return [kind.strip() for kind in bcs_str.split(',') if kind.strip()]


def _merge_ids(ids1: Optional[np.ndarray], ids2: Optional[np.ndarray]) -> Optional[np.ndarray]:
    """the union of two optional id arrays (None if both are None)"""
    if ids1 is None:
        return ids2
    if ids2 is None:
        return ids1
    return np.union1d(ids1, ids2)


def _parse_coords(coords_str: Optional[str]) -> Optional[list[int] | str]:
    """parses 'all' or '0,1,5' (Patran syntax) into the save_views coords"""
    if not coords_str:
        return None
    if coords_str == 'all':
        return 'all'
    return [int(cid) for cid in _parse_ids(coords_str)]


def _animation_kwargs(args: argparse.Namespace) -> Optional[dict[str, Any]]:
    """the save_views animation dict from --gif and the --anim_* options"""
    animation = {
        'profile': args.anim_profile, 'time': args.anim_time, 'fps': args.anim_fps,
        'nrepeat': args.anim_nrepeat, 'icase_disp_end': args.anim_disp_end,
        'icase_fringe_end': args.anim_case_end, 'delta': args.anim_delta,
    }
    animation = {key: value for key, value in animation.items() if value is not None}
    if args.anim_phase:
        animation['phase'] = True
    if args.anim_fringe:
        animation['animate_fringe'] = True
    # any --anim_* option implies --gif
    if not args.gif and not animation:
        return None
    return animation


def _explode_kwargs(args: argparse.Namespace) -> Optional[dict[str, Any]]:
    """the save_views explode dict from --explode and the --explode_* options"""
    is_option = (args.explode_factor is not None or args.explode_axis is not None or
                 args.no_explode_labels)
    if args.explode is None:
        if is_option:
            raise ValueError('--explode_factor/--explode_axis/--no_explode_labels '
                             'require --explode')
        return None
    explode: dict[str, Any] = {'by': args.explode, 'labels': not args.no_explode_labels}
    if args.explode_factor is not None:
        explode['factor'] = args.explode_factor
    if args.explode_axis is not None:
        explode['axis'] = args.explode_axis
    return explode


def _json_default(value: Any) -> Any:
    """json.dumps fallback for numpy scalars/arrays"""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f'{type(value).__name__} is not JSON serializable')


def _region_element_ids(gui: MainWindow,
                        groups_eid: Optional[dict[str, np.ndarray]],
                        groups_pid: Optional[dict[str, np.ndarray]]) -> Optional[np.ndarray]:
    """the union of the --group/--group_pid element ids (None: no groups)"""
    eids = list((groups_eid or {}).values())
    eids += [get_property_element_ids(gui, pids) for pids in (groups_pid or {}).values()]
    if not eids:
        return None
    return np.unique(np.hstack(eids))


def _build_parser() -> argparse.ArgumentParser:
    """the ``python -m pyNastran.gui.headless`` arguments"""
    parser = argparse.ArgumentParser(
        prog='pyNastranGUI_headless',
        description='Saves pictures of a model without opening the GUI.')
    parser.add_argument('input', nargs='?', default=None,
                        help='geometry file (e.g., model.bdf); optional with --recipe')
    parser.add_argument('results', nargs='?', default=None,
                        help='results file (e.g., model.op2)')
    parser.add_argument('-o', '--png', default=None,
                        help='image filename (default=<input>.png)')
    parser.add_argument('-f', '--format', default=None,
                        help='GUI input format; required if the extension is ambiguous '
                        '(default: guess like pyNastranGUI; .bdf/.op2 -> nastran)')
    # comma separated because argparse treats '-y' as a flag
    parser.add_argument('--view', default='iso',
                        help=f"comma separated camera views {list(VIEWS)} or directions from the "
                        "model to the camera (dx:dy:dz, e.g. 1:-2:0.5); use --view=-y for a leading '-' "
                        '(default=iso)')
    parser.add_argument('--case', type=_case_type, default=None,
                        help="result case to fringe: icase or text, e.g. 'von Mises; Subcase 2' "
                        '(default=geometry only)')
    parser.add_argument('--disp_case', type=_case_type, default=None,
                        help='displacement case (icase or text) that deflects the model')
    parser.add_argument('--scale', type=float, default=None,
                        help='true deflection scale factor (default=GUI auto scale)')
    parser.add_argument('--vector_case', type=_case_type, default=None,
                        help='3-component case (icase or text) drawn as arrows')
    parser.add_argument('--arrow_scale', type=float, default=None,
                        help='arrow scale factor (default=GUI auto scale)')
    parser.add_argument('--min', type=float, default=None, dest='min_value',
                        help='legend min of --case')
    parser.add_argument('--max', type=float, default=None, dest='max_value',
                        help='legend max of --case')
    parser.add_argument('--colormap', default='viridis', choices=colormap_keys,
                        help='legend colormap of --case (default=viridis)')
    parser.add_argument('--above_color', nargs=3, type=float, default=None,
                        metavar=('R', 'G', 'B'),
                        help='color in [0, 1] of values above --max (default=clip to the end color)')
    parser.add_argument('--below_color', nargs=3, type=float, default=None,
                        metavar=('R', 'G', 'B'),
                        help='color in [0, 1] of values below --min (default=clip to the end color)')
    parser.add_argument('--nlabels', type=int, default=None, help='number of legend labels')
    parser.add_argument('--ncolors', type=int, default=None, help='number of legend colors')
    parser.add_argument('--data_format', default=None,
                        help="legend value format; e.g., '%%.3f'")
    parser.add_argument('--highlight_nodes', default=None, metavar='NIDS',
                        help="nodes to highlight/label using Patran syntax; e.g., '10:20,35'")
    parser.add_argument('--highlight_elements', default=None, metavar='EIDS',
                        help="elements to highlight/label using Patran syntax; e.g., '100:110'")
    parser.add_argument('--no_highlight_labels', action='store_true',
                        help='highlight without the id labels')
    parser.add_argument('--highlight_color', nargs=3, type=float, default=[1., 0., 1.],
                        metavar=('R', 'G', 'B'),
                        help='highlight/label color in [0, 1] (default=1 0 1, magenta)')
    parser.add_argument('--camera', default=None, metavar='JSON',
                        help='use a saved camera (see --save_camera) instead of --view')
    parser.add_argument('--fit_camera', action='store_true',
                        help="keep --camera's direction, but fit each group/clipped region")
    parser.add_argument('--save_camera', default=None, metavar='JSON',
                        help='write the camera of the first image to a json file')
    parser.add_argument('--clip', action='append', default=None,
                        help="section plane; keep 'x>100', 'z<0', or 'ox,oy,oz,nx,ny,nz' "
                        '(the normal side) (repeatable)')
    parser.add_argument('--clip_box', type=_float_list(6), default=None,
                        metavar='XMIN,XMAX,YMIN,YMAX,ZMIN,ZMAX',
                        help='keep the inside of a box (global frame; its outline is drawn)')
    parser.add_argument('--clip_box_angles', type=_float_list(3), default=None,
                        metavar='RX,RY,RZ',
                        help="rotate --clip_box like the Clipping menu's Rotate X/Y/Z: "
                        'absolute angles (deg) about the global X, then Y, then Z axes '
                        'through --clip_box_pivot')
    parser.add_argument('--clip_box_pivot', default='box', metavar='box|model|X,Y,Z',
                        help="what the box rotations turn about: 'box' (its center; "
                        "default), 'model' (the middle of the model bounds), or a point")
    parser.add_argument('--clip_box_rotate', type=_float_list(4), action='append', default=None,
                        metavar='AX,AY,AZ,ANGLE',
                        help='rotate --clip_box about --clip_box_pivot by ANGLE (deg) about the '
                        '(AX,AY,AZ) axis (repeatable; applied in order)')
    parser.add_argument('--no_clip_outlines', action='store_true',
                        help="don't draw the --clip/--clip_box outlines (they still clip)")
    parser.add_argument('--clip_mode', choices=CLIP_MODES, default='cut',
                        help="'cut' slices through the elements; 'elements' shows whole "
                        'elements by centroid (shows solid faces inside the model) (default=cut)')
    parser.add_argument('--zoom', type=float, default=1.0,
                        help='zoom after fitting the model; >1 is closer (default=1.0)')
    parser.add_argument('--list_cases', action='store_true',
                        help='print the result cases and exit')
    parser.add_argument('--size', nargs=2, type=int, default=[1600, 1000],
                        metavar=('WIDTH', 'HEIGHT'), help='image size (default=1600 1000)')
    parser.add_argument('--magnify', type=int, default=1, help='resolution multiplier')
    parser.add_argument('--quality', choices=list(RENDER_QUALITIES), default='normal',
                        help="render preset: draft (fast, no anti-aliasing), normal "
                             "(GUI settings), high (8x multisampling, magnify>=2)")
    parser.add_argument('--shrink', type=float, default=None,
                        help='draw each element shrunk about its centroid by this factor '
                             'in (0, 1], e.g. 0.8; default: no shrink')
    parser.add_argument('--lighting', choices=list(LIGHTING_MODES), default=None,
                        help="'shaded' (headlight), 'auto' (flat when a fringe is shown, "
                             "so colors match the legend), 'flat' (exact colors); "
                             "default: the GUI's setting")
    parser.add_argument('--jpeg_quality', type=int, default=None,
                        help='JPEG quality in [0, 100] for .jpg output (default: the preset)')
    parser.add_argument('--background', nargs=3, type=float, default=None,
                        metavar=('R', 'G', 'B'),
                        help="background color in [0, 1] (default=GUI setting); e.g., 1 1 1 is white")
    parser.add_argument('--text', action='store_true',
                        help='show the corner text when plotting a case')
    parser.add_argument('--min_max', action='store_true',
                        help='label the min/max locations of --case')
    parser.add_argument('--opacity', action='append', default=None,
                        help="opacity in [0, 1]: '0.3' (main model) or 'caero=0.5' (repeatable)")
    parser.add_argument('--group', action='append', default=None, metavar='NAME=EIDS',
                        help="element group using Patran syntax; e.g., 'skin=1:5000,6000' (repeatable)")
    parser.add_argument('--group_pid', action='append', default=None, metavar='NAME=PIDS',
                        help="property group using Patran syntax; e.g., 'spar=10:12' (repeatable)")
    parser.add_argument('--hide', default=None,
                        help="comma separated actors to hide; e.g., 'caero,conm2'")
    parser.add_argument('--groups_by_property', action='store_true',
                        help='one image per property id')

    display = parser.add_argument_group('display')
    display.add_argument('--title', default=None, help='caption text on each image')
    display.add_argument('--title_size', type=int, default=18,
                         help='caption font size in pixels (default=18)')
    display.add_argument('--legend_title', default=None,
                         help="legend title of --case (default: the result's)")
    legend_dir = display.add_mutually_exclusive_group()
    legend_dir.add_argument('--legend_horizontal', dest='legend_horizontal',
                            action='store_true', default=None,
                            help='legend along the bottom (default: the GUI setting)')
    legend_dir.add_argument('--legend_vertical', dest='legend_horizontal',
                            action='store_false', help='legend up the right side')
    display.add_argument('--legend_reverse', action='store_true',
                         help='flip the colormap (high values get the low-end color)')
    display.add_argument('--labelsize', type=int, default=None,
                         help='legend label size of --case')
    display.add_argument('--legend_text_size', type=int, default=None,
                         help='legend font size in pixels in [0, 72]; 0 fits the bar '
                         "(default: the GUI's)")
    colors = display.add_mutually_exclusive_group()
    colors.add_argument('--discrete_colors', dest='discrete_colors',
                        action='store_true', default=None,
                        help='fringe in --ncolors constant bands (default: the GUI setting)')
    colors.add_argument('--smooth_colors', dest='discrete_colors', action='store_false',
                        help='smoothly blended fringe')
    edges = display.add_mutually_exclusive_group()
    edges.add_argument('--edges', dest='edges', action='store_true', default=None,
                       help='draw the element edges (default: the GUI setting)')
    edges.add_argument('--no_edges', dest='edges', action='store_false',
                       help="don't draw the element edges")
    display.add_argument('--line_width', type=float, default=None,
                         help="line width in pixels of the main model (default: the GUI's)")
    display.add_argument('--roll', type=float, default=0.,
                         help='degrees to turn the camera about its view direction (default=0)')
    projection = display.add_mutually_exclusive_group()
    projection.add_argument('--parallel', dest='parallel_projection',
                            action='store_true', default=None,
                            help='orthographic projection (default: the camera setting)')
    projection.add_argument('--perspective', dest='parallel_projection',
                            action='store_false', help='perspective projection')
    display.add_argument('--free_edges', action='store_true',
                         help='draw the free edges of the model in red')
    display.add_argument('--coords', default=None, metavar='all|CIDS',
                         help="coordinate system triads to show: 'all' or Patran syntax, "
                         "e.g. '0,1,5'")
    display.add_argument('--label_ids', choices=AUTO_LABEL_MODES, default=None,
                         help='label every node/element id in each image region (a --group '
                         'and the --clip side) when it holds at most --max_auto_labels ids')
    display.add_argument('--max_auto_labels', type=int, default=200,
                         help='the largest region --label_ids labels (default=200)')
    display.add_argument('--bcs', default=None, metavar='KINDS',
                         help=f"boundary conditions from the deck: comma separated "
                         f"{list(BOUNDARY_CONDITIONS)} or 'all' (SPC/SUPORT grids with DOFs, "
                         'RBE lines, CONM2 points)')
    display.add_argument('--bc_subcase', type=int, default=None,
                         help='the subcase whose SPC=/SUPORT1= sets --bcs draws '
                         '(default: every set in case control)')
    display.add_argument('--shell_normals', action='store_true',
                         help='fringe shells whose normal is flipped relative to their '
                         'neighbors (1) and highlight them (unless --case is given)')
    display.add_argument('--undeformed', action='store_true',
                         help='draw the undeformed shape (gray wireframe) behind the deflected one')
    display.add_argument('--point_scale', action='append', default=None,
                         metavar='[NAME=]SCALE',
                         help=f'draw a point actor as spheres sized by its value; SCALE in '
                         f"{SCALE_NAMES}; NAME defaults to conm2 (mass), e.g. 'cbrt', "
                         f"'power:0.5', 'expr:sqrt(abs(v))' (repeatable)")
    display.add_argument('--point_size', type=float, default=None,
                         help='largest sphere radius / model size (default: 0.03)')
    display.add_argument('--point_min_size', type=float, default=None,
                         help='smallest drawn radius / largest radius in [0, 1] '
                         '(default: 0.1 for range, else 0)')
    display.add_argument('--point_value_range', type=float, nargs=2, default=None,
                         metavar=('VMIN', 'VMAX'),
                         help='clip the point values to this range (the ends of the range scale)')
    display.add_argument('--point_values', default=None, metavar='CSV',
                         help='id,value[,color] rows (e.g. CONM2 ids); points without a row '
                         'are not drawn; a third column colors the spheres')
    display.add_argument('--point_color', choices=('value', 'none'), default=None,
                         help='color the spheres by their value (or not)')
    display.add_argument('--point_colormap', default=None,
                         help="the point colormap (default: the GUI's)")
    display.add_argument('--point_color_range', type=float, nargs=2, default=None,
                         metavar=('MIN', 'MAX'), help='the point color range')
    display.add_argument('--point_color_scale', choices=COLOR_SCALES, default=None,
                         help='linear or log (log10) point colors')
    display.add_argument('--point_legend_title', default=None,
                         help='the point legend title (default: the actor name)')
    display.add_argument('--no_point_legend', action='store_true',
                         help="don't draw the point color legend")

    anim = parser.add_argument_group('animation (any --anim_* option implies --gif)')
    anim.add_argument('--gif', action='store_true',
                      help='write an animated .gif per view/group of --disp_case '
                      '(or a displacement --case); needs imageio')
    anim.add_argument('--anim_profile', choices=ANIMATION_PROFILES, default=None,
                      help=f"deflection cycle (default={ANIMATION_DEFAULTS['profile']!r})")
    anim.add_argument('--anim_time', type=float, default=None,
                      help=f"gif length in seconds (default={ANIMATION_DEFAULTS['time']})")
    anim.add_argument('--anim_fps', type=int, default=None,
                      help=f"frames per second (default={ANIMATION_DEFAULTS['fps']})")
    anim.add_argument('--anim_nrepeat', type=int, default=None,
                      help='0 loops forever; n plays n times (default=0)')
    anim.add_argument('--anim_phase', action='store_true',
                      help='animate a complex result through 0-360 degrees of phase')
    anim.add_argument('--anim_fringe', action='store_true',
                      help='scale the fringe with the deflection')
    anim.add_argument('--anim_disp_end', type=_case_type, default=None,
                      help='time steps: animate from --disp_case to this case')
    anim.add_argument('--anim_case_end', type=_case_type, default=None,
                      help='time steps: the fringe goes from --case to this case')
    anim.add_argument('--anim_delta', type=int, default=None,
                      help='time steps: the icase stride (default: the next case with the same title)')

    explode = parser.add_argument_group('exploded view')
    explode.add_argument('--explode', nargs='?', const='property', default=None,
                         choices=['property', 'material'],
                         help='move the property (default) or material groups apart')
    explode.add_argument('--explode_factor', type=float, default=None,
                         help=f"how far apart (default={EXPLODE_DEFAULTS['factor']})")
    explode.add_argument('--explode_axis', type=_float_list(3), default=None, metavar='X,Y,Z',
                         help='stack the groups along this axis (default: out from the center)')
    explode.add_argument('--no_explode_labels', action='store_true',
                         help="don't label the groups")

    envelope = parser.add_argument_group('envelope')
    envelope.add_argument('--envelope', choices=ENVELOPE_MODES, default=None,
                          help='fringe the envelope of --envelope_cases instead of --case '
                          '(also adds a controlling-case case)')
    envelope.add_argument('--envelope_controlling', action='store_true',
                          help='fringe which case controls the envelope and print the '
                          'count per case')
    envelope.add_argument('--controlling_by', choices=CONTROLLING_BY, default='auto',
                          help="--envelope_controlling numbers: subcase id, 1-based index, "
                          "or icase (default=auto: subcase if they differ, else index)")
    envelope.add_argument('--envelope_cases', default=None, metavar='ICASES',
                          help="the cases to envelope: icases using Patran syntax (e.g., '10:20,25') "
                          "or case text matching several cases (e.g., 'von Mises; Plate')")

    calc = parser.add_argument_group('difference / calculator (Result Calculator fringes)')
    calc.add_argument('--results_b', default=None, metavar='RESULTS_B',
                      help='a second results file of the same model (e.g., rev B); '
                      'its cases are added after the first file\'s')
    calc.add_argument('--diff', action='store_true',
                      help='fringe B - A: --case is found in the first results file and '
                      'matched by title/path in --results_b')
    calc.add_argument('--diff_relative', action='store_true',
                      help='with --diff: 100 * (B - A) / max(|A|)')
    calc.add_argument('--calc', default=None, metavar='EXPRESSION',
                      help="fringe a calculator expression of r<icase>, x, y, z, nid, eid; "
                      "e.g., 'sqrt(r12**2 + r13**2)' or 'r200 - r53'")
    calc.add_argument('--calc_name', default='result',
                      help='legend title of --calc (default=result)')

    tiles = parser.add_argument_group('tiles (one image with a picture per case or view)')
    tiles.add_argument('--tile_cases', default=None, metavar='ICASES',
                       help="one tile per case using Patran syntax; e.g., '5,9,12' "
                       '(titled by the case; first --view)')
    tiles.add_argument('--tile_views', default=None, metavar='VIEWS',
                       help="one tile per view; e.g., 'iso,+z,-y' (with --case); "
                       "use --tile_views=-y,iso for a leading '-'")
    tiles.add_argument('--ncols', type=int, default=2, help='tiles per row (default=2)')
    tiles.add_argument('--tile_size', nargs=2, type=int, default=[800, 500],
                       metavar=('WIDTH', 'HEIGHT'), help='size of each tile (default=800 500)')

    options = parser.add_argument_group(
        'result options (the results sidebar: coordinate system, components, plies)')
    options.add_argument('--transform', default=None, metavar='CID|NAME',
                         help="coordinate system of the --case components: a coord id "
                         "(0=Global; cylindrical -> R/theta/Z), 'Material', or 'Coord N'")
    options.add_argument('--component', default=None, metavar='NAMES',
                         help="comma separated methods of --case; e.g., 'Tx' (with "
                         "--transform <cylindrical cid>: the radial deflection), 'Top'")
    options.add_argument('--layer', default=None, metavar='PLIES',
                         help="composite ply ids of --case using Patran syntax; e.g., "
                         "'1:10,12' (missing plies are skipped)")
    options.add_argument('--derivation', default=None, metavar='METHOD',
                         help="how layers/components reduce to one value; e.g., 'Max', "
                         "'Absolute Max', 'Mean'")
    options.add_argument('--nodal_combine', default=None, metavar='METHOD',
                         help="'Centroid' or a nodal averaging; e.g., 'Mean'")
    options.add_argument('--custom_results', action='append', default=None,
                         metavar='node|centroid:CSV',
                         help="load a CSV of id,value columns as fringe cases (repeatable); "
                         "e.g., 'centroid:allowables.csv' (use them in --calc)")

    loop = parser.add_argument_group('several cases (one image per case)')
    loop.add_argument('--cases', default=None, metavar='ICASES|TEXT',
                      help="icases using Patran syntax ('12:20') or case text matching "
                      "several cases ('Eigenvector'); the images are <png>_case<icase>")
    loop.add_argument('--cases_title', default='{path}', metavar='FORMAT',
                      help="caption of each --cases image: {title}, {path}, {legend}, "
                      "{label}, {subcase}, {subtitle}, {icase} (default='{path}')")

    batch = parser.add_argument_group('recipes and watching')
    batch.add_argument('--recipe', default=None, metavar='JSON',
                       help='make every picture of a JSON recipe (see headless_recipe); '
                       'input/results replace the recipe\'s (e.g., rev B)')
    batch.add_argument('--output_dir', default=None,
                       help="--recipe image folder (default=the recipe's output_dir, else cwd)")
    batch.add_argument('--watch', action='store_true',
                       help='remake the images whenever the input/results/recipe files change '
                       '(Ctrl+C to stop)')
    batch.add_argument('--watch_interval', type=float, default=2.0,
                       help='seconds between --watch checks (default=2.0)')

    query = parser.add_argument_group('queries (print JSON for --case and exit)')
    query.add_argument('--probe_nodes', default=None, metavar='NIDS',
                       help="values at nodes using Patran syntax; e.g., '10:20'")
    query.add_argument('--probe_elements', default=None, metavar='EIDS',
                       help="values at elements using Patran syntax; e.g., '100:110'")
    query.add_argument('--probe_xyz', type=_float_list(3), action='append', default=None,
                       metavar='X,Y,Z', help='values nearest a point (repeatable)')
    query.add_argument('--stats', action='store_true',
                       help='statistics of --case over the --group/--group_pid elements '
                       '(union) and the --clip side (default: the whole model)')
    return parser


def _check_args(args: argparse.Namespace) -> None:
    """argument combinations argparse can't check"""
    is_probe = (args.probe_nodes is not None or args.probe_elements is not None or
                args.probe_xyz is not None)
    is_case = args.case is not None or args.envelope is not None or args.calc is not None
    if args.input is None and args.recipe is None:
        raise ValueError('the input file is required (unless --recipe has one)')
    if args.recipe is not None:
        used = [flag for flag, value in (
            ('--case', args.case), ('--cases', args.cases), ('--envelope', args.envelope),
            ('--calc', args.calc), ('--tile_cases', args.tile_cases),
            ('--tile_views', args.tile_views), ('--png', args.png),
            ('--results_b', args.results_b), ('--custom_results', args.custom_results))
            if value is not None]
        if used or args.list_cases or args.stats or is_probe:
            raise ValueError(f'--recipe sets the pictures; remove {used or "the query"}')
    elif args.output_dir is not None:
        raise ValueError('--output_dir requires --recipe (use -o otherwise)')
    if args.watch and (args.list_cases or args.stats or is_probe):
        raise ValueError('--watch makes images; it can not be used with queries')
    if args.cases is not None:
        if is_case or args.diff:
            raise ValueError('use --cases or --case/--envelope/--calc/--diff, not several')
        if args.tile_cases is not None or args.tile_views is not None:
            raise ValueError('use --cases or tiles, not both')
        if args.stats or is_probe:
            raise ValueError('--probe_*/--stats need one --case, not --cases')
    is_options = any(value is not None for value in (
        args.transform, args.component, args.layer, args.derivation, args.nodal_combine))
    if is_options and not (is_case or args.cases is not None):
        raise ValueError('--transform/--component/--layer/--derivation/--nodal_combine '
                         'require --case or --cases')
    if args.envelope_controlling and args.envelope is None:
        raise ValueError('--envelope_controlling requires --envelope')
    if args.diff and (args.results_b is None or args.case is None):
        raise ValueError('--diff requires --case and --results_b')
    if args.diff_relative and not args.diff:
        raise ValueError('--diff_relative requires --diff')
    if args.calc is not None and (args.case is not None or args.envelope is not None):
        raise ValueError('use --calc, --case, or --envelope, not several')
    if args.envelope is None and args.envelope_cases is not None:
        raise ValueError('--envelope_cases requires --envelope')
    if args.envelope is not None:
        if args.envelope_cases is None:
            raise ValueError('--envelope requires --envelope_cases')
        if args.case is not None:
            raise ValueError('use --case or --envelope, not both')
    if args.tile_cases is not None and args.tile_views is not None:
        raise ValueError('use --tile_cases or --tile_views, not both')
    if (is_probe or args.stats) and not is_case:
        raise ValueError('--probe_nodes/--probe_elements/--probe_xyz/--stats require --case')
    if args.min_max and not is_case:
        raise ValueError('--min_max requires --case')


def _result_options_args(args: argparse.Namespace) -> Optional[dict[str, Any]]:
    """--transform/--component/--layer/... -> save_views(result_options=...)"""
    options: dict[str, Any] = {}
    if args.transform is not None:
        transform = args.transform.strip()
        options['transform'] = int(transform) if transform.lstrip('-').isdigit() else transform
    if args.component is not None:
        options['methods'] = [name.strip() for name in args.component.split(',') if name.strip()]
    if args.layer is not None:
        options['layers'] = [int(ply) for ply in _parse_ids(args.layer)]
    if args.derivation is not None:
        options['derivation'] = args.derivation
    if args.nodal_combine is not None:
        options['nodal_combine'] = args.nodal_combine
    return options or None


def _parse_custom_results(custom_strs: Optional[list[str]]) -> list[tuple[str, str]]:
    """['centroid:allow.csv', ...] -> [(location, filename), ...]"""
    out = []
    for custom_str in custom_strs or []:
        location, sep, filename = custom_str.partition(':')
        # a Windows drive (C:\...) has no location
        if not sep or location not in {'node', 'centroid'}:
            raise ValueError(f'--custom_results {custom_str!r}; use node:<csv> or centroid:<csv>')
        out.append((location, filename))
    return out


def cmd_line(argv: Optional[list[str]]=None, quiet: bool=False) -> list[str]:
    """
    ``python -m pyNastran.gui.headless``

    Returns
    -------
    filenames : list[str]
        the images/gifs written ([] for --list_cases, --probe_*, and --stats,
        which print instead)
    """
    if argv is None:
        argv = sys.argv
    parser = _build_parser()
    args = parser.parse_args(argv[1:])
    _check_args(args)
    custom_results = _parse_custom_results(args.custom_results)
    cache: dict[str, MainWindow] = {}
    if args.recipe is not None:
        # function-level import: headless_recipe imports this module
        from pyNastran.gui.headless_recipe import run_recipe, recipe_files
        watched = recipe_files(args.recipe, args.input, args.results)

        def run() -> list[str]:
            if 'gui' not in cache:
                cache['gui'] = create_headless_gui()
            return run_recipe(args.recipe, args.input, args.results,
                              output_dir=args.output_dir, gui=cache['gui'], quiet=quiet)
    else:
        watched = [filename for filename in (args.input, args.results, args.results_b,
                                             args.point_values) if filename is not None]
        watched.extend(filename for unused_location, filename in custom_results)

        def run() -> list[str]:
            return _run_args(args, custom_results, cache, quiet)
    if not args.watch:
        return run()

    # function-level import: headless_recipe imports this module
    from pyNastran.gui.headless_recipe import watch_files
    filenames: list[str] = []

    def run_watch() -> None:
        filenames[:] = run()
    watch_files(watched, run_watch, interval=args.watch_interval)
    return filenames


def _run_args(args: argparse.Namespace, custom_results: list[tuple[str, str]],
              cache: dict[str, MainWindow], quiet: bool) -> list[str]:
    """
    Makes the images (or prints the queries) of the command line arguments.

    Parameters
    ----------
    custom_results : list[(location, csv)]
        the parsed --custom_results
    cache : dict[str, MainWindow]
        {'gui': the GUI} to reuse (e.g., --watch); filled on the first call
    """
    is_probe = (args.probe_nodes is not None or args.probe_elements is not None or
                args.probe_xyz is not None)
    is_tiles = args.tile_cases is not None or args.tile_views is not None
    animation = _animation_kwargs(args)
    explode = _explode_kwargs(args)
    point_scales = _parse_point_scales(args.point_scale, args)
    coords = _parse_coords(args.coords)
    groups_eid = parse_groups(args.group)
    groups_pid = parse_groups(args.group_pid)
    views = args.view.split(',')
    for view in views:
        parse_view(view)
    if is_tiles and (animation is not None or args.groups_by_property or
                     groups_eid or groups_pid):
        raise ValueError('tiles can not be combined with --gif or groups')

    # the queries print to stdout (e.g., piped JSON), so the GUI's
    # loading chatter goes to stderr
    is_query = args.list_cases or is_probe or args.stats
    width, height = args.tile_size if is_tiles else args.size
    quiet_load = contextlib.redirect_stdout(sys.stderr) if is_query else contextlib.nullcontext()
    with quiet_load:
        if 'gui' not in cache:
            cache['gui'] = create_headless_gui(width, height)
        gui = cache['gui']
        gui.render_window.SetSize(width, height)
        load_model(gui, args.input, output_filename=args.results, input_format=args.format)
        for location, csv_filename in custom_results:
            load_custom_results(gui, csv_filename, location)

        icase = args.case
        icases_b: list[int] = []
        if args.results_b is not None:
            icases_b = load_results(gui, args.results_b)
        if args.diff:
            set_b = set(icases_b)
            icases_a = [icasei for icasei in gui.result_cases if icasei not in set_b]
            icase_a = find_case(gui, args.case, icases=icases_a)
            icase_b = match_case(gui, icase_a, icases_b)
            icase = difference_case(gui, icase_a, icase_b, relative=args.diff_relative)
            if not quiet:
                print(f'difference case {icase} = case {icase_b} - case {icase_a}')
        elif args.calc is not None:
            icase = calculator_case(gui, args.calc, args.calc_name)
            if not quiet:
                print(f'calculator case {icase}')
        flipped_ids = None
        if args.shell_normals:
            check = shell_normal_check(gui)
            flipped_ids = check['flipped_element_ids']
            if not quiet:
                print(f"shell normals: {check['nshells']} shells in {check['npatches']} patches; "
                      f"{len(flipped_ids)} flipped")
            if icase is None:
                icase = add_fringe_case(gui, 'flipped normal', check['is_flipped'], 'centroid',
                                        data_format='%.0f')
        if args.envelope is not None:
            icases = find_cases(gui, args.envelope_cases)
            icase, icase_controlling = envelope_case(
                gui, icases, mode=args.envelope, controlling_by=args.controlling_by)
            if not quiet:
                print(f'envelope case {icase}; controlling case {icase_controlling}')
            if args.envelope_controlling:
                icase = icase_controlling
                # one legend color per controlling case
                by, labels = controlling_labels(gui, icases, by=args.controlling_by)
                label_values = sorted(set(labels.values()))
                nlabels = len(label_values)
                if args.discrete_colors is None:
                    args.discrete_colors = True
                for name, value in (('nlabels', nlabels), ('ncolors', nlabels),
                                    ('min_value', label_values[0]),
                                    ('max_value', label_values[-1]),
                                    ('legend_title', f'controlling {by}')):
                    if getattr(args, name) is None:
                        setattr(args, name, value)
                if not quiet:
                    rows = envelope_summary(gui, icases, mode=args.envelope,
                                            by=args.controlling_by)
                    print(f'{"label":>6} {"icase":>6} {"count":>7} {"%":>6}  case')
                    for row in rows:
                        print(f"{row['label']:6d} {row['icase']:6d} {row['count']:7d} "
                              f"{100. * row['fraction']:6.1f}  {row['path'] or row['title']}")

        out: dict[str, Any] = {}
        if is_probe or args.stats:
            out['icase'] = find_case(gui, icase)
        if is_probe:
            xyz = None if args.probe_xyz is None else np.array(args.probe_xyz)
            out['probe'] = probe_case(
                gui, icase, node_ids=_parse_ids(args.probe_nodes),
                element_ids=_parse_ids(args.probe_elements), xyz=xyz)
        if args.stats:
            out['stats'] = case_stats(
                gui, icase, element_ids=_region_element_ids(gui, groups_eid, groups_pid),
                clips=args.clip)

    if args.list_cases:
        for icase, info in get_case_info(gui).items():
            flags = ' [disp]' if info['is_displacement'] else (' [vector]' if info['is_vector'] else '')
            print(f"{icase:4d}: {info['title']} (subcase {info['subcase_id']}){flags}")
        return []
    if out:
        print(json.dumps(out, indent=2, default=_json_default))
        return []

    png_filename = args.png
    if png_filename is None:
        png_filename = os.path.splitext(args.input)[0] + '.png'
    is_fringe = icase is not None or args.tile_cases is not None or args.cases is not None
    kwargs: dict[str, Any] = dict(
        zoom=args.zoom, magnify=args.magnify,
        quality=args.quality, jpeg_quality=args.jpeg_quality, lighting=args.lighting,
        shrink=args.shrink, show_text=args.text,
        opacity=_parse_opacity(args.opacity), show_min_max=args.min_max,
        hidden_actors=args.hide.split(',') if args.hide else None,
        min_value=args.min_value, max_value=args.max_value,
        colormap=args.colormap if is_fringe else None,
        above_color=args.above_color, below_color=args.below_color,
        nlabels=args.nlabels, ncolors=args.ncolors, data_format=args.data_format,
        labelsize=args.labelsize, legend_text_size=args.legend_text_size,
        discrete_colors=args.discrete_colors,
        icase_disp=args.disp_case, deflection_scale=args.scale,
        icase_vector=args.vector_case, arrow_scale=args.arrow_scale,
        highlight_node_ids=_parse_ids(args.highlight_nodes),
        highlight_element_ids=_merge_ids(_parse_ids(args.highlight_elements), flipped_ids),
        highlight_labels=not args.no_highlight_labels,
        highlight_color=tuple(args.highlight_color),
        camera=args.camera, fit_camera=args.fit_camera,
        save_camera_filename=args.save_camera, clip=args.clip,
        clip_mode=args.clip_mode, show_clip_outlines=not args.no_clip_outlines,
        title_size=args.title_size, legend_title=args.legend_title,
        legend_horizontal=args.legend_horizontal,
        legend_reverse=True if args.legend_reverse else None,
        edges=args.edges, line_width=args.line_width, roll=args.roll,
        parallel_projection=args.parallel_projection,
        free_edges=args.free_edges, coords=coords, undeformed=args.undeformed,
        label_ids=args.label_ids, max_auto_labels=args.max_auto_labels,
        boundary_conditions=_parse_bcs(args.bcs), bc_subcase_id=args.bc_subcase,
        point_scales=point_scales, explode=explode,
        result_options=_result_options_args(args),
        **_clip_box_kwargs(args))

    if args.cases is not None:
        filenames = save_cases(
            gui, png_filename, args.cases,
            title=args.cases_title if args.title is None else args.title,
            views=None if args.camera else views,
            width=width, height=height, background=args.background,
            groups=groups_eid, groups_by_property=args.groups_by_property,
            group_property_ids=groups_pid, animation=animation, **kwargs)
    elif is_tiles:
        if args.tile_cases is not None:
            titles = get_case_titles(gui)
            tile_icases = find_cases(gui, args.tile_cases)
            tiles = [{'icase': icase_tile, 'title': titles[find_case(gui, icase_tile)]}
                     for icase_tile in tile_icases]
            kwargs['views'] = None if args.camera else views[:1]
        else:
            tiles = [{'views': [view], 'title': view}
                     for view in args.tile_views.split(',')]
            kwargs['icase'] = icase
        if args.title is not None:
            for tile in tiles:
                tile['title'] = f"{args.title}: {tile['title']}"
        tile_kwargs = {} if args.background is None else {'background': tuple(args.background)}
        filename = save_tiles(gui, png_filename, tiles, ncols=args.ncols,
                              width=width, height=height, **tile_kwargs, **kwargs)
        filenames = [filename]
    else:
        filenames = save_views(
            gui, png_filename, views=None if args.camera else views, icase=icase,
            width=width, height=height, background=args.background,
            groups=groups_eid, groups_by_property=args.groups_by_property,
            group_property_ids=groups_pid, animation=animation, title=args.title,
            **kwargs)
    if not quiet:
        for fname in filenames:
            print(f'wrote {fname}')
    return filenames


if __name__ == '__main__':  # pragma: no cover
    cmd_line()
