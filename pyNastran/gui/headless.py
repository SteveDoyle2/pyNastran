"""
Headless (no window) screenshots of models using the pyNastran GUI.

The real :class:`pyNastran.gui.main_window.MainWindow` (which includes
``NastranIO`` and every other format) is built on Qt's ``offscreen``
platform, so geometry/results are loaded with exactly the same code as
the interactive GUI.

Example
-------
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

Command line (a quick look at one case; everything else -- groups, clips,
envelopes, differences, tiles, gifs, probes -- goes in a JSON recipe, see
``headless_recipe``)::

    python -m pyNastran.gui.headless bwb_saero.bdf -o bwb.png --view=iso,+z,-y
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --list_cases
    python -m pyNastran.gui.headless bwb_saero.bdf bwb_saero.op2 --case "von Mises; Subcase 1" --size 800 500
    python -m pyNastran.gui.headless model.h5               # pyNastran BDF h5, fluent h5, or MSC h5
    python -m pyNastran.gui.headless --recipe report.json
    python -m pyNastran.gui.headless rev_b.bdf rev_b.op2 --recipe report.json --output_dir rev_b
    python -m pyNastran.gui.headless --recipe report.json --watch              # remake when the op2 changes

In-memory models (no file) work too:

>>> load_model(gui, model)  # BDF -> 'nastran'; vectorized BDF -> 'nastranv'

"""
from __future__ import annotations
import os
import shutil
import sys
import argparse
import contextlib
import tempfile
from typing import Any, Callable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonDataModel import vtkImageData
from vtkmodules.vtkRenderingCore import (
    vtkDataSetMapper, vtkProp, vtkTextActor, vtkWindowToImageFilter)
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
    is_point_scaled, point_scaling_options, set_point_scaling)
from pyNastran.gui.utils.vtk.lighting import LIGHTING_MODES
from pyNastran.gui.menus.clipping.clip_utils import (
    CLIP_MODES, parse_clip, box_clips, check_box, rotate_box)
from pyNastran.gui.headless_cases import (
    HOTSPOT_CLUSTER_MODES, HOTSPOT_MODES,
    find_case, find_cases, find_hotspots, get_case_info, get_current_fringe_case,
    get_group_cells, get_id_groups, get_property_element_ids)
from pyNastran.gui.headless_cases import result_options as result_options_kwargs
from pyNastran.gui.headless_view import (
    RENDER_QUALITIES, VIEWS, _actor_labels, _sanitize, _view_name, auto_frame,
    get_camera, get_group_bounds, hide_actors, load_camera, parse_view, read_camera,
    save_camera, set_opacity, set_render_quality, set_view)
from pyNastran.gui.headless_draw import (
    HIGHLIGHT_NAME, MAX_EXPLODE_GROUPS, AUTO_LABEL_MODES, BOUNDARY_CONDITIONS,
    GEOM_DIFF_COLORS, RBE_SPIDER_COLORS,
    draw_beam_diagrams, draw_boundary_conditions, draw_contact_glue,
    draw_exploded, draw_free_edges, draw_geometry_diff, draw_hotspots, draw_labels,
    draw_load_arrows, draw_loads_and_bcs, draw_patches, draw_rbe_spiders,
    draw_spheres, declutter_labels, highlight_ids, label_region, mark_min_max,
    show_coords)
from pyNastran.gui.headless_animation import (
    ANIMATION_EXTENSIONS, _animation_ext, _check_animation, _save_animation,
    capture_animation_frames, encode_animation)
from pyNastran.gui.qt_files.split_view import (
    SPLIT_LAYOUT_VIEWS, normalize_split_layout)
from pyNastran.gui.headless_section_cut import (
    draw_section_cut, section_cut_loads, section_cut_result, validate_section_cut_options)
from pyNastran.gui.utils.path_probe import (
    PATH_MODES, draw_path_probe, plot_path_probe, probe_path)
from pyNastran.gui.utils.scene_animations import ExplodeSweepAnimator
from pyNastran.gui.utils.vtk.export_3d import SUPPORTED_3D_EXTENSIONS, export_3d

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


# save_views(icase=CURRENT_CASE): keep the fringe the GUI shows
CURRENT_CASE = 'current'
# save_views(result_options=...) keys (see headless_cases.result_options)
RESULT_OPTION_KEYS = (
    'transform', 'methods', 'layers', 'derivation', 'nodal_combine',
    'averaging_domain', 'averaging_method')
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
# save_split_view: layout -> (ncols, view_ids in row-major top-left..bottom-right order)
# Note: SplitViewManager numbers '4' clockwise (1=TL, 2=TR, 3=BR, 4=BL),
# so row-major order for '4' is (1, 2, 4, 3).
SPLIT_LAYOUT_ORDER: dict[str, tuple[int, tuple[int, ...]]] = {
    '1': (1, (1,)),
    '2v': (2, (1, 2)),
    '2h': (1, (1, 2)),
    '4': (2, (1, 2, 4, 3)),
}
DISALLOWED_SPLIT_PANE_KEYS: tuple[str, ...] = (
    'png_filename', 'width', 'height',
    'groups', 'groups_by_property', 'group_property_ids',
)
# save_views(explode=...) options (see draw_exploded)
#   by : 'property', 'material', or {group name: element ids}
EXPLODE_DEFAULTS: dict[str, Any] = {
    'by': 'property', 'factor': 0.5, 'axis': None, 'labels': True,
    'max_groups': MAX_EXPLODE_GROUPS,
}
_SECTION_CUT_DRAW_KEYS = (
    'p1', 'p2', 'zaxis', 'p3', 'method',
    'cid_p1', 'cid_p2', 'cid_p3', 'cid_zaxis',
    'nplanes', 'color', 'opacity', 'line_width', 'point_size',
    'show_plane', 'show_stations', 'show_axes', 'loads', 'arrow_length',
)
_SECTION_CUT_VALIDATE_KEYS = (
    'p1', 'p2', 'p3', 'zaxis', 'method',
    'cid_p1', 'cid_p2', 'cid_p3', 'cid_zaxis',
    'nplanes', 'color', 'opacity', 'line_width', 'point_size', 'arrow_length',
)
_PATH_PROBE_RUN_KEYS = (
    'start', 'end', 'mode', 'projection_dir', 'npoints',
    'start_is_node', 'end_is_node', 'csv_filename', 'plot_filename',
)
_PATH_PROBE_DRAW_KEYS = ('color', 'line_width', 'show_endpoints', 'show_ticks')
_PATH_PROBE_KEYS = _PATH_PROBE_RUN_KEYS + _PATH_PROBE_DRAW_KEYS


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
    from pyNastran.gui.utils.qt.utils import install_qt_offscreen_message_filter

    install_qt_offscreen_message_filter()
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


def load_model(gui: MainWindow, input_filename: str | Any,
               output_filename: Optional[str | Any]=None,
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
            ``pyNastran.bdfv.bdf.BDF`` (format 'nastranv',
            call ``model.setup()`` first); other formats need input_format
    output_filename : str, PathLike, or in-memory results object (e.g., OP2); default=None
        the results file (e.g., an op2) or an already-loaded ``OP2`` object
    input_format : str; default=None
        the GUI format (nastran, cart3d, stl, ...)
        None : guess from the extensions like pyNastranGUI (.bdf/.op2 -> nastran,
               .h5 -> its format tag: nastran (pyNastran BDF/OP2), fluent, or
               nastranv (MSC h5); .obj -> obj); use 'nastran' for a pickled .obj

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
    is_out_file = isinstance(output_filename, (str, os.PathLike))
    if is_file and not os.path.exists(input_filename):
        raise FileNotFoundError(input_filename)
    if is_out_file and not os.path.exists(output_filename):
        raise FileNotFoundError(output_filename)

    if input_format is None and is_file:
        output_filenames = [str(output_filename)] if is_out_file else []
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
        gui.on_load_results(str(output_filename) if is_out_file else output_filename)
    return input_format


def load_results(gui: MainWindow, results_filename: str | Any) -> list[int]:
    """
    Loads another results file (or an in-memory ``OP2`` object) onto the
    loaded model (e.g., rev B of a run, or a Python-computed OP2).

    Parameters
    ----------
    gui : MainWindow
        from ``create_headless_gui``; ``load_model`` must have been called
    results_filename : str, PathLike, or in-memory results object (e.g., OP2)
        the results file (e.g., an op2) or an ``OP2`` instance of the same model

    Returns
    -------
    icases : list[int]
        the cases the file/object added (sorted); use them with
        ``find_case(..., icases=)`` to pick a case from this load, and with
        ``difference_case``

    Notes
    -----
    The cases are appended to the ones already loaded; nothing is replaced.
    The results are mapped by node/element id onto the loaded geometry, so
    ids the geometry doesn't have are dropped and missing ones are NaN.
    With two or more results files, ``get_case_info`` paths start with the
    '<file>-Results' root, so case text can name the file.
    """
    is_file = isinstance(results_filename, (str, os.PathLike))
    if is_file and not os.path.exists(results_filename):
        raise FileNotFoundError(results_filename)
    if gui.format is None:
        raise RuntimeError('load a model (load_model) before load_results')
    icases0 = set(gui.result_cases)
    gui.on_load_results(str(results_filename) if is_file else results_filename)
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
    Gets the GUI format of an in-memory model ('nastran' or 'nastranv')

    Notes
    -----
    The vectorized BDF is identified by its module, so the GUI doesn't
    import the dev package.
    """
    if isinstance(model, BDF):
        return 'nastran'
    if type(model).__module__.startswith('pyNastran.bdfv') and hasattr(model, 'grid'):
        return 'nastranv'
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


def validate_save_views_args(
    gui: MainWindow,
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
    show_legend: bool=True,
    edges: Optional[bool]=None,
    line_width: Optional[float]=None,
    shrink: Optional[float]=None,
    roll: float=0.,
    parallel_projection: Optional[bool]=None,
    above_color: Optional[tuple[float, float, float]]=None,
    below_color: Optional[tuple[float, float, float]]=None,
    threshold_min: Optional[float]=None,
    threshold_max: Optional[float]=None,
    nan_color: Optional[tuple[float, float, float]]=None,
    nan_opacity: Optional[float]=None,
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
    result_options: Optional[dict[str, Any]]=None,
    ruler: Optional[bool]=None,
    ruler_units: Optional[str]=None,
    section_cuts: Optional[list[dict[str, Any]]]=None,
    path_probes: Optional[list[dict[str, Any]]]=None,
    export_3d_filename: Optional[str]=None,
    contact_glue: Optional[bool | dict[str, Any]]=None,
    rbe_spiders: Optional[bool | dict[str, Any]]=None,
    loads_and_bcs: Optional[bool | dict[str, Any]]=None,
    beam_diagrams: Optional[str | dict[str, Any]]=None,
) -> dict[str, Any]:
    """
    Validates all ``save_views`` arguments against the loaded GUI without
    mutating GUI state or writing any files.

    Returns a dict of normalized/resolved values consumed by ``save_views``.
    """
    if views is None:
        views = ['iso']
    for view in views:
        if view != 'auto':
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
        animation_kwargs = _check_animation(gui, animation, icase, icase_disp,
                                            deflection_scale, png_filename=png_filename)
        if (explode is not None and
                isinstance(animation_kwargs.get('scene_animator'), ExplodeSweepAnimator)):
            raise ValueError('use explode or animation type="explode", not both')
    if label_ids is not None and label_ids not in AUTO_LABEL_MODES:
        raise ValueError(f'label_ids={label_ids!r} not in {AUTO_LABEL_MODES}')
    if boundary_conditions:
        bad = [kind for kind in boundary_conditions if kind not in BOUNDARY_CONDITIONS]
        if bad:
            raise ValueError(f'boundary_conditions={bad} not in {BOUNDARY_CONDITIONS}')
        _bdf_model(gui)
    if coords is not None:
        if isinstance(coords, str):
            if coords != 'all':
                raise ValueError(f"coords={coords!r}; use 'all' or a list of ids")
        else:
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
    if threshold_min is not None or threshold_max is not None:
        if icase is None:
            raise ValueError('threshold_min/threshold_max require icase (the fringe result)')
        if threshold_min is not None:
            threshold_min = float(threshold_min)
            if not np.isfinite(threshold_min):
                raise ValueError(f'threshold_min={threshold_min!r} must be finite')
        if threshold_max is not None:
            threshold_max = float(threshold_max)
            if not np.isfinite(threshold_max):
                raise ValueError(f'threshold_max={threshold_max!r} must be finite')
        if (threshold_min is not None and threshold_max is not None and
                threshold_min > threshold_max):
            raise ValueError(
                f'threshold_min={threshold_min} > threshold_max={threshold_max}')
    if nan_color is not None:
        if len(nan_color) != 3 or not all(0. <= float(value) <= 1. for value in nan_color):
            raise ValueError(f'nan_color={nan_color!r} must be 3 floats in [0, 1]')
        nan_color = tuple(float(value) for value in nan_color)
    if nan_opacity is not None:
        nan_opacity = float(nan_opacity)
        if not np.isfinite(nan_opacity) or not 0.0 <= nan_opacity <= 1.0:
            raise ValueError(f'nan_opacity={nan_opacity!r} must be in [0, 1]')
    if opacity is not None:
        opacity_dict = opacity if isinstance(opacity, dict) else {'main': opacity}
        for name, opacityi in opacity_dict.items():
            if name not in gui.geometry_actors:
                raise ValueError(f'actor={name!r} not in {list(gui.geometry_actors)}')
            if not 0.0 <= float(opacityi) <= 1.0:
                raise ValueError(f'opacity[{name!r}]={opacityi} is not in [0, 1]')
    if hidden_actors:
        for name in hidden_actors:
            if name not in gui.geometry_actors:
                raise ValueError(f'actor={name!r} not in {list(gui.geometry_actors)}')
    if groups_by_property or group_property_ids is not None:
        try:
            gui.find_result_by_name('PropertyID', restype='fringe')
        except RuntimeError:
            raise ValueError("the model has no 'PropertyID' result") from None
    if point_scales is not None:
        if not isinstance(point_scales, dict):
            raise ValueError(f'point_scales={point_scales!r} must be a dict of {{actor: options}}')
        for name, options in point_scales.items():
            if name not in gui.geometry_actors:
                raise ValueError(f'actor={name!r} not in {list(gui.geometry_actors)}')
            point_scaling_options(options)
    if ruler is not None and not isinstance(ruler, bool):
        raise ValueError(f'ruler={ruler!r} must be a bool')
    if ruler_units is not None and not isinstance(ruler_units, str):
        raise ValueError(f'ruler_units={ruler_units!r} must be a str')
    if section_cuts is not None:
        if not isinstance(section_cuts, list):
            raise ValueError('section_cuts must be a list of dicts')
        for icut, sc in enumerate(section_cuts):
            where = f'section_cuts[{icut}]'
            if not isinstance(sc, dict):
                raise ValueError(f'{where} must be a dict')
            bad = sorted(set(sc) - set(_SECTION_CUT_DRAW_KEYS))
            if bad:
                raise ValueError(f'{where} keys {bad} not in {_SECTION_CUT_DRAW_KEYS}')
            if 'p1' not in sc or 'p2' not in sc:
                raise ValueError(f"{where} requires 'p1' and 'p2'")
            vkwargs = {k: sc[k] for k in _SECTION_CUT_VALIDATE_KEYS if k in sc}
            validate_section_cut_options(where=where, **vkwargs)
    if path_probes is not None:
        if not isinstance(path_probes, list):
            raise ValueError('path_probes must be a list of dicts')
        for iprobe, pp in enumerate(path_probes):
            where = f'path_probes[{iprobe}]'
            if not isinstance(pp, dict):
                raise ValueError(f'{where} must be a dict')
            bad = sorted(set(pp) - set(_PATH_PROBE_KEYS))
            if bad:
                raise ValueError(f'{where} keys {bad} not in {_PATH_PROBE_KEYS}')
            if pp.get('start') is None or pp.get('end') is None:
                raise ValueError(f"{where} requires 'start' and 'end'")
            mode = pp.get('mode', '3d_geodesic')
            if not isinstance(mode, str) or mode.strip().lower() not in PATH_MODES:
                raise ValueError(f'{where}: mode={mode!r} not in {PATH_MODES}')
            if 'npoints' in pp:
                npoints = pp['npoints']
                if isinstance(npoints, bool) or not isinstance(npoints, int) or npoints < 2:
                    raise ValueError(f'{where}: npoints={npoints!r} must be an int >= 2')
            if 'color' in pp and pp['color'] is not None:
                col = pp['color']
                if len(col) != 3 or not all(0. <= float(v) <= 1. for v in col):
                    raise ValueError(f'{where}: color={col!r} must be 3 floats in [0, 1]')
            if 'line_width' in pp and pp['line_width'] is not None:
                lw = float(pp['line_width'])
                if not np.isfinite(lw) or lw <= 0.:
                    raise ValueError(f'{where}: line_width={pp["line_width"]!r} must be > 0')
    if export_3d_filename is not None:
        if not isinstance(export_3d_filename, (str, os.PathLike)) or not str(export_3d_filename).strip():
            raise ValueError(f'export_3d_filename={export_3d_filename!r} must be a non-empty path')
        ext3d = os.path.splitext(str(export_3d_filename))[1].lower()
        if ext3d not in SUPPORTED_3D_EXTENSIONS:
            raise ValueError(
                f'export_3d_filename={export_3d_filename!r} has unsupported extension {ext3d!r}; '
                f'use {SUPPORTED_3D_EXTENSIONS}')
    return {
        'views': views,
        'camera': camera,
        'all_clips': all_clips,
        'clip_box': clip_box,
        'clip_box_axes': clip_box_axes,
        'clip_box_origin': clip_box_origin,
        'is_clipped': is_clipped,
        'icase': icase,
        'icase_disp': icase_disp,
        'icase_vector': icase_vector,
        'sidebar_kwargs': sidebar_kwargs,
        'undeformed_options': undeformed_options,
        'explode_options': explode_options,
        'animation_kwargs': animation_kwargs,
        'coords': coords,
        'threshold_min': threshold_min,
        'threshold_max': threshold_max,
        'nan_color': nan_color,
        'nan_opacity': nan_opacity,
    }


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
               show_legend: bool=True,
               edges: Optional[bool]=None,
               line_width: Optional[float]=None,
               shrink: Optional[float]=None,
               roll: float=0.,
               parallel_projection: Optional[bool]=None,
               above_color: Optional[tuple[float, float, float]]=None,
               below_color: Optional[tuple[float, float, float]]=None,
               threshold_min: Optional[float]=None,
               threshold_max: Optional[float]=None,
               nan_color: Optional[tuple[float, float, float]]=None,
               nan_opacity: Optional[float]=None,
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
               result_options: Optional[dict[str, Any]]=None,
               ruler: Optional[bool]=None,
               ruler_units: Optional[str]=None,
               section_cuts: Optional[list[dict[str, Any]]]=None,
               path_probes: Optional[list[dict[str, Any]]]=None,
               export_3d_filename: Optional[str]=None,
               contact_glue: Optional[bool | dict[str, Any]]=None,
               rbe_spiders: Optional[bool | dict[str, Any]]=None,
               loads_and_bcs: Optional[bool | dict[str, Any]]=None,
               beam_diagrams: Optional[str | dict[str, Any]]=None) -> list[str]:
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
    threshold_min / threshold_max : float; default=None
        mask fringe values strictly below threshold_min or strictly above
        threshold_max to NaN (drawn with nan_color / nan_opacity; e.g.,
        nan_opacity=0.0 hides out-of-range cells/nodes, 0.15 ghosts them).
        Requires icase; restored after the call.
    nan_color : (r, g, b) floats in [0, 1]; default=None -> current
        the fringe color of NaN (and thresholded) cells/nodes; restored
        after the call.
    nan_opacity : float in [0, 1]; default=None -> current
        the opacity of NaN (and thresholded) cells/nodes (0.0: hidden,
        1.0: solid); restored after the call.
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
        write an animated .gif, .mp4, or .webm per view/group instead of an
        image (other extensions become .gif); the deflection is icase_disp
        (or icase, if it is a displacement) at deflection_scale (default: the
        case's).  Options (``ANIMATION_DEFAULTS``): profile, time, fps,
        nrepeat (.gif only), phase (complex), animate_fringe, codec
        (.mp4/.webm), and for time steps icase_disp_end, icase_fringe_end,
        delta.  .gif needs imageio; .mp4/.webm need imageio-ffmpeg or ffmpeg.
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
        {'transform': 5 or 'Coord 5'/'Global'/'Element'/'Material'/'Ply',
         'methods': ['Tx'] (components) or ['Top'] (plate layers),
         'layers': [1, 2, 3] (composite ply ids; missing plies are skipped),
         'derivation': 'Max', 'nodal_combine': 'Mean',
         'averaging_domain': 'By Property'};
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
    validated = validate_save_views_args(
        gui, png_filename, views=views, icase=icase, zoom=zoom,
        width=width, height=height, magnify=magnify, background=background,
        show_text=show_text, opacity=opacity, show_min_max=show_min_max,
        groups=groups, groups_by_property=groups_by_property,
        group_property_ids=group_property_ids, hidden_actors=hidden_actors,
        min_value=min_value, max_value=max_value, colormap=colormap,
        nlabels=nlabels, ncolors=ncolors, labelsize=labelsize,
        data_format=data_format, icase_disp=icase_disp,
        deflection_scale=deflection_scale, icase_vector=icase_vector,
        arrow_scale=arrow_scale, highlight_node_ids=highlight_node_ids,
        highlight_element_ids=highlight_element_ids,
        highlight_labels=highlight_labels, highlight_color=highlight_color,
        load_arrows=load_arrows, load_arrow_length=load_arrow_length,
        patches=patches, spheres=spheres, point_scales=point_scales,
        labels=labels, free_edges=free_edges, coords=coords,
        label_ids=label_ids, max_auto_labels=max_auto_labels,
        boundary_conditions=boundary_conditions, bc_subcase_id=bc_subcase_id,
        animation=animation, undeformed=undeformed, explode=explode,
        title=title, title_size=title_size, legend_title=legend_title,
        legend_horizontal=legend_horizontal, legend_reverse=legend_reverse,
        show_legend=show_legend,
        edges=edges, line_width=line_width, shrink=shrink, roll=roll,
        parallel_projection=parallel_projection, above_color=above_color,
        below_color=below_color, threshold_min=threshold_min,
        threshold_max=threshold_max, nan_color=nan_color,
        nan_opacity=nan_opacity, camera=camera, fit_camera=fit_camera,
        save_camera_filename=save_camera_filename, clip=clip,
        clip_box=clip_box, clip_box_axes=clip_box_axes,
        clip_box_origin=clip_box_origin,
        clip_box_rotations=clip_box_rotations, clip_box_pivot=clip_box_pivot,
        clip_mode=clip_mode, show_clip_outlines=show_clip_outlines,
        quality=quality, jpeg_quality=jpeg_quality, lighting=lighting,
        discrete_colors=discrete_colors, legend_text_size=legend_text_size,
        result_options=result_options,
        ruler=ruler, ruler_units=ruler_units,
        section_cuts=section_cuts, path_probes=path_probes,
        export_3d_filename=export_3d_filename,
    )
    views = validated['views']
    camera = validated['camera']
    all_clips = validated['all_clips']
    clip_box = validated['clip_box']
    clip_box_axes = validated['clip_box_axes']
    clip_box_origin = validated['clip_box_origin']
    is_clipped = validated['is_clipped']
    icase = validated['icase']
    icase_disp = validated['icase_disp']
    icase_vector = validated['icase_vector']
    sidebar_kwargs = validated['sidebar_kwargs']
    undeformed_options = validated['undeformed_options']
    explode_options = validated['explode_options']
    animation_kwargs = validated['animation_kwargs']
    coords = validated['coords']
    threshold_min = validated['threshold_min']
    threshold_max = validated['threshold_max']
    nan_color = validated['nan_color']
    nan_opacity = validated['nan_opacity']
    if width is not None or height is not None:
        width0, height0 = gui.render_window.GetSize()
        gui.render_window.SetSize(width0 if width is None else width,
                                  height0 if height is None else height)

    if background is not None:
        gui.settings.set_gradient_background(use_gradient_background=False, render=False)
        gui.settings.set_background_color(tuple(background), render=False, quiet=True)
    # the legend text color follows the background (Settings.legend_text_color_auto)
    gui.scalar_bar.set_style()

    # resets the deflection/arrows of an earlier call
    gui.on_clear_results(show_msg=False)
    if icase is None:
        gui.hide_legend()
        gui.turn_corner_text_off()
    else:
        gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
        if show_legend:
            gui.show_legend()
        else:
            gui.hide_legend()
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
    extra_actors: list[vtkProp] = []
    groups2: dict[str, np.ndarray] = {}
    try:
        settings = gui.settings
        if ruler is not None or ruler_units is not None:
            restore.append((settings.set_ruler,
                            settings.show_ruler, settings.ruler_units,
                            settings.ruler_width, settings.ruler_divisions,
                            settings.ruler_font_size, False, True))
            settings.set_ruler(
                show=ruler, units=ruler_units, render=False, quiet=True)
        if discrete_colors is not None:
            restore.append((settings.set_discrete_colors, settings.is_discrete_colors, False))
            settings.set_discrete_colors(discrete_colors, render=False)
        if legend_text_size is not None:
            restore.append((settings.set_legend_text_size, settings.legend_text_size, False))
            settings.set_legend_text_size(legend_text_size, render=False)
        if nan_color is not None or nan_opacity is not None:
            nan_color0 = settings.nan_color
            nan_opacity0 = settings.nan_opacity
            restore.append((settings.set_nan_color, nan_color0, nan_opacity0, False, True))
            settings.set_nan_color(
                nan_color0 if nan_color is None else nan_color,
                nan_opacity0 if nan_opacity is None else nan_opacity,
                render=False, quiet=True)
        if threshold_min is not None or threshold_max is not None:
            restore.append((settings.set_fringe_threshold,
                            settings.threshold_min, settings.threshold_max, False, True))
            settings.set_fringe_threshold(
                threshold_min, threshold_max, render=False, quiet=True)
        if sidebar_kwargs:
            _apply_sidebar_options(gui, restore, icase, sidebar_kwargs)
        _apply_result_settings(
            gui, restore, icase, icase_disp, deflection_scale, icase_vector, arrow_scale,
            min_value, max_value, colormap, nlabels, ncolors, labelsize, data_format)
        _apply_legend_options(gui, restore, icase, legend_title,
                              legend_horizontal, legend_reverse)
        _set_out_of_range_colors(gui, restore, above_color, below_color)
        if not show_legend:
            gui.hide_legend()
            restore.append((gui.show_legend,))
        _apply_display_options(gui, restore, edges, line_width, parallel_projection)
        if undeformed_options is not None:
            _show_undeformed(gui, restore, undeformed_options)
        if title:
            _add_title(gui, title, title_size)
        highlight_actors: list = []
        if highlight_node_ids is not None or highlight_element_ids is not None:
            highlight_actors = highlight_ids(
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
        if contact_glue:
            cg_kwargs = dict(contact_glue) if isinstance(contact_glue, dict) else {}
            draw_contact_glue(gui, name=HIGHLIGHT_NAME, **cg_kwargs)
        if rbe_spiders:
            rbe_kwargs = dict(rbe_spiders) if isinstance(rbe_spiders, dict) else {}
            draw_rbe_spiders(gui, _bdf_model(gui), name=HIGHLIGHT_NAME, **rbe_kwargs)
        if loads_and_bcs:
            lb_kwargs = dict(loads_and_bcs) if isinstance(loads_and_bcs, dict) else {}
            draw_loads_and_bcs(gui, _bdf_model(gui), name=HIGHLIGHT_NAME, **lb_kwargs)
        if beam_diagrams:
            bd_kwargs = (dict(beam_diagrams) if isinstance(beam_diagrams, dict)
                         else {'component': str(beam_diagrams)})
            draw_beam_diagrams(gui, name=HIGHLIGHT_NAME, **bd_kwargs)
        if section_cuts:
            for sc in section_cuts:
                extra_actors.extend(draw_section_cut(gui, **sc))
        if path_probes:
            for pp in path_probes:
                probe_kwargs = {k: pp[k] for k in _PATH_PROBE_RUN_KEYS if k in pp}
                draw_kwargs = {k: pp[k] for k in _PATH_PROBE_DRAW_KEYS if k in pp}
                res = probe_path(gui, icase=icase, **probe_kwargs)
                extra_actors.extend(draw_path_probe(gui, res, **draw_kwargs))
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
        if (explode_bounds is None and animation_kwargs is not None and
                isinstance(animation_kwargs.get('scene_animator'), ExplodeSweepAnimator)):
            anim = animation_kwargs['scene_animator']
            anim.setup(2)
            explode_bounds = anim.fit_bounds
            anim.reset()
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
                                          max_auto_labels=max_auto_labels,
                                          highlight_actors=highlight_actors,
                                          highlight_labels=highlight_labels,
                                          highlight_element_ids=highlight_element_ids,
                                          highlight_node_ids=highlight_node_ids)
        if export_3d_filename is not None:
            out_dir = os.path.dirname(os.path.abspath(str(export_3d_filename)))
            if out_dir:
                os.makedirs(out_dir, exist_ok=True)
            export_3d(gui, export_3d_filename, title=title)
    finally:
        # leave the GUI reusable
        for actor in extra_actors:
            gui.rend.RemoveActor(actor)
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
                      max_auto_labels: int=200,
                      highlight_actors: Optional[list]=None,
                      highlight_labels: bool=True,
                      highlight_element_ids: Optional[np.ndarray]=None,
                      highlight_node_ids: Optional[np.ndarray]=None) -> list[str]:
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
        ext = _animation_ext(png_filename)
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
                elif view == 'auto':
                    if highlight_element_ids is not None or highlight_node_ids is not None:
                        auto_frame(gui, element_ids=highlight_element_ids,
                                   node_ids=highlight_node_ids)
                    elif icells is not None:
                        auto_frame(gui, element_ids=gui.element_ids[icells])
                    elif bounds is not None:
                        auto_frame(gui, bounds=bounds)
                    else:
                        auto_frame(gui)
                    vtk_cam = gui.rend.GetActiveCamera()
                    if zoom != 1.0:
                        vtk_cam.Zoom(zoom)
                    if roll:
                        vtk_cam.Roll(roll)
                    vtk_cam.Modified()
                else:
                    set_view(gui, view, zoom=zoom, bounds=bounds, roll=roll)
                if highlight_actors and highlight_labels:
                    declutter_labels(gui, highlight_actors)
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


def reset_scene(gui: MainWindow, *,
                reset_camera: bool=True,
                view: str | tuple[float, float, float]='iso',
                clear_highlights: bool=True,
                render: bool=False) -> dict[str, Any]:
    """
    Resets visual state on a cached headless GUI without reloading the model.

    Clears temporary overlays, named highlight sets, title captions, clip
    planes, fringe thresholds, active group isolation, undeformed ghost
    visibility, and opacity/representation overrides so consecutive headless
    or MCP calls never leak visual state into one another.

    Parameters
    ----------
    gui : MainWindow
        the headless GUI
    reset_camera : bool; default=True
        re-fit the camera to the full model using ``view``
    view : str or (dx, dy, dz); default='iso'
        camera direction when ``reset_camera=True``
    clear_highlights : bool; default=True
        clear all named highlight sets (highlights, contact, beam diagrams, etc.)
    render : bool; default=False
        call ``gui.Render()`` after resetting

    Returns
    -------
    summary : dict[str, Any]
        what was reset: ``cleared_highlights``, ``title_removed``,
        ``clips_cleared``, ``threshold_cleared``, ``group_reset``,
        ``camera_reset``
    """
    title_removed = id(gui) in _TITLE_ACTORS
    _remove_title(gui)

    cleared_highlights: list[str] = []
    if clear_highlights and hasattr(gui, 'mark_actions'):
        cleared_highlights = list(gui.mark_actions.clear_highlight('.*', render=False))

    clips_cleared = False
    clipping_obj = getattr(gui, 'clipping_obj', None)
    if clipping_obj is not None and hasattr(clipping_obj, 'set_clip_planes'):
        had_clips = bool(getattr(clipping_obj, 'planes', None))
        clipping_obj.set_clip_planes([], render=False)
        clips_cleared = had_clips

    threshold_cleared = False
    settings = getattr(gui, 'settings', None)
    if settings is not None and hasattr(settings, 'set_fringe_threshold'):
        had_threshold = (getattr(settings, 'threshold_min', None) is not None or
                         getattr(settings, 'threshold_max', None) is not None)
        if had_threshold:
            settings.set_fringe_threshold(None, None, render=False, quiet=True)
            threshold_cleared = True

    group_reset = False
    if getattr(gui, 'group_active', 'main') != 'main' and 'main' in getattr(gui, 'groups', {}):
        gui.post_group_by_name('main')
        group_reset = True

    if 'main' in getattr(gui, 'geometry_actors', {}):
        main_actor = gui.geometry_actors['main']
        main_actor.SetVisibility(True)
        prop = main_actor.GetProperty()
        prop.SetOpacity(1.0)
        prop.SetRepresentationToSurface()
        if hasattr(gui, 'geometry_properties') and 'main' in gui.geometry_properties:
            gui.geometry_properties['main'].opacity = 1.0
    if UNDEFORMED_ACTOR in getattr(gui, 'geometry_actors', {}):
        gui.geometry_actors[UNDEFORMED_ACTOR].SetVisibility(False)
    if getattr(gui, 'edge_actor', None) is not None:
        gui.edge_actor.GetProperty().SetOpacity(1.0)
    if getattr(gui, 'rend', None) is not None:
        gui.rend.SetUseDepthPeeling(False)

    camera_reset = False
    if reset_camera and getattr(gui, 'grid', None) is not None and gui.grid.GetNumberOfPoints() > 0:
        set_view(gui, view)
        camera_reset = True

    if render:
        gui.Render()

    return {
        'cleared_highlights': cleared_highlights,
        'title_removed': title_removed,
        'clips_cleared': clips_cleared,
        'threshold_cleared': threshold_cleared,
        'group_reset': group_reset,
        'camera_reset': camera_reset,
    }


def render_to_bytes(
    gui: MainWindow,
    *,
    fmt: str='png',
    width: Optional[int]=None,
    height: Optional[int]=None,
    magnify: int=1,
    jpeg_quality: Optional[int]=None,
) -> bytes:
    """
    Captures the current offscreen VTK render window directly to PNG or JPEG
    bytes in memory (no temporary file I/O).

    Parameters
    ----------
    gui : MainWindow
        the headless GUI
    fmt : str; default='png'
        ``'png'``, ``'jpg'``, or ``'jpeg'``
    width / height : int; default=None
        optional temporary render window size (restored afterwards)
    magnify : int; default=1
        integer resolution multiplier
    jpeg_quality : int; default=None
        JPEG quality 0..100 when ``fmt`` is ``'jpg'``/``'jpeg'``

    Returns
    -------
    image_bytes : bytes
        the encoded image bytes
    """
    fmt_low = fmt.lower().lstrip('.')
    if fmt_low == 'png':
        writer = vtkPNGWriter()
    elif fmt_low in ('jpg', 'jpeg'):
        writer = vtkJPEGWriter()
        if jpeg_quality is not None:
            writer.SetQuality(int(jpeg_quality))
    else:
        raise ValueError(f"fmt={fmt!r}; use 'png' or 'jpg'")

    render_window = gui.render_window
    orig_size = render_window.GetSize()
    resized = width is not None or height is not None
    try:
        if resized:
            new_w = int(width) if width is not None else orig_size[0]
            new_h = int(height) if height is not None else orig_size[1]
            render_window.SetSize(new_w, new_h)
        render_window.Render()
        w2i = vtkWindowToImageFilter()
        w2i.SetInput(render_window)
        w2i.SetScale(int(magnify), int(magnify))
        w2i.SetInputBufferTypeToRGB()
        w2i.ReadFrontBufferOff()
        w2i.Update()

        writer.SetInputConnection(w2i.GetOutputPort())
        writer.WriteToMemoryOn()
        writer.Write()
        result_arr = writer.GetResult()
        return bytes(vtk_to_numpy(result_arr))
    finally:
        if resized:
            render_window.SetSize(*orig_size)


def save_hotspot_tiles(
    gui: MainWindow,
    png_filename: str,
    icase: int | str,
    n_hotspots: int=4,
    *,
    mode: str='abs',
    cluster_by: str='radius',
    radius: Optional[float]=None,
    radius_fraction: float=0.05,
    threshold: Optional[float]=None,
    threshold_fraction: Optional[float]=None,
    element_ids: Optional[np.ndarray]=None,
    property_ids: Optional[list[int]]=None,
    clips: Optional[list[str]]=None,
    overview_view: str | tuple[float, float, float]='iso',
    margin: float=2.0,
    auto_ghost_if_occluded: bool=True,
    ghost_opacity: float=0.15,
    ncols: Optional[int]=None,
    width: int=800,
    height: int=500,
    padding: int=4,
    background: tuple[float, float, float]=(1., 1., 1.),
    **save_views_kwargs: Any,
) -> tuple[str, dict[str, Any]]:
    """
    One-call hotspot report sheet: Tile 1 is the full-model overview with
    ranked hotspot markers (``#1..#N``), and the remaining tiles are
    ``auto_frame``-zoomed close-ups of each hotspot (auto-ghosting the main
    mesh if a hotspot is occluded internally).

    Returns
    -------
    out_filename : str
        the stitched tile sheet path
    hotspot_result : dict[str, Any]
        the dict from ``find_hotspots`` (each hotspot also gets an
        ``'auto_frame'`` entry with its visibility/occlusion info)
    """
    hs_result = find_hotspots(
        gui, icase, n_hotspots=n_hotspots, mode=mode, cluster_by=cluster_by,
        radius=radius, radius_fraction=radius_fraction,
        threshold=threshold, threshold_fraction=threshold_fraction,
        element_ids=element_ids, property_ids=property_ids, clips=clips,
    )
    hotspots = hs_result['hotspots']
    icase_id = hs_result['icase']
    location = hs_result['location']

    if ncols is None:
        ntiles = 1 + len(hotspots)
        ncols = 2 if ntiles <= 4 else 3

    out_dir = os.path.dirname(os.path.abspath(png_filename))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp_dir:
        tile_files: list[str] = []

        # Tile 0: full-model overview with all hotspot markers
        overview_png = os.path.join(tmp_dir, 'tile_00_overview.png')
        hs_actors = draw_hotspots(gui, hs_result, name='__hotspot_overview__')
        try:
            save_views(
                gui, overview_png, views=[overview_view], icase=icase_id,
                width=width, height=height,
                title=f"Overview: {hs_result['title']} (top {len(hotspots)})",
                **save_views_kwargs,
            )
        finally:
            gui.mark_actions.clear_highlight(r'__hotspot_overview__$', render=False)
            del hs_actors
        tile_files.append(overview_png)

        # Tiles 1..N: auto-framed close-up of each hotspot
        entity_word = 'Node' if location == 'node' else 'Elem'
        for h in hotspots:
            rank = h['rank']
            tile_png = os.path.join(tmp_dir, f'tile_{rank:02d}.png')
            frame_kwargs: dict[str, Any] = {
                'bounds': tuple(h['cluster_bounds']),
                'margin': margin,
                'apply': True,
                'auto_ghost_if_occluded': False,
            }
            if location == 'centroid':
                frame_kwargs['element_ids'] = h['member_ids']
            else:
                frame_kwargs['node_ids'] = h['member_ids']
            frame_info = auto_frame(gui, **frame_kwargs)
            h['auto_frame'] = {
                'direction': frame_info['direction'],
                'visible_fraction': frame_info['visible_fraction'],
                'occluded': frame_info['occluded'],
            }
            tile_kwargs = dict(save_views_kwargs)
            if frame_info['occluded'] and auto_ghost_if_occluded:
                tile_kwargs.setdefault('opacity', ghost_opacity)
            pid_str = f" PID {h['pid']}" if h['pid'] is not None else ''
            tile_title = f"#{rank}: {h['value']:.4g} ({entity_word} {h['id']}{pid_str})"
            hl_kwargs: dict[str, Any] = (
                {'highlight_element_ids': [h['id']]} if location == 'centroid'
                else {'highlight_node_ids': [h['id']]}
            )
            save_views(
                gui, tile_png, camera=frame_info['camera'], icase=icase_id,
                width=width, height=height, title=tile_title,
                **hl_kwargs, **tile_kwargs,
            )
            tile_files.append(tile_png)

        _join_images(tile_files, png_filename, ncols=ncols, padding=padding,
                     background=background)

    return png_filename, hs_result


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


def _normalize_split_panes(
    layout: Any,
    panes: list[dict[str, Any]] | dict[int | str, dict[str, Any]],
) -> tuple[str, dict[int, dict[str, Any]]]:
    """
    Normalizes ``(layout, panes)`` for :func:`save_split_view`.

    Returns ``(mode, {view_id: pane_dict})`` with an entry for every visible
    view in ``SPLIT_LAYOUT_VIEWS[mode]``.
    """
    mode = normalize_split_layout(layout)
    visible = SPLIT_LAYOUT_VIEWS[mode]
    pane_map: dict[int, dict[str, Any]] = {vid: {} for vid in visible}
    if isinstance(panes, (list, tuple)):
        if not panes:
            raise ValueError('panes is empty')
        if len(panes) > len(visible):
            raise ValueError(
                f'layout={mode!r} supports at most {len(visible)} panes; got {len(panes)}')
        for vid, pane in zip(visible, panes):
            if not isinstance(pane, dict):
                raise ValueError(f'pane {vid} must be a dict')
            pane_map[vid] = dict(pane)
    elif isinstance(panes, dict):
        if not panes:
            raise ValueError('panes is empty')
        seen: set[int] = set()
        for raw_key, pane in panes.items():
            try:
                vid = int(raw_key)
            except (TypeError, ValueError):
                raise ValueError(
                    f'pane key={raw_key!r} must be a view id in {visible}') from None
            if vid not in visible:
                raise ValueError(
                    f'pane key={raw_key!r} is not visible in layout={mode!r}; '
                    f'available views={visible}')
            if vid in seen:
                raise ValueError(f'duplicate pane key for view {vid}')
            if not isinstance(pane, dict):
                raise ValueError(f'pane {vid} must be a dict')
            seen.add(vid)
            pane_map[vid] = dict(pane)
    else:
        raise ValueError(
            'panes must be a list of dicts (clockwise order) or a dict keyed by view id (1..4)')
    return mode, pane_map


def save_split_view(
    gui: MainWindow,
    png_filename: str,
    panes: list[dict[str, Any]] | dict[int | str, dict[str, Any]],
    layout: str | int='2v',
    width: int=800,
    height: int=500,
    padding: int=4,
    background: tuple[float, float, float]=(1., 1., 1.),
    sync_cameras: bool=False,
    animation: Optional[dict[str, Any]]=None,
    **kwargs: Any,
) -> str:
    """
    Renders a multi-pane split view using ``gui.split_view_manager`` (reusing
    the same loaded model and ``gui.result_cases`` across all panes) and writes
    a single stitched image or synchronized multi-pane animation.

    Parameters
    ----------
    gui : MainWindow
        a GUI with a model (see ``create_headless_gui`` and ``load_model``)
    png_filename : str
        output image (``.png``, ``.jpg``/``.jpeg``, ``.bmp``, ``.tif``) or,
        when ``animation`` is set, synchronized animation (``.gif``, ``.mp4``,
        ``.webm``)
    panes : list[dict] or dict[int | str, dict]
        one ``save_views`` keyword dict per pane, either as a list in clockwise
        view order (``1, 2, ...``) or a dict keyed by view id (``1..4``).
        Omitted panes inherit ``**kwargs``.
    layout : str or int; default='2v'
        split-view layout: ``'1'``, ``'2v'`` (side-by-side ``[1 | 2]``),
        ``'2h'`` (stacked ``[1 / 2]``), or ``'4'`` (2x2 clockwise quad
        ``[[1 | 2] / [4 | 3]]``)
    width / height : int; default=800/500
        size of each pane in pixels (before ``magnify``)
    padding : int; default=4
        gap between panes in pixels
    background : (r, g, b) in [0, 1]; default=white
        gap color
    sync_cameras : bool; default=False
        True : capture View 1's camera and apply it to every other pane that
        does not specify its own ``camera`` (pixel-exact alignment)
    animation : dict; default=None
        synchronized multi-pane animation options (as in ``save_views``); each
        pane renders its frames in lockstep and frames are stitched per step
        into one ``.gif``, ``.mp4``, or ``.webm``
    **kwargs
        ``save_views`` keywords shared by every pane (a pane overrides them)

    Returns
    -------
    png_filename : str
        the output image or animation filename
    """
    mode, pane_map = _normalize_split_panes(layout, panes)
    if width < 1 or height < 1 or padding < 0:
        raise ValueError(
            f'width={width} and height={height} must be >= 1 and padding={padding} >= 0')
    for key in DISALLOWED_SPLIT_PANE_KEYS:
        if key in kwargs or any(key in pane for pane in pane_map.values()):
            raise ValueError(
                f'{key!r} is not allowed in save_split_view (one view per pane)')
    is_animated = (
        animation is not None or
        any(pane.get('animation') is not None for pane in pane_map.values())
    )
    ext = os.path.splitext(png_filename)[1].lower()
    if is_animated:
        if ext not in ANIMATION_EXTENSIONS:
            raise ValueError(
                f'png_filename={png_filename!r}; animated split view requires '
                f'{list(ANIMATION_EXTENSIONS)}')
    elif ext not in IMAGE_WRITERS:
        raise ValueError(f'png_filename={png_filename!r}; use {list(IMAGE_WRITERS)}')
    background = tuple(float(value) for value in background)

    mgr = gui.split_view_manager
    prev_layout = mgr.layout_mode
    prev_active = mgr.active_view_id
    prev_sync = mgr.sync_cameras

    dirname = tempfile.mkdtemp()
    try:
        gui.set_split_view(mode)
        gui.on_toggle_sync_cameras(bool(sync_cameras))

        visible = SPLIT_LAYOUT_VIEWS[mode]
        synced_camera: Optional[dict[str, Any]] = None
        pane_pngs: dict[int, str] = {}
        pane_frames: dict[int, list[str]] = {}
        anim_time: Optional[float] = None
        anim_nrepeat: int = 0
        anim_codec: Optional[str] = None

        for vid in visible:
            gui.set_active_view(vid)
            options = {**kwargs, **pane_map[vid]}
            if sync_cameras and vid != 1 and synced_camera is not None:
                if 'camera' not in pane_map[vid]:
                    options.pop('views', None)
                    options['camera'] = synced_camera
            views = options.get('views')
            if views is not None and len(views) != 1:
                raise ValueError(f'pane {vid} has views={views}; a pane is one view')

            if not is_animated:
                pane_filename = os.path.join(dirname, f'pane_{vid}.png')
                filenames = save_views(
                    gui, pane_filename, width=width, height=height, **options)
                assert len(filenames) == 1, filenames
                pane_pngs[vid] = filenames[0]
            else:
                pane_anim_override = options.pop('animation', None)
                pane_anim = {**(animation or {}), **(pane_anim_override or {})}
                if not pane_anim:
                    raise ValueError(
                        f'pane {vid} has no animation options in animated save_split_view')
                pane_frame_dir = os.path.join(dirname, f'pane_{vid}_frames')
                dummy_anim = os.path.join(dirname, f'pane_{vid}{ext}')
                with capture_animation_frames(pane_frame_dir) as cap:
                    save_views(
                        gui, dummy_anim, width=width, height=height,
                        animation=pane_anim, **options)
                pane_frames[vid] = cap['frames']
                if anim_time is None:
                    anim_time = cap['time']
                    anim_nrepeat = cap['nrepeat']
                    anim_codec = cap['codec']

            if sync_cameras and vid == 1:
                synced_camera = get_camera(gui)

        ncols, row_major_ids = SPLIT_LAYOUT_ORDER[mode]
        if not is_animated:
            ordered = [pane_pngs[vid] for vid in row_major_ids]
            _join_images(ordered, png_filename, ncols, padding, background)
        else:
            counts = {vid: len(pane_frames[vid]) for vid in row_major_ids}
            nframes = min(counts.values())
            if len(set(counts.values())) > 1:
                raise ValueError(
                    f'split-view panes produced different frame counts {counts}; '
                    'use matching time/fps/steps across panes')
            joined_dir = os.path.join(dirname, 'joined_frames')
            os.makedirs(joined_dir, exist_ok=True)
            joined_frames: list[str] = []
            for iframe in range(nframes):
                frame_out = os.path.join(joined_dir, f'frame_{iframe:05d}.png')
                ordered = [pane_frames[vid][iframe] for vid in row_major_ids]
                _join_images(ordered, frame_out, ncols, padding, background)
                joined_frames.append(frame_out)
            encode_animation(
                png_filename, joined_frames,
                time=anim_time if anim_time is not None else 2.0,
                nrepeat=anim_nrepeat, codec=anim_codec)
    finally:
        gui.on_toggle_sync_cameras(prev_sync)
        gui.set_split_view(prev_layout)
        if prev_active in SPLIT_LAYOUT_VIEWS[prev_layout]:
            gui.set_active_view(prev_active)
        shutil.rmtree(dirname, ignore_errors=True)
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


def _build_parser() -> argparse.ArgumentParser:
    """the ``python -m pyNastran.gui.headless`` arguments"""
    parser = argparse.ArgumentParser(
        prog='pyNastranGUI_headless',
        description='Saves pictures of a model without opening the GUI.  '
        'Use a --recipe for anything beyond a view of one case.')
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
    parser.add_argument('--transform', type=_case_type, default=None,
                        help='coordinate transform for --case: coord id (0=Global), '
                        "'Global', 'Coord N', 'Element', 'Material', or 'Ply'")
    parser.add_argument('--size', nargs=2, type=int, default=[1600, 1000],
                        metavar=('WIDTH', 'HEIGHT'), help='image size (default=1600 1000)')
    parser.add_argument('--list_cases', action='store_true',
                        help='print the result cases and exit')

    batch = parser.add_argument_group('recipes and watching')
    batch.add_argument('--recipe', default=None, metavar='JSON',
                       help='make every picture/query of a JSON recipe (see headless_recipe); '
                       'input/results replace the recipe\'s (e.g., rev B)')
    batch.add_argument('--output_dir', default=None,
                       help="--recipe image folder (default=the recipe's output_dir, else cwd)")
    batch.add_argument('--watch', action='store_true',
                       help='remake the images whenever the input/results/recipe files change '
                       '(Ctrl+C to stop)')
    batch.add_argument('--watch_interval', type=float, default=2.0,
                       help='seconds between --watch checks (default=2.0)')
    return parser


def _check_args(args: argparse.Namespace) -> None:
    """argument combinations argparse can't check"""
    if args.input is None and args.recipe is None:
        raise ValueError('the input file is required (unless --recipe has one)')
    if args.recipe is not None:
        used = [flag for flag, value in (('--case', args.case), ('--png', args.png),
                                         ('--transform', args.transform))
                if value is not None]
        if used or args.list_cases:
            raise ValueError(f'--recipe sets the pictures; remove {used or "--list_cases"}')
    elif args.output_dir is not None:
        raise ValueError('--output_dir requires --recipe (use -o otherwise)')
    if args.watch and args.list_cases:
        raise ValueError('--watch makes images; it can not be used with --list_cases')


def cmd_line(argv: Optional[list[str]]=None, quiet: bool=False) -> list[str]:
    """
    ``python -m pyNastran.gui.headless``

    Returns
    -------
    filenames : list[str]
        the images written ([] for --list_cases, which prints instead)
    """
    if argv is None:
        argv = sys.argv
    parser = _build_parser()
    args = parser.parse_args(argv[1:])
    _check_args(args)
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
        watched = [filename for filename in (args.input, args.results) if filename is not None]

        def run() -> list[str]:
            return _run_args(args, cache, quiet)
    if not args.watch:
        return run()

    # function-level import: headless_recipe imports this module
    from pyNastran.gui.headless_recipe import watch_files
    filenames: list[str] = []

    def run_watch() -> None:
        filenames[:] = run()
    watch_files(watched, run_watch, interval=args.watch_interval)
    return filenames


def _run_args(args: argparse.Namespace, cache: dict[str, MainWindow],
              quiet: bool) -> list[str]:
    """
    Makes the images (or prints the cases) of the command line arguments.

    Parameters
    ----------
    cache : dict[str, MainWindow]
        {'gui': the GUI} to reuse (e.g., --watch); filled on the first call
    """
    views = args.view.split(',')
    for view in views:
        parse_view(view)
    width, height = args.size
    # --list_cases prints to stdout (e.g., piped), so the GUI's loading
    # chatter goes to stderr
    quiet_load = (contextlib.redirect_stdout(sys.stderr) if args.list_cases
                  else contextlib.nullcontext())
    with quiet_load:
        if 'gui' not in cache:
            cache['gui'] = create_headless_gui(width, height)
        gui = cache['gui']
        gui.render_window.SetSize(width, height)
        load_model(gui, args.input, output_filename=args.results, input_format=args.format)

    if args.list_cases:
        for icase, info in get_case_info(gui).items():
            flags = ' [disp]' if info['is_displacement'] else (' [vector]' if info['is_vector'] else '')
            print(f"{icase:4d}: {info['title']} (subcase {info['subcase_id']}){flags}")
        return []

    png_filename = args.png
    if png_filename is None:
        png_filename = os.path.splitext(args.input)[0] + '.png'
    options = {'transform': args.transform} if args.transform is not None else None
    filenames = save_views(gui, png_filename, views=views, icase=args.case,
                           width=width, height=height, result_options=options)
    if not quiet:
        for fname in filenames:
            print(f'wrote {fname}')
    return filenames


if __name__ == '__main__':  # pragma: no cover
    cmd_line()
