"""tests pyNastran.gui.headless (offscreen screenshots)"""
from __future__ import annotations
import io
from copy import deepcopy
import os
import json
import contextlib
import tempfile
import unittest
from typing import TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy, numpy_to_vtk
from vtkmodules.vtkCommonCore import vtkLookupTable
from vtkmodules.vtkIOImage import vtkPNGReader
from vtkmodules.vtkRenderingCore import vtkBillboardTextActor3D

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.bdf.bdf import BDF, CaseControlDeck
from pyNastran.gui.headless import (
    create_headless_gui, take_screenshots, load_model, load_results, save_views, cmd_line,
    save_tiles)
from pyNastran.gui.headless_cases import (
    get_case_titles, get_case_info, find_case, probe_case, case_stats,
    get_element_centroids, add_fringe_case, get_neighbor_cells, get_point_cells,
    envelope_values, envelope_case, get_id_groups, match_case, difference_case,
    calculator_case, get_group_cells, shell_normal_check)
from pyNastran.gui.headless_view import (
    load_camera, get_camera, read_camera, parse_view, VIEWS,
    RENDER_QUALITIES, set_render_quality, set_view)
from pyNastran.gui.headless_draw import (
    highlight_ids, mark_min_max, draw_load_arrows, draw_patches, draw_spheres,
    draw_free_edges, show_coords, draw_exploded, draw_boundary_conditions, label_region)
from pyNastran.gui import headless as headless_module
from pyNastran.gui.menus.legend.write_gif import IS_IMAGEIO
if IS_IMAGEIO:
    import imageio.v3 as imageio3
from pyNastran.gui.menus.clipping.clip_utils import parse_clip
from pyNastran.gui.utils.vtk.screen_scale import view_height
from pyNastran.gui.utils.vtk.vtk_utils import COORD_TEXT_FONT_SIZE, COORD_TEXT_FONT_SIZE_MIN
from pyNastran.gui.utils.vtk.point_scaling import (
    set_point_scaling, is_point_scaled, point_scaling_options, sphere_diameters,
    validate_scale, GLYPH_SCALE_ARRAY, ID_ARRAY, POINT_SIZE_TO_SIZE, VALUE_ARRAY)
from pyNastran.gui.utils.colormaps import colormap_dict
from pyNastran.gui.gui_objects.gui_result import GuiResult
from pyNastran.gui.qt_files.scalar_bar import (
    fill_color_function, discretize_color_function, get_nlabels_ncolors, NCOLORS_CONTINUOUS,
    get_contrast_text_color, indexed_color_function_to_lookup_table)
from vtkmodules.vtkRenderingCore import vtkColorTransferFunction
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


def _png_size(png_filename: str) -> tuple[int, int]:
    """gets the (width, height) of a png"""
    reader = vtkPNGReader()
    reader.SetFileName(png_filename)
    reader.Update()
    width, height, unused_depth = reader.GetOutput().GetDimensions()
    return width, height


def _png_rgb(png_filename: str) -> np.ndarray:
    """gets the (npixels, 3) uint8 colors of a png"""
    reader = vtkPNGReader()
    reader.SetFileName(png_filename)
    reader.Update()
    rgb = vtk_to_numpy(reader.GetOutput().GetPointData().GetScalars())
    return rgb[:, :3]


def _count_billboards(gui) -> int:
    """counts the 3d text labels (e.g., min/max markers) in the renderer"""
    props = gui.rend.GetViewProps()
    return sum(isinstance(props.GetItemAsObject(iprop), vtkBillboardTextActor3D)
               for iprop in range(props.GetNumberOfItems()))


def _two_plates() -> BDF:
    """two CQUAD4s side by side: x=0-1 (eid 1) and x=1-2 (eid 2) in the xy plane"""
    model = BDF(debug=None)
    for nid, xyz in enumerate([[0., 0., 0.], [1., 0., 0.], [2., 0., 0.],
                               [0., 1., 0.], [1., 1., 0.], [2., 1., 0.]], start=1):
        model.add_grid(nid, xyz)
    model.add_cquad4(1, 1, [1, 2, 5, 4])
    model.add_cquad4(2, 1, [2, 3, 6, 5])
    model.add_pshell(1, mid1=1, t=0.1)
    model.add_mat1(1, 1e7, None, 0.3)
    return model


def _lit_halves(png_filename: str) -> tuple[int, int]:
    """counts the non-black pixels in the (left, right) image halves"""
    reader = vtkPNGReader()
    reader.SetFileName(png_filename)
    reader.Update()
    width, height, unused_depth = reader.GetOutput().GetDimensions()
    rgb = _png_rgb(png_filename).reshape(height, width, 3).astype('int32')
    lit = rgb.sum(axis=2) > 30
    return int(lit[:, :width // 2].sum()), int(lit[:, width // 2:].sum())


def _shell_bar_aero(dirname: str) -> tuple[str, str]:
    """
    Writes the small static_solid_shell_bar model (25 nodes; solids,
    shells, composites, bars, rods) with a CAERO1 panel added, so the
    tests get a 'caero' actor and every static result type (displacement,
    stress/strain incl. composites, forces, SPC forces, grid point forces).

    The element/node ids are unchanged, so the original op2 still matches.

    Returns
    -------
    bdf_filename, op2_filename : str
    """
    bdf_filename0 = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
    op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
    model = read_bdf(bdf_filename0, debug=None)
    model.add_aero(velocity=1.0, cref=1.0, rho_ref=1.0)
    model.add_paero1(10000)
    model.add_caero1(10000, 10000, 1, p1=[0., -1., 3.5], x12=1.0,
                     p4=[0., 2., 3.5], x43=1.0, nspan=2, nchord=2)
    bdf_filename = os.path.join(dirname, 'shell_bar_aero.bdf')
    model.write_bdf(bdf_filename)
    return bdf_filename, op2_filename


def _create_gui(width: int, height: int) -> MainWindow:
    """
    Creates a headless GUI in a consistent state: the default settings
    (not the user's Preferences) with the min/max labels hidden and small
    axis labels, so the lit-pixel counts only measure the model.
    """
    gui = create_headless_gui(width, height, default_settings=True)
    settings = gui.settings
    if settings.is_min_visible:
        gui.view_actions.on_show_hide_min_actor()
    if settings.is_max_visible:
        gui.view_actions.on_show_hide_max_actor()
    settings.set_coord_text_scale(0.12, render=False)
    return gui


class TestHeadless(unittest.TestCase):
    def test_headless_geometry_results(self):
        """
        Loads the shell/bar + CAERO1 geometry/results into one offscreen GUI and checks:
         - geometry-only images are written for multiple views
         - the image size is width*magnify x height*magnify (exact)
         - the op2 adds result cases, and a displacement case can be plotted
         - the max marker labels the node at the fringe argmax (exact)
         - opacity/hidden actors are applied, groups (element & property ids)
           write one image each, and the min/max labels are removed after
         - groups_by_property writes one image per property id
         - the command line writes the -o image at --size
        Tolerances: none (file existence and exact pixel sizes).
        """
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename, op2_filename = _shell_bar_aero(dirname)
            gui = create_headless_gui(default_settings=True)
            png_filename = os.path.join(dirname, 'model.png')
            png_filenames = take_screenshots(
                bdf_filename, png_filename, views=['iso', '+z', '-y'],
                width=400, height=300, magnify=2, gui=gui)
            assert len(png_filenames) == 3, png_filenames
            assert png_filenames[0].endswith('model_iso.png'), png_filenames
            for fname in png_filenames:
                assert os.path.exists(fname), fname
                assert _png_size(fname) == (800, 600), (fname, _png_size(fname))

            png_filename = os.path.join(dirname, 'model_disp.png')
            take_screenshots(bdf_filename, png_filename, output_filename=op2_filename,
                             width=400, height=300, gui=gui, icase=0)
            titles = get_case_titles(gui)
            icases = [icase for icase, title in titles.items()
                      if title.startswith('Displacement')]
            assert len(icases), titles
            take_screenshots(bdf_filename, png_filename, output_filename=op2_filename,
                             icase=icases[0], show_text=True,
                             width=400, height=300, gui=gui)
            assert _png_size(png_filename) == (400, 300)

            # min/max markers: the max node matches the fringe argmax (exact)
            icase = icases[0]
            obj, (i, resname) = gui.result_cases[icase]
            fringe = obj.get_fringe_result(i, resname)
            nid_max = gui.node_ids[np.nanargmax(fringe)]
            actors = mark_min_max(gui, icase)
            assert len(actors) == 4, actors  # 2 labels + 2 markers
            assert f'Node {nid_max}' in actors[2].GetInput(), actors[2].GetInput()
            for actor in actors:
                gui.rend.RemoveActor(actor)

            # transparency, hidden actors, property groups, min/max in a group
            pids = gui.find_result_by_name('PropertyID', restype='fringe')
            upids = np.unique(pids)
            png_filename = os.path.join(dirname, 'model_grp.png')
            n_annotations0 = _count_billboards(gui)
            png_filenames = take_screenshots(
                bdf_filename, png_filename, output_filename=op2_filename,
                icase=icase, show_min_max=True,
                opacity={'main': 0.5, 'caero': 0.3}, hidden_actors=['caero'],
                groups={'eids': gui.element_ids[:100]},
                group_property_ids={'two_pids': upids[:2]},
                width=400, height=300, gui=gui)
            assert [os.path.basename(fname) for fname in png_filenames] == [
                'model_grp_eids.png', 'model_grp_two_pids.png'], png_filenames
            # the opacity/visibility are restored, so the GUI is reusable
            assert gui.geometry_actors['main'].GetProperty().GetOpacity() == 1.0
            assert gui.geometry_actors['caero'].GetVisibility()
            # the group markers are cleaned up
            # (the GUI may have its own labels)
            n_annotations = _count_billboards(gui)
            assert n_annotations == n_annotations0, (n_annotations, n_annotations0)

            png_filename = os.path.join(dirname, 'model_pid.png')
            png_filenames = take_screenshots(
                bdf_filename, png_filename, groups_by_property=True,
                width=200, height=100, gui=gui)
            assert len(png_filenames) == len(upids), (len(png_filenames), len(upids))

            with self.assertRaises(ValueError):
                take_screenshots(bdf_filename, png_filename, views=['bad'], gui=gui)
            with self.assertRaises(ValueError):
                take_screenshots(bdf_filename, png_filename, opacity={'bad': 0.5}, gui=gui)
            with self.assertRaises(ValueError):
                take_screenshots(bdf_filename, png_filename, show_min_max=True, gui=gui)

            # command line; a leading '-' view needs '--view=-x'
            png_filename = os.path.join(dirname, 'model_cmd.png')
            png_filename_g1 = os.path.join(dirname, 'model_cmd_g1.png')
            png_filenames = cmd_line(
                ['pyNastranGUI_headless', bdf_filename, '-o', png_filename,
                 '--view=-x', '--size', '200', '100', '--opacity', '0.5',
                 '--opacity', 'caero=0.2', '--group', 'g1=1:100000', '--hide', 'caero'],
                quiet=True)
            assert png_filenames == [png_filename_g1], png_filenames
            assert _png_size(png_filenames[0]) == (200, 100)

    def test_headless_reuse(self):
        """
        Loads the shell/bar model once and makes many pictures with save_views
        (no reload, no new GUI):
         - geometry -> fringe -> geometry toggles the legend (exact)
         - width/height change the image size per call (exact)
         - opacity/hidden actors/groups only apply to that call
           (opacity, visibility, and the shown cell count are restored)
         - errors (bad view/case, min/max without a case) leave the GUI usable
        Tolerances: none (exact sizes, opacity, and counts).
        """
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename, op2_filename = _shell_bar_aero(dirname)
            gui = _create_gui(300, 200)
            assert load_model(gui, bdf_filename, op2_filename) == 'nastran'
            titles = get_case_titles(gui)
            icase = [icase for icase, title in titles.items()
                     if title.startswith('Displacement')][0]
            main_prop = gui.geometry_actors['main'].GetProperty()
            opacity0 = main_prop.GetOpacity()

            fname = os.path.join(dirname, 'geom.png')
            assert save_views(gui, fname, icase=None) == [fname]
            assert not gui.scalar_bar_actor.GetVisibility()

            fnames = save_views(gui, os.path.join(dirname, 'disp.png'), icase=icase,
                                views=['iso', '+z'], show_min_max=True,
                                opacity={'main': 0.4}, hidden_actors=['caero'],
                                groups={'g1': gui.element_ids[:50]},
                                width=200, height=100)
            assert [os.path.basename(fname) for fname in fnames] == [
                'disp_g1_iso.png', 'disp_g1_+z.png'], fnames
            assert _png_size(fnames[0]) == (200, 100)
            assert gui.scalar_bar_actor.GetVisibility()
            assert main_prop.GetOpacity() == opacity0
            assert gui.geometry_actors['caero'].GetVisibility()
            assert gui.grid_selected.GetNumberOfCells() == gui.grid.GetNumberOfCells()

            with self.assertRaises(ValueError):
                save_views(gui, fname, views=['bad'])
            with self.assertRaises(ValueError):
                save_views(gui, fname, icase=10**6)
            with self.assertRaises(ValueError):
                save_views(gui, fname, icase=None, show_min_max=True)
            with self.assertRaises(ValueError):
                save_views(gui, fname, opacity={'bad': 0.5})
            assert main_prop.GetOpacity() == opacity0

            os.remove(fname)
            assert save_views(gui, fname, views=['-y'], icase=None) == [fname]
            assert os.path.exists(fname)
            assert not gui.scalar_bar_actor.GetVisibility()
            assert _png_size(fname) == (200, 100)

    def test_headless_result_settings(self):
        """
        Loads the shell/bar model once and checks the result controls of save_views:
         - find_case: int, exact title, ';' pieces + 'Subcase N' (exact
           subcase), and ValueError for ambiguous/missing text
         - get_case_info flags the displacement case (is_displacement)
         - deflection_scale=1.0 is the true deflection: the max grid motion
           equals the max displacement magnitude (rtol=1e-5; float32 grid)
         - legend min/max/colormap/nlabels/data_format reach the scalar bar
           (range exact) and the result object is restored after the call
           (exact)
         - above_color/below_color: with max_value at half the peak, the image
           has magenta (above) pixels (exact color match), the legend gets
           the swatches, and the color function/scalar bar flags are
           restored after the call (exact)
         - icase_disp deflects a different fringe (PropertyID); the next
           geometry call restores the nominal grid (exact)
         - icase_vector/arrow_scale set the glyph scale (exact) and show arrows
         - highlight_ids: actor/label counts, nodal values in the node labels,
           missing ids skipped; save_views removes the highlight actors
         - bad inputs raise ValueError before the GUI is changed
         - the command line takes case text, --scale, --min/--max,
           --colormap, --above_color, and --highlight_*
        Tolerances: rtol=1e-5 on the deflection; everything else exact.
        """
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename, op2_filename = _shell_bar_aero(dirname)
            gui = _create_gui(300, 200)
            load_model(gui, bdf_filename, op2_filename)
            info = get_case_info(gui)
            icase_disp = find_case(gui, 'Displacement T_XYZ; Subcase 1')
            icase_rot = find_case(gui, 'displacement r_xyz')
            icase_pid = find_case(gui, 'PropertyID')
            assert find_case(gui, icase_disp) == icase_disp
            assert info[icase_disp]['is_displacement'], info[icase_disp]
            assert info[icase_disp]['subcase_id'] == 1, info[icase_disp]
            assert not info[icase_pid]['is_displacement'], info[icase_pid]
            for bad_case in ('Thickness', 'not a result', 'Displacement; Subcase 2', 10**6):
                with self.assertRaises(ValueError):
                    find_case(gui, bad_case)

            # every result type loads (the user's saved GUI settings can turn off
            # stress/strain/force) and the composite results are loaded once
            # (the SOL 144 TFLAP hinge moment key used to add them again)
            paths = [infoi['path'] for infoi in info.values()]
            for path in ('Subcase 1; DEFAULT / Static / Stress / Composite Plate Stress / Max Principal',
                         'Subcase 1; DEFAULT / Static / Strain / Composite Plate Strain / Max Principal',
                         'Subcase 1; DEFAULT / Static / Force / Plate Force / Fx',
                         'Subcase 1; DEFAULT / Static / SPC Forces T_XYZ',
                         'Subcase 1; DEFAULT / Static / Grid Point Forces'):
                assert paths.count(path) == 1, (path, paths.count(path))
            # the path tells stress from strain (the titles are the same)
            icase_stress = find_case(gui, 'Stress / Composite Plate Stress / Max Principal')
            icase_strain = find_case(gui, 'Strain / Composite Plate Strain / Max Principal')
            assert info[icase_stress]['title'] == info[icase_strain]['title']
            assert icase_stress != icase_strain

            fname = os.path.join(dirname, 'tmp.png')
            xyz0 = vtk_to_numpy(gui.grid.GetPoints().GetData()).copy()

            # true-scale deflection + legend settings
            obj, (i, resname) = gui.result_cases[icase_disp]
            def get_state() -> tuple:
                # the result setters store None (default) as -1
                colors = tuple(-1 if value is None else value
                               for value in obj.get_nlabels_labelsize_ncolors_colormap(i, resname))
                return (obj.get_min_max(i, resname), obj.get_data_format(i, resname),
                        colors, obj.get_scale(i, resname))
            state0 = get_state()
            save_views(gui, fname, icase='Displacement T_XYZ', deflection_scale=1.0,
                       min_value=0.0, max_value=1.0, colormap='viridis', nlabels=3,
                       data_format='%.2f')
            dxyz = vtk_to_numpy(gui.grid.GetPoints().GetData()) - xyz0
            fringe = obj.get_fringe_result(i, resname)
            assert np.allclose(np.linalg.norm(dxyz, axis=1).max(), np.nanmax(fringe), rtol=1e-5)
            assert gui.scalar_bar_actor.GetLookupTable().GetRange() == (0.0, 1.0)
            state = get_state()
            assert state == state0, (state, state0)

            # out-of-range colors: magenta above half the peak, on a black
            # background with lighting off so the fringe colors are exact
            color_function = gui.color_function
            scalar_bar = gui.scalar_bar_actor
            flags0 = (color_function.GetUseAboveRangeColor(), color_function.GetUseBelowRangeColor(),
                      scalar_bar.GetDrawAboveRangeSwatch(), scalar_bar.GetDrawBelowRangeSwatch())
            fnames = save_views(gui, fname, icase=icase_disp, views=['+z'], background=(0., 0., 0.),
                                min_value=0.0, max_value=0.5 * float(np.nanmax(fringe)),
                                above_color=(1., 0., 1.), below_color=(0.5, 0.5, 0.5),
                                lighting='flat')
            rgb = _png_rgb(fnames[0])
            is_magenta = (rgb[:, 0] == 255) & (rgb[:, 1] == 0) & (rgb[:, 2] == 255)
            assert is_magenta.sum() > 100, is_magenta.sum()
            flags = (color_function.GetUseAboveRangeColor(), color_function.GetUseBelowRangeColor(),
                     scalar_bar.GetDrawAboveRangeSwatch(), scalar_bar.GetDrawBelowRangeSwatch())
            assert flags == flags0, (flags, flags0)

            # a different fringe on the deflected shape; geometry resets it
            save_views(gui, fname, icase=icase_pid, icase_disp=icase_disp, deflection_scale=2.0)
            dxyz = vtk_to_numpy(gui.grid.GetPoints().GetData()) - xyz0
            assert np.allclose(np.linalg.norm(dxyz, axis=1).max(), 2 * np.nanmax(fringe), rtol=1e-5)
            assert gui.icase_fringe == icase_pid, gui.icase_fringe
            save_views(gui, fname)
            assert np.array_equal(vtk_to_numpy(gui.grid.GetPoints().GetData()), xyz0)

            # arrows
            save_views(gui, fname, icase_vector=icase_rot, arrow_scale=1000.)
            assert gui.glyphs.GetScaleFactor() == 1000. * gui.glyph_scale_factor
            assert gui.arrow_actor.GetVisibility()
            save_views(gui, fname)
            assert not gui.arrow_actor.GetVisibility()

            # highlights: 3 nodes (+1 missing) and 5 elements
            gui.cycle_results_explicit(icase_disp, explicit=True, show_msg=False)
            nids = gui.node_ids[:3]
            eids = gui.element_ids[:5]
            actors = highlight_ids(gui, node_ids=np.hstack([nids, [10**8]]),
                                   element_ids=eids, icase=icase_disp)
            # node points + 3 labels, element cells + 5 labels
            assert len(actors) == 10, len(actors)
            value = obj.get_data_format(i, resname) % fringe[0]
            assert actors[1].GetInput() == f'Node {nids[0]}\n{value}', actors[1].GetInput()
            assert actors[5].GetInput() == f'Element {eids[0]}', actors[5].GetInput()
            assert actors[4].GetMapper().GetInput().GetNumberOfCells() == 5
            for actor in actors:
                gui.rend.RemoveActor(actor)
            nprops0 = gui.rend.GetViewProps().GetNumberOfItems()
            save_views(gui, fname, icase=icase_disp, highlight_node_ids=nids,
                       highlight_element_ids=eids)
            assert gui.rend.GetViewProps().GetNumberOfItems() == nprops0

            # bad inputs
            bad_kwargs = [
                {'icase': None, 'deflection_scale': 2.0},  # no displacement case
                {'icase': icase_pid, 'deflection_scale': 2.0},
                {'icase_disp': icase_pid},  # not a displacement
                {'arrow_scale': 2.0},
                {'icase': icase_disp, 'colormap': 'bad'},
                {'icase': icase_disp, 'min_value': 1.0, 'max_value': 0.0},
                {'icase': icase_disp, 'data_format': 'bad'},
                {'icase': None, 'min_value': 0.0},  # no fringe case
                {'icase': 'Thickness'},
                {'icase': None, 'above_color': (1., 0., 1.)},  # no fringe case
                {'icase': icase_disp, 'below_color': (2., 0., 0.)},
            ]
            for kwargs in bad_kwargs:
                with self.assertRaises(ValueError, msg=str(kwargs)):
                    save_views(gui, fname, **kwargs)
            assert save_views(gui, fname, icase=icase_disp) == [fname]

            png_filename = os.path.join(dirname, 'model_cmd.png')
            png_filenames = cmd_line(
                ['pyNastranGUI_headless', bdf_filename, op2_filename, '-o', png_filename,
                 '--case', 'Displacement T_XYZ; Subcase 1', '--scale', '1.0',
                 '--min', '0', '--max', '2', '--colormap', 'viridis',
                 '--above_color', '1', '0', '1',
                 '--highlight_nodes', f'{nids[0]}:{nids[1]}', '--size', '200', '100'],
                quiet=True)
            assert png_filenames == [png_filename], png_filenames
            assert _png_size(png_filename) == (200, 100)

    def test_gui_out_of_range_colors(self):
        """
        The GUI legend's above-max/below-min colors (Settings, shared with
        headless above_color/below_color):
         - off by default (values clamp to the colormap end colors)
         - the Legend window's checkboxes/colors go through apply_legend into
           Settings and the lookup table/scalar bar swatches
         - they persist when the fringe case changes (scalar_bar.update)
         - headless above_color overrides them for one call, then restores
         - they round-trip through QSettings save/load
        Tolerances: colors to 1e-12; everything else exact.
        """
        from qtpy.QtCore import QSettings
        from pyNastran.gui.menus.legend.qt_legend import LegendPropertiesWindow
        dirname0 = self.enterContext(tempfile.TemporaryDirectory())
        bdf_filename, op2_filename = _shell_bar_aero(dirname0)
        gui = _create_gui(300, 200)
        load_model(gui, bdf_filename, op2_filename)
        settings = gui.settings
        color_function = gui.color_function
        scalar_bar = gui.scalar_bar_actor

        def get_flags() -> tuple[bool, bool, bool, bool]:
            return (bool(color_function.GetUseAboveRangeColor()),
                    bool(color_function.GetUseBelowRangeColor()),
                    bool(scalar_bar.GetDrawAboveRangeSwatch()),
                    bool(scalar_bar.GetDrawBelowRangeSwatch()))

        titles = get_case_titles(gui)
        icases = [icase for icase, title in titles.items() if title.startswith('Displacement')]
        gui.cycle_results_explicit(icases[0], explicit=True, show_msg=False)
        assert get_flags() == (False, False, False, False)

        # the legend window -> apply_legend
        obj, (i, resname) = gui.result_cases[icases[0]]
        min_value, max_value = obj.get_min_max(i, resname)
        scale, phase, default_scale, default_phase = gui.legend_obj.get_legend_disp(gui.icase_disp)
        arrow_scale, default_arrow_scale = gui.legend_obj.get_legend_vector(gui.icase_vector)
        data = {
            'icase_fringe': gui.icase_fringe, 'icase_disp': gui.icase_disp,
            'icase_vector': gui.icase_vector,
            'is_fringe': True, 'font_size': 8, 'title': 'disp',
            'min_value': min_value, 'max_value': max_value, 'filter_value': None,
            'scale': scale, 'default_scale': default_scale, 'arrow_scale': arrow_scale,
            'default_arrow_scale': default_arrow_scale, 'phase': phase,
            'default_phase': default_phase,
            'nlabels': None, 'default_nlabels': None, 'labelsize': None,
            'default_labelsize': None, 'ncolors': None, 'default_ncolors': None,
            'colormap': 'jet', 'default_colormap': 'jet',
            'default_format': '%g', 'format': '%g',
            'use_above_range_color': settings.use_above_range_color,
            'above_range_color': settings.above_range_color,
            'use_below_range_color': settings.use_below_range_color,
            'below_range_color': settings.below_range_color,
            'is_low_to_high': True, 'is_discrete': settings.is_discrete_colors,
            'is_horizontal': False,
            'is_shown': True, 'clicked_ok': False, 'close': False,
        }
        window = LegendPropertiesWindow(data, show_animation_button=False)
        assert not window.above_range_color_edit.isEnabled()
        window.above_range_checkbox.setChecked(True)
        window.on_above_range_checkbox()
        assert window.above_range_color_edit.isEnabled()
        window._above_range_color = (0., 1., 0.)
        window.below_range_checkbox.setChecked(True)
        assert window.on_validate()
        gui.legend_obj.apply_legend(window.out_data)
        assert settings.use_above_range_color and settings.use_below_range_color
        assert get_flags() == (True, True, True, True)
        assert np.allclose(color_function.GetAboveRangeColor(), (0., 1., 0.), atol=1e-12)
        assert np.allclose(color_function.GetBelowRangeColor(), settings.below_range_color, atol=1e-12)
        assert not settings.is_discrete_colors

        # Discrete Colors (a global setting) and Label Size (this result)
        assert not window.discrete_checkbox.isChecked()
        window.discrete_checkbox.setChecked(True)
        window.labelsize_edit.setText('20')
        assert window.on_validate()
        gui.legend_obj.apply_legend(window.out_data)
        assert settings.is_discrete_colors
        assert gui.grid_mapper.GetInterpolateScalarsBeforeMapping()
        label_prop = gui.scalar_bar.scalar_bar.GetLabelTextProperty()
        assert label_prop.GetFontSize() == 20, label_prop.GetFontSize()
        window.discrete_checkbox.setChecked(False)
        window.labelsize_edit.setText('')
        assert window.on_validate()
        gui.legend_obj.apply_legend(window.out_data)
        assert not settings.is_discrete_colors
        assert label_prop.GetFontSize() == settings.legend_text_size
        # a blank Label Size shows the global (Preferences) size
        window.set_legend_text_size(16)
        assert window.labelsize_edit.placeholderText() == '16 (Preferences)'
        window.set_legend_text_size(0)
        assert window.labelsize_edit.placeholderText() == 'Auto (Preferences)'

        # Color Map (this result): the legend window -> the color function the
        # model's mapper uses (jet's 75% point is yellow; viridis isn't)
        mapper_lut = gui.grid_mapper.GetLookupTable
        cmin, cmax = color_function.GetRange()
        value75 = cmin + 0.75 * (cmax - cmin)
        for colormap in ('viridis', 'jet'):
            window.colormap_edit.setCurrentIndex(window.colormap_edit.findText(colormap))
            assert window.on_validate()
            gui.legend_obj.apply_legend(window.out_data)
            assert gui.scalar_bar.colormap == colormap, gui.scalar_bar.colormap
            assert mapper_lut() is color_function
            is_yellow = np.allclose(color_function.GetColor(value75), (1., 1., 0.), atol=1e-3)
            assert is_yellow == (colormap == 'jet'), (colormap, color_function.GetColor(value75))

        # a new fringe keeps them
        gui.cycle_results_explicit(icases[1], explicit=True, show_msg=False)
        assert get_flags() == (True, True, True, True)

        # headless override is temporary
        with tempfile.TemporaryDirectory() as dirname:
            save_views(gui, os.path.join(dirname, 'disp.png'), icase=icases[0],
                       above_color=(1., 0., 0.))
        assert np.allclose(color_function.GetAboveRangeColor(), (0., 1., 0.), atol=1e-12)
        assert settings.above_range_color == (0., 1., 0.)

        # turn one side off
        settings.set_out_of_range_colors(True, (0., 1., 0.), False, settings.below_range_color,
                                         render=False)
        assert get_flags() == (True, False, True, False)
        with self.assertRaises(ValueError):
            settings.set_out_of_range_colors(True, (2., 0., 0.), False, (0., 0., 0.))

        # QSettings round trip
        with tempfile.TemporaryDirectory() as dirname:
            qsettings = QSettings(os.path.join(dirname, 'settings.ini'), QSettings.IniFormat)
            settings.save(qsettings, is_testing=True)
            settings.use_above_range_color = False
            settings.above_range_color = (0., 0., 0.)
            settings.load(qsettings)
            del qsettings
        assert settings.use_above_range_color is True
        assert settings.use_below_range_color is False
        assert np.allclose(settings.above_range_color, (0., 1., 0.), atol=1e-12)

    def test_gui_default_colormap(self):
        """
        Results default to colormap='' ("Default" in the legend), which
        follows the Preferences colormap (Settings.colormap):
         - every result but Normals is '' (Normals keep 'jet' for the
           front/back face colors)
         - Settings.set_colormap recolors a Default result
         - the legend window shows '' as "Default" (index 0) and returns ''
           for it; a named colormap round-trips as itself
        Tolerances: colors to 1e-3; everything else exact.
        """
        from pyNastran.gui.gui_objects.gui_result import NormalResult
        from pyNastran.gui.menus.legend.qt_legend import LegendPropertiesWindow
        dirname = self.enterContext(tempfile.TemporaryDirectory())
        bdf_filename, op2_filename = _shell_bar_aero(dirname)
        gui = _create_gui(300, 200)
        load_model(gui, bdf_filename, op2_filename)
        settings = gui.settings
        color_function = gui.color_function

        nnormals = 0
        for icase, (obj, (i, resname)) in gui.result_cases.items():
            colormap = obj.get_nlabels_labelsize_ncolors_colormap(i, resname)[3]
            if isinstance(obj, NormalResult):
                nnormals += 1
                assert colormap == 'jet', (icase, colormap)
            else:
                assert colormap in {'', None}, (icase, obj.class_name, colormap)  # None: also Default
        assert nnormals > 0

        titles = get_case_titles(gui)
        icase = [icase for icase, title in titles.items() if title.startswith('Displacement')][0]
        gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
        cmin, cmax = color_function.GetRange()
        value75 = cmin + 0.75 * (cmax - cmin)
        for colormap in ('viridis', 'jet'):
            settings.set_colormap(colormap, render=False)
            assert gui.scalar_bar.colormap == colormap, gui.scalar_bar.colormap
            is_yellow = np.allclose(color_function.GetColor(value75), (1., 1., 0.), atol=1e-3)
            assert is_yellow == (colormap == 'jet'), (colormap, color_function.GetColor(value75))
        with self.assertRaises(ValueError):
            settings.set_colormap('cat')

        # the legend window: '' <-> "Default"
        obj, (i, resname) = gui.result_cases[icase]
        min_value, max_value = obj.get_min_max(i, resname)
        scale, phase, default_scale, default_phase = gui.legend_obj.get_legend_disp(gui.icase_disp)
        arrow_scale, default_arrow_scale = gui.legend_obj.get_legend_vector(gui.icase_vector)
        data = {
            'icase_fringe': icase, 'icase_disp': gui.icase_disp,
            'icase_vector': gui.icase_vector,
            'is_fringe': True, 'font_size': 8, 'title': 'disp',
            'min_value': min_value, 'max_value': max_value, 'filter_value': None,
            'scale': scale, 'default_scale': default_scale, 'arrow_scale': arrow_scale,
            'default_arrow_scale': default_arrow_scale, 'phase': phase,
            'default_phase': default_phase,
            'nlabels': None, 'default_nlabels': None, 'labelsize': None,
            'default_labelsize': None, 'ncolors': None, 'default_ncolors': None,
            'colormap': '', 'default_colormap': '',
            'default_format': '%g', 'format': '%g',
            'use_above_range_color': False, 'above_range_color': (1., 0., 1.),
            'use_below_range_color': False, 'below_range_color': (0.3, 0.3, 0.3),
            'is_low_to_high': True, 'is_discrete': False, 'is_horizontal': False,
            'is_shown': True, 'clicked_ok': False, 'close': False,
        }
        window = LegendPropertiesWindow(data, show_animation_button=False)
        assert window.colormap_edit.currentIndex() == 0
        assert window.colormap_edit.currentText() == 'Default'
        assert window.on_validate()
        assert window.out_data['colormap'] == ''
        window.colormap_edit.setCurrentIndex(window.colormap_edit.findText('viridis'))
        assert window.on_validate()
        assert window.out_data['colormap'] == 'viridis'
        gui.legend_obj.apply_legend(window.out_data)
        assert obj.get_nlabels_labelsize_ncolors_colormap(i, resname)[3] == 'viridis'
        window.on_default_colormap()
        assert window.colormap_edit.currentText() == 'Default'
        assert window.on_validate()
        gui.legend_obj.apply_legend(window.out_data)
        assert obj.get_nlabels_labelsize_ncolors_colormap(i, resname)[3] == ''

    def test_headless_formats(self):
        """
        Each input format/extension loads and writes an image:
         - format=None guesses like pyNastranGUI: .bdf/.op2 -> nastran,
           .h5 -> its contents (pyNastran BDF h5 + OP2 h5 results -> nastran,
           MSC h5 -> nastran3), .obj -> obj (Wavefront)
         - format='nastran' loads a pickled BDF .obj
        Also a regression test for nastran3 (a CQUAD8 without midside nodes
        crashed VTK) and the BDF hdf5 loader (CBEAM offt, encoding).
        A disabled format (nastran3) says so instead of "import failed".
        Tolerances: none (element counts are exact).
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        msc_h5_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.h5')
        wavefront_filename = os.path.join(PKG_PATH, 'converters', 'dev', 'obj', 'shuttle.obj')
        with tempfile.TemporaryDirectory() as dirname:
            bdf_h5_filename = os.path.join(dirname, 'tmp_model.h5')
            op2_h5_filename = os.path.join(dirname, 'tmp_model_op2.h5')

            # the pickled .obj is written here, not next to the .bdf:
            # other tests write/delete MODEL_PATH/.../static_solid_shell_bar.obj,
            # so a shared copy makes this test depend on test order
            obj_filename = os.path.join(dirname, 'tmp_model.obj')
            model = read_bdf(bdf_filename, debug=None)
            model.export_hdf5_filename(bdf_h5_filename)
            model.save(obj_filename, unxref=True)
            read_op2(op2_filename, debug=None).export_hdf5_filename(op2_h5_filename)

            # (name, input_format, geometry, results)
            cases = [
                ('bdf_op2', None, bdf_filename, op2_filename),
                ('bdf_h5', None, bdf_h5_filename, op2_h5_filename),
                ('pickle_obj', 'nastran', obj_filename, None),
                ('msc_h5', None, msc_h5_filename, None),
                ('wavefront_obj', None, wavefront_filename, None),
            ]
            nelements = {}
            for name, input_format, geom_filename, results_filename in cases:
                gui = create_headless_gui(200, 100, default_settings=True)
                # nastran3/obj are DEV formats (off by default in a release);
                # turn on the ones tested here
                gui.settings.format_enabled.update({'nastran3': True, 'obj': True})
                gui.update_formats()
                png_filename = os.path.join(dirname, f'{name}.png')
                take_screenshots(geom_filename, png_filename, output_filename=results_filename,
                                 input_format=input_format, width=200, height=100, gui=gui)
                assert os.path.exists(png_filename), name
                nelements[name] = gui.grid.GetNumberOfCells()
            assert nelements['bdf_h5'] == nelements['bdf_op2'], nelements
            assert nelements['pickle_obj'] == nelements['bdf_op2'], nelements
            assert nelements['msc_h5'] == 29, nelements
            assert nelements['wavefront_obj'] == 375, nelements

            gui = create_headless_gui(200, 100, default_settings=True)
            gui.settings.format_enabled['nastran3'] = False
            gui.update_formats()
            with self.assertRaisesRegex(RuntimeError, 'disabled'):
                gui.on_load_geometry(msc_h5_filename, geometry_format='nastran3')


    def test_headless_objects_camera_clip(self):
        """
        Tests (exact pixel counts/colors, offscreen):
         - load_model takes a BDF object ('nastran'); another object needs
           input_format (BDFv3 -> 'nastran3' is tested in bdf_vectorized3)
         - save_camera/load_camera (json) reproduce the camera (exact, but
           the reset clip range) and the image (<0.05% of the pixels differ,
           on edge lines); camera can't be combined with views
         - parse_clip: 'x>1' keeps +x, 'y<=0' keeps -y, 6 floats = origin
           + unit normal; bad text raises
         - clip=['x>1'] (with the same camera) blanks the left plate and
           leaves the right one unchanged; the planes are removed after
         - highlight_color colors the highlight, and the save_views
           highlight set is cleared afterwards
         - the command line --camera/--save_camera/--clip/--highlight_color
        """
        black = (0., 0., 0.)
        with tempfile.TemporaryDirectory() as tmp:
            gui = _create_gui(400, 300)
            self.assertEqual(load_model(gui, _two_plates()), 'nastran')
            with self.assertRaises(ValueError):
                load_model(gui, object())

            cam = os.path.join(tmp, 'cam.json')
            full = os.path.join(tmp, 'full.png')
            save_views(gui, full, views=['+z'], icase=None, background=black,
                       save_camera_filename=cam)
            camera0 = get_camera(gui)
            load_camera(gui, cam)
            camera1 = get_camera(gui)
            # load_camera resets the clipping range to the model
            del camera0['clip_range'], camera1['clip_range']
            self.assertEqual(camera0, camera1)
            again = os.path.join(tmp, 'again.png')
            save_views(gui, again, icase=None, background=black, camera=cam)
            # edge lines may differ by a few pixels (the reset clip range
            # changes the depth precision)
            ndiff = int(np.any(_png_rgb(full) != _png_rgb(again), axis=1).sum())
            self.assertLess(ndiff, 0.0005 * len(_png_rgb(full)))
            with self.assertRaises(ValueError):
                save_views(gui, again, views=['+z'], camera=cam)

            for clip, origin, normal in (('x>1', [1, 0, 0], [1, 0, 0]),
                                         ('y<=0', [0, 0, 0], [0, -1, 0]),
                                         ('0,0,2,0,0,-3', [0, 0, 2], [0, 0, -1])):
                origin2, normal2 = parse_clip(clip)
                np.testing.assert_array_equal(origin2, origin)
                np.testing.assert_array_equal(normal2, normal)
            for bad in ('x=1', 'w>1', '1,2,3', '0,0,0,0,0,0'):
                with self.assertRaises(ValueError):
                    parse_clip(bad)

            clipped = os.path.join(tmp, 'clip.png')
            # no outline, so the right plate is pixel-identical
            save_views(gui, clipped, icase=None, background=black, camera=cam, clip=['x>1'],
                       show_clip_outlines=False)
            left0, right0 = _lit_halves(full)
            left, right = _lit_halves(clipped)
            self.assertGreater(left0, 1000)
            self.assertLess(left, left0 // 20)
            self.assertEqual(right, right0)
            for actor in gui.geometry_actors.values():
                if hasattr(actor, 'GetMapper') and actor.GetMapper() is not None:
                    self.assertEqual(actor.GetMapper().GetNumberOfClippingPlanes(), 0)
            # the clip fits what's left: the right plate fills the view
            fit = os.path.join(tmp, 'fit.png')
            save_views(gui, fit, views=['+z'], icase=None, background=black, clip=['x>1'])
            self.assertGreater(sum(_lit_halves(fit)), right0)

            green = os.path.join(tmp, 'green.png')
            save_views(gui, green, icase=None, background=black, camera=cam,
                       highlight_element_ids=np.array([2]), highlight_labels=False,
                       highlight_color=(0., 1., 0.))
            rgb = _png_rgb(green)
            self.assertGreater(int(((rgb[:, 1] > 200) & (rgb[:, 0] < 60) & (rgb[:, 2] < 60)).sum()), 50)
            self.assertEqual(gui.mark_actions.highlights, {})

            bdf = os.path.join(tmp, 'plates.bdf')
            _two_plates().write_bdf(bdf)
            cam2 = os.path.join(tmp, 'cam2.json')
            out = cmd_line(['headless', bdf, '-o', os.path.join(tmp, 'cmd.png'), '--view=+z',
                            '--save_camera', cam2, '--size', '200', '150'], quiet=True)
            self.assertTrue(os.path.exists(cam2))
            out = cmd_line(['headless', bdf, '-o', os.path.join(tmp, 'cmd2.png'),
                            '--camera', cam2, '--clip', 'x>1', '--clip', 'y<0.5',
                            '--highlight_elements', '2', '--highlight_color', '0', '1', '0',
                            '--size', '200', '150'], quiet=True)
            self.assertEqual(len(out), 1)
            self.assertTrue(os.path.exists(out[0]))

    def test_headless_clip_box(self):
        """
        Tests the save_views clip box/mode on two plates (eid 1 x=0-1, eid 2 x=1-2):
         - clip_box x=1.2-5 (with the same camera) blanks the left plate
           (< 1/20 of its pixels); the right plate stays lit
         - a box around the whole model draws its orange outline (> 20 pixels)
         - show_clip_outlines=False: no orange pixels; the box still clips
         - clip_mode='elements' with 'x>0.8' drops all of eid 1 (centroid
           x=0.5), while 'cut' keeps its x>0.8 strip: fewer left pixels
         - the GUI's own clipping (y>0.5) is restored after each call; the
           box outline is hidden again
         - 7 planes ('x>1' + a big box) still blank the left plate (CPU cut;
           OpenGL ignores more than 6 planes)
         - a bad clip_mode/clip_box raises ValueError
         - clip_box_rotations 180 deg about z with clip_box_pivot='model'
           orbits a box around the right plate to the left plate; about the
           box center (default) it stays on the right plate; rotations
           without a box, with clip_box_axes, or a bad pivot raise ValueError
         - the command line --clip_box/--clip_box_rotate/--clip_mode and
           --clip_box_angles/--clip_box_pivot (model, x,y,z); a rotation or
           pivot without a box, or --clip_box_angles with --clip_box_rotate,
           raises ValueError
        """
        black = (0., 0., 0.)
        with tempfile.TemporaryDirectory() as tmp:
            gui = _create_gui(400, 300)
            load_model(gui, _two_plates())
            cam = os.path.join(tmp, 'cam.json')
            full = os.path.join(tmp, 'full.png')
            save_views(gui, full, views=['+z'], icase=None, background=black,
                       save_camera_filename=cam)
            left0, right0 = _lit_halves(full)

            clip_obj = gui.clipping_obj
            clip_obj.set_clip_planes(['y>0.5'], enabled=[False])
            boxed = os.path.join(tmp, 'box.png')
            save_views(gui, boxed, icase=None, background=black, camera=cam,
                       clip_box=[1.2, 5., -1., 2., -1., 1.])
            left, right = _lit_halves(boxed)
            self.assertLess(left, left0 // 20)
            self.assertGreater(right, right0 // 2)
            self.assertEqual(clip_obj.clips, ['y>0.5'])
            self.assertEqual(clip_obj.enabled, [False])
            self.assertIsNone(clip_obj.box)
            self.assertFalse(clip_obj._box_actor.GetVisibility())

            outline = os.path.join(tmp, 'outline.png')
            save_views(gui, outline, icase=None, background=black, camera=cam,
                       clip_box=[-0.5, 2.5, -0.5, 1.5, -0.5, 0.5])
            rgb = _png_rgb(outline).astype('int32')
            is_orange = (rgb[:, 0] > 200) & (rgb[:, 1] > 100) & (rgb[:, 1] < 210) & (rgb[:, 2] < 80)
            self.assertGreater(int(is_orange.sum()), 20)
            hidden = os.path.join(tmp, 'hidden.png')
            save_views(gui, hidden, icase=None, background=black, camera=cam,
                       clip_box=[-0.5, 2.5, -0.5, 1.5, -0.5, 0.5], show_clip_outlines=False)
            rgb = _png_rgb(hidden).astype('int32')
            is_orange = (rgb[:, 0] > 200) & (rgb[:, 1] > 100) & (rgb[:, 1] < 210) & (rgb[:, 2] < 80)
            self.assertEqual(int(is_orange.sum()), 0)
            self.assertTrue(clip_obj.show_outlines)

            cut = os.path.join(tmp, 'cut.png')
            elements = os.path.join(tmp, 'elements.png')
            save_views(gui, cut, icase=None, background=black, camera=cam, clip=['x>0.8'])
            save_views(gui, elements, icase=None, background=black, camera=cam,
                       clip=['x>0.8'], clip_mode='elements')
            left_cut = _lit_halves(cut)[0]
            left_elements = _lit_halves(elements)[0]
            self.assertLess(left_elements, left_cut)
            self.assertIsNone(clip_obj.ielement_visible)
            self.assertEqual(gui.grid_selected.GetNumberOfCells(), 2)

            # 7 planes: OpenGL ignores them all, so they're cut on the CPU
            seven = os.path.join(tmp, 'seven.png')
            save_views(gui, seven, icase=None, background=black, camera=cam,
                       clip=['x>1'], clip_box=[-5., 5., -5., 5., -5., 5.],
                       show_clip_outlines=False)
            left7, right7 = _lit_halves(seven)
            self.assertLess(left7, left0 // 20)
            self.assertGreater(right7, right0 // 2)
            self.assertFalse(clip_obj.is_cpu_cut)

            # a box around the right plate orbits the model center (1, 0.5, 0)
            # by 180 deg about z, so it keeps the left plate instead
            orbit = os.path.join(tmp, 'orbit.png')
            save_views(gui, orbit, icase=None, background=black, camera=cam,
                       clip_box=[1.2, 5., -1., 2., -1., 1.],
                       clip_box_rotations=[([0., 0., 1.], 180.)], clip_box_pivot='model',
                       show_clip_outlines=False)
            left_orbit, right_orbit = _lit_halves(orbit)
            self.assertGreater(left_orbit, left0 // 2)
            self.assertLess(right_orbit, right0 // 20)
            # about the box center it turns in place (keeps the right plate)
            spin = os.path.join(tmp, 'spin.png')
            save_views(gui, spin, icase=None, background=black, camera=cam,
                       clip_box=[1.2, 5., -1., 2., -1., 1.],
                       clip_box_rotations=[([0., 0., 1.], 180.)],
                       show_clip_outlines=False)
            left_spin, right_spin = _lit_halves(spin)
            self.assertLess(left_spin, left0 // 20)
            self.assertGreater(right_spin, right0 // 2)
            for kwargs in ({'clip_box_rotations': [([0., 0., 1.], 10.)]},
                           {'clip_box': [0., 1., 0., 1., 0., 1.],
                            'clip_box_rotations': [([0., 0., 1.], 10.)], 'clip_box_axes': np.eye(3)},
                           {'clip_box': [0., 1., 0., 1., 0., 1.],
                            'clip_box_rotations': [([0., 0., 1.], 10.)], 'clip_box_pivot': 'bad'}):
                with self.assertRaises(ValueError):
                    save_views(gui, cut, icase=None, **kwargs)

            with self.assertRaises(ValueError):
                save_views(gui, cut, icase=None, clip=['x>1'], clip_mode='bad')
            with self.assertRaises(ValueError):
                save_views(gui, cut, icase=None, clip_box=[0., 1.])

            bdf = os.path.join(tmp, 'plates.bdf')
            _two_plates().write_bdf(bdf)
            out = cmd_line(['headless', bdf, '-o', os.path.join(tmp, 'cmd.png'),
                            '--clip_box', '0,2,0,1,-1,1', '--clip_box_rotate', '0,0,1,90',
                            '--clip_box_rotate', '1,0,0,10', '--clip_mode', 'elements',
                            '--no_clip_outlines',
                            '--size', '200', '150'], quiet=True)
            self.assertEqual(len(out), 1)
            self.assertTrue(os.path.exists(out[0]))
            for pivot in ('model', '1,0.5,0'):
                out = cmd_line(['headless', bdf, '-o', os.path.join(tmp, 'cmd_angles.png'),
                                '--clip_box', '1.2,5,-1,2,-1,1', '--clip_box_angles', '0,0,180',
                                '--clip_box_pivot', pivot, '--size', '200', '150'], quiet=True)
                self.assertTrue(os.path.exists(out[0]))
            for bad_args in (['--clip_box_rotate', '0,0,1,90'],
                             ['--clip_box_pivot', 'model'],
                             ['--clip_box', '0,1,0,1,0,1', '--clip_box_angles', '0,0,1',
                              '--clip_box_rotate', '0,0,1,90']):
                with self.assertRaises(ValueError):
                    cmd_line(['headless', bdf, '-o', os.path.join(tmp, 'cmd2.png')] + bad_args,
                             quiet=True)

    def test_headless_camera_options(self):
        """
        Tests (exact unless noted, offscreen):
         - parse_view: names come from VIEWS; 'dx:dy:dz' / tuples are a
           direction with +z up (+y up when vertical); bad text raises
         - a '0:0:1' direction gives the '+z' camera (exact) and image
           (<0.05% of the pixels differ, on edge lines)
         - several views name the files <base>_<view>, with ':' -> '_'
         - a parallel-projection camera round-trips (it used to come back
           as perspective); the old 'prallel_proj' key is still read
         - a hand-written camera (position, focal_point, view_up) works; a
           bad camera or fit_camera without a camera raises before drawing
         - camera + zoom=2 lights more pixels; camera + group keeps the
           saved framing, fit_camera fits the group (more lit pixels)
         - the command line --view=dx:dy:dz and --fit_camera
        """
        black = (0., 0., 0.)
        self.assertEqual(parse_view('iso'), VIEWS['iso'])
        self.assertEqual(parse_view('-1:-1:1'), ((-1., -1., 1.), (0., 0., 1.)))
        self.assertEqual(parse_view((0, 0, -2)), ((0., 0., -2.), (0., 1., 0.)))
        for bad in ('top', '1:2', 'a:b:c', '0:0:0', (1., 2.)):
            with self.assertRaises(ValueError):
                parse_view(bad)

        with tempfile.TemporaryDirectory() as tmp:
            gui = _create_gui(400, 300)
            load_model(gui, _two_plates())
            named = os.path.join(tmp, 'named.png')
            direction = os.path.join(tmp, 'direction.png')
            save_views(gui, named, views=['+z'], icase=None, background=black)
            camera_named = get_camera(gui)
            save_views(gui, direction, views=['0:0:1'], icase=None, background=black)
            camera_direction = get_camera(gui)
            # the clipping range is reset by each render
            del camera_named['clip_range'], camera_direction['clip_range']
            self.assertEqual(camera_direction, camera_named)
            # re-rendering the same camera can differ on a few edge-line pixels
            ndiff = int(np.any(_png_rgb(named) != _png_rgb(direction), axis=1).sum())
            self.assertLess(ndiff, 0.0005 * len(_png_rgb(named)))
            out = save_views(gui, os.path.join(tmp, 'views.png'), views=['+z', '1:-2:0.5'],
                             icase=None)
            self.assertEqual([os.path.basename(fname) for fname in out],
                             ['views_+z.png', 'views_1_-2_0.5.png'])

            # parallel projection round trip
            cam = os.path.join(tmp, 'cam.json')
            gui.settings.set_parallel_projection(True, render=False)
            save_views(gui, named, views=['+z'], icase=None, background=black,
                       save_camera_filename=cam)
            self.assertIs(read_camera(cam)['parallel_proj'], True)
            gui.settings.set_parallel_projection(False, render=False)
            load_camera(gui, cam)
            self.assertTrue(gui.rend.GetActiveCamera().GetParallelProjection())
            self.assertTrue(gui.settings.use_parallel_projection)
            old_style = read_camera(cam)
            old_style['prallel_proj'] = old_style.pop('parallel_proj')
            gui.settings.set_parallel_projection(False, render=False)
            load_camera(gui, old_style)
            self.assertTrue(gui.rend.GetActiveCamera().GetParallelProjection())
            gui.settings.set_parallel_projection(False, render=False)

            # hand-written camera
            hand = os.path.join(tmp, 'hand.png')
            save_views(gui, hand, icase=None, background=black,
                       camera={'position': [1., 0.5, 5.], 'focal_point': [1., 0.5, 0.],
                               'view_up': [0., 1., 0.]})
            self.assertGreater(sum(_lit_halves(hand)), 1000)
            with self.assertRaises(KeyError):
                save_views(gui, hand, camera={'position': [1., 0.5, 5.]})
            with self.assertRaises(FileNotFoundError):
                save_views(gui, hand, camera=os.path.join(tmp, 'missing.json'))
            with self.assertRaises(ValueError):
                save_views(gui, hand, fit_camera=True)

            # zoom/fit with a camera
            save_views(gui, named, views=['+z'], icase=None, background=black,
                       save_camera_filename=cam)
            unused_left0, right0 = _lit_halves(named)
            zoomed = os.path.join(tmp, 'zoomed.png')
            save_views(gui, zoomed, icase=None, background=black, camera=cam, zoom=2.)
            self.assertGreater(sum(_lit_halves(zoomed)), sum(_lit_halves(named)))
            groups = {'right': np.array([2])}
            out = save_views(gui, os.path.join(tmp, 'saved.png'), icase=None,
                             background=black, camera=cam, groups=groups)
            left, right = _lit_halves(out[0])
            # the right plate's edge is on the center line, so one column spills
            self.assertLess(left, right0 // 20)
            self.assertEqual(right, right0)
            out = save_views(gui, os.path.join(tmp, 'fit.png'), icase=None,
                             background=black, camera=cam, groups=groups, fit_camera=True)
            self.assertGreater(sum(_lit_halves(out[0])), right0)

            bdf = os.path.join(tmp, 'plates.bdf')
            _two_plates().write_bdf(bdf)
            out = cmd_line(['headless', bdf, '-o', os.path.join(tmp, 'cmd.png'),
                            '--view=1:-2:0.5,+z', '--size', '200', '150'], quiet=True)
            self.assertEqual([os.path.basename(fname) for fname in out],
                             ['cmd_1_-2_0.5.png', 'cmd_+z.png'])
            out = cmd_line(['headless', bdf, '-o', os.path.join(tmp, 'cmd_fit.png'),
                            '--camera', cam, '--fit_camera', '--group', 'right=2',
                            '--size', '200', '150'], quiet=True)
            self.assertEqual(len(out), 1)
            self.assertTrue(os.path.exists(out[0]))

    def test_headless_render_quality(self):
        """
        Render presets and image formats:
         - quality='draft' turns multisampling off (the pixels change vs
           'normal'), 'high' doubles the size (magnify >= 2); the render
           window settings are restored after each call
         - a .jpg/.bmp/.tif name writes that format with that name (it used
           to be <name>.jpg.png); jpeg_quality sets the JPEG compression
           (quality 20 is smaller than 95)
         - a bad quality/jpeg_quality raises before anything is drawn
        Tolerances: none (exact settings, sizes, and file names).
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        gui = create_headless_gui(300, 200, default_settings=True)
        load_model(gui, bdf_filename, op2_filename)
        render_window = gui.render_window
        settings0 = (render_window.GetMultiSamples(), render_window.GetLineSmoothing(),
                     gui.rend.GetMaximumNumberOfPeels())
        with tempfile.TemporaryDirectory() as dirname:
            images = {}
            for quality in RENDER_QUALITIES:
                png_filename = os.path.join(dirname, f'{quality}.png')
                save_views(gui, png_filename, icase=1, quality=quality)
                settings = (render_window.GetMultiSamples(), render_window.GetLineSmoothing(),
                            gui.rend.GetMaximumNumberOfPeels())
                assert settings == settings0, (quality, settings, settings0)
                reader = vtkPNGReader()
                reader.SetFileName(png_filename)
                reader.Update()
                images[quality] = (reader.GetOutput().GetDimensions()[:2],
                                   vtk_to_numpy(reader.GetOutput().GetPointData().GetScalars()))
            assert images['draft'][0] == (300, 200), images['draft'][0]
            assert images['high'][0] == (600, 400), images['high'][0]
            if settings0[0] > 0:  # the default GUI multisamples
                assert not np.array_equal(images['draft'][1], images['normal'][1])

            preset = set_render_quality(gui, 'draft', restore=[])
            assert render_window.GetMultiSamples() == 0
            assert gui.rend.GetMaximumNumberOfPeels() == preset['max_peels']
            render_window.SetMultiSamples(settings0[0])
            render_window.SetLineSmoothing(settings0[1])
            gui.rend.SetMaximumNumberOfPeels(settings0[2])

            sizes = {}
            for name, kwargs in (('q95.jpg', {'jpeg_quality': 95}), ('q20.jpg', {'jpeg_quality': 20}),
                                 ('model.bmp', {}), ('model.tif', {})):
                filename = os.path.join(dirname, name)
                out = save_views(gui, filename, icase=1, **kwargs)
                assert out == [filename], out
                assert os.path.exists(filename), os.listdir(dirname)
                assert not os.path.exists(filename + '.png'), os.listdir(dirname)
                sizes[name] = os.path.getsize(filename)
            with open(os.path.join(dirname, 'q95.jpg'), 'rb') as jpg_file:
                assert jpg_file.read(2) == b'\xff\xd8'  # JPEG magic number
            assert sizes['q20.jpg'] < sizes['q95.jpg'], sizes

            with self.assertRaises(ValueError):
                save_views(gui, os.path.join(dirname, 'bad.png'), quality='best')
            with self.assertRaises(ValueError):
                save_views(gui, os.path.join(dirname, 'bad.jpg'), jpeg_quality=101)

    def test_categorical_legend(self):
        """
        A string (labeled) result with non-consecutive codes (1, 4, 7):
         - the legend has one swatch per label (IndexedLookup), not one
           color per integer from min to max (7 colors, 3 labels)
         - the swatches are low code at the bottom (exact color order), the
           middle one is green for jet (no HSV wrap through magenta)
         - the model's cells get their label's color (exact 8-bit RGB), a
           code without a label gets the NaN color; a translucent NaN
           table (nan_opacity < 1) is indexed too
         - a numeric result afterwards turns IndexedLookup off and refills
           the colormap (blue -> red)
        Tolerances: 1e-12 on the colors.
        """
        bdf_filename = os.path.join(MODEL_PATH, 'plate', 'plate.bdf')
        gui = create_headless_gui(300, 400, default_settings=True)
        load_model(gui, bdf_filename)
        icase = [i for i, (unused_res, (unused_j, name)) in gui.result_cases.items()
                 if name == 'ElementID'][0]
        icase_numeric = [i for i, (unused_res, (unused_j, name)) in gui.result_cases.items()
                         if name == 'NodeID'][0]
        nelements = len(gui.result_cases[icase][0].scalar)
        codes = np.array([1, 4, 7], dtype='int32')[np.arange(nelements) % 3]
        labels = {1: 'Airframe', 4: 'Landing Gear', 7: 'Fuel System'}
        res = GuiResult(0, header='Subsystem', title='Subsystem', location='centroid',
                        scalar=codes, labels=labels)
        gui.result_cases[icase] = (res, (0, 'Subsystem'))
        gui.settings.set_discrete_colors(True, render=False)
        gui.cycle_results_explicit(icase, explicit=True, show_msg=False)

        color_function = gui.scalar_bar.color_function
        assert color_function.GetIndexedLookup()
        assert color_function.GetNumberOfAnnotatedValues() == 3
        # vertical: top down = high code first
        annotated = [color_function.GetAnnotatedValue(i).ToInt() for i in range(3)]
        assert annotated == [7, 4, 1], annotated
        rgba = [0., 0., 0., 0.]
        expected = {7: (1., 0., 0.), 4: (0., 1., 0.), 1: (0., 0., 1.)}
        for i, code in enumerate(annotated):
            color_function.GetIndexedColor(i, rgba)
            assert np.allclose(rgba[:3], expected[code], atol=1e-12), (code, rgba)
        # what the model's cells get (8-bit RGBA); 5 has no label -> NaN color
        mapped = vtk_to_numpy(color_function.MapScalars(
            numpy_to_vtk(np.array([7, 4, 1, 5], dtype='int32')), 1, -1))
        assert np.array_equal(mapped[:3, :3], [[255, 0, 0], [0, 255, 0], [0, 0, 255]]), mapped
        nan_color = [round(255 * value) for value in gui.settings.nan_color]
        assert np.array_equal(mapped[3, :3], nan_color), mapped
        lookup_table = vtkLookupTable()
        indexed_color_function_to_lookup_table(color_function, lookup_table, nan_opacity=0.5)
        assert lookup_table.GetIndexedLookup()
        assert lookup_table.GetNumberOfTableValues() == 3
        assert np.allclose(lookup_table.GetTableValue(0)[:3], (1., 0., 0.), atol=1e-12)

        gui.cycle_results_explicit(icase_numeric, explicit=True, show_msg=False)
        assert not color_function.GetIndexedLookup()
        assert color_function.GetNumberOfAnnotatedValues() == 0
        assert color_function.GetSize() > 3
        cmin, cmax = color_function.GetRange()
        assert np.allclose(color_function.GetColor(cmin), (0., 0., 1.), atol=1e-12)
        assert np.allclose(color_function.GetColor(cmax), (1., 0., 0.), atol=1e-12)

    def test_discrete_color_function(self):
        """
        discretize_color_function / get_nlabels_ncolors (no rendering):
         - 4 bands on [0, 1]: constant inside a band (1e-12), different
           across a band edge, band k is the smooth color at k/3 (1e-12),
           the first/last bands are the end colors
         - a flat range (min == max) or 1 band leaves it smooth
         - discrete float results default to nlabels-1 bands (labels on the
           band edges); '%i' results keep one band per label; an explicit
           ncolors wins; the count is capped at 100
         - patran_jet/patran_pink: red at the max, their last color at the
           min, and no black anywhere (black is the above-range color, not a
           colormap color); smooth and discrete, 1e-6
        """
        for colormap in ('patran_jet', 'patran_pink'):
            colors = colormap_dict[colormap]
            self.assertFalse((colors.sum(axis=1) == 0.).any(), colormap)
            ncolors = len(colors)
            for is_discrete in (False, True):
                func = fill_color_function(vtkColorTransferFunction(), 0., 1., ncolors, colormap,
                                           is_discrete=is_discrete)
                np.testing.assert_allclose(func.GetColor(1.), (1., 0., 0.), atol=1e-6)
                np.testing.assert_allclose(func.GetColor(0.), colors[-1], atol=1e-6)
                sampled = np.array([func.GetColor(x) for x in np.linspace(0., 1., 201)])
                self.assertTrue((sampled.sum(axis=1) > 0.1).all(), (colormap, is_discrete))

        for colormap in ('jet', 'viridis'):
            smooth = fill_color_function(vtkColorTransferFunction(), 0., 1., 4, colormap)
            colors = [smooth.GetColor(k / 3.) for k in range(4)]
            bands = fill_color_function(vtkColorTransferFunction(), 0., 1., 4, colormap,
                                        is_discrete=True)
            for k, (lo, hi) in enumerate([(0.0, 0.24), (0.26, 0.49), (0.51, 0.74), (0.76, 1.0)]):
                np.testing.assert_allclose(bands.GetColor(lo), bands.GetColor(hi), atol=1e-12)
                np.testing.assert_allclose(bands.GetColor(lo), colors[k], atol=1e-12)
            self.assertNotEqual(bands.GetColor(0.24), bands.GetColor(0.26))
            self.assertEqual(bands.GetSize(), 8)

        smooth = fill_color_function(vtkColorTransferFunction(), 1., 1., 11, 'viridis')
        nsmooth = smooth.GetSize()
        discretize_color_function(smooth, 1., 1., 5)
        self.assertEqual(smooth.GetSize(), nsmooth)
        discretize_color_function(smooth, 0., 1., 1)
        self.assertEqual(smooth.GetSize(), nsmooth)

        self.assertEqual(get_nlabels_ncolors(0., 1., '%g', None, None, True), ('%g', 11, 10))
        self.assertEqual(get_nlabels_ncolors(0., 1., '%g', None, None, False), ('%g', 11, 11))
        self.assertEqual(get_nlabels_ncolors(0., 1., '%g', 6, None, True), ('%g', 6, 5))
        self.assertEqual(get_nlabels_ncolors(0., 1., '%g', 6, 7, True), ('%g', 6, 7))
        self.assertEqual(get_nlabels_ncolors(1., 9., '%i', None, None, True), ('%.0f', 9, 9))
        self.assertEqual(get_nlabels_ncolors(0., 1., '%g', 500, 500, True), ('%g', 100, 100))
        # one label per integer (no repeats), one label for a constant result
        self.assertEqual(get_nlabels_ncolors(1., 3., '%i', None, None, False), ('%.0f', 3, 3))
        self.assertEqual(get_nlabels_ncolors(2., 2., '%i', None, None, False), ('%.0f', 1, 1))
        self.assertEqual(get_nlabels_ncolors(2., 2., '%g', None, None, True), ('%g', 1, 1))
        self.assertEqual(get_nlabels_ncolors(0., 100., '%i', None, None, False), ('%.0f', 11, 11))
        # legend text contrast: black on light, white on dark, a gradient is averaged
        self.assertEqual(get_contrast_text_color([(1., 1., 1.)]), (0., 0., 0.))
        self.assertEqual(get_contrast_text_color([(0.2, 0.2, 0.2)]), (1., 1., 1.))
        self.assertEqual(get_contrast_text_color([(0.8, 0.8, 0.8), (0., 0., 0.)]), (1., 1., 1.))

    def test_headless_discrete_legend_text(self):
        """
        Discrete colors and the legend text size through save_views:
         - discrete_colors=True, ncolors=5 (flat lighting): >= 60% of the
           model pixels are exactly one of the 5 band colors (~66%; the rest
           are edges/blends); smooth: < 20% are in its 8 most common colors
         - discrete: the legend bar has 5 colors and the mapper interpolates
           values (sharp band edges); smooth: 256 colors, a float nodal
           result interpolates colors
         - legend_text_size: a fixed label size (title 25% bigger); 0 is
           VTK's fit-to-bar; a result's labelsize overrides it; magnify=2
           doubles it for the picture only
         - the settings are restored after each call; bad values raise
        Tolerances: pixel fractions as above; the rest is exact.
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, bdf_filename, op2_filename)
        settings = gui.settings
        scalar_bar = gui.scalar_bar.scalar_bar
        self.assertFalse(settings.is_discrete_colors)
        self.assertEqual(settings.legend_text_size, 14)
        icase = next(i for i, info in get_case_info(gui).items()
                     if info['is_displacement'] and info['location'] == 'node')

        def model_rgb(png_filename: str) -> np.ndarray:
            """the model pixels (not the white background or black edges)"""
            rgb = _png_rgb(png_filename).astype('int32')
            total = rgb.sum(axis=1)
            return rgb[(total > 60) & (total < 750)]

        with tempfile.TemporaryDirectory() as dirname:
            fractions = {}
            for is_discrete in (False, True):
                png_filename = os.path.join(dirname, f'discrete_{is_discrete}.png')
                save_views(gui, png_filename, icase=icase, views=['iso'],
                           background=(1., 1., 1.), quality='draft', lighting='flat',
                           discrete_colors=is_discrete, ncolors=5)
                self.assertFalse(settings.is_discrete_colors)
                rgb = model_rgb(png_filename)
                unused_colors, counts = np.unique(rgb, axis=0, return_counts=True)
                counts = np.sort(counts)[::-1]
                ntop = 5 if is_discrete else 8
                fractions[is_discrete] = counts[:ntop].sum() / len(rgb)
            self.assertGreater(fractions[True], 0.6)
            self.assertLess(fractions[False], 0.2)

            # the GUI state that the pictures used
            gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
            self.assertFalse(gui.grid_mapper.GetInterpolateScalarsBeforeMapping())
            self.assertEqual(scalar_bar.GetMaximumNumberOfColors(), NCOLORS_CONTINUOUS)
            settings.set_discrete_colors(True)
            self.assertTrue(gui.grid_mapper.GetInterpolateScalarsBeforeMapping())
            self.assertEqual(scalar_bar.GetMaximumNumberOfColors(), 10)  # 11 labels
            settings.set_discrete_colors(False)
            self.assertFalse(gui.grid_mapper.GetInterpolateScalarsBeforeMapping())

            # text size
            def text_sizes() -> tuple[bool, int, int]:
                return (bool(scalar_bar.GetUnconstrainedFontSize()),
                        scalar_bar.GetLabelTextProperty().GetFontSize(),
                        scalar_bar.GetTitleTextProperty().GetFontSize())
            self.assertEqual(text_sizes(), (True, 14, 18))
            save_views(gui, os.path.join(dirname, 'big.png'), icase=icase, legend_text_size=20,
                       magnify=2)
            self.assertEqual(text_sizes(), (True, 14, 18))
            settings.set_legend_text_size(20)
            self.assertEqual(text_sizes(), (True, 20, 25))
            settings.set_legend_text_size(0)
            self.assertFalse(scalar_bar.GetUnconstrainedFontSize())
            gui.scalar_bar.set_text_size(12, magnify=2)
            self.assertEqual(text_sizes(), (True, 24, 30))
            self.assertEqual(gui.scalar_bar.text_size, 12)
            with self.assertRaises(ValueError):
                settings.set_legend_text_size(100)
            with self.assertRaises(ValueError):
                save_views(gui, os.path.join(dirname, 'bad.png'), legend_text_size=-1)

    def test_headless_lighting(self):
        """
        settings.lighting ('shaded', 'auto', 'flat') and save_views(lighting=):
         - with a fringe, 'auto' and 'flat' draw the same image (exact) and
           most model pixels are full-brightness legend colors (jet has a
           channel at 255); 'shaded' darkens them (>= 0.25 fewer, as a
           fraction of the model pixels)
         - without a fringe, 'auto' is the same image as 'shaded' (exact)
           and 'flat' differs
         - save_views restores settings.lighting; a bad value raises
         - the render observer applies it to the main actor and the group
           actors (a use_fringe group goes flat with 'auto', a solid color
           group stays lit)
        Tolerances: pixel fractions as above; the rest is exact.
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        gui = create_headless_gui(300, 200, default_settings=True)
        load_model(gui, bdf_filename, op2_filename)
        settings = gui.settings
        self.assertEqual(settings.lighting, 'shaded')

        def saturated_fraction(rgb: np.ndarray) -> float:
            """the fraction of model pixels (not white/black) with a channel >= 250"""
            total = rgb.astype('int32').sum(axis=1)
            model_rgb = rgb[(total > 60) & (total < 750)]
            return float((model_rgb.max(axis=1) >= 250).mean())

        with tempfile.TemporaryDirectory() as dirname:
            images = {}
            for icase in (1, None):
                for lighting in ('shaded', 'auto', 'flat'):
                    png_filename = os.path.join(dirname, f'{lighting}_{icase}.png')
                    save_views(gui, png_filename, icase=icase, views=['iso'],
                               background=(1., 1., 1.), quality='draft', lighting=lighting)
                    self.assertEqual(settings.lighting, 'shaded')
                    images[(lighting, icase)] = _png_rgb(png_filename)
            np.testing.assert_array_equal(images[('auto', 1)], images[('flat', 1)])
            flat = saturated_fraction(images[('flat', 1)])
            shaded = saturated_fraction(images[('shaded', 1)])
            self.assertGreater(flat, 0.7)
            self.assertLess(shaded, flat - 0.25)
            np.testing.assert_array_equal(images[('auto', None)], images[('shaded', None)])
            self.assertFalse(np.array_equal(images[('flat', None)], images[('shaded', None)]))
            with self.assertRaises(ValueError):
                save_views(gui, os.path.join(dirname, 'bad.png'), lighting='dark')
        with self.assertRaises(ValueError):
            settings.set_lighting('dark')

        # groups follow the setting through the render observer
        gui.cycle_results_explicit(1, explicit=True, show_msg=False)
        eids = gui.element_ids
        group_solid = gui.create_group_with_name('solid', eids[:2])
        group_fringe = gui.create_group_with_name('fringe', eids[2:4])
        group_solid.set_display(is_visible=True)
        group_fringe.set_display(is_visible=True, use_fringe=True)
        gui.update_group_actors()
        settings.set_lighting('auto')
        self.assertFalse(gui.geom_actor.GetProperty().GetLighting())
        self.assertTrue(gui.group_actors['solid'].GetProperty().GetLighting())
        self.assertFalse(gui.group_actors['fringe'].GetProperty().GetLighting())
        settings.set_lighting('flat')
        self.assertFalse(gui.group_actors['solid'].GetProperty().GetLighting())
        settings.set_lighting('shaded')
        self.assertTrue(gui.geom_actor.GetProperty().GetLighting())
        self.assertTrue(gui.group_actors['fringe'].GetProperty().GetLighting())


class TestHeadlessCustomCases(unittest.TestCase):
    def test_spheres_custom_case_neighbors(self):
        """
        draw_spheres / add_fringe_case / get_neighbor_cells / get_point_cells
        on two CQUAD4s (cells 0, 1; points 0-5):
         - neighbors: rings=0 is the cell itself, rings=1 adds the cell
           sharing an edge (exact); point 1 (node 2) is used by both cells
         - add_fringe_case: a new case found by its title; case_stats of it
           ignores the NaN (exact); a wrong length/location raises
         - draw_spheres: one actor per color + labels, removed by name; the
           sphere radius sets the actor bounds (rtol 1e-2, tessellated);
           save_views(spheres=) draws its color (pixel count)
         - a bad radius raises ValueError
        """
        gui = _create_gui(300, 200)
        assert load_model(gui, _two_plates()) == 'nastran'
        assert get_neighbor_cells(gui, np.array([0]), rings=0).tolist() == [0]
        assert get_neighbor_cells(gui, np.array([0]), rings=1).tolist() == [0, 1]
        assert get_point_cells(gui, np.array([1])).tolist() == [0, 1]
        assert get_point_cells(gui, np.array([0])).tolist() == [0]

        icase = add_fringe_case(gui, 'my envelope', np.array([np.nan, 7.]), 'centroid')
        assert find_case(gui, 'my envelope') == icase
        stats = case_stats(gui, icase)
        assert stats['n'] == 2 and stats['nnan'] == 1, stats
        assert stats['max'] == {'value': 7.0, 'id': 2}, stats
        with self.assertRaises(ValueError):
            add_fringe_case(gui, 'bad', np.zeros(5), 'centroid')
        with self.assertRaises(ValueError):
            add_fringe_case(gui, 'bad', np.zeros(2), 'edge')

        nprops0 = gui.rend.GetViewProps().GetNumberOfItems()
        spheres = [{'xyz': [0.5, 0.5, 0.], 'radius': 0.25, 'label': 'm1'},
                   {'xyz': [1.5, 0.5, 0.], 'radius': 0.1},
                   {'xyz': [1., 1., 0.], 'radius': 0.1, 'color': (0., 0., 1.)}]
        actors = draw_spheres(gui, spheres, name='spheres')
        # [orange glyphs, blue glyph, label]
        assert len(actors) == 3, actors
        bounds = actors[0].GetBounds()
        assert np.isclose(bounds[0], 0.25, rtol=1e-2), bounds
        assert np.isclose(bounds[1], 1.6, rtol=1e-2), bounds
        gui.mark_actions.clear_highlight('spheres$', render=False)
        assert gui.rend.GetViewProps().GetNumberOfItems() == nprops0
        with self.assertRaises(ValueError):
            draw_spheres(gui, [{'xyz': [0., 0., 0.], 'radius': 0.}])

        with tempfile.TemporaryDirectory() as dirname:
            fname = os.path.join(dirname, 'spheres.png')
            save_views(gui, fname, icase=None, views=['+z'], background=(1., 1., 1.),
                       spheres=spheres)
            rgb = _png_rgb(fname).astype('int32')
            orange = (rgb[:, 0] > 180) & (rgb[:, 1] > 50) & (rgb[:, 1] < 160) & (rgb[:, 2] < 60)
            assert orange.sum() > 50, orange.sum()
            assert gui.rend.GetViewProps().GetNumberOfItems() == nprops0


class TestPointScaling(unittest.TestCase):
    def test_mass_scaling(self):
        """
        set_point_scaling on the 'conm2' actor (CONM2 masses 1, 8, 64 on the
        two-plate model):
         - the actor stores the masses as its 'value' array (exact)
         - sphere_diameters: linear 1:8:64, cbrt 1:2:4, sqrt, log, and a
           callable, largest = 2 x max_radius (rtol 1e-12)
         - scaled -> 'surface' representation, glyph bounds = size x the
           view height (rtol 2e-2, tessellated); None -> back to 'point'
         - zooming in 4x shrinks the spheres with the view height (constant
           on screen); coords are coord_scale x the view height (rtol 1e-6) and
           the coord text is a fixed font size (exact)
         - a magnify=2 screenshot keeps the coord/sphere model-unit sizes
           in every tile (rtol 1e-6, parallel view) and resets after
         - toggle_mass_scaling flips it; save_views(point_scales=) scales
           only for that call
         - Edit Geometry Properties Scale (point_value='mass'): applies,
           saves mass_scale, a bad scale is kept out (exact)
         - its Point Size sizes the spheres: constant diameters =
           2 x POINT_SIZE_TO_SIZE x point_size x dim_max (4 -> 8 doubles; rtol 1e-12)
         - a bad scale name / value length raises ValueError
         - the actor stores the element ids (10, 11, 12)
         - square, rank, constant, range (min_size 0.1), power:0.5 = sqrt,
           expr:, min_size, value_range (rtol 1e-12)
         - unsafe/invalid expr: and power: scales raise
         - value={eid: v}: ids without a value aren't drawn; color='value'
           puts the values on the spheres (exact) with a point legend that
           goes away with scale=None; unknown ids raise
         - point_scaling_options converts JSON (string keys, lists)
         - CLI: --point_values CSV (id,value,color) + --point_colormap
        """
        model = _two_plates()
        for eid, (nid, mass) in enumerate([(1, 1.), (3, 8.), (6, 64.)], start=10):
            model.add_conm2(eid, nid, mass)
        gui = _create_gui(300, 200)
        # a file: the secondary actors (e.g. 'conm2') aren't built for an
        # in-memory model
        dirname0 = tempfile.mkdtemp()
        bdf_filename = os.path.join(dirname0, 'masses.bdf')
        model.write_bdf(bdf_filename)
        assert load_model(gui, bdf_filename) == 'nastran'
        grid = gui.alt_grids['conm2']
        values = vtk_to_numpy(grid.GetPointData().GetArray(VALUE_ARRAY))
        assert values.tolist() == [1., 8., 64.], values
        values = values.astype('float64')  # stored as float32

        assert np.allclose(sphere_diameters(values, 1.0, 'linear'), [2 / 64, 2 / 8, 2.], rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, 'cbrt'), [0.5, 1.0, 2.0], rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, 'sqrt'), [0.25, 2 * np.sqrt(8.) / 8., 2.0], rtol=1e-12)
        log_sizes = 1. + np.log10(values)  # decades above the smallest (1)
        assert np.allclose(sphere_diameters(values, 1.0, 'log'), 2 * log_sizes / log_sizes[-1], rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, np.log1p), 2 * np.log1p(values) / np.log1p(64.), rtol=1e-12)
        assert sphere_diameters(np.zeros(2), 1.0).tolist() == [0., 0.]

        diameters = set_point_scaling(gui, 'conm2', scale='linear', size=0.1, render=False)
        assert is_point_scaled(gui, 'conm2')
        assert gui.geometry_properties['conm2'].representation == 'surface'
        dim_max = gui.settings.dim_max
        assert np.isclose(diameters.max(), 0.2 * dim_max, rtol=1e-12), (diameters, dim_max)
        actor = gui.geometry_actors['conm2']
        actor.GetMapper().Update()
        bounds = actor.GetMapper().GetInput().GetBounds()
        # drawn as a fraction of the view height (constant on screen)
        camera = gui.rend.GetActiveCamera()
        height = view_height(camera)
        assert np.isclose(bounds[5] - bounds[4], 0.2 * height, rtol=2e-2), (bounds, height)

        # zoom in 4x: the view height and the spheres (in model units) shrink
        # (Zoom, not Dolly: the GUI camera may be parallel)
        camera.Zoom(4.)
        gui.rend.ResetCameraClippingRange()
        gui.Render()
        height2 = view_height(camera)
        assert height2 < height / 3., (height, height2)
        actor.GetMapper().Update()
        bounds = actor.GetMapper().GetInput().GetBounds()
        assert np.isclose(bounds[5] - bounds[4], 0.2 * height2, rtol=2e-2), (bounds, height2)

        # magnified screenshot (also each animation frame): VTK renders the
        # tiles with a 1/magnify view; the coords (SetScale(magnify)) and the
        # spheres (screen_scale_magnify) keep their model-unit size, so they
        # fill the same fraction of the image as of the screen
        camera.SetParallelProjection(True)  # exact 1/magnify tiles
        gui.Render()
        axes0 = gui.axes[0]
        glyph = gui.point_glyphs['conm2'][1]

        def _sizes() -> tuple[float, float]:
            return axes0.GetTotalLength()[0] * axes0.GetScale()[0], glyph.GetScaleFactor()

        screen_sizes = _sizes()
        tile_sizes = []
        # priority -1: runs after the screen-scale observer
        tag = gui.rend.AddObserver(
            'StartEvent', lambda unused_obj, unused_event: tile_sizes.append(_sizes()), -1.0)
        magnify_png = os.path.join(dirname0, 'magnify.png')
        gui.on_take_screenshot(fname=magnify_png, magnify=2, show_msg=False)
        gui.rend.RemoveObserver(tag)
        os.remove(magnify_png)
        assert len(tile_sizes) >= 4, tile_sizes  # 2x2 tiles
        assert np.allclose(tile_sizes, [screen_sizes] * len(tile_sizes), rtol=1e-6), (
            screen_sizes, tile_sizes)
        assert gui.screen_scale_magnify == 1.0
        gui.Render()  # the next render puts the screen sizes back
        assert np.allclose(_sizes(), screen_sizes, rtol=1e-12)

        # coordinate systems: coord_scale x the view height at the origin;
        # text is a fixed font size in pixels
        for axes in gui.axes.values():
            origin = axes.GetUserTransform().GetPosition()
            length = gui.settings.coord_scale * view_height(camera, origin)
            assert np.isclose(axes.GetTotalLength()[0], length, rtol=1e-6)
            caption = axes.GetXAxisCaptionActor2D()
            assert caption.GetTextActor().GetTextScaleMode() == caption.GetTextActor().TEXT_SCALE_MODE_NONE
            font_size = max(COORD_TEXT_FONT_SIZE_MIN,
                            round(COORD_TEXT_FONT_SIZE * gui.settings.coord_text_scale))
            assert caption.GetCaptionTextProperty().GetFontSize() == font_size
        gui.settings.set_coord_text_scale(1.0, render=False)
        caption = gui.axes[0].GetXAxisCaptionActor2D()
        assert caption.GetCaptionTextProperty().GetFontSize() == COORD_TEXT_FONT_SIZE
        set_point_scaling(gui, 'conm2', scale=None, render=False)
        assert not is_point_scaled(gui, 'conm2')
        assert gui.geometry_properties['conm2'].representation == 'point'

        gui.toggle_mass_scaling()
        assert is_point_scaled(gui, 'conm2')
        gui.toggle_mass_scaling()
        assert not is_point_scaled(gui, 'conm2')

        # Edit Geometry Properties: the Scale of a point_value actor applies,
        # syncs the dialog's copy, and is saved like the toolbar toggle
        prop = gui.geometry_properties['conm2']
        assert prop.point_value == 'mass'
        out_data = {'conm2': deepcopy(prop)}
        out_data['conm2'].point_scale = 'cbrt'
        gui.on_update_geometry_properties(out_data, name='conm2')
        assert is_point_scaled(gui, 'conm2')
        assert (prop.point_scale, prop.representation) == ('cbrt', 'surface')
        assert out_data['conm2'].representation == 'surface'
        assert gui.settings.nastran_settings.mass_scale == 'cbrt'
        out_data['conm2'].point_scale = 'bad'  # logged; the scale is kept
        gui.on_update_geometry_properties(out_data, name='conm2')
        assert prop.point_scale == out_data['conm2'].point_scale == 'cbrt'
        # the Point Size sizes the spheres (constant: every one the same)
        def diameters() -> np.ndarray:
            array = gui.alt_grids['conm2'].GetPointData().GetArray(GLYPH_SCALE_ARRAY)
            return vtk_to_numpy(array).astype('float64')
        dim_max = float(gui.settings.dim_max)
        out_data['conm2'].point_scale = 'constant'
        gui.on_update_geometry_properties(out_data, name='conm2')
        assert np.allclose(diameters(), 2 * POINT_SIZE_TO_SIZE * 4 * dim_max, rtol=1e-12)
        out_data['conm2'].point_size = 8
        gui.on_update_geometry_properties(out_data, name='conm2')
        assert prop.point_size == 8
        assert np.allclose(diameters(), 2 * POINT_SIZE_TO_SIZE * 8 * dim_max, rtol=1e-12)
        out_data['conm2'].point_size = 4
        gui.on_update_geometry_properties(out_data, name='conm2')

        out_data['conm2'].point_scale = ''
        gui.on_update_geometry_properties(out_data, name='conm2')
        assert not is_point_scaled(gui, 'conm2')
        assert (prop.point_scale, prop.representation) == ('', 'point')
        assert gui.settings.nastran_settings.mass_scale == ''

        with self.assertRaises(ValueError):
            set_point_scaling(gui, 'conm2', scale='bad')
        with self.assertRaises(ValueError):
            set_point_scaling(gui, 'conm2', value=np.ones(2))

        with tempfile.TemporaryDirectory() as dirname:
            fname = os.path.join(dirname, 'masses.png')
            save_views(gui, fname, icase=None, views=['+z'], point_scales={'conm2': 'cbrt'})
            assert os.path.exists(fname)
        assert not is_point_scaled(gui, 'conm2')

        ids = vtk_to_numpy(grid.GetPointData().GetArray(ID_ARRAY))
        assert ids.tolist() == [10, 11, 12], ids
        assert np.allclose(sphere_diameters(values, 1.0, 'square'), 2 * values**2 / 64**2, rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, 'rank'), [2 / 3, 4 / 3, 2.], rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, 'constant'), [2., 2., 2.], rtol=1e-12)
        range_size = 0.1 + 0.9 * (values - 1.) / 63.
        assert np.allclose(sphere_diameters(values, 1.0, 'range'), 2 * range_size, rtol=1e-12)
        sqrt_diameters = sphere_diameters(values, 1.0, 'sqrt')
        assert np.allclose(sphere_diameters(values, 1.0, 'power:0.5'), sqrt_diameters, rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, 'expr:sqrt(abs(v))'), sqrt_diameters, rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, 'expr:where(v > vmin, 1, 0)'), [0., 2., 2.], rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, 'linear', min_size=0.5),
                           2 * (0.5 + 0.5 * values / 64.), rtol=1e-12)
        assert np.allclose(sphere_diameters(values, 1.0, 'linear', value_range=(0., 8.)),
                           [0.25, 2., 2.], rtol=1e-12)
        for bad_scale in ('power:-1', 'power:x', 'expr:__import__("os")', 'expr:v.real',
                          'expr:open(1)', 'expr:sqrt(v, out=v)', 'expr:(', 'range:1'):
            with self.assertRaises(ValueError, msg=bad_scale):
                validate_scale(bad_scale)

        diameters = set_point_scaling(gui, 'conm2', value={12: 0.5, 10: 2.0}, scale='constant',
                                      color='value', colormap='viridis', render=False)
        assert diameters[1] == 0. and diameters[0] == diameters[2] > 0., diameters
        mapper = gui.geometry_actors['conm2'].GetMapper()
        mapper.Update()
        sphere_colors = vtk_to_numpy(mapper.GetInput().GetPointData().GetScalars())
        assert set(sphere_colors[np.isfinite(sphere_colors)].tolist()) == {0.5, 2.0}
        assert list(gui.point_legends) == ['conm2']
        set_point_scaling(gui, 'conm2', scale=None, render=False)
        assert gui.point_legends == {}
        with self.assertRaises(ValueError):
            set_point_scaling(gui, 'conm2', value={99: 1.0}, render=False)
        options = point_scaling_options({'scale': 'cbrt', 'value': {'10': 1}, 'color': [1, 2, 3],
                                         'color_range': [0, 5]})
        assert options['value'] == {10: 1.0} and options['color_range'] == (0., 5.), options
        with self.assertRaises(ValueError):
            point_scaling_options({'scale': 'cbrt', 'bad': 1})

        csv_filename = os.path.join(dirname0, 'values.csv')
        with open(csv_filename, 'w') as csv_file:
            csv_file.write('id,value,color\n10,1.0,5.0\n12,3.0,7.0\n')
        png_filename = os.path.join(dirname0, 'values.png')
        out = cmd_line(['headless', bdf_filename, '--point_scale', 'expr:sqrt(v)',
                        '--point_values', csv_filename, '--point_colormap', 'jet',
                        '-o', png_filename], quiet=True)
        assert out == [png_filename], out
        os.remove(png_filename)
        os.remove(csv_filename)
        os.remove(bdf_filename)
        os.rmdir(dirname0)

    def test_mass_deflection(self) -> None:
        """
        Deflecting the model moves the mass points and keeps one vertex cell
        per mass (a CMASS used to gain a cell on every update).

        Tests: cell/point counts (exact) and the moved CONM2 point / CMASS2
        node average (atol=1e-6, float32 points).
        """
        model = _two_plates()
        model.add_conm2(10, 1, 2.)
        model.add_cmass2(11, 3., [2, 5], 1, 1)
        gui = _create_gui(300, 200)
        dirname0 = tempfile.mkdtemp()
        bdf_filename = os.path.join(dirname0, 'cmass.bdf')
        model.write_bdf(bdf_filename)
        assert load_model(gui, bdf_filename) == 'nastran'
        grid = gui.alt_grids['conm2']
        assert (grid.GetNumberOfCells(), grid.GetNumberOfPoints()) == (2, 2)

        nodes = vtk_to_numpy(gui.grid.GetPoints().GetData()).astype('float64')
        for i in range(3):
            shift = 0.1 * (i + 1)
            gui._update_grid(nodes + shift)
            assert (grid.GetNumberOfCells(), grid.GetNumberOfPoints()) == (2, 2), i
        xyz = vtk_to_numpy(grid.GetPoints().GetData())
        expected = np.array([[0., 0., 0.], [1., 0.5, 0.]]) + 0.3
        assert np.allclose(xyz, expected, atol=1e-6), xyz
        os.remove(bdf_filename)
        os.rmdir(dirname0)


class TestBarScale(unittest.TestCase):
    def test_bar_scale(self):
        """
        Edit Geometry Properties Bar Scale on a 2-long CBAR

        Tests (rtol 1e-6; the points are float32):
         - the axis is drawn bar_scale x L long (0.15 by default)
         - a new bar_scale from the menu is drawn (0.5 -> 1.0 long) and stored
         - reapplying the same bar_scale is idempotent
        """
        model = BDF(debug=None)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [2., 0., 0.])
        model.add_cbar(10, 1, [1, 2], [0., 1., 0.], None)
        model.add_pbarl(1, 1, 'ROD', [0.1])
        model.add_mat1(1, 1e7, None, 0.3)
        gui = _create_gui(300, 200)
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'bar.bdf')
            model.write_bdf(bdf_filename)
            assert load_model(gui, bdf_filename) == 'nastran'

        def axis_length() -> float:
            points = gui.alt_grids['ROD_y'].GetPoints()
            return float(np.linalg.norm(np.subtract(points.GetPoint(1), points.GetPoint(0))))

        prop = gui.geometry_properties['ROD_y']
        assert np.isclose(axis_length(), 0.15 * 2., rtol=1e-6), axis_length()
        for unused_i in range(2):
            out_data = {'ROD_y': deepcopy(prop)}
            out_data['ROD_y'].bar_scale = 0.5
            gui.on_update_geometry_properties(out_data, name='ROD_y')
            assert prop.bar_scale == 0.5
            assert np.isclose(axis_length(), 0.5 * 2., rtol=1e-6), axis_length()


class TestHeadlessLoadArrows(unittest.TestCase):
    def test_load_arrows(self):
        """
        Force/moment arrows (draw_load_arrows, save_views(load_arrows=...)):
         - the largest force arrow is ``length`` long and starts at xyz;
           a half-size force is half as long (actor bounds, rtol 1e-6 of
           the tessellated arrow; the tip radius widens the bounds
           sideways only)
         - forces and moments are scaled separately (the moment's own max
           is ``length``)
         - save_views draws red (force) and blue (moment) pixels and leaves
           no extra actors behind (exact prop count)
         - a bad kind / vector shape raises ValueError
        """
        gui = _create_gui(300, 200)
        assert load_model(gui, _two_plates()) == 'nastran'
        nprops0 = gui.rend.GetViewProps().GetNumberOfItems()
        arrows = [
            {'xyz': [1., 0.5, 0.], 'vector': [0., 0., 10.], 'label': 'F'},
            {'xyz': [0.5, 0.5, 0.], 'vector': [0., 0., 5.]},
            {'xyz': [1.5, 0.5, 0.], 'vector': [1000., 0., 0.], 'kind': 'moment'},
        ]
        actors = draw_load_arrows(gui, arrows, length=2.0, name='arrows')
        # [force arrow, its label, half force arrow, moment arrow]
        assert len(actors) == 4, actors
        force_bounds = actors[0].GetBounds()
        half_bounds = actors[2].GetBounds()
        moment_bounds = actors[3].GetBounds()
        # z runs from the start (z=0) to the tip
        assert np.isclose(force_bounds[5], 2.0, rtol=1e-6), force_bounds
        assert np.isclose(force_bounds[4], 0.0, atol=1e-6), force_bounds
        assert np.isclose(half_bounds[5], 1.0, rtol=1e-6), half_bounds
        assert np.isclose(moment_bounds[1], 1.5 + 2.0, rtol=1e-6), moment_bounds
        gui.mark_actions.clear_highlight('arrows$', render=False)
        assert gui.rend.GetViewProps().GetNumberOfItems() == nprops0

        with self.assertRaises(ValueError):
            draw_load_arrows(gui, [{'xyz': [0., 0., 0.], 'vector': [1., 0., 0.], 'kind': 'bad'}])
        with self.assertRaises(ValueError):
            draw_load_arrows(gui, [{'xyz': [0., 0., 0.], 'vector': [1., 0.]}])

        with tempfile.TemporaryDirectory() as dirname:
            fname = os.path.join(dirname, 'arrows.png')
            save_views(gui, fname, icase=None, views=['iso'], background=(1., 1., 1.),
                       load_arrows=arrows)
            rgb = _png_rgb(fname).astype('int32')
            red = (rgb[:, 0] > 150) & (rgb[:, 1] < 80) & (rgb[:, 2] < 80)
            blue = (rgb[:, 2] > 150) & (rgb[:, 0] < 80) & (rgb[:, 1] < 120)
            assert red.sum() > 20, red.sum()
            assert blue.sum() > 20, blue.sum()
            assert gui.rend.GetViewProps().GetNumberOfItems() == nprops0


class TestHeadlessProbe(unittest.TestCase):
    def test_probe_stats_patches(self):
        """
        probe_case / case_stats / get_element_centroids / draw_patches on two
        CQUAD4s (eid 1: x=0-1, eid 2: x=1-2; nodes 1-6):
         - centroids are the corner averages (exact)
         - probe by element id (centroidal ElementID case) and by node id
           (nodal NodeID case) returns the id itself as the value (exact);
           element ids on a nodal case give the element's nodes, a node asked
           twice is listed once
         - probe by xyz returns the nearest centroid and its distance (exact)
         - node ids on a centroidal case raise ValueError
         - case_stats: min/max/mean/percentiles of NodeID over all nodes, a
           property/element filter, and a clip plane (exact)
         - draw_patches: one actor per color + labels; save_views(patches=)
           draws the color (pixel count) and removes the actors afterwards
         - bad patch corners/color raise ValueError
        """
        gui = _create_gui(300, 200)
        assert load_model(gui, _two_plates()) == 'nastran'
        centroids = get_element_centroids(gui)
        assert np.array_equal(centroids, [[0.5, 0.5, 0.], [1.5, 0.5, 0.]]), centroids

        rows = probe_case(gui, 'ElementID', element_ids=np.array([2]))
        assert rows == [{'element_id': 2, 'value': 2.0, 'xyz': [1.5, 0.5, 0.0]}], rows
        rows = probe_case(gui, 'NodeID', node_ids=np.array([2, 3]), element_ids=np.array([2]))
        assert [row['node_id'] for row in rows] == [2, 3, 5, 6], rows
        assert all(row['value'] == row['node_id'] for row in rows), rows
        rows = probe_case(gui, 'ElementID', xyz=np.array([[1.4, 0.5, 0.]]), nnearest=2)
        assert [row['element_id'] for row in rows] == [2, 1], rows
        assert np.isclose(rows[0]['distance'], 0.1, rtol=1e-12), rows
        with self.assertRaises(ValueError):
            probe_case(gui, 'ElementID', node_ids=np.array([1]))

        stats = case_stats(gui, 'NodeID', percentiles=(50., ))
        assert stats['n'] == 6 and stats['nnan'] == 0, stats
        assert stats['min'] == {'value': 1.0, 'id': 1}, stats
        assert stats['max'] == {'value': 6.0, 'id': 6}, stats
        assert stats['mean'] == 3.5 and stats['percentiles'] == {'p50': 3.5}, stats
        assert [row['id'] for row in stats['largest']] == [6, 5, 4, 3, 2], stats
        stats = case_stats(gui, 'NodeID', element_ids=np.array([2]))
        assert stats['n'] == 4 and stats['min']['id'] == 2, stats
        stats = case_stats(gui, 'ElementID', property_ids=np.array([1]), clips=['x>1'])
        assert stats['n'] == 1 and stats['max'] == {'value': 2.0, 'id': 2}, stats
        stats = case_stats(gui, 'ElementID', clips=['x>5'])
        assert stats['n'] == 0 and 'note' in stats, stats

        nprops0 = gui.rend.GetViewProps().GetNumberOfItems()
        patches = [
            {'corners': [[0., 0., 0.1], [1., 0., 0.1], [1., 1., 0.1], [0., 1., 0.1]],
             'color': (1., 0., 0.), 'label': 'red box'},
            {'corners': [[1., 0., 0.1], [2., 0., 0.1], [2., 1., 0.1]], 'color': (1., 0., 0.)},
            {'corners': [[0., 1., 0.1], [2., 1., 0.1], [1., 2., 0.1]], 'color': (0., 0., 1.)},
        ]
        actors = draw_patches(gui, patches, name='patches')
        # red polygons share an actor: [red, blue, label]
        assert len(actors) == 3, actors
        gui.mark_actions.clear_highlight('patches$', render=False)
        assert gui.rend.GetViewProps().GetNumberOfItems() == nprops0
        with self.assertRaises(ValueError):
            draw_patches(gui, [{'corners': [[0., 0., 0.], [1., 0., 0.]]}])
        with self.assertRaises(ValueError):
            draw_patches(gui, [{'corners': np.eye(3), 'color': (2., 0., 0.)}])

        with tempfile.TemporaryDirectory() as dirname:
            fname = os.path.join(dirname, 'patches.png')
            save_views(gui, fname, icase=None, views=['+z'], background=(1., 1., 1.),
                       patches=patches)
            rgb = _png_rgb(fname).astype('int32')
            red = (rgb[:, 0] > 200) & (rgb[:, 1] < 60) & (rgb[:, 2] < 60)
            blue = (rgb[:, 2] > 200) & (rgb[:, 0] < 60) & (rgb[:, 1] < 60)
            assert red.sum() > 100, red.sum()
            assert blue.sum() > 50, blue.sum()
            assert gui.rend.GetViewProps().GetNumberOfItems() == nprops0


class TestHeadlessTilesDisplay(unittest.TestCase):
    def test_tiles_display_options(self) -> None:
        """
        save_views display options and save_tiles on mode_solid_shell_bar.

        Tests (exact):
         - undeformed/title/legend_title/legend_horizontal/legend_reverse/
           edges/line_width/roll/parallel_projection write an image and the
           GUI is put back (projection, line width, edges, legend orientation
           and flip, legend title, main_copy hidden, no caption actor)
         - roll turns the view up by the angle (atol=1e-9)
         - 3 tiles in 2 columns -> a 2 x 2 grid image of
           (2*(w+pad)) x (2*(h+pad)) pixels
         - bad inputs raise
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.op2')
        gui = _create_gui(200, 150)
        load_model(gui, bdf_filename, op2_filename)
        info = get_case_info(gui)
        idisp = [icase for icase, value in info.items() if value['is_displacement']]
        obj, (i, resname) = gui.result_cases[idisp[0]]
        title0 = obj.get_legend_title(i, resname)
        camera = gui.rend.GetActiveCamera()
        state0 = (camera.GetParallelProjection(), gui.geom_actor.GetProperty().GetLineWidth(),
                  gui.settings.is_edges_visible, gui.settings.is_horizontal_scalar_bar,
                  gui.legend_obj.is_low_to_high)

        set_view(gui, '+z')
        up0 = np.array(camera.GetViewUp())
        set_view(gui, '+z', roll=90.)
        up90 = np.array(camera.GetViewUp())
        assert np.allclose(np.cross(up0, up90), [0., 0., 1.], atol=1e-9) or \
            np.allclose(np.cross(up0, up90), [0., 0., -1.], atol=1e-9), (up0, up90)

        with tempfile.TemporaryDirectory() as dirname:
            png_filename = os.path.join(dirname, 'one.png')
            save_views(gui, png_filename, icase=idisp[0], undeformed={'color': (0., 0., 1.)},
                       title='mode 1', legend_title='|u|', legend_horizontal=True,
                       legend_reverse=True, edges=True, line_width=3., roll=30.,
                       parallel_projection=True)
            assert os.path.exists(png_filename)
            state = (camera.GetParallelProjection(), gui.geom_actor.GetProperty().GetLineWidth(),
                     gui.settings.is_edges_visible, gui.settings.is_horizontal_scalar_bar,
                     gui.legend_obj.is_low_to_high)
            assert state == state0, (state, state0)
            assert obj.get_legend_title(i, resname) == title0
            assert not gui.geometry_actors['main_copy'].GetVisibility()
            assert id(gui) not in headless_module._TITLE_ACTORS

            width, height, padding = 120, 90, 4
            tiled = save_tiles(gui, os.path.join(dirname, 'tiles.png'),
                               [{'icase': icase, 'title': f'mode {imode + 1}'}
                                for imode, icase in enumerate(idisp[:3])],
                               ncols=2, width=width, height=height, padding=padding,
                               undeformed=True)
            reader = vtkPNGReader()
            reader.SetFileName(tiled)
            reader.Update()
            dims = reader.GetOutput().GetDimensions()
            assert dims[:2] == (2 * (width + padding), 2 * (height + padding)), dims
            # the tile images are cleaned up
            assert sorted(os.listdir(dirname)) == ['one.png', 'tiles.png'], os.listdir(dirname)

            for kwargs in (dict(undeformed={'bad': 1}), dict(legend_title='x', icase=None),
                           dict(line_width=0.), dict(roll=np.nan)):
                kwargs = {'icase': idisp[0], **kwargs}
                with self.assertRaises(ValueError):
                    save_views(gui, png_filename, **kwargs)
            with self.assertRaises(ValueError):
                save_tiles(gui, os.path.join(dirname, 'bad.png'), [{'views': ['iso', '+z']}])
            with self.assertRaises(ValueError):
                save_tiles(gui, os.path.join(dirname, 'bad.gif'), [{}])
            with self.assertRaises(ValueError):
                save_tiles(gui, os.path.join(dirname, 'bad.png'), [])


class TestHeadlessAnimationEnvelope(unittest.TestCase):
    def test_animation_envelope(self) -> None:
        """
        save_views(animation=) gifs and envelope_values/envelope_case on the
        6 modes of mode_solid_shell_bar.

        Tests:
         - a mode-shape gif and a time-step gif (modes 1-3, auto delta) are
           written; the time-step gif has 3 frames (exact)
         - the corner 'Label:' text stays off while animating
         - bad animation options raise before the GUI changes
         - max/min/absmax envelopes match numpy (rtol=1e-12) and the
           controlling case is one of the inputs
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.op2')
        gui = _create_gui(200, 150)
        load_model(gui, bdf_filename, op2_filename)
        info = get_case_info(gui)
        idisp = [icase for icase, value in info.items() if value['is_displacement']]
        assert len(idisp) == 6, idisp

        # envelopes
        stack = np.column_stack([gui.result_cases[icase][0].get_fringe_vector_result(
            *gui.result_cases[icase][1])[0] for icase in idisp]).astype('float64')
        expected = {
            'max': stack.max(axis=1),
            'min': stack.min(axis=1),
            'absmax': stack[np.arange(len(stack)), np.abs(stack).argmax(axis=1)],
        }
        for mode, values_expected in expected.items():
            location, values, controlling = envelope_values(gui, idisp, mode=mode)
            assert location == 'node', location
            assert np.allclose(values, values_expected, rtol=1e-12), mode
            assert set(controlling.tolist()) <= set(idisp), controlling
        icase_envelope, icase_controlling = envelope_case(gui, idisp, mode='max', title='env')
        titles = get_case_titles(gui)
        assert titles[icase_envelope] == 'env', titles[icase_envelope]
        assert titles[icase_controlling] == 'env: controlling icase'
        with self.assertRaises(ValueError):
            envelope_values(gui, idisp, mode='bad')

        if not IS_IMAGEIO:  # pragma: no cover
            self.skipTest('the animations need imageio')
        with tempfile.TemporaryDirectory() as dirname:
            png_filename = os.path.join(dirname, 'mode1.png')
            for animation in ({'profile': 'bad'}, {'bad_key': 1}, {'time': 0.},
                              {'phase': True, 'icase_disp_end': idisp[2]}):
                with self.assertRaises(ValueError):
                    save_views(gui, png_filename, icase=idisp[0], animation=animation)
            with self.assertRaises(ValueError):
                # not a displacement
                save_views(gui, png_filename, icase=icase_envelope, animation={})

            gif_filenames = save_views(gui, png_filename, icase=idisp[0],
                                       animation={'time': 0.5, 'fps': 6})
            assert gif_filenames == [os.path.join(dirname, 'mode1.gif')], gif_filenames
            assert os.path.getsize(gif_filenames[0]) > 0
            assert not gui.corner_text_actors[3].GetVisibility()
            # no leftover frames
            assert sorted(os.listdir(dirname)) == ['mode1.gif'], os.listdir(dirname)

            gif_filenames = save_views(gui, os.path.join(dirname, 'steps.png'), icase=idisp[0],
                                       animation={'icase_disp_end': idisp[2], 'time': 1.})
            frames = imageio3.imread(gif_filenames[0], index=None)
            assert len(frames) == 3, frames.shape

    def test_difference_calculator(self) -> None:
        """
        load_results, find_case(icases=), match_case, difference_case,
        calculator_case and the --results_b/--diff/--calc flags on
        static_solid_shell_bar, with a B op2 whose displacements are 2x A's.

        Tests:
         - load_results appends B's cases (the same count as A's results)
           and the paths name the file ('<file>-Results / ...')
         - match_case finds B's displacement from A's (same title/path)
         - B - A of the displacement magnitude = A (atol=1e-6, float32 results)
         - relative: max = 100% of max |A| (rtol=1e-6)
         - calculator_case with named variables = numpy (rtol=1e-12); bad
           expressions and nodal/elemental mixes raise ValueError
         - --diff prints the B - A stats; --calc writes a png
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        with tempfile.TemporaryDirectory() as tmp:
            op2_b = os.path.join(tmp, 'rev_b.op2')
            model = read_op2(op2_filename, debug=None)
            for disp in model.displacements.values():
                disp.data *= 2.
            model.write_op2(op2_b)

            gui = _create_gui(200, 150)
            load_model(gui, bdf_filename, op2_filename)
            ncases_a = len(gui.result_cases)
            icases_b = load_results(gui, op2_b)
            assert icases_b[0] == ncases_a, (icases_b[0], ncases_a)
            info = get_case_info(gui)
            icases_a = [icase for icase in info if icase < icases_b[0]]
            idisp_a = find_case(gui, 'Displacement T_XYZ', icases=icases_a)
            assert info[idisp_a]['is_displacement'], info[idisp_a]
            assert info[idisp_a]['path'].startswith('static_solid_shell_bar.op2-Results'), info[idisp_a]
            with self.assertRaises(ValueError):  # in both files
                find_case(gui, 'Displacement T_XYZ')
            idisp_b = match_case(gui, idisp_a, icases_b)
            assert info[idisp_b]['path'].startswith('rev_b.op2-Results'), info[idisp_b]

            fringe_a = gui.result_cases[idisp_a][0].get_fringe_result(*gui.result_cases[idisp_a][1])
            icase = difference_case(gui, idisp_a, idisp_b)
            fringe = gui.result_cases[icase][0].get_fringe_result(*gui.result_cases[icase][1])
            assert np.allclose(fringe, fringe_a, atol=1e-6), np.abs(fringe - fringe_a).max()
            assert get_case_titles(gui)[icase].startswith('B - A: Displacement'), get_case_titles(gui)[icase]
            icase = difference_case(gui, idisp_a, idisp_b, relative=True)
            fringe = gui.result_cases[icase][0].get_fringe_result(*gui.result_cases[icase][1])
            assert np.isclose(np.nanmax(fringe), 100., rtol=1e-6), np.nanmax(fringe)

            icase = calculator_case(gui, 'sqrt(a**2 + b**2) + x', 'mix',
                                    variables={'a': idisp_a, 'b': idisp_b})
            fringe = gui.result_cases[icase][0].get_fringe_result(*gui.result_cases[icase][1])
            fringe_b = gui.result_cases[idisp_b][0].get_fringe_result(*gui.result_cases[idisp_b][1])
            expected = np.sqrt(fringe_a.astype('float64')**2 + fringe_b**2) + gui.xyz_cid0[:, 0]
            assert np.allclose(fringe, expected, rtol=1e-12), np.abs(fringe - expected).max()
            with self.assertRaises(ValueError):
                calculator_case(gui, 'a.real', 'bad', variables={'a': idisp_a})
            with self.assertRaises(ValueError):
                calculator_case(gui, 'a + eid', 'bad', variables={'a': idisp_a})

            base = ['headless', bdf_filename, op2_filename, '--size', '200', '150', '--quality', 'draft']
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                assert cmd_line(base + ['--results_b', op2_b, '--diff', '--case',
                                        'Displacement T_XYZ', '--stats'], quiet=True) == []
            stats = json.loads(stdout.getvalue())['stats']
            assert np.isclose(stats['max']['value'], np.nanmax(fringe_a), rtol=1e-6), stats['max']
            png = os.path.join(tmp, 'calc.png')
            out = cmd_line(base + ['--calc', 'x * 2', '--calc_name', 'x2', '-o', png], quiet=True)
            assert out == [png] and os.path.getsize(png) > 0, out
            with self.assertRaises(ValueError):
                cmd_line(base + ['--diff', '--case', '1'], quiet=True)

    def test_free_edges_coords_mass_setting(self) -> None:
        """
        draw_free_edges, show_coords, save_views(free_edges=, coords=), and
        the saved Scale Masses setting on two plates (+ a CORD2R, a CONM2).

        Tests (exact):
         - two side-by-side plates have 6 free edges (no non-manifold edges,
           so non_manifold=True is still 6)
         - 'all' coords is [5]; save_views(coords=) puts the triad back to hidden
         - nastran_settings.mass_scale='cbrt' draws the masses as spheres
           when the model loads; the toolbar toggle clears it
        """
        model = _two_plates()
        model.add_cord2r(5, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.add_conm2(10, 1, 2.)
        gui = _create_gui(200, 150)
        gui.settings.nastran_settings.mass_scale = 'cbrt'
        dirname0 = tempfile.mkdtemp()
        bdf_filename = os.path.join(dirname0, 'plates.bdf')
        model.write_bdf(bdf_filename)
        assert load_model(gui, bdf_filename) == 'nastran'
        assert is_point_scaled(gui, 'conm2')
        gui.toggle_mass_scaling()
        assert not is_point_scaled(gui, 'conm2')
        assert gui.settings.nastran_settings.mass_scale == ''

        assert draw_free_edges(gui, name='edges') == 6
        assert draw_free_edges(gui, name='edges', non_manifold=True) == 6
        gui.mark_actions.clear_highlight('edges$', render=False)

        assert not gui.axes[5].GetVisibility()
        assert show_coords(gui, 'all') == [5]
        assert gui.axes[5].GetVisibility()
        gui.axes[5].VisibilityOff()
        with self.assertRaises(ValueError):
            show_coords(gui, [99])
        with self.assertRaises(ValueError):
            save_views(gui, os.path.join(dirname0, 'bad.png'), icase=None, coords=[99])

        png_filename = os.path.join(dirname0, 'edges.png')
        save_views(gui, png_filename, icase=None, free_edges=True, coords=[5])
        assert os.path.exists(png_filename)
        assert not gui.axes[5].GetVisibility()
        os.remove(png_filename)
        os.remove(bdf_filename)
        os.rmdir(dirname0)


class TestHeadlessExplode(unittest.TestCase):
    def test_explode(self) -> None:
        """
        get_id_groups, draw_exploded, and save_views(explode=) on two plates
        with different properties (x=0-1 PID 1, x=1-2 PID 2).

        Tests (atol=1e-6, float32 points):
         - radial factor=0.5 moves the plates by -/+0.25 in x (half of the
           group center - model center); the pieces span x=-0.25..2.25
         - axis=z stacks them -/+ factor/2 * model diagonal in z
         - save_views(explode=) hides 'main' and the masses during the call
           and puts them back; the pieces are removed
         - bad options raise
        """
        model = _two_plates()
        model.elements[2].pid = 2
        model.add_pshell(2, mid1=1, t=0.2)
        model.add_conm2(10, 1, 2.)
        gui = _create_gui(200, 150)
        dirname0 = tempfile.mkdtemp()
        bdf_filename = os.path.join(dirname0, 'plates.bdf')
        model.write_bdf(bdf_filename)
        assert load_model(gui, bdf_filename) == 'nastran'

        groups = get_id_groups(gui, 'property')
        assert list(groups) == ['property 1', 'property 2'], groups
        assert groups['property 1'].tolist() == [1] and groups['property 2'].tolist() == [2]
        with self.assertRaises(ValueError):
            get_id_groups(gui, 'bad')

        info = draw_exploded(gui, groups, factor=0.5, name='explode')
        assert np.allclose(info['offsets']['property 1'], [-0.25, 0., 0.], atol=1e-6)
        assert np.allclose(info['offsets']['property 2'], [0.25, 0., 0.], atol=1e-6)
        assert np.allclose(info['bounds'][:2], [-0.25, 2.25], atol=1e-6), info['bounds']
        gui.mark_actions.clear_highlight('explode$', render=False)

        info = draw_exploded(gui, groups, factor=0.5, axis=[0., 0., 2.], labels=False,
                             name='explode')
        dz = 0.5 * np.sqrt(5.) / 2.
        offsets = sorted(offset[2] for offset in info['offsets'].values())
        assert np.allclose(offsets, [-dz, dz], atol=1e-6), offsets
        gui.mark_actions.clear_highlight('explode$', render=False)
        with self.assertRaises(ValueError):
            draw_exploded(gui, groups, axis=[0., 0., 0.])
        with self.assertRaises(ValueError):
            draw_exploded(gui, groups, max_groups=1)

        nprops0 = gui.rend.GetViewProps().GetNumberOfItems()
        png_filename = os.path.join(dirname0, 'explode.png')
        save_views(gui, png_filename, icase=None, explode={'factor': 1.})
        assert os.path.exists(png_filename)
        assert gui.geometry_actors['main'].GetVisibility()
        assert gui.geometry_actors['conm2'].GetVisibility()
        assert gui.rend.GetViewProps().GetNumberOfItems() == nprops0
        for kwargs in (dict(explode={'bad': 1}), dict(explode={}, clip=['x>1']),
                       dict(explode={}, groups_by_property=True),
                       dict(explode={'by': 'bad'}), dict(explode={'factor': -1.})):
            with self.assertRaises(ValueError):
                save_views(gui, png_filename, icase=None, **kwargs)
        os.remove(png_filename)
        os.remove(bdf_filename)
        os.rmdir(dirname0)


class TestHeadlessShrink(unittest.TestCase):
    def test_shrink(self) -> None:
        """
        save_views(shrink=) and _shrink_mapper on two plates (x=0-1, x=1-2).

        Tests (atol=1e-6, float32 points):
         - shrink=0.5 puts element 1 (0-1 x 0-1) at 0.25-0.75 in x and y
           (half size about its centroid); the shrunk grid has its own 4
           points per cell (8, not 6)
         - unshrink reconnects the original input (6 points)
         - shrink with a fringe, groups, highlighted elements, and an
           exploded view renders, and the main mapper is put back
         - shrink outside (0, 1] raises
        """
        model = _two_plates()
        model.elements[2].pid = 2
        model.add_pshell(2, mid1=1, t=0.2)
        gui = _create_gui(200, 150)
        dirname0 = tempfile.mkdtemp()
        bdf_filename = os.path.join(dirname0, 'plates.bdf')
        model.write_bdf(bdf_filename)
        assert load_model(gui, bdf_filename) == 'nastran'

        mapper = gui.grid_mapper
        unshrink = headless_module._shrink_mapper(mapper, 0.5)
        mapper.Update()
        shrunk = mapper.GetInput()
        assert shrunk.GetNumberOfPoints() == 8, shrunk.GetNumberOfPoints()
        bounds = shrunk.GetCell(0).GetBounds()
        assert np.allclose(bounds[:4], [0.25, 0.75, 0.25, 0.75], atol=1e-6), bounds
        unshrink()
        mapper.Update()
        assert mapper.GetInput().GetNumberOfPoints() == 6

        png_filename = os.path.join(dirname0, 'shrink.png')
        icase = find_case(gui, 'ElementID')
        for kwargs in (dict(icase=icase, highlight_element_ids=[2]),
                       dict(icase=icase, groups={'one': np.array([1])}),
                       dict(icase=icase, explode={'factor': 0.5})):
            filenames = save_views(gui, png_filename, shrink=0.8, **kwargs)
            assert all(os.path.exists(filename) for filename in filenames)
            for filename in filenames:
                os.remove(filename)
            mapper.Update()
            assert mapper.GetInput().GetNumberOfPoints() == 6, kwargs
        for shrink in (0., 1.5):
            with self.assertRaises(ValueError):
                save_views(gui, png_filename, icase=None, shrink=shrink)
        os.remove(bdf_filename)
        os.rmdir(dirname0)

    def test_cmd_line_options(self) -> None:
        """
        The command line flags for the save_views display options, gifs,
        exploded views, envelopes, tiles, and the probe/stats queries
        (mode_solid_shell_bar, 6 modes).

        Tests:
         - display flags (title, legend, edges, projection, free edges,
           coords, undeformed, ...) write one png
         - --gif and an --anim_* option alone write a .gif (needs imageio)
         - --explode material writes one png
         - --envelope max fringes the envelope; --stats of it matches
           envelope_values (max, rtol=1e-12)
         - --probe_nodes/--probe_xyz print the probe_case rows (exact)
         - --tile_cases/--tile_views write one image of ncols tiles
           (width >= ncols * tile width)
         - bad flag combinations raise ValueError before loading the model
        """
        bdf = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.bdf')
        op2 = os.path.join(MODEL_PATH, 'sol_101_elements', 'mode_solid_shell_bar.op2')
        # built like cmd_line builds it, so the icase numbers match
        gui = create_headless_gui(200, 150)
        load_model(gui, bdf, op2)
        info = get_case_info(gui)
        idisp = [icase for icase, value in info.items() if value['is_displacement']]
        assert len(idisp) == 6, idisp
        base = ['headless', bdf, op2, '--size', '200', '150', '--quality', 'draft']

        def run_json(argv: list[str]) -> dict:
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                assert cmd_line(argv, quiet=True) == []
            return json.loads(stdout.getvalue())

        with tempfile.TemporaryDirectory() as tmp:
            png = os.path.join(tmp, 'disp.png')
            out = cmd_line(base + [
                '-o', png, '--case', str(idisp[0]), '--disp_case', str(idisp[0]),
                '--title', 'mode 1', '--legend_title', 'disp', '--legend_horizontal',
                '--legend_reverse', '--labelsize', '10', '--legend_text_size', '12',
                '--smooth_colors', '--no_edges', '--line_width', '2', '--roll', '30',
                '--parallel', '--free_edges', '--coords', 'all', '--undeformed'], quiet=True)
            assert out == [png] and os.path.exists(png), out

            out = cmd_line(base + ['-o', os.path.join(tmp, 'exp.png'), '--case', 'NodeID',
                                   '--explode', 'material', '--explode_factor', '0.3',
                                   '--no_explode_labels'], quiet=True)
            assert len(out) == 1 and os.path.exists(out[0]), out

            out = cmd_line(base + ['-o', os.path.join(tmp, 'env.png'), '--envelope', 'max',
                                   '--envelope_cases', f'{idisp[0]}:{idisp[2]}'], quiet=True)
            assert len(out) == 1 and os.path.exists(out[0]), out

            unused_location, env_values, unused_controlling = envelope_values(
                gui, idisp[:3], mode='max')
            stats = run_json(base + ['--envelope', 'max', '--stats',
                                     '--envelope_cases', f'{idisp[0]}:{idisp[2]}'])['stats']
            assert np.isclose(stats['max']['value'], np.nanmax(env_values), rtol=1e-12), stats

            probe = run_json(base + ['--case', str(idisp[1]), '--probe_nodes', '1:3',
                                     '--probe_xyz', '0,0,0'])
            expected = probe_case(gui, idisp[1], node_ids=np.array([1, 2, 3]),
                                  xyz=np.array([[0., 0., 0.]]))
            assert probe['icase'] == idisp[1], probe['icase']
            assert probe['probe'] == json.loads(json.dumps(expected)), probe['probe']

            tiles_png = os.path.join(tmp, 'tiles.png')
            for tile_args in (['--tile_cases', f'{idisp[0]}:{idisp[1]}'],
                              ['--case', str(idisp[0]), '--tile_views=iso,+z']):
                out = cmd_line(base + ['-o', tiles_png, '--tile_size', '200', '150',
                                       '--ncols', '2'] + tile_args, quiet=True)
                assert out == [tiles_png], out
                width, height = _png_size(tiles_png)
                assert width >= 400 and height >= 150, (width, height)

            if IS_IMAGEIO:
                for gif_args in (['--gif'], ['--anim_fps', '4']):
                    out = cmd_line(base + ['-o', os.path.join(tmp, 'mode.png'),
                                           '--case', str(idisp[0]), '--anim_time', '0.5']
                                   + gif_args, quiet=True)
                    assert out == [os.path.join(tmp, 'mode.gif')], out

            bad = os.path.join(tmp, 'does_not_exist.bdf')  # raises before loading
            for bad_args in (['--envelope_cases', '1:2'],
                             ['--envelope', 'max'],
                             ['--envelope', 'max', '--envelope_cases', '1:2', '--case', '1'],
                             ['--stats'],
                             ['--probe_nodes', '1'],
                             ['--min_max'],
                             ['--tile_cases', '1', '--tile_views', 'iso'],
                             ['--tile_cases', '1', '--gif'],
                             ['--explode_factor', '0.5'],
                             ['--point_scale', 'conm2=bad']):
                with self.assertRaises(ValueError, msg=str(bad_args)):
                    cmd_line(['headless', bad] + bad_args, quiet=True)


def _bc_plate_web() -> BDF:
    """
    A 3x3 CQUAD4 plate (z=0, eids 1-9, eid 5 reversed) with a 3 element web
    (eids 20-22, eid 20 reversed) standing on its y=1 line (a T-joint), an
    SPC1 on the x=0 edge (SPC=1 in subcase 1), GRID 16 PS=3, a SUPORT on
    grid 4, an RBE2 from grid 100 to grids 13-16, and a CONM2 on grid 100.
    """
    model = BDF(debug=None)
    n = 4

    def nid(i: int, j: int) -> int:
        return 1 + i + n * j
    for j in range(n):
        for i in range(n):
            model.add_grid(nid(i, j), [float(i), float(j), 0.], ps='3' if nid(i, j) == 16 else '')
    eid = 1
    for j in range(n - 1):
        for i in range(n - 1):
            nodes = [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]
            model.add_cquad4(eid, 1, nodes[::-1] if eid == 5 else nodes)
            eid += 1
    for i in range(n):
        model.add_grid(200 + i, [float(i), 1., 1.])
    for i in range(n - 1):
        nodes = [nid(i, 1), nid(i + 1, 1), 200 + i + 1, 200 + i]
        model.add_cquad4(20 + i, 1, nodes[::-1] if i == 0 else nodes)
    model.add_pshell(1, mid1=1, t=0.1)
    model.add_mat1(1, 1e7, None, 0.3)
    model.add_spc1(1, '123456', [nid(0, j) for j in range(n)])
    model.add_suport([4], ['12'])
    model.add_grid(100, [1.5, 4., 0.])
    model.add_rbe2(50, 100, '123456', [13, 14, 15, 16])
    model.add_conm2(60, 100, 2.0)
    model.sol = 101
    model.case_control_deck = CaseControlDeck(['SUBCASE 1', '  SPC = 1'], log=model.log)
    return model


class TestHeadlessLabelsBcsNormals(unittest.TestCase):
    def test_labels_bcs_shell_normals(self) -> None:
        """
        shell_normal_check, draw_boundary_conditions, label_region, and the
        save_views / command line options on ``_bc_plate_web``.

        Tests (exact; ids and counts):
         - shell normals: 3 patches (the T-joint splits the plate) and
           flipped eids 5 and 20, no conflicts; is_flipped is 1 on them, 0 on
           the other shells; element_ids limits the check
         - boundary conditions: 5 SPC grids (4 SPC1 + PS) with spc_ids [1],
           1 SUPORT grid, 1 RBE with 4 lines, 1 CONM2 grid; draw=True adds
           actors to the highlight set; a bad kind/subcase raises
         - label_region: element 1 'both' = 4 nodes + 1 element labels; the
           whole model with max_labels=5 is not labeled; a clip keeps the
           x < 0.5 nodes only
         - save_views(label_ids=, boundary_conditions=) writes an image and
           leaves no extra actors; bad label_ids raises
         - the --bcs/--label_ids/--group and --shell_normals flags write images
        """
        model = _bc_plate_web()
        gui = _create_gui(200, 150)
        load_model(gui, model)

        check = shell_normal_check(gui)
        assert check['npatches'] == 3, check['patches']
        assert check['flipped_element_ids'].tolist() == [5, 20], check['flipped_element_ids']
        assert check['nconflicts'] == 0, check['nconflicts']
        eids = np.asarray(gui.element_ids)
        is_flipped = check['is_flipped']
        shells = np.isin(eids, list(range(1, 10)) + [20, 21, 22])
        assert np.array_equal(is_flipped[shells], np.isin(eids[shells], [5, 20])), is_flipped
        sub = shell_normal_check(gui, element_ids=np.array([4, 5, 6]))
        assert sub['nshells'] == 3 and sub['flipped_element_ids'].tolist() == [5], sub

        summary = draw_boundary_conditions(gui, gui.model, draw=False)
        assert summary['spc']['nnodes'] == 5 and summary['spc']['spc_ids'] == [1], summary['spc']
        assert summary['suport']['nnodes'] == 1, summary['suport']
        assert summary['rbe'] == {'nelements': 1, 'nlines': 4, 'ndependent_nodes': 4}, summary['rbe']
        assert summary['conm2']['nnodes'] == 1, summary['conm2']
        nactors0 = gui.rend.GetViewProps().GetNumberOfItems()
        draw_boundary_conditions(gui, gui.model, name='bc_test')
        assert gui.rend.GetViewProps().GetNumberOfItems() > nactors0
        gui.mark_actions.clear_highlight('bc_test$', render=False)
        assert gui.rend.GetViewProps().GetNumberOfItems() == nactors0
        with self.assertRaises(ValueError):
            draw_boundary_conditions(gui, gui.model, show=['bad'])
        with self.assertRaises(ValueError):
            draw_boundary_conditions(gui, gui.model, subcase_id=99)

        icell1 = get_group_cells(gui, np.array([1]))
        actors, info = label_region(gui, 'both', icells=icell1)
        assert info == {'nnodes': 4, 'nelements': 1, 'labeled': True}, info
        assert len(actors) == 5, len(actors)
        for actor in actors:
            gui.rend.RemoveActor(actor)
        actors, info = label_region(gui, 'nodes', max_labels=5)
        assert actors == [] and not info['labeled'], info
        actors, info = label_region(gui, 'nodes', icells=icell1, clips=['x<0.5'])
        assert info['nnodes'] == 2, info
        for actor in actors:
            gui.rend.RemoveActor(actor)

        nactors0 = gui.rend.GetViewProps().GetNumberOfItems()
        with tempfile.TemporaryDirectory() as tmp:
            png = os.path.join(tmp, 'bcs.png')
            out = save_views(gui, png, icase=None, label_ids='elements',
                             boundary_conditions=['spc', 'suport', 'rbe', 'conm2'],
                             bc_subcase_id=1, quality='draft')
            assert out == [png] and os.path.getsize(png) > 0, out
            assert gui.rend.GetViewProps().GetNumberOfItems() == nactors0
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=None, label_ids='bad')
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=None, boundary_conditions=['bad'])

            bdf_filename = os.path.join(tmp, 'plate_web.bdf')
            model.write_bdf(bdf_filename)
            base = ['headless', bdf_filename, '--size', '200', '150', '--quality', 'draft']
            png = os.path.join(tmp, 'cli_bcs.png')
            out = cmd_line(base + ['-o', png, '--bcs', 'all', '--label_ids', 'both',
                                   '--group', 'g=1:3'], quiet=True)
            assert out == [png.replace('.png', '_g.png')], out
            png = os.path.join(tmp, 'cli_normals.png')
            out = cmd_line(base + ['-o', png, '--shell_normals'], quiet=True)
            assert out == [png] and os.path.getsize(png) > 0, out


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
