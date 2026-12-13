"""tests pyNastran.gui.headless (offscreen screenshots)"""
from __future__ import annotations
import os
import tempfile
import unittest
from typing import TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOImage import vtkPNGReader
from vtkmodules.vtkRenderingCore import vtkBillboardTextActor3D

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import (
    create_headless_gui, take_screenshots, load_model, save_views, get_case_titles,
    get_case_info, find_case, highlight_ids, mark_min_max, cmd_line, draw_load_arrows,
    save_camera, load_camera, get_camera, read_camera, parse_view, VIEWS,
    RENDER_QUALITIES, set_render_quality)
from pyNastran.gui.menus.clipping.clip_utils import parse_clip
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
    def test_headless_bwb(self):
        """
        Loads the BWB geometry/results into one offscreen GUI and checks:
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
        bdf_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.op2')
        with tempfile.TemporaryDirectory() as dirname:
            gui = create_headless_gui(default_settings=True)
            png_filename = os.path.join(dirname, 'bwb.png')
            png_filenames = take_screenshots(
                bdf_filename, png_filename, views=['iso', '+z', '-y'],
                width=400, height=300, magnify=2, gui=gui)
            assert len(png_filenames) == 3, png_filenames
            assert png_filenames[0].endswith('bwb_iso.png'), png_filenames
            for fname in png_filenames:
                assert os.path.exists(fname), fname
                assert _png_size(fname) == (800, 600), (fname, _png_size(fname))

            png_filename = os.path.join(dirname, 'bwb_disp.png')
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
            png_filename = os.path.join(dirname, 'bwb_grp.png')
            n_annotations0 = _count_billboards(gui)
            png_filenames = take_screenshots(
                bdf_filename, png_filename, output_filename=op2_filename,
                icase=icase, show_min_max=True,
                opacity={'main': 0.5, 'caero': 0.3}, hidden_actors=['caero'],
                groups={'eids': gui.element_ids[:100]},
                group_property_ids={'two_pids': upids[:2]},
                width=400, height=300, gui=gui)
            assert [os.path.basename(fname) for fname in png_filenames] == [
                'bwb_grp_eids.png', 'bwb_grp_two_pids.png'], png_filenames
            # the opacity/visibility are restored, so the GUI is reusable
            assert gui.geometry_actors['main'].GetProperty().GetOpacity() == 1.0
            assert gui.geometry_actors['caero'].GetVisibility()
            # the group markers are cleaned up
            # (the GUI has its own labels, e.g., TFLAP)
            n_annotations = _count_billboards(gui)
            assert n_annotations == n_annotations0, (n_annotations, n_annotations0)

            png_filename = os.path.join(dirname, 'bwb_pid.png')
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
            png_filename = os.path.join(dirname, 'bwb_cmd.png')
            png_filename_g1 = os.path.join(dirname, 'bwb_cmd_g1.png')
            png_filenames = cmd_line(
                ['pyNastranGUI_headless', bdf_filename, '-o', png_filename,
                 '--view=-x', '--size', '200', '100', '--opacity', '0.5',
                 '--opacity', 'caero=0.2', '--group', 'g1=1:100000', '--hide', 'caero'],
                quiet=True)
            assert png_filenames == [png_filename_g1], png_filenames
            assert _png_size(png_filenames[0]) == (200, 100)

    def test_headless_reuse(self):
        """
        Loads the BWB once and makes many pictures with save_views
        (no reload, no new GUI):
         - geometry -> fringe -> geometry toggles the legend (exact)
         - width/height change the image size per call (exact)
         - opacity/hidden actors/groups only apply to that call
           (opacity, visibility, and the shown cell count are restored)
         - errors (bad view/case, min/max without a case) leave the GUI usable
        Tolerances: none (exact sizes, opacity, and counts).
        """
        bdf_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.op2')
        with tempfile.TemporaryDirectory() as dirname:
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
        Loads the BWB once and checks the result controls of save_views:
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
        bdf_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.op2')
        with tempfile.TemporaryDirectory() as dirname:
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
            for path in ('Subcase 1 / Static / Stress / Composite Plate Stress / Max Principal',
                         'Subcase 1 / Static / Strain / Composite Plate Strain / Max Principal',
                         'Subcase 1 / Static / Force / Plate Force / Fx',
                         'Subcase 1 / Static / SPC Forces T_XYZ',
                         'Subcase 1 / Static / Grid Point Forces'):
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
            prop = gui.geom_actor.GetProperty()
            lighting0 = prop.GetLighting()
            prop.LightingOff()
            try:
                fnames = save_views(gui, fname, icase=icase_disp, views=['+z'], background=(0., 0., 0.),
                                    min_value=0.0, max_value=0.5 * float(np.nanmax(fringe)),
                                    above_color=(1., 0., 1.), below_color=(0.5, 0.5, 0.5))
            finally:
                prop.SetLighting(lighting0)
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

            png_filename = os.path.join(dirname, 'bwb_cmd.png')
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
        bdf_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'bwb', 'bwb_saero.op2')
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
            'is_low_to_high': True, 'is_discrete': True, 'is_horizontal': False,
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

    def test_headless_formats(self):
        """
        Each input format/extension loads and writes an image:
         - format=None guesses like pyNastranGUI: .bdf/.op2 -> nastran,
           .h5 -> nastran3 (MSC h5), .obj -> obj (Wavefront)
         - format='nastran' loads a pyNastran BDF .h5 (+ OP2 .h5 results)
           and a pickled BDF .obj
        Also a regression test for nastran3 (a CQUAD8 without midside nodes
        crashed VTK) and the BDF hdf5 loader (CBEAM offt, encoding).
        Tolerances: none (element counts are exact).
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        obj_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.obj')
        msc_h5_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.h5')
        wavefront_filename = os.path.join(PKG_PATH, 'converters', 'dev', 'obj', 'shuttle.obj')
        with tempfile.TemporaryDirectory() as dirname:
            bdf_h5_filename = os.path.join(dirname, 'tmp_model.h5')
            op2_h5_filename = os.path.join(dirname, 'tmp_model_op2.h5')
            read_bdf(bdf_filename, debug=None).export_hdf5_filename(bdf_h5_filename)
            read_op2(op2_filename, debug=None).export_hdf5_filename(op2_h5_filename)

            # (name, input_format, geometry, results)
            cases = [
                ('bdf_op2', None, bdf_filename, op2_filename),
                ('bdf_h5', 'nastran', bdf_h5_filename, op2_h5_filename),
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


if __name__ == '__main__':  # pragma: no cover
    unittest.main()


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
