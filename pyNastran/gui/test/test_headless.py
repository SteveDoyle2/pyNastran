"""tests pyNastran.gui.headless (offscreen screenshots)"""
import os
import tempfile
import unittest

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOImage import vtkPNGReader
from vtkmodules.vtkRenderingCore import vtkBillboardTextActor3D

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.gui.headless import (
    create_headless_gui, take_screenshots, load_model, save_views, get_case_titles,
    get_case_info, find_case, highlight_ids, mark_min_max, cmd_line)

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
            gui = create_headless_gui()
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
            gui = create_headless_gui(300, 200)
            assert load_model(gui, bdf_filename, op2_filename) == 'nastran'
            titles = get_case_titles(gui)
            icase = [icase for icase, title in titles.items()
                     if title.startswith('Displacement')][0]
            main_prop = gui.geometry_actors['main'].GetProperty()
            opacity0 = main_prop.GetOpacity()

            fname = os.path.join(dirname, 'geom.png')
            assert save_views(gui, fname) == [fname]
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
                save_views(gui, fname, show_min_max=True)
            with self.assertRaises(ValueError):
                save_views(gui, fname, opacity={'bad': 0.5})
            assert main_prop.GetOpacity() == opacity0

            os.remove(fname)
            assert save_views(gui, fname, views=['-y']) == [fname]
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
            gui = create_headless_gui(300, 200)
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
                {'deflection_scale': 2.0},  # no displacement case
                {'icase': icase_pid, 'deflection_scale': 2.0},
                {'icase_disp': icase_pid},  # not a displacement
                {'arrow_scale': 2.0},
                {'icase': icase_disp, 'colormap': 'bad'},
                {'icase': icase_disp, 'min_value': 1.0, 'max_value': 0.0},
                {'icase': icase_disp, 'data_format': 'bad'},
                {'min_value': 0.0},  # no fringe case
                {'icase': 'Thickness'},
                {'above_color': (1., 0., 1.)},  # no fringe case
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
        gui = create_headless_gui(300, 200)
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
                gui = create_headless_gui(200, 100)
                png_filename = os.path.join(dirname, f'{name}.png')
                take_screenshots(geom_filename, png_filename, output_filename=results_filename,
                                 input_format=input_format, width=200, height=100, gui=gui)
                assert os.path.exists(png_filename), name
                nelements[name] = gui.grid.GetNumberOfCells()
            assert nelements['bdf_h5'] == nelements['bdf_op2'], nelements
            assert nelements['pickle_obj'] == nelements['bdf_op2'], nelements
            assert nelements['msc_h5'] == 29, nelements
            assert nelements['wavefront_obj'] == 375, nelements


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
