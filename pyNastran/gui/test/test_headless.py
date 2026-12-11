"""tests pyNastran.gui.headless (offscreen screenshots)"""
import os
import tempfile
import unittest

import numpy as np
from vtkmodules.vtkIOImage import vtkPNGReader
from vtkmodules.vtkRenderingCore import vtkBillboardTextActor3D

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.gui.headless import (
    create_headless_gui, take_screenshots, load_model, save_views, get_case_titles,
    mark_min_max, cmd_line)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


def _png_size(png_filename: str) -> tuple[int, int]:
    """gets the (width, height) of a png"""
    reader = vtkPNGReader()
    reader.SetFileName(png_filename)
    reader.Update()
    width, height, unused_depth = reader.GetOutput().GetDimensions()
    return width, height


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
