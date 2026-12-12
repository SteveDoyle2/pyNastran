"""tests the main model edges ('e' key / Show/Hide Edges)"""
import os
import tempfile
import unittest

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOImage import vtkPNGReader

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import load_model, save_views
from pyNastran.gui.test.test_headless import _create_gui


def _hexa_block(n: int) -> BDF:
    """an n x n x n block of unit CHEXAs"""
    model = BDF(debug=None)
    nid = 1
    nids = np.zeros((n+1, n+1, n+1), dtype='int32')
    for i in range(n+1):
        for j in range(n+1):
            for k in range(n+1):
                model.add_grid(nid, [float(i), float(j), float(k)])
                nids[i, j, k] = nid
                nid += 1
    eid = 1
    for i in range(n):
        for j in range(n):
            for k in range(n):
                nodes = [nids[i, j, k], nids[i+1, j, k], nids[i+1, j+1, k], nids[i, j+1, k],
                         nids[i, j, k+1], nids[i+1, j, k+1], nids[i+1, j+1, k+1], nids[i, j+1, k+1]]
                model.add_chexa(eid, 1, [int(nid) for nid in nodes])
                eid += 1
    model.add_psolid(1, 1)
    model.add_mat1(1, 1e7, None, 0.3)
    return model


def _ndark(png_filename: str) -> int:
    """counts the dark (edge) pixels of a picture on a white background"""
    reader = vtkPNGReader()
    reader.SetFileName(png_filename)
    reader.Update()
    rgb = vtk_to_numpy(reader.GetOutput().GetPointData().GetScalars())[:, :3]
    return int((rgb.astype('int32').sum(axis=1) < 150).sum())


class TestEdges(unittest.TestCase):
    def test_edges(self):
        """
        Tests the edge settings on a 4x4x4 CHEXA block

         - black edges (default): drawn by the main actor's EdgeVisibility;
           the vtkExtractEdges actor stays hidden (so it's never built)
         - 'e' (on_flip_edge_visibility) turns them off/on
         - colored edges: the vtkExtractEdges actor is shown instead
         - a new model (get_edges) keeps the settings
         - the picture: edges on draws dark lines (>200 pixels); edges off
           draws <5% as many (the overlay text/axes are dark too)
        """
        white = (1., 1., 1.)
        with tempfile.TemporaryDirectory() as tmp:
            # default settings without the min/max labels (dark text)
            gui = _create_gui(400, 300)
            load_model(gui, _hexa_block(4))
            settings = gui.settings
            gui.on_set_edge_visibility(True, render=False)
            gui.on_set_edge_color(True, render=False)
            prop = gui.geom_actor.GetProperty()

            def check(is_main_edges: bool, is_edge_actor: bool) -> None:
                self.assertEqual(bool(prop.GetEdgeVisibility()), is_main_edges)
                self.assertEqual(bool(gui.edge_actor.GetVisibility()), is_edge_actor)

            check(True, False)
            png_on = os.path.join(tmp, 'on.png')
            save_views(gui, png_on, views=['iso'], icase=None, background=white)
            self.assertGreater(_ndark(png_on), 200)

            gui.on_flip_edge_visibility()
            self.assertFalse(settings.is_edges_visible)
            check(False, False)
            png_off = os.path.join(tmp, 'off.png')
            save_views(gui, png_off, views=['iso'], icase=None, background=white)
            self.assertLess(_ndark(png_off), _ndark(png_on) // 20)

            gui.on_flip_edge_visibility()
            check(True, False)

            # colored by result -> the extracted edges
            gui.on_set_edge_color(False, render=True)
            check(False, True)
            gui.on_flip_edge_visibility()
            check(False, False)
            gui.on_flip_edge_visibility()
            gui.on_set_edge_color(True, render=False)
            check(True, False)

            # reloading keeps the settings
            load_model(gui, _hexa_block(2))
            prop = gui.geom_actor.GetProperty()
            check(True, False)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
