"""tests that the nodal arrows (e.g., SPC forces) follow the shown group"""
import os
import getpass
import unittest

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.headless_cases import find_case

PKG_PATH = pyNastran.__path__[0]
BWB_PATH = os.path.join(PKG_PATH, '..', 'models', 'bwb')


def _glyph_points(gui) -> tuple[np.ndarray, np.ndarray]:
    """gets the (0-based grid point ids, vectors) the arrows are drawn on"""
    gui.glyphs.Update()
    glyph_input = gui.glyphs.GetInput()
    point_data = glyph_input.GetPointData()
    vectors = vtk_to_numpy(point_data.GetVectors())
    original_ids = point_data.GetArray('vtkOriginalPointIds')
    if original_ids is None:
        ipoints = np.arange(glyph_input.GetNumberOfPoints())
    else:
        ipoints = vtk_to_numpy(original_ids)
    return ipoints, vectors


def _group_point_ids(gui, eids: np.ndarray) -> np.ndarray:
    """gets the 0-based grid points used by a set of elements"""
    icells = np.searchsorted(gui.element_ids, eids)
    cells = gui.grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray())
    connectivity = vtk_to_numpy(cells.GetConnectivityArray())
    return np.unique(np.hstack([connectivity[offsets[i]:offsets[i+1]] for i in icells]))


class TestGroupArrows(unittest.TestCase):
    @unittest.skipIf(getpass.getuser() != 'sdoyle', 'local test')
    def test_group_arrows_bwb(self):
        """
        Tests the SPC force arrows of bwb_saero with groups (exact checks)

         - 'main' (no group): the arrows use every grid point
         - a group (the first quarter of the elements): the arrows are only
           on the group's nodes, with the same vectors as the full grid
         - changing the vector result (forces -> moments) with the group
           posted updates the arrows (live pipeline)
         - hide_eids (the other mask path) also limits the arrows
         - posting 'main' brings all the arrows back
        """
        op2_filename = os.path.join(BWB_PATH, 'bwb_saero.op2')
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, os.path.join(BWB_PATH, 'bwb_saero.bdf'),
                   op2_filename)
        nnodes = gui.grid.GetNumberOfPoints()
        point_data = gui.grid.GetPointData()

        gui.on_vector(find_case(gui, 'Subcase 1 / Static / SPC Forces T_XYZ'))
        ipoints, vectors = _glyph_points(gui)
        np.testing.assert_array_equal(ipoints, np.arange(nnodes))
        nonzero_all = np.linalg.norm(vectors, axis=1) > 0
        self.assertGreater(nonzero_all.sum(), 100)

        eids = gui.element_ids[:len(gui.element_ids) // 4]
        gui.create_group_with_name('quarter', eids)
        gui.post_group_by_name('quarter')
        expected = _group_point_ids(gui, eids)
        self.assertLess(len(expected), nnodes)
        ipoints, vectors = _glyph_points(gui)
        np.testing.assert_array_equal(ipoints, expected)
        grid_vectors = vtk_to_numpy(point_data.GetVectors())
        np.testing.assert_array_equal(vectors, grid_vectors[expected])
        # some SPC forces are hidden
        nonzero = np.linalg.norm(vectors, axis=1) > 0
        self.assertLess(nonzero.sum(), nonzero_all.sum())

        gui.on_vector(find_case(gui, 'Subcase 1 / Static / SPC Forces R_XYZ'))
        ipoints, vectors = _glyph_points(gui)
        np.testing.assert_array_equal(ipoints, expected)
        grid_vectors = vtk_to_numpy(point_data.GetVectors())
        np.testing.assert_array_equal(vectors, grid_vectors[expected])

        hidden_eids = gui.element_ids[len(gui.element_ids) // 2:]
        gui.hide_eids(hidden_eids)
        shown_eids = np.setdiff1d(gui.element_ids, hidden_eids)
        ipoints, unused_vectors = _glyph_points(gui)
        np.testing.assert_array_equal(ipoints, _group_point_ids(gui, shown_eids))

        gui.post_group_by_name('main')
        ipoints, unused_vectors = _glyph_points(gui)
        np.testing.assert_array_equal(ipoints, np.arange(nnodes))

    def test_group_live_mask_bwb(self):
        """
        Tests that a group is a live mask on bwb_saero (exact checks)

         - the group shows only its cells (vtkOriginalCellIds = the group)
         - a new fringe result reaches the shown cells without re-posting
           (shown scalars == the grid's scalars of the group cells)
         - a displacement deflects the shown cells without re-posting
           (shown points == the grid's deflected points)
         - re-posting the same group doesn't rebuild the mask
         - the result colored edges use the shown cells
         - 'main' bypasses the extraction (the mapper reads self.grid)
        """
        op2_filename = os.path.join(BWB_PATH, 'bwb_saero.op2')
        if not os.path.exists(op2_filename):  # the op2 isn't checked in
            return
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, os.path.join(BWB_PATH, 'bwb_saero.bdf'),
                   op2_filename)
        eids = gui.element_ids[:len(gui.element_ids) // 4]
        icells = np.searchsorted(gui.element_ids, eids)
        gui.create_group_with_name('quarter', eids)
        gui.post_group_by_name('quarter')

        def shown_cells() -> np.ndarray:
            gui.grid_mapper.Update()
            original_ids = gui.grid_selected.GetCellData().GetArray('vtkOriginalCellIds')
            return vtk_to_numpy(original_ids)

        np.testing.assert_array_equal(shown_cells(), icells)

        gui.on_fringe(find_case(
            gui, 'Subcase 1 / Static / Stress / Absolute Max Corner Stress / Stress XX'))
        np.testing.assert_array_equal(shown_cells(), icells)
        shown = vtk_to_numpy(gui.grid_selected.GetCellData().GetScalars())
        full = vtk_to_numpy(gui.grid.GetCellData().GetScalars())
        np.testing.assert_array_equal(shown, full[icells])

        mask_ids = gui._mask_ids
        gui.post_group_by_name('quarter')
        self.assertIs(gui._mask_ids, mask_ids)

        gui.on_disp(find_case(gui, 'Subcase 1 / Static / Displacement T_XYZ'))
        gui.grid_mapper.Update()
        shown_xyz = vtk_to_numpy(gui.grid_selected.GetPoints().GetData())
        original_points = vtk_to_numpy(
            gui.grid_selected.GetPointData().GetArray('vtkOriginalPointIds'))
        full_xyz = vtk_to_numpy(gui.grid.GetPoints().GetData())
        np.testing.assert_array_equal(shown_xyz, full_xyz[original_points])

        gui.on_set_edge_color(False, render=False)
        edge_filter = gui.edge_mapper.GetInputAlgorithm()
        self.assertIs(edge_filter.GetInputAlgorithm(), gui.extract_selection)
        gui.on_set_edge_color(True, render=False)

        gui.post_group_by_name('main')
        self.assertIs(gui.grid_mapper.GetInput(), gui.grid)
        self.assertIs(gui.grid_selected, gui.grid)

    @unittest.skipIf(getpass.getuser() != 'sdoyle', 'local test')
    def test_group_picking_bwb(self):
        """
        Tests picking with a group shown on bwb_saero

         - the picked cell (the center of the view, zoomed on a group
           element) maps to a cell of the full grid that's in the group,
           and the picked point is inside its bounds (1e-3 relative)
         - emit_element_picked returns that element id
         - the probed centroidal value == the full result for that element
         - area pick (the whole window) only returns shown elements/nodes
        """
        from vtkmodules.vtkRenderingCore import vtkAreaPicker
        from pyNastran.gui.styles.area_pick_utils import get_depth_ids

        op2_filename = os.path.join(BWB_PATH, 'bwb_saero.op2')
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, os.path.join(BWB_PATH, 'bwb_saero.bdf'),
                   op2_filename)
        icase = find_case(
            gui, 'Subcase 1 / Static / Stress / Absolute Max Corner Stress / Stress XX')
        gui.on_fringe(icase)
        neids = len(gui.element_ids)
        eids = gui.element_ids[neids // 2:]
        gui.create_group_with_name('half', eids)
        gui.post_group_by_name('half')
        mouse_actions = gui.mouse_actions

        # zoom on a group element (well inside the second half)
        target = np.searchsorted(gui.element_ids, eids[len(eids) // 2])
        bounds = gui.grid.GetCell(target).GetBounds()
        gui.rend.ResetCamera(bounds)
        gui.render_window.Render()
        width, height = gui.render_window.GetSize()
        picker = gui.cell_picker
        picker.Pick(width // 2, height // 2, 0, gui.rend)
        self.assertGreaterEqual(picker.GetCellId(), 0)
        cell_id = mouse_actions.get_picked_cell_id(picker)
        self.assertIn(gui.element_ids[cell_id], eids)
        xyz = np.array(picker.GetPickPosition())
        xmin, xmax, ymin, ymax, zmin, zmax = gui.grid.GetCell(cell_id).GetBounds()
        tol = 1e-3 * max(xmax - xmin, ymax - ymin, zmax - zmin)
        self.assertTrue(xmin - tol <= xyz[0] <= xmax + tol)
        self.assertTrue(ymin - tol <= xyz[1] <= ymax + tol)
        self.assertTrue(zmin - tol <= xyz[2] <= zmax + tol)
        self.assertEqual(mouse_actions.emit_element_picked(cell_id, xyz),
                         gui.element_ids[cell_id])

        unused_name, value, unused_xyz = gui.mark_actions.get_result_by_cell_id(
            cell_id, xyz, icase=icase)
        obj, (i, res_name) = gui.result_cases[gui.case_keys[icase]]
        full = obj.get_fringe_result(i, res_name)
        self.assertEqual(float(value), float(full[cell_id]))

        # area pick the whole window
        gui.rend.ResetCamera()
        gui.render_window.Render()
        area_picker = vtkAreaPicker()
        area_picker.AreaPick(0, 0, width - 1, height - 1, gui.rend)
        unused_ugrid, picked_eids, picked_nids = get_depth_ids(
            mouse_actions, area_picker.GetFrustum(), model_name='main',
            is_nids=True, is_eids=True)
        self.assertGreater(len(picked_eids), 0)
        self.assertTrue(np.isin(picked_eids, eids).all())
        shown_nids = gui.node_ids[gui._mask_point_ids]
        self.assertTrue(np.isin(picked_nids, shown_nids).all())


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
