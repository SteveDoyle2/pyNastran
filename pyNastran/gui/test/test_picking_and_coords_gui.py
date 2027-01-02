"""Tests for front-face (visible-only) picking, polygon picking, and NastranV coord actors."""
from __future__ import annotations
import unittest
import numpy as np

from pyNastran.bdfv.bdf import BDF as BDFV
from pyNastran.bdfv.nastranv_io import NastranV
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.styles.area_pick_utils import (
    points_in_polygon,
    world_to_display_coords,
    get_depth_ids,
    get_visible_ids,
    get_polygon_depth_ids,
    get_actors_by_visible_box,
    get_actors_by_polygon,
)


def _make_two_layer_bdfv() -> BDFV:
    """
    Creates a 2-layer mesh with 4 quads in back (z=0) and 4 quads in front (z=1):
      - Back layer (z=0): nodes 1..9 (3x3 grid on [0, 2] x [0, 2]), eids 101..104
      - Front layer (z=1): nodes 11..19 (same x,y), eids 201..204
    Plus CORD2R (10), CORD2C (20), CORD2S (30).
    """
    model = BDFV(debug=False)
    model.add_mat1(1, 1e7, None, 0.3)
    model.add_pshell(1, mid1=1, t=0.1)

    # Back layer nodes 1..9 at z=0
    nid = 1
    for iy in range(3):
        for ix in range(3):
            model.add_grid(nid, [float(ix), float(iy), 0.0])
            nid += 1
    # Front layer nodes 11..19 at z=1
    nid = 11
    for iy in range(3):
        for ix in range(3):
            model.add_grid(nid, [float(ix), float(iy), 1.0])
            nid += 1

    # 4 quads per layer
    quads = [
        (0, 1, 4, 3),  # bottom-left  [0,1]x[0,1]
        (1, 2, 5, 4),  # bottom-right [1,2]x[0,1]
        (3, 4, 7, 6),  # top-left     [0,1]x[1,2]
        (4, 5, 8, 7),  # top-right    [1,2]x[1,2]
    ]
    for k, (n0, n1, n2, n3) in enumerate(quads):
        model.add_cquad4(101 + k, 1, [1 + n0, 1 + n1, 1 + n2, 1 + n3])
        model.add_cquad4(201 + k, 1, [11 + n0, 11 + n1, 11 + n2, 11 + n3])

    model.add_cord2r(10, [1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 0.0])
    model.add_cord2c(20, [0.0, 1.0, 0.0], [0.0, 1.0, 1.0], [1.0, 1.0, 0.0])
    model.add_cord2s(30, [0.0, 0.0, 1.0], [0.0, 0.0, 2.0], [1.0, 0.0, 1.0])
    model.setup()
    return model


class TestPickingAndCoordsGui(unittest.TestCase):
    def test_points_in_polygon_concave(self) -> None:
        # L-shaped concave polygon: [0,2]x[0,2] minus [1,2]x[1,2]
        poly = np.array([
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0],
        ])
        px = np.array([0.5, 1.5, 0.5, 1.5, -0.5, 2.5])
        py = np.array([0.5, 0.5, 1.5, 1.5, 0.5, 0.5])
        inside = points_in_polygon(px, py, poly)
        np.testing.assert_array_equal(inside, [True, True, True, False, False, False])

    def test_front_face_and_polygon_picking(self) -> None:
        from vtkmodules.vtkRenderingCore import vtkAreaPicker

        gui = create_headless_gui(400, 400, default_settings=True)
        model = _make_two_layer_bdfv()
        NastranV(gui).load_nastranv_geometry(model)

        # Look straight down -Z so front layer (z=1, eids 201..204) completely
        # occludes back layer (z=0, eids 101..104).
        cam = gui.rend.GetActiveCamera()
        cam.SetParallelProjection(1)
        cam.SetPosition(1.0, 1.0, 10.0)
        cam.SetFocalPoint(1.0, 1.0, 0.0)
        cam.SetViewUp(0.0, 1.0, 0.0)
        cam.SetParallelScale(1.5)
        gui.rend.ResetCameraClippingRange()
        gui.render_window.Render()

        width, height = gui.render_window.GetSize()
        ma = gui.mouse_actions

        # 1. Depth box pick over whole window -> gets ALL 8 elements (front + back)
        area_picker = vtkAreaPicker()
        area_picker.AreaPick(0, 0, width - 1, height - 1, gui.rend)
        _, depth_eids, depth_nids = get_depth_ids(
            ma, area_picker.GetFrustum(), model_name='main',
            is_nids=True, is_eids=True)
        self.assertEqual(set(depth_eids.tolist()), {101, 102, 103, 104, 201, 202, 203, 204})
        self.assertEqual(len(depth_nids), 18)

        # 2. Front-face (visible-only) box pick over whole window -> ONLY front layer
        _, vis_eids, vis_nids = get_visible_ids(
            ma, 0, 0, width - 1, height - 1, model_name='main',
            is_nids=True, is_eids=True)
        self.assertEqual(set(vis_eids.tolist()), {201, 202, 203, 204})
        self.assertEqual(set(vis_nids.tolist()), set(range(11, 20)))

        # 3. Actors helper for visible box
        actors, box_eids, box_nids = get_actors_by_visible_box(
            ma, 0, 0, width - 1, height - 1, 'main',
            is_nids=True, is_eids=True, representation='wire+point', add_actors=False)
        self.assertEqual(len(actors), 2)
        self.assertEqual(set(box_eids.tolist()), {201, 202, 203, 204})
        self.assertEqual(set(box_nids.tolist()), set(range(11, 20)))

        # 4. Polygon pick around ONLY the bottom-left quadrant [0, 0.9] x [0, 0.9]
        # Project a small triangle inside the bottom-left quad (eid 101 / 201)
        tri_world = np.array([
            [0.2, 0.2, 1.0],
            [0.8, 0.2, 1.0],
            [0.5, 0.8, 1.0],
        ])
        dx, dy, _ = world_to_display_coords(gui.rend, tri_world)
        tri_poly = np.column_stack([dx, dy])

        # Depth polygon pick -> gets BOTH back (101) and front (201) bottom-left quads
        _, poly_depth_eids, _ = get_polygon_depth_ids(
            ma, tri_poly, model_name='main', is_nids=True, is_eids=True)
        self.assertEqual(set(poly_depth_eids.tolist()), {101, 201})

        # Front-face polygon pick -> gets ONLY front bottom-left quad (201)
        _, poly_vis_eids, _ = get_actors_by_polygon(
            ma, tri_poly, 'main', is_nids=True, is_eids=True,
            representation='wire', add_actors=False, pick_visible=True)
        self.assertEqual(set(poly_vis_eids.tolist()), {201})

        # 5. Visibility / masking: hide front layer -> front-face pick now sees back layer
        gui.visibility_actions.isolate_elements(np.array([101, 102, 103, 104]))
        gui.render_window.Render()
        _, grp_vis_eids, grp_vis_nids = get_visible_ids(
            ma, 0, 0, width - 1, height - 1, model_name='main',
            is_nids=True, is_eids=True)
        self.assertEqual(set(grp_vis_eids.tolist()), {101, 102, 103, 104})
        self.assertEqual(set(grp_vis_nids.tolist()), set(range(1, 10)))

        # 6. MouseActions toggle & style wiring
        self.assertFalse(ma.is_pick_visible())
        ma.on_pick_visible(True)
        self.assertTrue(ma.is_pick_visible())
        gui.actions['area_pick'].setChecked(True)
        area_style = ma.on_area_pick(cleanup=False)
        self.assertIsNotNone(area_style)
        self.assertTrue(area_style._pick_visible)

        gui.actions['polygon_pick'].setChecked(True)
        poly_style = ma.on_polygon_pick(cleanup=False)
        self.assertIsNotNone(poly_style)
        self.assertTrue(poly_style._pick_visible)
        self.assertFalse(gui.actions['area_pick'].isChecked())

        ma.on_pick_visible(False)
        self.assertFalse(ma.is_pick_visible())

    def test_nastranv_coord_actors(self) -> None:
        gui = create_headless_gui(300, 300, default_settings=True)
        gui.settings.nastran_settings.create_coords = True
        model = _make_two_layer_bdfv()
        NastranV(gui).load_nastranv_geometry(model)

        # Global XYZ (0) plus CORD2R (10), CORD2C (20), CORD2S (30)
        self.assertIn(0, gui.axes)
        self.assertIn(10, gui.axes)
        self.assertIn(20, gui.axes)
        self.assertIn(30, gui.axes)
        self.assertIn('Coord 10', gui.geometry_properties)
        self.assertIn('Coord 20', gui.geometry_properties)
        self.assertIn('Coord 30', gui.geometry_properties)

        # Respects create_coords = False
        gui2 = create_headless_gui(300, 300, default_settings=True)
        gui2.settings.nastran_settings.create_coords = False
        NastranV(gui2).load_nastranv_geometry(_make_two_layer_bdfv())
        self.assertIn(0, gui2.axes)
        self.assertNotIn(10, gui2.axes)
        self.assertNotIn(20, gui2.axes)
        self.assertNotIn(30, gui2.axes)

    def test_highlight_mark_groups_menu_integration(self) -> None:
        from pyNastran.gui.menus.highlight.highlight import HighlightWindow
        from pyNastran.gui.menus.groups_modify.groups_modify import GroupsModify
        from pyNastran.gui.menus.groups_modify.groups import Group

        gui = create_headless_gui(300, 300, default_settings=True)
        NastranV(gui).load_nastranv_geometry(_make_two_layer_bdfv())

        # Highlight menu: polygon + front-face wiring
        hdata = {'font_size': 8, 'model_name': 'main', 'clicked_ok': False, 'close': False}
        hwin = HighlightWindow(hdata, win_parent=gui, menu_type='highlight')
        hwin.on_pick_polygon()
        self.assertEqual(hwin.nodes_edit.pick_style, 'polygon')
        self.assertEqual(hwin.elements_edit.pick_style, 'polygon')
        hwin.pick_visible_checkbox.setChecked(True)
        hwin.on_pick_visible()
        self.assertTrue(hwin.nodes_edit.pick_visible)
        self.assertTrue(hwin.elements_edit.pick_visible)
        hwin.elements_edit.setText('201:202')
        self.assertTrue(hwin.on_show())
        self.assertEqual(len(hwin.actors), 1)
        hwin.on_close()

        # Mark menu: elements-only (previously crashed), nodes-only, and both with custom label size
        mdata = {'font_size': 8, 'model_name': 'main', 'clicked_ok': False, 'close': False}
        mwin = HighlightWindow(mdata, win_parent=gui, menu_type='mark')
        mwin.elements_edit.setText('201:202')
        self.assertTrue(mwin.on_show())
        self.assertEqual(len(mwin.actors), 1)
        gui.render_window.Render()

        mwin.elements_edit.setText('')
        mwin.nodes_edit.setText('11:13')
        self.assertTrue(mwin.on_show())
        self.assertEqual(len(mwin.actors), 1)
        gui.render_window.Render()

        mwin.elements_edit.setText('201:202')
        mwin.label_size_edit.setValue(16)
        self.assertTrue(mwin.on_show())
        self.assertEqual(len(mwin.actors), 2)
        gui.render_window.Render()
        mwin.on_close()

        # GroupsModify: polygon + front-face wiring
        g0 = gui.groups['main']
        gdata = {
            'font_size': 8,
            0: g0,
            'name': 'main',
            'clicked_ok': False,
            'close': False,
        }
        gwin = GroupsModify(gdata, win_parent=gui)
        gwin.on_pick_polygon()
        self.assertEqual(gwin.add_edit.pick_style, 'polygon')
        self.assertEqual(gwin.remove_edit.pick_style, 'polygon')
        gwin.pick_visible_checkbox.setChecked(True)
        gwin.on_pick_visible()
        self.assertTrue(gwin.add_edit.pick_visible)
        self.assertTrue(gwin.remove_edit.pick_visible)
        gwin.close()

    def test_measure_distance_ruler(self) -> None:
        gui = create_headless_gui(300, 300, default_settings=True)
        NastranV(gui).load_nastranv_geometry(_make_two_layer_bdfv())
        ma = gui.mouse_actions

        dxyz, mag = ma.measure_distance_between_points(
            np.array([0.0, 0.0, 0.0]),
            np.array([3.0, 4.0, 0.0]),
            nid1=1, nid2=2, render=True,
        )
        np.testing.assert_allclose(dxyz, [3.0, 4.0, 0.0])
        self.assertAlmostEqual(mag, 5.0)
        self.assertEqual(len(ma._measure_distance_actors), 2)
        # Billboard label is placed at the midpoint
        label_actor = ma._measure_distance_actors[1]
        np.testing.assert_allclose(label_actor.GetPosition(), [1.5, 2.0, 0.0])
        self.assertIn('d = 5', label_actor.GetInput())

        ma.clear_measure_distance_actors(render=True)
        self.assertEqual(len(ma._measure_distance_actors), 0)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
