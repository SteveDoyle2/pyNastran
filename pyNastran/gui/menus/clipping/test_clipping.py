"""tests the Clipping menu (section planes)"""
import unittest

import numpy as np
from qtpy.QtCore import Qt

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.clipping.clip_utils import (
    parse_clip, clip_to_str, box_clips, box_corners, keep_mask, get_clippable_mappers,
    rotation_matrix, rotate_clip, check_box, rotate_box, rotation_between,
    euler_matrix, euler_rotations)
from pyNastran.gui.menus.clipping.clipping import ClippingWindow, ICOL_ON, ICOL_PLANE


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


def _nplanes(gui) -> int:
    """the total number of clipping planes on the clippable mappers"""
    return sum(mapper.GetNumberOfClippingPlanes()
               for mapper in get_clippable_mappers(gui))


class TestClipUtils(unittest.TestCase):
    def test_clip_utils(self):
        """
        Tests the plane helpers:
         - clip_to_str writes axis planes as 'x>1'/'z<-2.5' and others as 6 floats
         - parse_clip(clip_to_str(o, n)) gives back (o, n) (atol=1e-12)
         - box_clips keeps the inside of the box (keep_mask exact)
         - keep_mask keeps points on the plane
        """
        self.assertEqual(clip_to_str([1., 0., 0.], [1., 0., 0.]), 'x>1')
        self.assertEqual(clip_to_str([0., 0., -2.5], [0., 0., -3.]), 'z<-2.5')
        origin = np.array([1., 2., 3.])
        normal = np.array([0., 1., 1.]) / np.sqrt(2.)
        clip = clip_to_str(origin, normal)
        self.assertEqual(len(clip.split(',')), 6)
        origin2, normal2 = parse_clip(clip)
        np.testing.assert_allclose(origin2, origin, atol=1e-12)
        np.testing.assert_allclose(normal2, normal, atol=1e-12)
        for bad in ('x=1', '1,2,3', 'a,b,c,d,e,f', '0,0,0,0,0,0'):
            with self.assertRaises(ValueError):
                parse_clip(bad)

        clips = box_clips((0., 1., 0., 2., 0., 3.))
        self.assertEqual(len(clips), 6)
        xyz = np.array([[0.5, 1., 1.],    # inside
                        [0., 0., 0.],     # corner (on the planes)
                        [1.5, 1., 1.],    # x out
                        [0.5, -1., 1.],   # y out
                        [0.5, 1., 4.]])   # z out
        np.testing.assert_array_equal(keep_mask(xyz, clips),
                                      [True, True, False, False, False])
        np.testing.assert_array_equal(keep_mask(xyz, []), [True] * 5)

    def test_rotation(self):
        """
        Tests the rotation helpers:
         - rotation_matrix: 90 deg about z takes x to y (atol=1e-15); it's
           orthonormal for any axis (atol=1e-12); a zero axis raises
         - rotate_clip: 'x>1' 90 deg about z -> 'y>0' (the plane through
           (1, 0, 0)); 360 deg gives back 'x>1' (exact text)
         - box_clips/keep_mask of a box rotated 45 deg about z keeps the
           points inside the rotated box (exact)
         - rotate_box turns a global box about its center (box = +/- half
           sizes, exact) or orbits a pivot (atol=1e-12); euler_rotations
           matches euler_matrix (atol=1e-12); check_box sorts min/max and
           rejects bad boxes
         - box_corners: the global box corners match the bounds (exact) and
           are in x-fastest order
        """
        rot = rotation_matrix([0., 0., 2.], 90.)
        np.testing.assert_allclose(rot @ [1., 0., 0.], [0., 1., 0.], atol=1e-15)
        rot = rotation_matrix([1., 2., 3.], 37.)
        np.testing.assert_allclose(rot.T @ rot, np.eye(3), atol=1e-12)
        with self.assertRaises(ValueError):
            rotation_matrix([0., 0., 0.], 10.)

        self.assertEqual(rotate_clip('x>1', [0., 0., 1.], 90.), 'y>0')
        self.assertEqual(rotate_clip('x>1', [1., 1., 0.], 360.), 'x>1')

        axes = rotation_matrix([0., 0., 1.], 45.)
        clips = box_clips([-1., 1., -0.1, 0.1, -1., 1.], axes, [0., 0., 0.])
        xyz = np.array([[0.5, 0.5, 0.],    # along the box x' axis
                        [0.5, -0.5, 0.],   # along -y' -> out
                        [0., 0., 0.]])
        np.testing.assert_array_equal(keep_mask(xyz, clips), [True, False, True])

        # rotate_box: 90 deg about z through the center of x=0-2, y=0-1
        box, axes, origin = rotate_box([0., 2., 0., 1., 0., 0.], [([0., 0., 1.], 90.)])
        np.testing.assert_array_equal(box, [-1., 1., -0.5, 0.5, 0., 0.])
        np.testing.assert_array_equal(origin, [1., 0.5, 0.])
        np.testing.assert_allclose(axes, rotation_matrix([0., 0., 1.], 90.), atol=1e-15)
        # about a pivot (the model center), the box center orbits it
        box, axes, origin = rotate_box([1.5, 2., 0., 1., 0., 0.], [([0., 0., 1.], 180.)],
                                       pivot=[1., 0.5, 0.])
        np.testing.assert_allclose(origin, [0.25, 0.5, 0.], atol=1e-12)
        np.testing.assert_array_equal(box, [-0.25, 0.25, -0.5, 0.5, 0., 0.])
        with self.assertRaises(ValueError):
            rotate_box([0., 1., 0., 1., 0., 1.], [], pivot=[1., 2.])
        # euler_rotations = the menu's Rotate X/Y/Z
        unused_box, axes, unused_origin = rotate_box(
            [0., 1., 0., 1., 0., 1.], euler_rotations([10., 20., 30.]))
        np.testing.assert_allclose(axes, euler_matrix([10., 20., 30.]), atol=1e-12)
        box, axes, origin = check_box([1., 0., 0., 1., 0., 1.])
        np.testing.assert_array_equal(box, [0., 1., 0., 1., 0., 1.])
        for bad in ([0., 1.], [np.nan, 1., 0., 1., 0., 1.]):
            with self.assertRaises(ValueError):
                check_box(bad)

        # rotation_between: the smallest turn from a to b (atol=1e-12);
        # opposite vectors turn 180 deg
        for vec1, vec2 in (([1., 0., 0.], [0., 1., 1.]), ([0., 0., 2.], [0., 0., 3.]),
                           ([1., 2., 3.], [-1., -2., -3.])):
            rot = rotation_between(vec1, vec2)
            np.testing.assert_allclose(rot @ (np.array(vec1) / np.linalg.norm(vec1)),
                                       np.array(vec2) / np.linalg.norm(vec2), atol=1e-12)
            np.testing.assert_allclose(rot.T @ rot, np.eye(3), atol=1e-12)

        corners = box_corners([0., 1., 2., 3., 4., 5.])
        np.testing.assert_array_equal(corners[0], [0., 2., 4.])
        np.testing.assert_array_equal(corners[1], [1., 2., 4.])
        np.testing.assert_array_equal(corners[2], [0., 3., 4.])
        np.testing.assert_array_equal(corners[7], [1., 3., 5.])


class TestClipping(unittest.TestCase):
    def test_clipping_object(self):
        """
        Tests ClippingObject on two plates (eid 1 x=0-1; eid 2 x=1-2):
         - cut mode adds one plane per active clip to each clippable mapper
           (off planes are remembered, but not applied); clear removes them
         - an invalid plane/mode raises ValueError and changes nothing
         - elements mode keeps the elements with a centroid on the kept
           side (x>1.2 -> eid 2 only) and the main mapper isn't cut
         - show_eids (re-posting a group) keeps clipped elements hidden
         - box=[1.2, 5, ...] keeps eid 2 in elements mode, adds 6 planes
           per mapper in cut mode, and shows the outline at the box bounds
           (atol=1e-6; float32 points); a swapped min/max is sorted; a bad box raises
         - a box rotated 90 deg about z (box x' = global y) centered on eid 2
           keeps eid 2; its outline spans the rotated box (atol=1e-6)
         - non-orthonormal box_axes raise
         - 7 planes (x>1.2 + a box) are cut on the CPU (OpenGL ignores
           them all past 6): no mapper planes, the main mapper draws the
           clip of eid 2 only, with vtkOriginalCellIds = [1] (picking);
           re-posting the elements keeps the clip; clearing restores the
           mapper input
         - loading a new model forgets the planes and hides the box outline
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _two_plates())
        clip_obj = gui.clipping_obj
        nmappers = len(get_clippable_mappers(gui))
        self.assertGreater(nmappers, 0)

        clip_obj.set_clip_planes(['x>1', 'z<0', 'y>0.5'], enabled=[True, True, False])
        self.assertEqual(_nplanes(gui), 2 * nmappers)
        self.assertEqual(clip_obj.active_clips, ['x>1', 'z<0'])
        self.assertTrue(clip_obj.is_clipped)

        with self.assertRaises(ValueError):
            clip_obj.set_clip_planes(['x>1', 'bad'])
        with self.assertRaises(ValueError):
            clip_obj.set_clip_planes(['x>1'], mode='crinkle')
        self.assertEqual(clip_obj.clips, ['x>1', 'z<0', 'y>0.5'])
        self.assertEqual(_nplanes(gui), 2 * nmappers)

        clip_obj.clear_clipping()
        self.assertEqual(_nplanes(gui), 0)
        self.assertFalse(clip_obj.is_clipped)

        centroids = clip_obj.get_element_centroids()
        np.testing.assert_allclose(centroids, [[0.5, 0.5, 0.], [1.5, 0.5, 0.]])
        clip_obj.set_clip_planes(['x>1.2'], mode='elements')
        np.testing.assert_array_equal(clip_obj.ielement_visible, [1])
        main_mapper = gui.geometry_actors['main'].GetMapper()
        self.assertEqual(main_mapper.GetNumberOfClippingPlanes(), 0)
        self.assertEqual(gui.grid_selected.GetNumberOfCells(), 1)
        gui.show_eids(gui.element_ids)
        self.assertEqual(gui.grid_selected.GetNumberOfCells(), 1)

        clip_obj.set_clip_planes(['x>1.2'], mode='cut')
        self.assertIsNone(clip_obj.ielement_visible)
        self.assertEqual(gui.grid_selected.GetNumberOfCells(), 2)
        self.assertEqual(main_mapper.GetNumberOfClippingPlanes(), 1)

        clip_obj.set_clip_planes([], box=[1.2, 5., -1., 2., -1., 1.], mode='elements')
        np.testing.assert_array_equal(clip_obj.ielement_visible, [1])
        clip_obj.set_clip_planes([], box=[5., 1.2, -1., 2., -1., 1.])
        np.testing.assert_array_equal(clip_obj.box, [1.2, 5., -1., 2., -1., 1.])
        self.assertEqual(_nplanes(gui), 6 * nmappers)
        self.assertTrue(clip_obj._box_actor.GetVisibility())
        # the outline points are float32
        np.testing.assert_allclose(clip_obj._box_actor.GetBounds(),
                                   [1.2, 5., -1., 2., -1., 1.], atol=1e-6)
        with self.assertRaises(ValueError):
            clip_obj.set_clip_planes([], box=[0., 1.])

        rot90 = rotation_matrix([0., 0., 1.], 90.)
        clip_obj.set_clip_planes([], box=[-0.2, 0.2, -0.3, 0.3, -1., 1.], mode='elements',
                                 box_axes=rot90, box_origin=[1.5, 0.5, 0.])
        np.testing.assert_array_equal(clip_obj.ielement_visible, [1])
        np.testing.assert_allclose(clip_obj._box_actor.GetBounds(),
                                   [1.2, 1.8, 0.3, 0.7, -1., 1.], atol=1e-6)
        local_bounds = clip_obj.get_model_bounds(rot90, [1.5, 0.5, 0.])
        np.testing.assert_allclose(local_bounds, [-0.5, 0.5, -0.5, 1.5, 0., 0.], atol=1e-12)
        with self.assertRaises(ValueError):
            clip_obj.set_clip_planes([], box=[0., 1., 0., 1., 0., 1.],
                                     box_axes=2 * np.eye(3))
        clip_obj.set_clip_planes([])

        main_mapper = gui.grid_mapper
        input0 = main_mapper.GetInputDataObject(0, 0)
        clip_obj.set_clip_planes(['x>1.2'], box=[-10., 10., -10., 10., -10., 10.])
        self.assertTrue(clip_obj.is_cpu_cut)
        self.assertEqual(_nplanes(gui), 0)
        for i in range(2):
            main_mapper.Update()
            clipped = main_mapper.GetInput()
            self.assertIsNot(clipped, gui.grid)
            self.assertEqual(clipped.GetNumberOfCells(), 1)
            ids = clipped.GetCellData().GetArray('vtkOriginalCellIds')
            self.assertEqual(ids.GetValue(0), 1)
            # posting a group replaces the mapper input; the clip comes back
            gui.show_eids(gui.element_ids[:1])
            gui.show_eids(gui.element_ids)
        clip_obj.set_clip_planes([])
        self.assertFalse(clip_obj.is_cpu_cut)
        self.assertIs(main_mapper.GetInputDataObject(0, 0), gui.grid_selected)

        load_model(gui, _two_plates())
        self.assertFalse(clip_obj._box_actor.GetVisibility())
        self.assertIsNone(clip_obj.box)
        self.assertEqual(clip_obj.clips, [])
        self.assertEqual(_nplanes(gui), 0)

    def test_clipping_window(self):
        """
        Tests the (offscreen) ClippingWindow buttons drive the ClippingObject:
         - Add X adds 'x>1' (the model center) and applies it
         - Flip -> 'x<1'; the slider runs along +x for both 'x>' and 'x<'
           planes (0 -> x<0, max -> x<2; exact)
         - unchecking On keeps the row, but removes the plane
         - an invalid row isn't applied; the valid rows still are
         - the box starts off at the model bounds; checking it adds the box;
           the x-min slider at the middle -> box xmin=1 (exact); dragging
           x-max below x-min pushes x-min down; Reset Box restores the bounds;
           unchecking removes it
         - the Rotate Z slider at 90 deg turns the box about its center
           (1, 0.5, 0): box_axes = Rz(90) (atol=1e-12); the min/max values
           don't change (exact) and the center stays (atol=1e-12); labels X';
           typing 45 gives Rz(45) about the same center; Unrotate gives the
           global box back (atol=1e-12)
         - unchecking Show Outlines hides the box and plane outlines (they
           still clip); checking it shows them again
         - plane angles: 'x>1' has pivot (1, 0.5, 0) (the model center);
           azimuth=90 -> 'y>0.5'; elevation=45 (typed) -> normal
           (0, .7071, .7071) through the pivot (atol=1e-12); a typed
           elevation of 100 is rejected
         - box Rotate About = Model Center: a box
           x=1.5-2 (center (1.75, 0.5, 0)) turned 180 deg about Z orbits the
           model center (1, 0.5, 0) to center (0.25, 0.5, 0); back to 0 deg
           puts it back (atol=1e-12)
         - plane Rotate About = Custom (0, 0.5, 0): 'x>1' at azimuth 180
           -> the plane through (-1, 0.5, 0) with normal -x (atol=1e-12)
         - Remove/Clear delete rows
         - closing the window keeps the clipping
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _two_plates())
        clip_obj = gui.clipping_obj
        clip_obj.set_clipping_menu()
        win = clip_obj._clipping_window
        self.assertIsInstance(win, ClippingWindow)

        win.add_x_button.click()
        self.assertEqual(clip_obj.clips, ['x>1'])
        self.assertTrue(clip_obj.is_clipped)

        win.table.selectRow(0)
        win.flip_button.click()
        self.assertEqual(clip_obj.clips, ['x<1'])

        # axis planes always slide along +x
        win.offset_slider.setValue(0)
        self.assertEqual(clip_obj.clips, ['x<0'])
        win.offset_slider.setValue(1000)
        self.assertEqual(clip_obj.clips, ['x<2'])

        win.table.item(0, ICOL_ON).setCheckState(Qt.Unchecked)
        self.assertEqual(clip_obj.enabled, [False])
        self.assertFalse(clip_obj.is_clipped)

        win.on_clear()
        self.assertFalse(win.box_group.isChecked())
        self.assertEqual(win.get_box(), None)
        win.box_group.setChecked(True)
        np.testing.assert_array_equal(clip_obj.box, [0., 2., 0., 1., 0., 0.])
        win.box_sliders[0][0].setValue(500)
        np.testing.assert_array_equal(clip_obj.box, [1., 2., 0., 1., 0., 0.])
        win.box_sliders[0][1].setValue(250)
        np.testing.assert_array_equal(clip_obj.box, [0.5, 0.5, 0., 1., 0., 0.])
        win.box_reset_button.click()
        np.testing.assert_array_equal(clip_obj.box, [0., 2., 0., 1., 0., 0.])

        win.box_angles[2].slider.setValue(900)
        np.testing.assert_allclose(clip_obj.box_axes, rotation_matrix([0., 0., 1.], 90.),
                                   atol=1e-12)
        np.testing.assert_array_equal(clip_obj.box, [0., 2., 0., 1., 0., 0.])
        self.assertEqual(win.box_labels[0].text(), "X':")
        self.assertEqual(win.box_center_label.text(), 'Center: (1, 0.5, 0)')
        win.box_angles[2].edit.setText('45')
        win.box_angles[2].edit.editingFinished.emit()
        np.testing.assert_allclose(clip_obj.box_axes, rotation_matrix([0., 0., 1.], 45.),
                                   atol=1e-12)
        np.testing.assert_array_equal(clip_obj.box, [0., 2., 0., 1., 0., 0.])
        self.assertEqual(win.box_center_label.text(), 'Center: (1, 0.5, 0)')
        win.box_unrotate_button.click()
        np.testing.assert_array_equal(clip_obj.box_axes, np.eye(3))
        np.testing.assert_allclose(clip_obj.box, [0., 2., 0., 1., 0., 0.], atol=1e-12)
        np.testing.assert_array_equal(clip_obj.box_origin, [0., 0., 0.])
        self.assertEqual(win.box_labels[0].text(), 'X:')

        win.add_x_button.click()
        self.assertTrue(clip_obj._plane_actor.GetVisibility())
        self.assertGreater(clip_obj._plane_actor.GetMapper().GetInput().GetNumberOfPoints(), 0)
        win.outline_checkbox.setChecked(False)
        self.assertFalse(clip_obj._box_actor.GetVisibility())
        self.assertFalse(clip_obj._plane_actor.GetVisibility())
        self.assertIsNotNone(clip_obj.box)
        self.assertTrue(clip_obj.is_clipped)
        win.outline_checkbox.setChecked(True)
        self.assertTrue(clip_obj._box_actor.GetVisibility())
        self.assertTrue(clip_obj._plane_actor.GetVisibility())

        win.box_group.setChecked(False)
        self.assertIsNone(clip_obj.box)

        win.table.selectRow(0)
        self.assertEqual(clip_obj.clips, ['x>1'])
        self.assertEqual(win.pivot_label.text(), 'Pivot: (1, 0.5, 0)')
        win.azimuth.slider.setValue(900)
        self.assertEqual(clip_obj.clips, ['y>0.5'])
        win.elevation.edit.setText('45')
        win.elevation.edit.editingFinished.emit()
        origin, normal = parse_clip(clip_obj.clips[0])
        np.testing.assert_allclose(origin, [1., 0.5, 0.], atol=1e-12)
        np.testing.assert_allclose(normal, [0., np.sqrt(0.5), np.sqrt(0.5)], atol=1e-12)
        win.elevation.edit.setText('100')
        win.elevation.edit.editingFinished.emit()
        origin2, normal2 = parse_clip(clip_obj.clips[0])
        np.testing.assert_array_equal(normal2, normal)
        win.on_clear()

        # the box orbits the model center
        win.box_group.setChecked(True)
        win.box_edits[0][0].setText('1.5')
        win.box_edits[0][0].editingFinished.emit()
        win.box_pivot_pulldown.setCurrentIndex(1)  # Model Center
        win.box_angles[2].edit.setText('180')
        win.box_angles[2].edit.editingFinished.emit()
        center = clip_obj.box_origin + clip_obj.box_axes @ (
            (clip_obj.box[0::2] + clip_obj.box[1::2]) / 2)
        np.testing.assert_allclose(center, [0.25, 0.5, 0.], atol=1e-12)
        win.box_unrotate_button.click()
        np.testing.assert_allclose(clip_obj.box, [1.5, 2., 0., 1., 0., 0.], atol=1e-12)
        win.box_pivot_pulldown.setCurrentIndex(0)
        win.box_group.setChecked(False)

        # the plane turns about a custom point
        win.add_x_button.click()
        win.pivot_pulldown.setCurrentIndex(2)  # Custom
        win.pivot_edit.setText('0,0.5,0')
        win.pivot_edit.editingFinished.emit()
        self.assertEqual(win.pivot_label.text(), 'Pivot: (0, 0.5, 0)')
        win.azimuth.edit.setText('180')
        win.azimuth.edit.editingFinished.emit()
        origin, normal = parse_clip(clip_obj.clips[0])
        np.testing.assert_allclose(normal, [-1., 0., 0.], atol=1e-12)
        self.assertAlmostEqual(origin[0], -1., delta=1e-12)
        win.pivot_pulldown.setCurrentIndex(0)
        win.on_clear()

        win.add_x_button.click()
        win.add_y_button.click()
        win.table.item(0, ICOL_PLANE).setText('bad')
        self.assertEqual(clip_obj.clips, ['y>0.5'])

        win.table.selectRow(0)
        win.remove_button.click()
        self.assertEqual(win.table.rowCount(), 1)
        win.clear_button.click()
        self.assertEqual(win.table.rowCount(), 0)
        self.assertEqual(clip_obj.clips, [])

        win.add_z_button.click()
        win.close()
        self.assertFalse(clip_obj._clipping_window_shown)
        self.assertEqual(clip_obj.clips, ['z>0'])
        self.assertTrue(clip_obj.is_clipped)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
