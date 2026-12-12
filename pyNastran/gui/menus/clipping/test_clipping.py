"""tests the Clipping menu (section planes)"""
import unittest

import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.clipping.clip_utils import (
    parse_clip, clip_to_str, box_clips, keep_mask, get_clippable_mappers)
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
         - loading a new model forgets the planes
        """
        gui = create_headless_gui(200, 150)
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

        load_model(gui, _two_plates())
        self.assertEqual(clip_obj.clips, [])
        self.assertEqual(_nplanes(gui), 0)

    def test_clipping_window(self):
        """
        Tests the (offscreen) ClippingWindow buttons drive the ClippingObject:
         - Add X adds 'x>1' (the model center) and applies it
         - Flip -> 'x<1'; the slider moves it to the model's x extent
           (0 -> x<2, the far end of the -x normal; exact)
         - unchecking On keeps the row, but removes the plane
         - an invalid row isn't applied; the valid rows still are
         - Box adds 6 planes; Remove/Clear delete rows
         - closing the window keeps the clipping
        """
        gui = create_headless_gui(200, 150)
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

        # normal = -x, so slider=0 is the smallest -x distance (x=2)
        win.offset_slider.setValue(0)
        self.assertEqual(clip_obj.clips, ['x<2'])
        win.offset_slider.setValue(1000)
        self.assertEqual(clip_obj.clips, ['x<0'])

        win.table.item(0, ICOL_ON).setCheckState(0)  # Qt.Unchecked
        self.assertEqual(clip_obj.enabled, [False])
        self.assertFalse(clip_obj.is_clipped)

        win.on_clear()
        win.add_box_button.click()
        self.assertEqual(len(clip_obj.clips), 6)
        self.assertEqual(clip_obj.clips[0], 'x>0')
        win.table.item(0, ICOL_PLANE).setText('bad')
        self.assertEqual(len(clip_obj.clips), 5)

        win.table.selectRow(0)
        win.remove_button.click()
        self.assertEqual(win.table.rowCount(), 5)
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
