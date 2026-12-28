"""tests the group display properties (color, opacity, ...) and the Groups: Modify menu"""
import os
import unittest

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.groups_modify.groups import Group, relative_luminance, contrast_ratio
from pyNastran.gui.menus.groups_modify.groups_modify import GroupsModify

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')
BDF_FILENAME = os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.bdf')


def _actor_cells(actor) -> np.ndarray:
    """the 0-based cells of gui.grid that a group actor draws"""
    mapper = actor.GetMapper()
    mapper.Update()
    ugrid = mapper.GetInput()
    return vtk_to_numpy(ugrid.GetCellData().GetArray('vtkOriginalCellIds'))


def _modify_groups_data(gui) -> dict:
    """the same data dict that on_set_modify_groups makes"""
    data = {'font_size': 8, 0: gui.groups['main'], 'clicked_ok': False, 'close': False}
    i = 1
    for name, group in sorted(gui.groups.items()):
        if name == 'main':
            continue
        data[i] = group
        i += 1
    return data


class TestGroupDisplay(unittest.TestCase):
    def test_group_display_headless(self):
        """
        Tests group display properties on solid_bending (exact checks)

         - Group.set_display sets/validates the values; None leaves them
         - a visible group gets an actor with its cells (vtkOriginalCellIds)
           and its color/opacity/representation
         - the main actor hides the visible group's cells
         - hiding the group removes the actor and restores the main actor
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, BDF_FILENAME)
        neids = len(gui.element_ids)
        eids = gui.element_ids[:neids // 3]
        icells = np.flatnonzero(np.isin(gui.element_ids, eids))
        group = gui.create_group_with_name('third', eids)
        self.assertEqual(gui.group_actors, {})

        group.set_display(is_visible=True, color=(0.0, 0.25, 1.0), opacity=0.3,
                          representation='wire', line_width=4)
        group.set_display(opacity=None)
        self.assertEqual(group.opacity, 0.3)
        self.assertEqual(group.color, (0.0, 0.25, 1.0))
        with self.assertRaises(AssertionError):
            group.set_display(representation='bad')
        with self.assertRaises(AssertionError):
            group.set_display(opacity=1.5)
        str(group)

        gui.update_group_actors(render=False)
        self.assertEqual(list(gui.group_actors), ['third'])
        actor = gui.group_actors['third']
        np.testing.assert_array_equal(_actor_cells(actor), icells)
        prop = actor.GetProperty()
        self.assertAlmostEqual(prop.GetOpacity(), 0.3)
        np.testing.assert_allclose(prop.GetColor(), (0.0, 0.25, 1.0))
        self.assertEqual(prop.GetRepresentationAsString(), 'Wireframe')
        self.assertEqual(prop.GetLineWidth(), 4.0)

        # main hides the group's cells
        np.testing.assert_array_equal(gui._mask_ids, np.setdiff1d(np.arange(neids), icells))

        group.set_display(is_visible=False)
        gui.update_group_actors(render=False)
        self.assertEqual(gui.group_actors, {})
        np.testing.assert_array_equal(gui._mask_ids, np.arange(neids))

    def test_group_display_fringe(self):
        """
        Tests a use_fringe group on solid_bending (exact checks)

         - the group actor shows the grid's fringe for its cells (the scalars
           of the actor's input == the grid's scalars of the group cells)
         - its mapper follows gui.grid_mapper (lookup table, scalar
           visibility, interpolation) when the fringe changes, without a
           rebuild: element ids (int, interpolated) -> von Mises (float)
         - use_fringe=False draws the solid color and drops the observer
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, BDF_FILENAME, BDF_FILENAME[:-4] + '.op2')
        neids = len(gui.element_ids)
        eids = gui.element_ids[:neids // 3]
        icells = np.flatnonzero(np.isin(gui.element_ids, eids))
        group = gui.create_group_with_name('third', eids)
        group.set_display(is_visible=True, use_fringe=True, opacity=0.5)
        gui.update_group_actors(render=False)
        self.assertIsNotNone(gui.group_fringe_observer)
        actor = gui.group_actors['third']
        mapper = actor.GetMapper()

        main_mapper = gui.grid_mapper
        for icase in (1, 33, 23):  # ElementID, von Mises (centroid), von Mises
            gui.on_fringe(icase)
            self.assertIs(gui.group_actors['third'], actor)
            self.assertIs(mapper.GetLookupTable(), main_mapper.GetLookupTable())
            self.assertTrue(mapper.GetScalarVisibility())
            self.assertEqual(mapper.GetInterpolateScalarsBeforeMapping(),
                             main_mapper.GetInterpolateScalarsBeforeMapping())
            mapper.Update()
            ugrid = mapper.GetInput()
            cell_scalars = gui.grid.GetCellData().GetScalars()
            if cell_scalars is not None:
                shown = vtk_to_numpy(ugrid.GetCellData().GetScalars())
                np.testing.assert_array_equal(shown, vtk_to_numpy(cell_scalars)[icells])
            else:
                ipoints = vtk_to_numpy(ugrid.GetPointData().GetArray('vtkOriginalPointIds'))
                shown = vtk_to_numpy(ugrid.GetPointData().GetScalars())
                full = vtk_to_numpy(gui.grid.GetPointData().GetScalars())
                np.testing.assert_array_equal(shown, full[ipoints])

        group.set_display(use_fringe=False)
        gui.update_group_actors(render=False)
        self.assertIsNone(gui.group_fringe_observer)
        self.assertFalse(gui.group_actors['third'].GetMapper().GetScalarVisibility())

    def _test_groups_modify_menu_display(self):
        """
        Tests the Groups: Modify menu with a headless gui (exact checks)

         - several selected groups get the same display property; each
           keeps its other properties (only the changed one is set)
         - 'main' is skipped and, alone, disables the display widgets
         - the gui draws the visible groups
         - Delete Group deletes all the selected groups (in place, so the
           caller's dict sees it) and their actors
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, BDF_FILENAME)
        eids = gui.element_ids
        neids = len(eids)
        group_a = gui.create_group_with_name('a', eids[:10])
        group_b = gui.create_group_with_name('b', eids[10:20])
        group_c = gui.create_group_with_name('c', eids[20:30])
        group_b.set_display(color=(0.0, 1.0, 0.0))

        data = _modify_groups_data(gui)
        menu = GroupsModify(data, win_parent=gui, group_active='main')
        gui._modify_groups_window = menu
        self.assertFalse(menu.display_checkbox.isEnabled())

        # select main, a, b
        for name in ('main', 'a', 'b'):
            menu.table.item(menu.keys.index(name)).setSelected(True)
        self.assertTrue(menu.display_checkbox.isEnabled())
        names = menu.set_display(is_visible=True, opacity=0.5)
        self.assertEqual(names, ['a', 'b'])
        self.assertTrue(group_a.is_visible and group_b.is_visible)
        self.assertFalse(group_c.is_visible)
        self.assertEqual((group_a.opacity, group_b.opacity), (0.5, 0.5))
        self.assertEqual(group_b.color, (0.0, 1.0, 0.0))  # unchanged
        self.assertEqual(sorted(gui.group_actors), ['a', 'b'])
        np.testing.assert_array_equal(gui._mask_ids, np.arange(20, neids))

        # the opacity spinner applies to the selection
        menu.opacity_spinner.setValue(0.25)
        self.assertEqual((group_a.opacity, group_b.opacity), (0.25, 0.25))
        self.assertAlmostEqual(gui.group_actors['b'].GetProperty().GetOpacity(), 0.25)

        # Random gives a and b (not main) different colors; the actors
        # are redrawn with them (exact) and the opacity is kept
        old_color_b = group_b.color
        names = menu.on_display_random_colors(rng=np.random.default_rng(1))
        self.assertEqual(names, ['a', 'b'])
        self.assertNotEqual(group_a.color, group_b.color)
        self.assertNotEqual(group_b.color, old_color_b)
        self.assertEqual(group_b.opacity, 0.25)
        self.assertEqual(gui.group_actors['b'].GetProperty().GetColor(), group_b.color)
        menu.random_color_button.click()  # the button is connected

        # a white background: the random colors aren't white-on-white
        gui.settings.set_background_color((1.0, 1.0, 1.0))
        gui.settings.set_gradient_background(use_gradient_background=False)
        self.assertEqual(menu._background_colors(), [(1.0, 1.0, 1.0)])
        menu.on_display_random_colors(rng=np.random.default_rng(2))
        for group in (group_a, group_b):
            contrast = contrast_ratio(relative_luminance(group.color), 1.0)
            self.assertGreaterEqual(contrast, 1.6, group.color)

        # delete a and b
        # the Nastran loader also makes the property/material groups
        keys0 = list(menu.keys)
        expected_keys = [key for key in keys0 if key not in ('a', 'b')]
        menu.on_delete_group()
        self.assertEqual(menu.keys, expected_keys)
        int_keys = [key for key in data if isinstance(key, int)]
        self.assertEqual(int_keys, list(range(len(expected_keys))))
        self.assertIs(data[expected_keys.index('c')], group_c)
        self.assertEqual(sorted(gui.groups), sorted(expected_keys))
        self.assertEqual(gui.group_actors, {})
        np.testing.assert_array_equal(gui._mask_ids, np.arange(neids))
        menu.close()
        self.assertTrue(data['close'])

    def test_groups_modify_menu_stretch(self):
        """the group list (not empty space) takes the extra dialog height"""
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, BDF_FILENAME)
        data = _modify_groups_data(gui)
        menu = GroupsModify(data, win_parent=gui, group_active='main')
        menu.resize(600, 400)
        menu.show()
        height1 = menu.table.height()
        menu.resize(600, 900)
        menu.layout().activate()
        height2 = menu.table.height()
        # the table gets most of the 500 px (an empty-space layout gives ~0); 80%,
        # since after other GUI tests in one process the other widgets take ~58 px
        self.assertGreaterEqual(height2 - height1, 0.8 * 500)
        menu.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
