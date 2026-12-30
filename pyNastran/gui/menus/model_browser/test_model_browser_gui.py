"""
tests the Model Browser, the element show/hide actions (Area Pick popup),
and Go To ID on a headless GUI
"""
import os
import tempfile
import unittest

import numpy as np
from qtpy.QtCore import Qt, QPoint
from qtpy.QtTest import QTest
from qtpy.QtWidgets import QAbstractItemView, QTreeWidgetItem

from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.vtk_util import vtk_to_numpy
from pyNastran.gui.qt_files.visibility_actions import parse_id_string, GOTO_HIGHLIGHT_NAME
from pyNastran.gui.headless_cases import find_case
from pyNastran.gui.menus.model_browser.model_browser_object import (
    HIDDEN, PARTIAL, SHOWN, HIGHLIGHT_NAME, HIGHLIGHT_ARRAY_NAME)
from pyNastran.gui.menus.model_browser.model_browser import CheckTreeWidget
from pyNastran.gui.menus.goto_id import GoToIdWindow
from pyNastran.converters.nastran.gui.test_element_groups import MAIN_DECK, INCLUDE_DECK


def _load_include_model(dirname: str):
    """a headless GUI with the 2 file (INCLUDE) deck"""
    bdf_filename = os.path.join(dirname, 'tmp_main.bdf')
    with open(bdf_filename, 'w') as bdf_file:
        bdf_file.write(MAIN_DECK)
    with open(os.path.join(dirname, 'tmp_part2.inc'), 'w') as inc_file:
        inc_file.write(INCLUDE_DECK)
    gui = create_headless_gui(400, 300, default_settings=True)
    load_model(gui, bdf_filename)
    return gui


class TestModelBrowser(unittest.TestCase):
    def test_parse_id_string(self):
        """Tests Patran/Nastran id syntax (exact)"""
        np.testing.assert_array_equal(parse_id_string('1 5:8 10:20:5'), [1, 5, 6, 7, 8, 10, 15, 20])
        np.testing.assert_array_equal(parse_id_string('1, 5 THRU 8, 10 thru 20 by 5'),
                                      [1, 5, 6, 7, 8, 10, 15, 20])
        np.testing.assert_array_equal(parse_id_string('3 3 1'), [1, 3])
        for bad in ['', '  ', 'cat']:
            with self.assertRaises(ValueError):
                parse_id_string(bad)

    def test_model_browser_visibility(self):
        """
        Tests the Model Browser + show/hide actions on a deck with an INCLUDE
        (exact cell indices)

         - loading sets the Property/Material/Element Type/Include File categories
         - hide composes: a 2nd hide keeps the 1st one hidden
         - item states: SHOWN/PARTIAL/HIDDEN from the shown cells
         - uncheck/check an item, isolate items, hide all, show all
         - a group from picked elements; unknown ids are skipped
         - the dock: one row per item, check states, uncheck hides, filter, isolate
         - the Area Pick callback stores the picked elements (no popup when headless)
         - a new (non-Nastran-categories) load clears the categories
        """
        with tempfile.TemporaryDirectory() as dirname:
            gui = _load_include_model(dirname)
        browser = gui.model_browser_obj
        actions = gui.visibility_actions
        categories = browser.categories
        self.assertEqual(list(categories), ['Property', 'Material', 'Element Type', 'Include File'])
        self.assertEqual(sorted(categories['Include File']), ['tmp_main.bdf', 'tmp_part2.inc'])

        eids = np.asarray(gui.element_ids)
        neids = len(eids)
        all_cells = np.arange(neids)
        quads = np.flatnonzero(np.isin(eids, [10, 11]))
        np.testing.assert_array_equal(categories['Element Type']['CQUAD4'], quads)
        np.testing.assert_array_equal(categories['Include File']['tmp_main.bdf'], quads)
        # every element is in a Property item
        np.testing.assert_array_equal(
            np.unique(np.hstack(list(categories['Property'].values()))), all_cells)

        # hide composes
        np.testing.assert_array_equal(actions.get_shown_cells(), all_cells)
        actions.hide_elements([10])
        actions.hide_elements([11, 12345])  # 12345 isn't in the model
        np.testing.assert_array_equal(actions.get_shown_cells(), np.setdiff1d(all_cells, quads))
        states = browser.get_item_states('Include File')
        self.assertEqual(states, {'tmp_main.bdf': HIDDEN, 'tmp_part2.inc': SHOWN})

        actions.show_elements([10])
        self.assertEqual(browser.get_item_states('Element Type')['CQUAD4'], PARTIAL)

        # items
        browser.set_items_visible('Element Type', ['CQUAD4'], True)
        np.testing.assert_array_equal(actions.get_shown_cells(), all_cells)
        browser.set_items_visible('Include File', ['tmp_part2.inc'], False)
        np.testing.assert_array_equal(actions.get_shown_cells(), quads)
        browser.isolate_items('Element Type', ['CTRIA3'])
        np.testing.assert_array_equal(actions.get_shown_cells(), np.flatnonzero(eids == 20))
        browser.hide_all()
        self.assertEqual(len(actions.get_shown_cells()), 0)
        browser.show_all()
        np.testing.assert_array_equal(actions.get_shown_cells(), all_cells)

        actions.isolate_elements([20])
        np.testing.assert_array_equal(actions.get_shown_cells(), np.flatnonzero(eids == 20))
        actions.isolate_elements([12345])  # nothing to show -> nothing changes
        np.testing.assert_array_equal(actions.get_shown_cells(), np.flatnonzero(eids == 20))
        actions.show_all_elements()

        # groups
        group = actions.create_group_from_elements(np.array([11, 10, 12345]))
        self.assertEqual(group.name, 'Picked 1')
        np.testing.assert_array_equal(np.sort(group.element_ids), [10, 11])
        np.testing.assert_array_equal(np.sort(group.node_ids), [1, 2, 3, 4, 5, 6])
        group = actions.create_group_from_elements([20], name=' wing  skin ')
        self.assertEqual(group.name, 'wing skin')
        self.assertIn('wing skin', gui.groups)
        self.assertIsNone(actions.create_group_from_elements([12345]))

        # the dock
        browser.show_menu()
        dock = browser.dock
        index = dock.category_pulldown.findText('Element Type')
        dock.category_pulldown.setCurrentIndex(index)
        tree = dock.tree
        nrows = tree.topLevelItemCount()
        self.assertEqual(nrows, len(categories['Element Type']))
        rows = {tree.topLevelItem(i).data(0, Qt.UserRole): tree.topLevelItem(i) for i in range(nrows)}
        self.assertEqual(rows['CQUAD4'].text(1), '2')
        self.assertEqual(rows['CQUAD4'].checkState(0), Qt.Checked)
        rows['CQUAD4'].setCheckState(0, Qt.Unchecked)  # itemChanged -> hide
        np.testing.assert_array_equal(actions.get_shown_cells(), np.setdiff1d(all_cells, quads))
        actions.show_elements([10])  # refreshes the dock
        self.assertEqual(rows['CQUAD4'].checkState(0), Qt.PartiallyChecked)

        dock.filter_edit.setText('quad')
        self.assertFalse(rows['CQUAD4'].isHidden())
        self.assertTrue(rows['CTRIA3'].isHidden())
        dock.filter_edit.setText('')
        rows['CTRIA3'].setSelected(True)
        dock.on_isolate_selected()
        np.testing.assert_array_equal(actions.get_shown_cells(), np.flatnonzero(eids == 20))
        dock.on_show_all()
        self.assertEqual(rows['CQUAD4'].checkState(0), Qt.Checked)

        # checking a highlighted row's box applies to every highlighted row
        tree.clearSelection()
        rows['CQUAD4'].setSelected(True)
        rows['CTRIA3'].setSelected(True)
        rows['CQUAD4'].setCheckState(0, Qt.Unchecked)
        self.assertEqual(rows['CTRIA3'].checkState(0), Qt.Unchecked)
        shown = actions.get_shown_cells()
        self.assertEqual(len(np.intersect1d(shown, quads)), 0)
        self.assertFalse(np.isin(np.flatnonzero(eids == 20), shown).any())
        rows['CTRIA3'].setCheckState(0, Qt.Checked)
        self.assertEqual(rows['CQUAD4'].checkState(0), Qt.Checked)
        # an unhighlighted row only changes itself
        tree.clearSelection()
        rows['CQUAD4'].setCheckState(0, Qt.Unchecked)
        self.assertEqual(rows['CTRIA3'].checkState(0), Qt.Checked)
        dock.on_show_all()

        # area pick
        gui.mouse_actions.on_area_pick_callback([10, 11], [1, 2], 'main')
        np.testing.assert_array_equal(actions.last_picked_element_ids, [10, 11])

        # a new model clears the old categories
        gui.model_browser_obj.clear()
        self.assertEqual(browser.categories, {})
        self.assertEqual(dock.category_pulldown.count(), 0)
        self.assertEqual(tree.topLevelItemCount(), 0)

    def test_model_browser_highlight(self):
        """
        Tests the Model Browser highlight (exact)

         - centroidal fringe: the highlighted cells keep their values, the
           others are NaN; the highlight actor is added
         - clear: the original fringe is active again and the temp array and
           actor are removed
         - nodal fringe: the nodes of the highlighted cells keep their values
         - hidden elements aren't highlighted; nothing shown -> nothing happens
         - the dock Highlight/Clear Highlight buttons
        """
        with tempfile.TemporaryDirectory() as dirname:
            gui = _load_include_model(dirname)
        browser = gui.model_browser_obj
        grid = gui.grid
        eids = np.asarray(gui.element_ids)
        quads = np.flatnonzero(np.isin(eids, [10, 11]))

        # centroidal
        gui.cycle_results(find_case(gui, 'ElementID'))
        cell_data = grid.GetCellData()
        original_name = cell_data.GetScalars().GetName()
        original = vtk_to_numpy(cell_data.GetScalars()).copy()
        icells = browser.highlight_items('Element Type', ['CQUAD4'])
        np.testing.assert_array_equal(icells, quads)
        self.assertEqual(cell_data.GetScalars().GetName(), HIGHLIGHT_ARRAY_NAME)
        values = vtk_to_numpy(cell_data.GetScalars())
        np.testing.assert_array_equal(values[quads], original[quads])
        self.assertTrue(np.isnan(np.delete(values, quads)).all())
        self.assertEqual(len(gui.mark_actions.highlights[HIGHLIGHT_NAME]), 1)

        browser.clear_highlight()
        self.assertEqual(cell_data.GetScalars().GetName(), original_name)
        np.testing.assert_array_equal(vtk_to_numpy(cell_data.GetScalars()), original)
        self.assertIsNone(cell_data.GetArray(HIGHLIGHT_ARRAY_NAME))
        self.assertNotIn(HIGHLIGHT_NAME, gui.mark_actions.highlights)

        # nodal
        gui.cycle_results(find_case(gui, 'NodeID'))
        point_data = grid.GetPointData()
        original = vtk_to_numpy(point_data.GetScalars()).copy()
        browser.highlight_items('Element Type', ['CTRIA3'])
        itria = np.flatnonzero(eids == 20)
        inodes = np.flatnonzero(np.isin(gui.node_ids, [1, 3, 4]))
        values = vtk_to_numpy(point_data.GetScalars())
        np.testing.assert_array_equal(values[inodes], original[inodes])
        self.assertTrue(np.isnan(np.delete(values, inodes)).all())
        browser.clear_highlight()
        np.testing.assert_array_equal(vtk_to_numpy(point_data.GetScalars()), original)

        # hidden elements aren't highlighted
        gui.visibility_actions.hide_elements([20])
        icells = browser.highlight_items('Element Type', ['CTRIA3'])
        self.assertEqual(len(icells), 0)
        self.assertNotIn(HIGHLIGHT_NAME, gui.mark_actions.highlights)
        np.testing.assert_array_equal(vtk_to_numpy(point_data.GetScalars()), original)
        gui.visibility_actions.show_all_elements()

        # the dock
        browser.show_menu()
        dock = browser.dock
        dock.category_pulldown.setCurrentIndex(dock.category_pulldown.findText('Element Type'))
        tree = dock.tree
        for irow in range(tree.topLevelItemCount()):
            item = tree.topLevelItem(irow)
            item.setSelected(item.data(0, Qt.UserRole) == 'CTRIA3')
        dock.on_highlight_selected()
        self.assertEqual(point_data.GetScalars().GetName(), HIGHLIGHT_ARRAY_NAME)
        self.assertIn(HIGHLIGHT_NAME, gui.mark_actions.highlights)
        dock.on_clear_highlight()
        self.assertNotIn(HIGHLIGHT_NAME, gui.mark_actions.highlights)
        tree.clearSelection()
        dock.on_highlight_selected()  # nothing selected -> error, no highlight
        self.assertNotIn(HIGHLIGHT_NAME, gui.mark_actions.highlights)

    def test_check_tree_click(self):
        """
        Tests a mouse click on CheckTreeWidget (exact):
         - clicking the check box of a highlighted row toggles it while every
           highlighted row is still selected (itemChanged sees them all), and
           they stay highlighted after the release
         - clicking the text is a normal click (selects only that row)
        """
        create_headless_gui(100, 100, default_settings=True)  # the QApplication
        tree = CheckTreeWidget()
        tree.setColumnCount(2)
        tree.setSelectionMode(QAbstractItemView.ExtendedSelection)
        items = []
        for name in ['a', 'b', 'c']:
            item = QTreeWidgetItem([name, '1'])
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
            item.setCheckState(0, Qt.Checked)
            tree.addTopLevelItem(item)
            items.append(item)
        changed = []
        tree.itemChanged.connect(
            lambda item, unused_col: changed.append(
                (item.text(0), sorted(i.text(0) for i in tree.selectedItems()))))
        tree.show()
        QTest.qWaitForWindowExposed(tree)
        items[0].setSelected(True)
        items[1].setSelected(True)
        rect = tree.visualItemRect(items[0])
        check_pos = QPoint(rect.left() + 8, rect.center().y())
        self.assertTrue(tree.is_on_check_box(items[0], check_pos))
        QTest.mouseClick(tree.viewport(), Qt.LeftButton, Qt.NoModifier, check_pos)
        self.assertEqual(items[0].checkState(0), Qt.Unchecked)
        self.assertEqual(changed, [('a', ['a', 'b'])])
        self.assertEqual(sorted(i.text(0) for i in tree.selectedItems()), ['a', 'b'])

        text_pos = QPoint(rect.left() + 60, rect.center().y())
        self.assertFalse(tree.is_on_check_box(items[0], text_pos))
        QTest.mouseClick(tree.viewport(), Qt.LeftButton, Qt.NoModifier, text_pos)
        self.assertEqual([i.text(0) for i in tree.selectedItems()], ['a'])
        tree.close()

    def test_goto_id(self):
        """
        Tests Go To ID (exact focal points)

         - a node: the focal point is the node
         - elements: the focal point is the mean of their nodes, and a
           hidden element is shown
         - missing ids are skipped; all missing -> nothing found
         - the dialog: bad syntax is an error; Clear removes the highlight
        """
        with tempfile.TemporaryDirectory() as dirname:
            gui = _load_include_model(dirname)
        actions = gui.visibility_actions
        camera = gui.rend.GetActiveCamera()
        xyz = vtk_to_numpy(gui.grid.GetPoints().GetData())

        found = actions.goto_ids([3, 999], kind='node')
        np.testing.assert_array_equal(found, [3])
        inode = np.flatnonzero(gui.node_ids == 3)[0]
        np.testing.assert_allclose(camera.GetFocalPoint(), xyz[inode])

        actions.hide_elements([20])
        found = actions.goto_ids([20], kind='element')
        np.testing.assert_array_equal(found, [20])
        self.assertIn(np.flatnonzero(gui.element_ids == 20)[0], actions.get_shown_cells())
        inodes = np.flatnonzero(np.isin(gui.node_ids, [1, 3, 4]))
        np.testing.assert_allclose(camera.GetFocalPoint(), xyz[inodes].mean(axis=0))

        self.assertEqual(len(actions.goto_ids([999], kind='element')), 0)

        window = GoToIdWindow(gui)
        window.kind_pulldown.setCurrentText('Element')
        window.ids_edit.setText('10 THRU 11')
        self.assertTrue(window.on_go())
        window.ids_edit.setText('cat')
        self.assertFalse(window.on_go())
        window.ids_edit.setText('10')
        self.assertTrue(window.on_go())
        window.on_clear()
        self.assertEqual(gui.mark_actions.clear_highlight(GOTO_HIGHLIGHT_NAME), [])
        window.close()

    def test_patran_and_femap_comments_nastran_and_nastranv(self):
        """
        Tests that both Nastran and NastranV loaders create matching property/material
        groups and Model Browser categories from Femap and Patran comments.
        """
        deck = """SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
CQUAD4,10,1,1,2,3,4
CTRIA3,20,2,1,2,3
CTRIA3,30,3,2,3,4
$ Femap Property 1 : femap_skin
PSHELL,1,1,0.1
$ Elements and Element Properties for region : patran_plate
PSHELL,2,2,0.2
$HMNAME PROP                   3"opti_panel" 4
$HWCOLOR PROP                  3      40
PSHELL,3,3,0.3
$ Femap Material 1 : Al_7075
MAT1,1,1.e7,,0.3
$ Referenced Material Records
$ Material Record : Aluminum_Patran
$ Description of Material : Date: 29-Nov-17
MAT1,2,1.e7,,0.33
$HMNAME MAT                    3"Al Alloy (Elastic)" "MAT1"
$HWCOLOR MAT                   3      11
MAT1,3,1.e7,,0.31
ENDDATA
"""
        expected_props = [
            'PID 1 PSHELL: femap_skin',
            'PID 2 PSHELL: patran_plate',
            'PID 3 PSHELL: opti_panel',
        ]
        expected_mats = [
            'MID 1 MAT1: Al_7075',
            'MID 2 MAT1: Aluminum_Patran',
            'MID 3 MAT1: Al Alloy (Elastic)',
        ]
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'femap_patran_gui.bdf')
            with open(bdf_filename, 'w') as bdf_file:
                bdf_file.write(deck)
            for fmt in ('nastran', 'nastranv'):
                gui = create_headless_gui(400, 300, default_settings=True)
                load_model(gui, bdf_filename, input_format=fmt)
                for name in expected_props + expected_mats:
                    self.assertIn(name, gui.groups, (fmt, name, list(gui.groups)))
                categories = gui.model_browser_obj.categories
                self.assertEqual(list(categories['Property']), expected_props, fmt)
                self.assertEqual(list(categories['Material']), expected_mats, fmt)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
