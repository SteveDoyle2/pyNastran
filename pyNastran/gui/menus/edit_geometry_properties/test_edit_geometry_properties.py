"""tests the grouped Edit Geometry Properties menu (requires qtpy)"""
import unittest

from qtpy.QtCore import Qt

from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui.gui_objects.alt_geometry_storage import AltGeometry
from pyNastran.gui.menus.edit_geometry_properties.manage_actors import EditGeometryProperties
from pyNastran.gui.menus.edit_geometry_properties.group_names import group_geometry_names


RULES = [('Splines', r'(?i)^(spline\d*_\d+_|all_spline_points$)')]
SPLINE_NAMES = ['all_spline_points', 'spline1_110000_boxes',
                'spline1_110000_structure_points']


def _make_data() -> dict:
    """a main mesh + 3 hidden spline actors with distinct point sizes"""
    data = {'main': AltGeometry(None, 'main', color=(1., 0., 0.), representation='main')}
    for i, name in enumerate(SPLINE_NAMES):
        data[name] = AltGeometry(None, name, color=(0., 0., 1.), point_size=3 + i,
                                 representation='point', is_visible=False)
    data['font_size'] = 8
    return data


class TestEditGeometryProperties(UsesQApplication):
    def test_group_child_precedence(self):
        """
        Splines group (3 hidden children) in the Edit Geometry Properties menu

        Tests (exact; booleans/ints only):
         - the spline actors are grouped under 'Splines'
         - hiding the group hides every child
         - showing one child shows only that child (the group doesn't override it)
         - reselecting the group: Show is partially checked (mixed) and the
           widgets are seeded from the shown child, not the first hidden one
         - clicking the mixed Show box shows every child
        """
        data = _make_data()
        groups = dict(group_geometry_names(data, rules=RULES))
        self.assertEqual(groups['Splines'], SPLINE_NAMES)

        win = EditGeometryProperties(data, None, is_gui=False, win_parent=None,
                                     group_rules=RULES)
        show = win.checkbox_show

        # hide the group
        win.update_active_names(SPLINE_NAMES, is_group=True)
        self.assertTrue(win.is_group_mode)
        self.assertEqual(show.checkState(), Qt.Unchecked)
        show.click()  # unchecked -> checked
        self.assertTrue(all(data[name].is_visible for name in SPLINE_NAMES))
        show.click()
        self.assertFalse(any(data[name].is_visible for name in SPLINE_NAMES))

        # show one child; the group's state must not win
        child = 'spline1_110000_structure_points'
        win.table.select_name(child)
        self.assertEqual(win.active_names, [child])
        self.assertFalse(win.is_group_mode)
        self.assertEqual(show.checkState(), Qt.Unchecked)
        show.click()
        self.assertEqual([data[name].is_visible for name in SPLINE_NAMES],
                         [False, False, True])

        # reselect the group: mixed, seeded from the shown child
        win.update_active_names(SPLINE_NAMES, is_group=True)
        self.assertEqual(show.checkState(), Qt.PartiallyChecked)
        self.assertEqual(win.active_key, child)
        self.assertEqual(win.point_size_edit.value(), data[child].point_size)
        self.assertEqual([data[name].is_visible for name in SPLINE_NAMES],
                         [False, False, True])

        # clicking a mixed box shows everything and drops the mixed state
        show.click()
        self.assertEqual(show.checkState(), Qt.Checked)
        self.assertFalse(show.isTristate())
        self.assertTrue(all(data[name].is_visible for name in SPLINE_NAMES))
        win.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
