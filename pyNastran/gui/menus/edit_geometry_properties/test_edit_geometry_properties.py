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

    def test_merged_rows_and_point_scale(self):
        """
        merged spline rows + the Scale/Value widgets

        Tests (exact; strings/booleans only):
         - a spline's boxes + structure points are one row ('spline1_1');
           'all_spline_points' + 'all_spline_boxes' are one row ('all_splines')
         - the Splines group counts rows (2), not actors (4)
         - selecting either actor selects the merged row -> both actors
         - Scale/Value only show for an actor with a point_value ('conm2')
         - picking a scale writes point_scale; 'points' writes ''
         - Point Size stays visible while scaled (representation='surface')
        """
        data = {'main': AltGeometry(None, 'main', color=(1., 0., 0.), representation='main')}
        for name, merge_name in [('all_spline_points', 'all_splines'),
                                 ('all_spline_boxes', 'all_splines'),
                                 ('spline1_1_structure_points', 'spline1_1'),
                                 ('spline1_1_boxes', 'spline1_1')]:
            data[name] = AltGeometry(None, name, color=(0., 0., 1.), representation='point',
                                     is_visible=False, merge_name=merge_name)
        data['conm2'] = AltGeometry(None, 'conm2', color=(1., 0.5, 0.), representation='point',
                                    point_value='mass')
        data['font_size'] = 8
        rules = [('Splines', r'(?i)^(spline\d*_\d+_|all_spline_(points|boxes)$)')]
        win = EditGeometryProperties(data, None, is_gui=False, win_parent=None,
                                     group_rules=rules)

        model = win.table.model()
        labels = []
        for irow in range(model.rowCount()):
            item = model.item(irow)
            labels.append(item.text())
            if item.text().startswith('Splines'):
                children = [item.child(i).text() for i in range(item.rowCount())]
        self.assertEqual(labels, ['main', 'Splines  (2)', 'conm2'])
        self.assertEqual(children, ['all_splines', 'spline1_1'])

        win.table.select_name('spline1_1_boxes')
        self.assertEqual(sorted(win.active_names),
                         ['spline1_1_boxes', 'spline1_1_structure_points'])
        self.assertTrue(win.is_group_mode)
        self.assertTrue(win.point_scale_edit.isHidden())

        win.table.select_name('conm2')
        self.assertFalse(win.point_scale_edit.isHidden())
        self.assertEqual(win.point_value_edit.text(), 'mass')
        self.assertEqual(win.point_scale_edit.currentText(), 'points')
        win.point_scale_edit.setCurrentText('cbrt')
        win.on_point_scale()
        self.assertEqual(data['conm2'].point_scale, 'cbrt')
        # scaled spheres are 'surface', but the point size still sizes them
        data['conm2'].representation = 'surface'
        win.table.select_name('main')
        win.table.select_name('conm2')
        self.assertFalse(win.point_size_edit.isHidden())
        self.assertTrue(win.point_size_edit.isEnabled())
        win.point_scale_edit.setCurrentText('points')
        win.on_point_scale()
        self.assertEqual(data['conm2'].point_scale, '')
        win.close()

    def test_merged_point_size_and_colors(self):
        """
        merged rows: spline boxes + points; bar y + z

        Tests (exact; ints/strings/booleans only):
         - spline row (boxes first, 'toggle'): Point Size is shown, seeded
           from the points (5), not mixed; editing it only sizes the points
         - bar row ('CBAR_y' + 'CBAR_z'): one color button per actor ('y',
           'z'); the single Color button is hidden; line width, opacity and
           bar scale apply to both; colors stay distinct
         - selecting a non-merged row restores the single Color button
        """
        green, blue = (0, 255, 0), (0, 0, 255)
        data = {'main': AltGeometry(None, 'main', color=(1., 0., 0.), representation='main')}
        data['spline1_1_boxes'] = AltGeometry(
            None, 'spline1_1_boxes', color=blue, line_width=4,
            representation='toggle', is_visible=False, merge_name='spline1_1')
        data['spline1_1_structure_points'] = AltGeometry(
            None, 'spline1_1_structure_points', color=blue, point_size=5,
            representation='point', is_visible=False, merge_name='spline1_1')
        for name, color in [('CBAR_y', green), ('CBAR_z', blue)]:
            data[name] = AltGeometry(None, name, color=color, line_width=5,
                                     representation='bar', bar_scale=0.15,
                                     is_visible=False, merge_name='CBAR')
        data['font_size'] = 8
        rules = [('Splines', r'(?i)^spline\d*_\d+_'), ('Bar Axes', r'^[A-Z][A-Z0-9_]*_[yz]$')]
        win = EditGeometryProperties(data, None, is_gui=False, win_parent=None,
                                     group_rules=rules)

        # spline: point size
        win.table.select_name('spline1_1_boxes')
        self.assertFalse(win.point_size_edit.isHidden())
        self.assertTrue(win.point_size_edit.isEnabled())
        self.assertEqual(win.point_size_edit.value(), 5)
        self.assertEqual(win.point_size.text(), 'Point Size:')
        boxes_size = data['spline1_1_boxes'].point_size
        win.point_size_edit.setValue(8)
        self.assertEqual(data['spline1_1_structure_points'].point_size, 8)
        self.assertEqual(data['spline1_1_boxes'].point_size, boxes_size)

        # bar y/z: per-actor colors, shared everything else
        win.table.select_name('CBAR_z')
        self.assertEqual(sorted(win.active_names), ['CBAR_y', 'CBAR_z'])
        self.assertTrue(win.color_edit.isHidden())
        self.assertFalse(win.merged_colors.isHidden())
        self.assertEqual([button.text() for button in win.merged_color_edits.values()],
                         ['y', 'z'])
        self.assertEqual(win.color.text(), 'Color:')
        win.line_width_edit.setValue(7)
        win.opacity_edit.setValue(0.5)
        win.bar_scale_edit.setValue(0.3)
        for name in ['CBAR_y', 'CBAR_z']:
            self.assertEqual(data[name].line_width, 7)
            self.assertEqual(data[name].opacity, 0.5)
            self.assertEqual(data[name].bar_scale, 0.3)
        self.assertEqual(data['CBAR_y'].color, green)
        self.assertEqual(data['CBAR_z'].color, blue)

        # back to a plain row
        win.table.select_name('main')
        self.assertFalse(win.color_edit.isHidden())
        self.assertTrue(win.merged_colors.isHidden())
        win.close()

    def test_batch_hide_many_actors_renders_once(self):
        """hiding 1000 mixed-type actors at once batches into a single Render and log call"""
        from copy import deepcopy
        from types import SimpleNamespace
        from pyNastran.gui.vtk_rendering_core import vtkActor, vtkAxesActor
        from pyNastran.gui.gui_objects.coord_properties import CoordProperties
        from pyNastran.gui.menus.edit_geometry_properties.edit_geometry_properties_object import (
            EditGeometryPropertiesObject,
        )

        rules = [
            ('Coords', r'^(Global XYZ|Coord \d+)$'),
            ('Splines', r'(?i)^(spline\d*_\d+_)'),
            ('Bar Axes', r'^[A-Z][A-Z0-9_]*_[yz]$'),
        ]
        geom_props = {
            'main': AltGeometry(None, 'main', color=(1., 0., 0.), representation='main'),
        }
        main_actor = vtkActor()
        main_actor.SetVisibility(True)
        geom_actors = {'main': main_actor}

        # 250 CoordProperties (vtkAxesActor)
        for i in range(250):
            name = f'Coord {i + 1}'
            geom_props[name] = CoordProperties(name, 'xyz', True, 1.0)
            axes = vtkAxesActor()
            axes.SetVisibility(True)
            geom_actors[name] = axes

        # 150 merged spline pairs (300 actors: toggle + point)
        for i in range(150):
            bname = f'spline1_{i}_boxes'
            pname = f'spline1_{i}_structure_points'
            mname = f'spline1_{i}'
            geom_props[bname] = AltGeometry(
                None, bname, color=(0., 0., 1.), line_width=2, representation='toggle',
                is_visible=True, merge_name=mname)
            geom_props[pname] = AltGeometry(
                None, pname, color=(0., 0., 1.), point_size=4, representation='point',
                is_visible=True, merge_name=mname)
            for n in (bname, pname):
                actor = vtkActor()
                actor.SetVisibility(True)
                geom_actors[n] = actor

        # 100 merged bar axis pairs (200 actors: bar _y and _z)
        for i in range(100):
            yname = f'BAR{i}_y'
            zname = f'BAR{i}_z'
            mname = f'BAR{i}'
            geom_props[yname] = AltGeometry(
                None, yname, color=(0., 1., 0.), line_width=3, bar_scale=0.15,
                representation='bar', is_visible=True, merge_name=mname)
            geom_props[zname] = AltGeometry(
                None, zname, color=(0., 0., 1.), line_width=3, bar_scale=0.15,
                representation='bar', is_visible=True, merge_name=mname)
            for n in (yname, zname):
                actor = vtkActor()
                actor.SetVisibility(True)
                geom_actors[n] = actor

        # 250 mixed AltGeometry actors (wire, point, surface, wire+point, wire+surf, point_value, label_actors)
        reps = ['wire', 'point', 'surface', 'wire+point', 'wire+surf']
        for i in range(250):
            name = f'misc_{i}'
            kwargs = {'point_value': 'mass'} if i % 10 == 0 else {}
            prop = AltGeometry(
                None, name, color=(0.5, 0.2, 0.8), line_width=2, point_size=3,
                opacity=0.8, representation=reps[i % len(reps)], is_visible=True, **kwargs)
            if i % 20 == 0:
                lbl = vtkActor()
                lbl.SetVisibility(True)
                prop.label_actors = [lbl]
            geom_props[name] = prop
            actor = vtkActor()
            actor.SetVisibility(True)
            geom_actors[name] = actor

        render_calls = []
        log_calls = []
        fake_gui = SimpleNamespace(
            geometry_properties=geom_props,
            geometry_actors=geom_actors,
            vtk_interactor=SimpleNamespace(Render=lambda: render_calls.append(1)),
            log_command=lambda msg: log_calls.append(msg),
        )
        gui_obj = EditGeometryPropertiesObject(fake_gui)

        data = {k: deepcopy(v) for k, v in geom_props.items()}
        data['font_size'] = 8
        win = EditGeometryProperties(
            data, gui_obj, is_gui=True, win_parent=None, group_rules=rules)

        win.table.selectAll()
        names = win.active_names
        self.assertEqual(len(names), 1001)

        win.checkbox_show.click()  # hide all 1001 actors at once
        self.assertEqual(len(render_calls), 1)
        self.assertEqual(len(log_calls), 1)
        self.assertFalse(any(bool(geom_actors[n].GetVisibility()) for n in names))
        self.assertFalse(any(geom_props[n].is_visible for n in names))

        win.checkbox_show.click()  # show all 1001 actors at once
        self.assertEqual(len(render_calls), 2)
        self.assertEqual(len(log_calls), 2)
        self.assertTrue(all(bool(geom_actors[n].GetVisibility()) for n in names))
        self.assertTrue(all(geom_props[n].is_visible for n in names))
        win.close()



if __name__ == '__main__':  # pragma: no cover
    unittest.main()
