"""
Tests for enhanced element groups:
 - group_utils selectors (material_ids, element_types, set_ids, bbox, clip)
 - group_utils boolean ops (union, intersect, subtract, invert) & cycle detection
 - validate_group_spec static validation
 - headless_cases.get_id_groups (multi-layer material & element_type)
 - GroupActions enhanced methods
 - GroupsModify widget Select By criteria, boolean buttons, and VTK node fallback
"""
from __future__ import annotations
import os
import tempfile
import unittest

import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.headless_cases import (
    get_id_groups,
    get_material_element_ids,
    get_element_type_element_ids,
    get_set_element_ids,
    get_spatial_element_ids,
    resolve_group_spec,
)
from pyNastran.gui.utils.group_utils import (
    GROUP_KEYS,
    validate_group_spec,
    resolve_group_specs,
)
from pyNastran.gui.menus.groups_modify.groups_modify import GroupsModify


def _build_test_bdf(bdf_filename: str) -> None:
    """
    Creates a 5-element BDF with multiple properties, multi-layer materials,
    multiple element types, known centroids, and SET1/SET3 cards:

      eid 101: CQUAD4, PID 10 (PSHELL MID1=1, MID2=2), nodes [1, 2, 5, 4], centroid (0.5, 0.5, 0.0)
      eid 102: CQUAD4, PID 10 (PSHELL MID1=1, MID2=2), nodes [2, 3, 6, 5], centroid (1.5, 0.5, 0.0)
      eid 103: CQUAD4, PID 20 (PCOMP  MID=2, 3),       nodes [4, 5, 8, 7], centroid (0.5, 1.5, 0.0)
      eid 104: CTRIA3, PID 20 (PCOMP  MID=2, 3),       nodes [5, 6, 8],    centroid (4/3, 4/3, 0.0)
      eid 105: CROD,   PID 30 (PROD   MID=1),          nodes [3, 9],       centroid (2.0, 0.0, 1.0)
    """
    model = BDF(debug=None)
    coords = {
        1: [0., 0., 0.],
        2: [1., 0., 0.],
        3: [2., 0., 0.],
        4: [0., 1., 0.],
        5: [1., 1., 0.],
        6: [2., 1., 0.],
        7: [0., 2., 0.],
        8: [1., 2., 0.],
        9: [2., 0., 2.],
    }
    for nid, xyz in coords.items():
        model.add_grid(nid, xyz)

    model.add_mat1(1, 1.0e7, None, 0.3)
    model.add_mat1(2, 2.0e7, None, 0.3)
    model.add_mat1(3, 3.0e7, None, 0.3)

    model.add_pshell(10, mid1=1, t=0.1, mid2=2)
    model.add_pcomp(20, mids=[2, 3], thicknesses=[0.05, 0.05], thetas=[0.0, 90.0])
    model.add_prod(30, mid=1, A=1.0)

    model.add_cquad4(101, 10, [1, 2, 5, 4])
    model.add_cquad4(102, 10, [2, 3, 6, 5])
    model.add_cquad4(103, 20, [4, 5, 8, 7])
    model.add_ctria3(104, 20, [5, 6, 8])
    model.add_crod(105, 30, [3, 9])

    # BDF sets
    model.add_set3(10, 'ELEM', [101, 104])
    model.add_set3(20, 'PROP', [20])
    model.add_set3(30, 'GRID', [1, 2, 4, 5])
    model.add_set1(40, [1, 2, 4, 5])       # node IDs
    model.add_set1(50, [102, 105])         # element IDs

    model.write_bdf(bdf_filename)


class TestGroupsEnhanced(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._tmpdir = tempfile.TemporaryDirectory()
        cls.bdf_filename = os.path.join(cls._tmpdir.name, 'groups_test.bdf')
        _build_test_bdf(cls.bdf_filename)
        cls.gui = create_headless_gui(400, 300, default_settings=True)
        load_model(cls.gui, cls.bdf_filename)

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmpdir.cleanup()

    def test_material_ids_selector(self) -> None:
        # MID 1: PSHELL MID1 (101, 102) + PROD (105)
        np.testing.assert_array_equal(
            get_material_element_ids(self.gui, [1]), [101, 102, 105])
        # MID 2: PSHELL MID2 (101, 102) + PCOMP ply 1 (103, 104)
        np.testing.assert_array_equal(
            get_material_element_ids(self.gui, [2]), [101, 102, 103, 104])
        # MID 3: PCOMP ply 2 (103, 104) — tests multi-layer material detection
        np.testing.assert_array_equal(
            get_material_element_ids(self.gui, [3]), [103, 104])
        # Patran syntax string
        np.testing.assert_array_equal(
            get_material_element_ids(self.gui, '1,3'), [101, 102, 103, 104, 105])
        # Non-existent material -> empty
        np.testing.assert_array_equal(
            get_material_element_ids(self.gui, [999]), [])

    def test_element_types_selector(self) -> None:
        np.testing.assert_array_equal(
            get_element_type_element_ids(self.gui, 'cquad4'), [101, 102, 103])
        np.testing.assert_array_equal(
            get_element_type_element_ids(self.gui, ['CTRIA3', 'crod']), [104, 105])
        np.testing.assert_array_equal(
            get_element_type_element_ids(self.gui, 'CTRIA3, CROD'), [104, 105])
        np.testing.assert_array_equal(
            get_element_type_element_ids(self.gui, ['CHEXA']), [])

    def test_set_ids_selector(self) -> None:
        # SET3 ELEMENT
        np.testing.assert_array_equal(
            get_set_element_ids(self.gui, [10]), [101, 104])
        # SET3 PROP
        np.testing.assert_array_equal(
            get_set_element_ids(self.gui, [20]), [103, 104])
        # SET3 GRID (nodes 1,2,4,5)
        np.testing.assert_array_equal(
            get_set_element_ids(self.gui, [30], node_match='all'), [101])
        np.testing.assert_array_equal(
            get_set_element_ids(self.gui, [30], node_match='any'), [101, 102, 103, 104])
        # SET1 nodes
        np.testing.assert_array_equal(
            get_set_element_ids(self.gui, [40], node_match='all'), [101])
        np.testing.assert_array_equal(
            get_set_element_ids(self.gui, [40], node_match='any'), [101, 102, 103, 104])
        # SET1 elements
        np.testing.assert_array_equal(
            get_set_element_ids(self.gui, [50]), [102, 105])
        # Multiple set IDs via Patran syntax
        np.testing.assert_array_equal(
            get_set_element_ids(self.gui, '10 50'), [101, 102, 104, 105])
        # Missing set ID raises ValueError
        with self.assertRaises(ValueError):
            get_set_element_ids(self.gui, [9999])
        with self.assertRaises(ValueError):
            get_set_element_ids(self.gui, [30], node_match='invalid')

    def test_spatial_selector(self) -> None:
        # bbox with None open-ended bounds: x <= 1.0 -> 101 (0.5), 103 (0.5)
        np.testing.assert_array_equal(
            get_spatial_element_ids(self.gui, bbox=[None, 1.0, None, None, None, None]),
            [101, 103])
        # bbox in x and y: 0 <= x <= 2, 1 <= y <= 2, z <= 0.5 -> 103, 104
        np.testing.assert_array_equal(
            get_spatial_element_ids(self.gui, bbox=[0.0, 2.0, 1.0, 2.0, None, 0.5]),
            [103, 104])
        # clip single plane: z > 0.5 -> 105 (z=1.0)
        np.testing.assert_array_equal(
            get_spatial_element_ids(self.gui, clip=['z>0.5']), [105])
        # clip multiple planes: x > 1.0 and y > 1.0 -> 104 (4/3, 4/3, 0)
        np.testing.assert_array_equal(
            get_spatial_element_ids(self.gui, clip=['x>1.0', 'y>1.0']), [104])
        # invalid bbox
        with self.assertRaises(ValueError):
            get_spatial_element_ids(self.gui, bbox=[2.0, 1.0, None, None, None, None])
        with self.assertRaises(ValueError):
            get_spatial_element_ids(self.gui, bbox=[0.0, 1.0])

    def test_resolve_group_spec_and_booleans(self) -> None:
        # Backward compatible: element_ids + property_ids unions them
        eids = resolve_group_spec(self.gui, {'element_ids': [105], 'property_ids': [20]})
        np.testing.assert_array_equal(eids, [103, 104, 105])

        # Filter + spatial intersects: PID 10 where x > 1.0 -> [102]
        eids = resolve_group_spec(self.gui, {'property_ids': [10], 'clip': ['x>1.0']})
        np.testing.assert_array_equal(eids, [102])

        # Material + bbox intersects: MID 1 with z >= 0.5 -> [105]
        eids = resolve_group_spec(
            self.gui, {'material_ids': [1], 'bbox': [None, None, None, None, 0.5, None]})
        np.testing.assert_array_equal(eids, [105])

        # invert: True modifier -> all except PID 10
        eids = resolve_group_spec(self.gui, {'property_ids': [10], 'invert': True})
        np.testing.assert_array_equal(eids, [103, 104, 105])

        # resolve_group_specs with out-of-order references and all boolean ops
        specs = {
            'combined': {'union': ['shell_p10', 'rod']},
            'shell_p10': {'property_ids': [10]},
            'rod': {'element_types': ['CROD']},
            'mat2_quads': {'intersect': [{'material_ids': [2]}, {'element_types': ['CQUAD4']}]},
            'sub_list': {'subtract': ['mat2_quads', 'shell_p10']},
            'sub_dict': {'subtract': {'base': 'combined', 'remove': ['rod', {'element_ids': [101]}]}},
            'not_combined': {'invert': 'combined'},
            'alias': {'group': 'rod'},
        }
        resolved = resolve_group_specs(self.gui, specs)
        self.assertEqual(list(resolved.keys()), list(specs.keys()))
        np.testing.assert_array_equal(resolved['combined'], [101, 102, 105])
        np.testing.assert_array_equal(resolved['mat2_quads'], [101, 102, 103])
        np.testing.assert_array_equal(resolved['sub_list'], [103])
        np.testing.assert_array_equal(resolved['sub_dict'], [102])
        np.testing.assert_array_equal(resolved['not_combined'], [103, 104])
        np.testing.assert_array_equal(resolved['alias'], [105])

        # Cycle detection
        with self.assertRaises(ValueError):
            resolve_group_specs(self.gui, {
                'a': {'union': ['b']},
                'b': {'union': ['a']},
            })

    def test_validate_group_spec(self) -> None:
        self.assertEqual(
            GROUP_KEYS,
            ('element_ids', 'property_ids', 'material_ids', 'element_types',
             'set_ids', 'bbox', 'clip', 'group', 'union', 'intersect',
             'subtract', 'invert'))

        # Valid specs
        validate_group_spec({'property_ids': '10:20', 'clip': ['y>0']})
        validate_group_spec({'bbox': [0, 10, None, 5, -1, None]})
        validate_group_spec({'union': ['a', {'material_ids': [1]}]}, group_names={'a', 'b'})
        validate_group_spec({'subtract': {'base': 'a', 'remove': 'b'}}, group_names={'a', 'b'})
        validate_group_spec({'invert': 'a'}, group_names={'a'})
        validate_group_spec({'property_ids': [10], 'invert': True})

        # Invalid specs
        with self.assertRaises(ValueError):
            validate_group_spec({'unknown_key': [1]})
        with self.assertRaises(ValueError):
            validate_group_spec({})
        with self.assertRaises(ValueError):
            validate_group_spec({'invert': True})
        with self.assertRaises(ValueError):
            validate_group_spec({'bbox': [5, 1, None, None, None, None]})
        with self.assertRaises(ValueError):
            validate_group_spec({'clip': ['not_a_clip']})
        with self.assertRaises(ValueError):
            validate_group_spec({'element_ids': 'bad_patran'})
        with self.assertRaises(ValueError):
            validate_group_spec({'union': ['missing']}, group_names={'a'})
        with self.assertRaises(ValueError):
            validate_group_spec({'subtract': ['only_one']}, group_names={'only_one'})

    def test_get_id_groups_enhanced(self) -> None:
        pid_groups = get_id_groups(self.gui, 'property')
        np.testing.assert_array_equal(pid_groups['property 10'], [101, 102])
        np.testing.assert_array_equal(pid_groups['property 20'], [103, 104])
        np.testing.assert_array_equal(pid_groups['property 30'], [105])

        # Multi-layer materials: MID 1, MID 2 (PSHELL MID2 + PCOMP ply 1), MID 3 (PCOMP ply 2)
        mid_groups = get_id_groups(self.gui, 'material')
        np.testing.assert_array_equal(mid_groups['material 1'], [101, 102, 105])
        np.testing.assert_array_equal(mid_groups['material 2'], [101, 102, 103, 104])
        np.testing.assert_array_equal(mid_groups['material 3'], [103, 104])

        # Element types (enables explode={'by': 'element_type'})
        et_groups = get_id_groups(self.gui, 'element_type')
        np.testing.assert_array_equal(et_groups['CQUAD4'], [101, 102, 103])
        np.testing.assert_array_equal(et_groups['CTRIA3'], [104])
        np.testing.assert_array_equal(et_groups['CROD'], [105])

        with self.assertRaises(ValueError):
            get_id_groups(self.gui, 'invalid_by')

    def test_group_actions_enhanced(self) -> None:
        ga = self.gui.group_actions
        g_p10 = ga.create_group_from_spec('test_p10', {'property_ids': [10]})
        np.testing.assert_array_equal(g_p10.element_ids, [101, 102])
        np.testing.assert_array_equal(g_p10.node_ids, [1, 2, 3, 4, 5, 6])

        g_p20 = ga.create_group_from_spec('test_p20', {'property_ids': [20]})
        np.testing.assert_array_equal(g_p20.element_ids, [103, 104])

        g_union = ga.union_groups(['test_p10', 'test_p20'], 'test_union')
        np.testing.assert_array_equal(g_union.element_ids, [101, 102, 103, 104])

        g_m2 = ga.create_group_from_spec('test_m2', {'material_ids': [2]})
        g_quads = ga.create_group_from_spec('test_quads', {'element_types': ['CQUAD4']})
        g_inter = ga.intersect_groups(['test_m2', 'test_quads'], 'test_inter')
        np.testing.assert_array_equal(g_inter.element_ids, [101, 102, 103])

        g_sub = ga.subtract_groups('test_inter', 'test_p10', 'test_sub')
        np.testing.assert_array_equal(g_sub.element_ids, [103])

        g_inv = ga.invert_group('test_union', 'test_inv')
        np.testing.assert_array_equal(g_inv.element_ids, [105])
        np.testing.assert_array_equal(g_inv.node_ids, [3, 9])

    def test_groups_modify_widget(self) -> None:
        # Prepare dialog data with main + 2 editable groups
        ga = self.gui.group_actions
        g_a = ga.create_group_from_spec('grp_a', {'element_ids': [101, 102]})
        g_b = ga.create_group_from_spec('grp_b', {'element_ids': [102, 103]})
        data = {
            'font_size': 8,
            0: self.gui.groups['main'],
            1: g_a,
            2: g_b,
            'clicked_ok': False,
            'close': False,
        }

        # Ensure VTK fallback works even if gui.models has no 'main'
        orig_models = getattr(self.gui, 'models', None)
        try:
            self.gui.models = {}
            dlg = GroupsModify(data, win_parent=self.gui, group_active='grp_a')

            # 1. Select By: Material IDs -> Add MID 3 (103, 104)
            dlg.select_by_combo.setCurrentText('Material IDs')
            dlg.add_edit.setText('3')
            dlg.on_add()
            np.testing.assert_array_equal(dlg.eids, [101, 102, 103, 104])
            # Node IDs computed via VTK fallback (all nodes of 101..104 -> 1..8)
            np.testing.assert_array_equal(dlg.nids, [1, 2, 3, 4, 5, 6, 7, 8])

            # 2. Select By: Element Types -> Remove CTRIA3 (104)
            dlg.select_by_combo.setCurrentText('Element Types')
            dlg.remove_edit.setText('CTRIA3')
            dlg.on_remove()
            np.testing.assert_array_equal(dlg.eids, [101, 102, 103])

            # 3. Select By: Spatial Clip -> Remove x > 1.0 (102)
            dlg.select_by_combo.setCurrentText('Spatial Clip')
            dlg.remove_edit.setText('x>1.0')
            dlg.on_remove()
            np.testing.assert_array_equal(dlg.eids, [101, 103])

            # 4. Select By: Spatial BBox -> Add z >= 0.5 (105)
            dlg.select_by_combo.setCurrentText('Spatial BBox')
            dlg.add_edit.setText('None, None, None, None, 0.5, None')
            dlg.on_add()
            np.testing.assert_array_equal(dlg.eids, [101, 103, 105])

            # Restore gui.models so BDF sets can be queried from the BDF model
            if orig_models is not None:
                self.gui.models = orig_models

            # 5. Select By: BDF Set -> Remove SET3 10 (101, 104)
            dlg.select_by_combo.setCurrentText('BDF Set')
            dlg.remove_edit.setText('10')
            dlg.on_remove()
            np.testing.assert_array_equal(dlg.eids, [103, 105])

            # Now grp_a has [103, 105] and grp_b has [102, 103].
            # Test boolean buttons on selected rows (rows 1 and 2):
            dlg.table.clearSelection()
            dlg.table.item(1).setSelected(True)
            dlg.table.item(2).setSelected(True)
            dlg._update_display_enabled()
            self.assertTrue(dlg.union_button.isEnabled())
            self.assertTrue(dlg.intersect_button.isEnabled())
            self.assertTrue(dlg.subtract_button.isEnabled())
            self.assertFalse(dlg.invert_button.isEnabled())

            # Union
            name_u = dlg.on_union_groups()
            self.assertIsNotNone(name_u)
            np.testing.assert_array_equal(dlg.out_data[dlg.active_key].element_ids, [102, 103, 105])

            # Intersect (re-select rows 1 and 2)
            dlg.table.clearSelection()
            dlg.table.item(1).setSelected(True)
            dlg.table.item(2).setSelected(True)
            name_i = dlg.on_intersect_groups()
            self.assertIsNotNone(name_i)
            np.testing.assert_array_equal(dlg.out_data[dlg.active_key].element_ids, [103])

            # Subtract (row 1 minus row 2 -> [103, 105] - [102, 103] = [105])
            dlg.table.clearSelection()
            dlg.table.item(1).setSelected(True)
            dlg.table.item(2).setSelected(True)
            name_s = dlg.on_subtract_groups()
            self.assertIsNotNone(name_s)
            np.testing.assert_array_equal(dlg.out_data[dlg.active_key].element_ids, [105])

            # Invert (single selection on the subtract result [105] -> [101, 102, 103, 104])
            dlg.table.clearSelection()
            dlg.table.item(dlg.active_key).setSelected(True)
            dlg._update_display_enabled()
            self.assertTrue(dlg.invert_button.isEnabled())
            name_inv = dlg.on_invert_group()
            self.assertIsNotNone(name_inv)
            np.testing.assert_array_equal(
                dlg.out_data[dlg.active_key].element_ids, [101, 102, 103, 104])

            dlg.close()
        finally:
            if orig_models is not None:
                self.gui.models = orig_models


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
