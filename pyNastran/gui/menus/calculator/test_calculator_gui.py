"""tests the Calculator menu in a headless GUI"""
import unittest

import numpy as np
from qtpy.QtCore import Qt

import os

import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.calculator.calculator import CalculatorWindow
from pyNastran.gui.menus.calculator.calculator_object import CALCULATOR_FOLDER, _find_form_label
from pyNastran.gui.gui_objects.displacement_results import DisplacementResultsGui
from pyNastran.gui.gui_objects.force_results import ForceResultsGui
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import (
    PlateStrainStressResults as PlateStrainStressResultsGui)
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import (
    SolidStrainStressResults as SolidStrainStressResultsGui)
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import (
    CompositeStrainStressResults as CompositeStrainStressResultsGui)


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


PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')
MATCH = Qt.MatchRecursive | Qt.MatchExactly


def _find_icase(gui, label: str, class_name: str | type='GuiResult') -> int:
    """the first result case of a type with a sidebar label"""
    for icase, (obj, (i, resname)) in gui.result_cases.items():
        if isinstance(class_name, type):
            is_match = isinstance(obj, class_name)
        else:
            is_match = type(obj).__name__ == class_name
        if is_match and _find_form_label(gui.get_form(), icase) == label:
            return icase
    raise KeyError(label)


def _calculator_folder(gui) -> list:
    folders = [item for item in gui.get_form() if item[0] == CALCULATOR_FOLDER]
    assert len(folders) == 1, folders
    return folders[0][2]


class TestCalculatorGui(unittest.TestCase):
    def test_calculator_object(self):
        """
        Tests CalculatorObject on two plates (6 nodes, eids 1-2):
         - x*2 + nid is a nodal result (exact)
         - eid**2 + r<ElementID> is elemental (exact)
         - a constant goes to the default location
         - results go in one 'Calculator' folder; the new case is shown
         - user variables: create, use in other variables and the result,
           rename (keeps order), edit, delete (blocked while used)
         - nodal/elemental mixes, unknown names, bad variable names and
           circular edits raise ValueError and leave the variables unchanged
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _two_plates())
        calc = gui.calculator_obj

        icase = calc.calculate('x * 2 + nid', 'x2_nid')
        obj, (i, resname) = gui.result_cases[icase]
        self.assertEqual(obj.get_location(i, resname), 'node')
        np.testing.assert_array_equal(obj.get_fringe_result(i, resname),
                                      gui.xyz_cid0[:, 0] * 2 + gui.node_ids)
        self.assertEqual(gui.icase_fringe, icase)

        ieid = _find_icase(gui, 'ElementID')
        icase2 = calc.calculate(f'eid ** 2 + r{ieid}', 'eid2')
        obj, (i, resname) = gui.result_cases[icase2]
        self.assertEqual(obj.get_location(i, resname), 'centroid')
        np.testing.assert_array_equal(obj.get_fringe_result(i, resname), [2, 6])

        icase3 = calc.calculate('3.5', 'const', default_location='centroid')
        obj, (i, resname) = gui.result_cases[icase3]
        self.assertEqual(obj.get_location(i, resname), 'centroid')
        self.assertEqual([item[1] for item in _calculator_folder(gui)], [icase, icase2, icase3])

        # user variables
        calc.set_variable('k', '2')
        calc.set_variable('kx', 'k * x')
        icase4 = calc.calculate('a = kx + 1\na * k', 'kx_result')
        obj, (i, resname) = gui.result_cases[icase4]
        np.testing.assert_array_equal(obj.get_fringe_result(i, resname),
                                      (2 * gui.xyz_cid0[:, 0] + 1) * 2)

        # k is used by kx, so it can't be renamed (kx would break)
        with self.assertRaises(ValueError):
            calc.set_variable('scale', '3', old_name='k')
        calc.set_variable('kx', '3 * x', old_name='kx')
        calc.set_variable('scale', '3', old_name='k')
        self.assertEqual(list(calc.user_variables), ['scale', 'kx'])
        calc.set_variable('kx', 'scale * x', old_name='kx')
        value, location = calc.evaluate_variable('kx')
        np.testing.assert_array_equal(value, 3 * gui.xyz_cid0[:, 0])
        self.assertEqual(location, 'node')

        with self.assertRaises(ValueError):
            calc.delete_variable('scale')  # used by kx
        before = dict(calc.user_variables)
        for name, expression, old_name in [
                ('r1', '2', None),            # reserved
                ('kx', '2', None),            # duplicate
                ('scale', 'kx', 'scale'),     # circular
                ('bad', 'x + eid', None),     # node/centroid mix
                ('bad', 'missing', None)]:    # undefined
            with self.assertRaises(ValueError, msg=(name, expression)):
                calc.set_variable(name, expression, old_name=old_name)
        self.assertEqual(calc.user_variables, before)

        calc.delete_variable('kx')
        calc.delete_variable('scale')
        self.assertEqual(calc.user_variables, {})

        # aliases: name results so the math reads like math
        inid = _find_icase(gui, 'NodeID')
        self.assertEqual(calc.add_alias(inid), 'nodeid')  # from the sidebar label
        self.assertEqual(calc.add_alias(inid), 'nodeid')  # same case/settings -> reused
        self.assertEqual(calc.add_alias(ieid, 'elem'), 'elem')
        self.assertEqual(calc.get_case_aliases(), {inid: ['nodeid'], ieid: ['elem']})
        self.assertEqual(str(calc.aliases['elem']), f'r{ieid}')  # GuiResult: no settings
        icase5 = calc.calculate('nodeid * 2', 'nid2')
        obj, (i, resname) = gui.result_cases[icase5]
        np.testing.assert_array_equal(obj.get_fringe_result(i, resname), gui.node_ids * 2)
        with self.assertRaises(ValueError):
            calc.add_alias(10_000)
        with self.assertRaises(ValueError):
            calc.set_variable('elem', '2')  # an alias has the name
        with self.assertRaises(ValueError):
            calc.calculate('nodeid + elem', 'mixed')  # nodal + elemental
        calc.set_variable('elem2', 'elem * 2')
        with self.assertRaises(ValueError):
            calc.set_alias('elem3', ieid, old_name='elem')  # used by elem2
        calc.delete_variable('elem2')
        calc.delete_variable('nodeid')
        calc.delete_variable('elem')
        with self.assertRaises(ValueError):
            calc.calculate('x + eid', 'mixed')
        with self.assertRaises(ValueError):
            calc.calculate('x', '  ')

    def test_calculator_window(self):
        """
        Tests the (offscreen) CalculatorWindow drives the CalculatorObject:
         - the results tree has every sidebar case; double clicking one
           inserts r<icase> into the expression
         - double clicking a function inserts 'sqrt('
         - Save Variable creates a variable; selecting it loads it; Update
           renames it; Delete removes it; errors show in the status (red)
         - Preview doesn't add a result; Apply adds it to the Calculator
           folder and the tree (exact values)
         - closing the window tells the object
         - the Calculator is in the Tools menu (not View)
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _two_plates())
        calc = gui.calculator_obj
        calc.set_calculator_menu()
        win = calc._calculator_window
        self.assertIsInstance(win, CalculatorWindow)

        # tree -> an alias of the result (made on the first double click)
        ieid = _find_icase(gui, 'ElementID')
        items = win.results_tree.findItems(f'r{ieid}', MATCH, 1)
        self.assertEqual(len(items), 1)
        win.expression_edit.setPlainText('')
        win.on_result_double_clicked(items[0], 0)
        self.assertEqual(win.expression_edit.toPlainText(), 'elementid')
        self.assertEqual(calc.aliases['elementid'].icase, ieid)

        # function -> sqrt(
        for irow in range(win.functions_list.count()):
            item = win.functions_list.item(irow)
            if item.text().strip() == 'sqrt()':
                break
        win.expression_edit.setPlainText('')
        win.on_function_double_clicked(item)
        self.assertEqual(win.expression_edit.toPlainText(), 'sqrt(')

        # variables
        win.on_new_variable()
        win.variable_name_edit.setText('k')
        win.variable_expression_edit.setText('10')
        self.assertTrue(win.on_save_variable())
        self.assertEqual(calc.user_variables, {'k': '10'})
        self.assertEqual(win.variables_table.rowCount(), 2)  # + the elementid alias

        win.on_new_variable()
        win.variable_name_edit.setText('bad')
        win.variable_expression_edit.setText('x + eid')
        self.assertFalse(win.on_save_variable())
        self.assertIn('red', win.status_label.styleSheet())
        self.assertEqual(list(calc.user_variables), ['k'])

        win.variables_table.selectRow(1)  # row 0: the elementid alias
        self.assertEqual(win.variable_name_edit.text(), 'k')
        win.variable_name_edit.setText('k2')
        self.assertTrue(win.on_save_variable())
        self.assertEqual(calc.user_variables, {'k2': '10'})

        # preview / apply
        ncases = len(gui.result_cases)
        win.expression_edit.setPlainText(f'eid * k2 + r{ieid}')
        win.name_edit.setText('eid_k2')
        self.assertTrue(win.on_preview())
        self.assertEqual(len(gui.result_cases), ncases)
        self.assertTrue(win.on_apply())
        self.assertEqual(len(gui.result_cases), ncases + 1)
        icase = _calculator_folder(gui)[-1][1]
        obj, (i, resname) = gui.result_cases[icase]
        np.testing.assert_array_equal(obj.get_fringe_result(i, resname), [11, 22])
        self.assertEqual(len(win.results_tree.findItems(f'r{icase}', MATCH, 1)), 1)

        win.expression_edit.setPlainText('k2 +')
        self.assertFalse(win.on_apply())
        self.assertEqual(len(gui.result_cases), ncases + 1)

        win.variables_table.selectRow(1)  # k2 (row 0: the elementid alias)
        self.assertTrue(win.on_delete_variable())
        self.assertEqual(calc.user_variables, {})

        # alias the selected result; double clicking it inserts the alias
        items = win.results_tree.findItems(f'r{ieid}', MATCH, 1)
        win.results_tree.setCurrentItem(items[0])
        self.assertTrue(win.on_alias_result())
        self.assertEqual(list(calc.aliases), ['elementid'])
        self.assertEqual(items[0].text(2), 'elementid')
        self.assertEqual(win.variable_name_edit.text(), 'elementid')
        self.assertEqual(win.variable_expression_edit.text(), f'r{ieid}')
        win.variable_name_edit.setText('eid_res')
        self.assertTrue(win.on_save_variable())
        self.assertEqual(list(calc.aliases), ['eid_res'])
        self.assertEqual(calc.aliases['eid_res'].icase, ieid)
        items = win.results_tree.findItems(f'r{ieid}', MATCH, 1)
        self.assertEqual(items[0].text(2), 'eid_res')
        win.expression_edit.setPlainText('')
        win._insert_target = win.expression_edit
        win.on_result_double_clicked(items[0], 0)
        self.assertEqual(win.expression_edit.toPlainText(), 'eid_res')
        win.results_tree.clearSelection()
        self.assertFalse(win.on_alias_result())

        # double clicking an unaliased result creates/inserts an alias
        inid = _find_icase(gui, 'NodeID')
        items = win.results_tree.findItems(f'r{inid}', MATCH, 1)
        win.expression_edit.setPlainText('')
        win._insert_target = win.expression_edit
        win.on_result_double_clicked(items[0], 0)
        self.assertEqual(win.expression_edit.toPlainText(), 'nodeid')
        self.assertIn('nodeid', calc.aliases)

        # alias -> variable and back by editing the definition
        win._edit_variable_name = 'nodeid'
        win.update_variables()
        win.on_variable_selected()
        win.variable_expression_edit.setText('nid * 1')
        self.assertTrue(win.on_save_variable())
        self.assertEqual(calc.user_variables['nodeid'], 'nid * 1')
        self.assertNotIn('nodeid', calc.aliases)
        win.variable_expression_edit.setText(f'r{inid}')
        self.assertTrue(win.on_save_variable())
        self.assertIn('nodeid', calc.aliases)
        self.assertNotIn('nodeid', calc.user_variables)
        # a failed conversion changes nothing
        win.variable_expression_edit.setText('nid + eid')
        self.assertFalse(win.on_save_variable())
        self.assertIn('nodeid', calc.aliases)

        win.on_close()
        self.assertFalse(calc._calculator_window_shown)
        self.assertIsNone(calc._calculator_window)

        layout = gui.get_menu_layout()
        self.assertIn('calculator', layout['tools'])
        self.assertNotIn('calculator', layout['view'])

    def test_calculator_settings(self):
        """
        Tests aliases capture the sidebar settings on real plate stress
        (static_solid_shell_bar; von Mises, top/bottom layers):
         - the active settings are captured when an alias is made, so the
           same case can be used with Max and Min derivations; they differ
           and match reading the result with those settings (exact)
         - a nodal combine (Absolute Max) makes the alias nodal; Centroid
           makes it elemental; mixing them raises ValueError
         - the plate settings passed to a displacement are ignored (no
           derivation/combine; the plate layers aren't used as components)
         - r<icase> uses the default settings
         - reading aliases restores the shown result's settings
        """
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, bdf_filename, op2_filename)
        calc = gui.calculator_obj
        ivm = _find_icase(gui, 'von Mises', class_name=PlateStrainStressResultsGui)
        idisp = _find_icase(gui, 'Displacement T_XYZ', class_name=DisplacementResultsGui)

        def show(icase: int, **settings) -> None:
            gui._set_case(None, icase, sidebar_kwargs=dict(settings),
                          skip_click_check=True, explicit=False)

        def read(icase: int, **settings) -> np.ndarray:
            obj, (i, resname) = gui.result_cases[icase]
            obj.set_sidebar_args(i, resname, **settings)
            return np.array(obj.get_fringe_result(i, resname))

        centroid = {'min_max_method': 'Max', 'nodal_combine': 'Centroid', 'methods_keys': [0, 1]}
        show(ivm, **centroid)
        self.assertEqual(calc.get_active_settings(), centroid)
        self.assertEqual(calc.add_alias(ivm), 'von_mises')
        show(ivm, **dict(centroid, min_max_method='Min'))
        self.assertEqual(calc.add_alias(ivm), 'von_mises_min_centroid_methods_0_1')
        calc.set_alias('vm_min', ivm, old_name='von_mises_min_centroid_methods_0_1')
        self.assertEqual(str(calc.aliases['von_mises']), f'r{ivm} [Max, Centroid, methods=[0, 1]]')

        vm_max, loc = calc.evaluate_variable('von_mises')
        vm_min, loc2 = calc.evaluate_variable('vm_min')
        self.assertEqual((loc, loc2), ('centroid', 'centroid'))
        np.testing.assert_array_equal(vm_max, read(ivm, **centroid))
        np.testing.assert_array_equal(vm_min, read(ivm, **dict(centroid, min_max_method='Min')))
        iplate = np.isfinite(vm_max)  # NaN: non-plate elements
        self.assertEqual(iplate.sum(), 6)
        self.assertTrue(np.all(vm_max[iplate] >= vm_min[iplate]))
        self.assertTrue(np.any(vm_max[iplate] > vm_min[iplate]))
        icase = calc.calculate('von_mises - vm_min', 'vm_range', show=False)
        obj, (i, resname) = gui.result_cases[icase]
        np.testing.assert_array_equal(obj.get_fringe_result(i, resname)[iplate],
                                      (vm_max - vm_min)[iplate])

        # reading restores the shown result's settings (Min is shown)
        obj, (i, resname) = gui.result_cases[ivm]
        self.assertEqual(obj.min_max_method, 'Min')

        # nodal combine -> nodal; mixing nodal/elemental raises
        calc.set_alias('vm_node', ivm, settings=dict(centroid, nodal_combine='Absolute Max'))
        self.assertEqual(calc.evaluate_variable('vm_node')[1], 'node')
        with self.assertRaises(ValueError):
            calc.calculate('vm_node + von_mises', 'mixed')

        # the plate settings are ignored by a displacement; without explicit
        # settings, DisplacementResults2 exposes its native (nnode, 3) vector
        # and produces a DisplacementResults2 result
        show(ivm, **centroid)
        disp_name = calc.add_alias(idisp)
        self.assertEqual(calc.aliases[disp_name].settings, {})
        disp, loc = calc.evaluate_variable(disp_name)
        self.assertEqual(loc, 'node')
        self.assertEqual(disp.ndim, 2)
        self.assertEqual(disp.shape[1], 3)
        disp_fringe = read(idisp)
        np.testing.assert_allclose(np.linalg.norm(disp, axis=1), disp_fringe, rtol=1e-6)
        calc.set_alias('disp2', idisp, settings={'min_max_method': 'Max', 'nodal_combine': 'Centroid'})
        self.assertEqual(calc.aliases['disp2'].settings, {})
        icase = calc.calculate(f'disp2 + r{idisp}', 'disp_sum', show=False)
        obj, (i, resname) = gui.result_cases[icase]
        self.assertIsInstance(obj, DisplacementResultsGui)
        self.assertTrue(obj.deflects(i, resname))
        np.testing.assert_allclose(obj.get_fringe_result(i, resname), 2 * disp_fringe, rtol=1e-6)

        # r<icase> on PlateStrainStressResults2 preserves PlateStrainStressResults2
        # with default settings matching read(ivm)
        icase_vm = calc.calculate(f'r{ivm}', 'vm_copy', show=False)
        obj_vm, (i_vm, resname_vm) = gui.result_cases[icase_vm]
        self.assertIsInstance(obj_vm, PlateStrainStressResultsGui)
        np.testing.assert_allclose(obj_vm.get_fringe_result(i_vm, resname_vm), read(ivm), rtol=1e-6)

    def test_calculator_non_gui_results(self):
        """
        Tests combining like non-GuiResult objects and rejecting mismatched
        result types/shapes across:
         - DisplacementResults2 (deflection + vector preservation + chaining)
         - ForceResults2 (vector preservation + node-set/offset mismatch rejection)
         - PlateStrainStressResults2 (component combination + layer derivation + nodal combine)
         - SolidStrainStressResults2 (I1 = XX + YY + ZZ, centroidal & corner)
         - CompositeStrainStressResults2 (11 - 22, ply derivation)
         - SimpleTableResults & PlateForceTableResults (same-eids ok, diff-eids rejected)
         - LayeredTableResults, VectorGuiResult, DisplacementResults, ForceTableResults
        """
        from pyNastran.gui.gui_objects.gui_result import VectorGuiResult
        from pyNastran.gui.gui_objects.displacements import (
            DisplacementResults, ForceTableResults)
        from pyNastran.converters.nastran.gui.result_objects.layered_table_results import (
            LayeredTableResults)

        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, bdf_filename, op2_filename)
        calc = gui.calculator_obj

        idisp_t = _find_icase(gui, 'Displacement T_XYZ', class_name=DisplacementResultsGui)
        idisp_r = _find_icase(gui, 'Displacement R_XYZ', class_name=DisplacementResultsGui)
        iforce_xyz = _find_icase(gui, 'Force XYZ', class_name=ForceResultsGui)
        ispc_t = _find_icase(gui, 'SPC Forces T_XYZ', class_name=ForceResultsGui)
        ispc_r = _find_icase(gui, 'SPC Forces R_XYZ', class_name=ForceResultsGui)
        iplate_xx = _find_icase(gui, 'Normal XX', class_name=PlateStrainStressResultsGui)
        iplate_yy = _find_icase(gui, 'Normal YY', class_name=PlateStrainStressResultsGui)
        isolid_xx = _find_icase(gui, 'Normal XX', class_name=SolidStrainStressResultsGui)
        isolid_yy = _find_icase(gui, 'Normal YY', class_name=SolidStrainStressResultsGui)
        isolid_zz = _find_icase(gui, 'Normal ZZ', class_name=SolidStrainStressResultsGui)
        icomp_11 = _find_icase(gui, 'Stress 11', class_name=CompositeStrainStressResultsGui)
        icomp_22 = _find_icase(gui, 'Stress 22', class_name=CompositeStrainStressResultsGui)
        irod_ax = _find_icase(gui, 'Axial', class_name='SimpleTableResults')
        irod_tor = _find_icase(gui, 'Torsion', class_name='SimpleTableResults')
        ibar_1a = _find_icase(gui, 'Stress 1A', class_name='SimpleTableResults')
        ipf_fx = _find_icase(gui, 'Fx', class_name='PlateForceTableResults')
        ipf_fy = _find_icase(gui, 'Fy', class_name='PlateForceTableResults')

        # 1. DisplacementResults2: preserve type, deflection, vector, and chaining
        orig_disp_obj, (orig_di, orig_dn) = gui.result_cases[idisp_t]
        orig_dxyz = orig_disp_obj.case.data[orig_di, :, :3]
        icase_d = calc.calculate(f'2.5 * r{idisp_t}', 'disp_2p5x', show=True)
        d_obj, (di, dn) = gui.result_cases[icase_d]
        self.assertIsInstance(d_obj, DisplacementResultsGui)
        self.assertTrue(d_obj.deflects(di, dn))
        np.testing.assert_allclose(d_obj.case.data[0, :, :3], 2.5 * orig_dxyz, rtol=1e-6)
        np.testing.assert_allclose(
            d_obj.get_fringe_result(di, dn),
            2.5 * orig_disp_obj.get_fringe_result(orig_di, orig_dn), rtol=1e-6)

        # chaining newly calculated DisplacementResults2 + scalar reduction
        icase_d2 = calc.calculate(f'(r{icase_d} - r{idisp_t}) / max(r{idisp_t})', 'disp_norm', show=False)
        d2_obj, (d2i, d2n) = gui.result_cases[icase_d2]
        self.assertIsInstance(d2_obj, DisplacementResultsGui)
        expected_d2 = (1.5 * orig_dxyz) / np.nanmax(orig_dxyz)
        np.testing.assert_allclose(d2_obj.case.data[0, :, :3], expected_d2, rtol=1e-6)

        # 2. ForceResults2: preserve type & vector values
        orig_spc_obj, (orig_si, orig_sn) = gui.result_cases[ispc_t]
        icase_f = calc.calculate(f'3.0 * r{ispc_t}', 'spc_3x', show=True)
        f_obj, (fi, fn) = gui.result_cases[icase_f]
        self.assertIsInstance(f_obj, ForceResultsGui)
        np.testing.assert_allclose(
            f_obj.case.data[0, :, :3], 3.0 * orig_spc_obj.case.data[orig_si, :, :3], rtol=1e-6)
        np.testing.assert_allclose(
            f_obj.get_fringe_result(fi, fn),
            3.0 * orig_spc_obj.get_fringe_result(orig_si, orig_sn), rtol=1e-6)

        # 3. PlateStrainStressResults2: Normal XX + Normal YY preserves layers & derivation
        orig_p_obj, (orig_pi, orig_pxx) = gui.result_cases[iplate_xx]
        unused_p_obj, (unused_pi, orig_pyy) = gui.result_cases[iplate_yy]
        icase_p = calc.calculate(f'r{iplate_xx} + r{iplate_yy}', 'plate_i1', show=True)
        p_obj, (pi, pn) = gui.result_cases[icase_p]
        self.assertIsInstance(p_obj, PlateStrainStressResultsGui)
        # Check Bottom layer (methods_keys=[0]) exact match
        orig_p_obj.set_sidebar_args(orig_pi, orig_pxx, min_max_method='Max',
                                    nodal_combine='Centroid', methods_keys=[0])
        xx_bot = np.array(orig_p_obj.get_fringe_result(orig_pi, orig_pxx))
        yy_bot = np.array(orig_p_obj.get_fringe_result(orig_pi, orig_pyy))
        p_obj.set_sidebar_args(pi, pn, min_max_method='Max',
                               nodal_combine='Centroid', methods_keys=[0])
        i1_bot = np.array(p_obj.get_fringe_result(pi, pn))
        mask_p = np.isfinite(xx_bot)
        self.assertTrue(mask_p.any())
        np.testing.assert_allclose(i1_bot[mask_p], (xx_bot + yy_bot)[mask_p], rtol=1e-6)
        # Check nodal combine works on the new PlateStrainStressResults2
        p_obj.set_sidebar_args(pi, pn, min_max_method='Max',
                               nodal_combine='Mean', methods_keys=[0, 1])
        self.assertEqual(p_obj.get_location(pi, pn), 'node')
        self.assertTrue(np.isfinite(p_obj.get_fringe_result(pi, pn)).any())

        # 4. SolidStrainStressResults2: I1 = XX + YY + ZZ
        orig_s_obj, (orig_si, orig_sxx) = gui.result_cases[isolid_xx]
        orig_syy = gui.result_cases[isolid_yy][1][1]
        orig_szz = gui.result_cases[isolid_zz][1][1]
        icase_s = calc.calculate(f'r{isolid_xx} + r{isolid_yy} + r{isolid_zz}', 'solid_i1', show=True)
        s_obj, (si, sn) = gui.result_cases[icase_s]
        self.assertIsInstance(s_obj, SolidStrainStressResultsGui)
        orig_s_obj.set_sidebar_args(orig_si, orig_sxx)
        s_obj.set_sidebar_args(si, sn)
        s_expected = (
            orig_s_obj.get_fringe_result(orig_si, orig_sxx) +
            orig_s_obj.get_fringe_result(orig_si, orig_syy) +
            orig_s_obj.get_fringe_result(orig_si, orig_szz)
        )
        s_actual = s_obj.get_fringe_result(si, sn)
        mask_s = np.isfinite(s_expected)
        self.assertTrue(mask_s.any())
        np.testing.assert_allclose(s_actual[mask_s], s_expected[mask_s], rtol=1e-6)

        # 5. CompositeStrainStressResults2: Stress 11 - Stress 22
        orig_c_obj, (orig_ci, orig_c11) = gui.result_cases[icomp_11]
        orig_c22 = gui.result_cases[icomp_22][1][1]
        icase_c = calc.calculate(f'r{icomp_11} - r{icomp_22}', 'comp_diff', show=True)
        c_obj, (ci, cn) = gui.result_cases[icase_c]
        self.assertIsInstance(c_obj, CompositeStrainStressResultsGui)
        orig_c_obj.set_sidebar_args(orig_ci, orig_c11, min_max_method='Max', methods_keys=[1])
        c_obj.set_sidebar_args(ci, cn, min_max_method='Max', methods_keys=[1])
        c_expected = (orig_c_obj.get_fringe_result(orig_ci, orig_c11) -
                      orig_c_obj.get_fringe_result(orig_ci, orig_c22))
        c_actual = c_obj.get_fringe_result(ci, cn)
        mask_c = np.isfinite(c_expected)
        self.assertTrue(mask_c.any())
        np.testing.assert_allclose(c_actual[mask_c], c_expected[mask_c], rtol=1e-6)

        # 6. SimpleTableResults & PlateForceTableResults
        orig_r_obj, (orig_ri, orig_rax) = gui.result_cases[irod_ax]
        orig_rtor = gui.result_cases[irod_tor][1][1]
        icase_r = calc.calculate(f'r{irod_ax} + r{irod_tor}', 'rod_sum', show=True)
        r_obj, (ri, rn) = gui.result_cases[icase_r]
        self.assertEqual(type(r_obj).__name__, 'SimpleTableResults')
        r_expected = (orig_r_obj.get_fringe_result(orig_ri, orig_rax) +
                      orig_r_obj.get_fringe_result(orig_ri, orig_rtor))
        r_actual = r_obj.get_fringe_result(ri, rn)
        mask_r = np.isfinite(r_expected)
        self.assertTrue(mask_r.any())
        np.testing.assert_allclose(r_actual[mask_r], r_expected[mask_r], rtol=1e-6)

        orig_pf_obj, (orig_pfi, orig_pfx) = gui.result_cases[ipf_fx]
        orig_pfy = gui.result_cases[ipf_fy][1][1]
        icase_pf = calc.calculate(f'r{ipf_fx} + r{ipf_fy}', 'pf_sum', show=False)
        pf_obj, (pfi, pfn) = gui.result_cases[icase_pf]
        self.assertEqual(type(pf_obj).__name__, 'SimpleTableResults')
        pf_expected = (orig_pf_obj.get_fringe_result(orig_pfi, orig_pfx) +
                       orig_pf_obj.get_fringe_result(orig_pfi, orig_pfy))
        pf_actual = pf_obj.get_fringe_result(pfi, pfn)
        mask_pf = np.isfinite(pf_expected)
        np.testing.assert_allclose(pf_actual[mask_pf], pf_expected[mask_pf], rtol=1e-6)

        # 7. Reject incompatible result types, shapes, offsets, and ID sets
        incompatible_expressions = [
            f'r{idisp_t} + r{idisp_r}',      # T_XYZ vs R_XYZ (different t123_offset)
            f'r{idisp_t} + r{ispc_t}',       # DisplacementResults2 vs ForceResults2
            f'r{idisp_t} + x',               # DisplacementResults2 vs GuiResult (model var)
            f'r{idisp_t} + nid',             # DisplacementResults2 vs GuiResult
            f'r{ispc_t} + r{ispc_r}',        # ForceResults2 T_XYZ vs R_XYZ
            f'r{iplate_xx} + r{isolid_xx}',  # Plate vs Solid
            f'r{iplate_xx} + r{icomp_11}',   # Plate vs Composite
            f'r{iplate_xx} + eid',           # Plate vs GuiResult
            f'r{irod_ax} + r{ibar_1a}',      # SimpleTableResults with different eids/shapes
            f'r{irod_ax} + eid',             # SimpleTableResults vs GuiResult
            f'r{irod_ax} + r{ipf_fx}',       # SimpleTableResults vs PlateForceTableResults
        ]
        for expr in incompatible_expressions:
            with self.assertRaises(ValueError, msg=expr):
                calc.calculate(expr, 'bad', show=False)

        # Also verify ForceResults2 with different node sets/shapes is rejected
        import copy as _copy
        sub_case = _copy.copy(orig_spc_obj.case)
        sub_case.node_gridtype = orig_spc_obj.case.node_gridtype[:4].copy()
        sub_case.data = orig_spc_obj.case.data[:, :4, :].copy()
        from pyNastran.gui.gui_objects.force_results import ForceResults
        sub_force = ForceResults(
            0, orig_spc_obj.node_id, orig_spc_obj.xyz, sub_case,
            'SubForce', orig_spc_obj.t123_offset,
            list(orig_spc_obj.methods_txyz_rxyz),
            _copy.deepcopy(orig_spc_obj.index_to_base_title_annotation),
            dim_max=orig_spc_obj.dim_max)
        ic_subf = gui.add_results([('TestSubForce', [('SubForce', sub_force)])])[0]
        gui.result_cases[ic_subf] = (sub_force, (0, 'SubForce'))
        with self.assertRaises(ValueError):
            calc.calculate(f'r{ispc_t} + r{ic_subf}', 'bad_subforce', show=False)

        # 8. LayeredTableResults, VectorGuiResult, DisplacementResults, ForceTableResults
        gui2 = create_headless_gui(200, 150, default_settings=True)
        load_model(gui2, _two_plates())
        calc2 = gui2.calculator_obj
        nnodes = len(gui2.node_ids)
        nelements = len(gui2.element_ids)

        # LayeredTableResults
        lscalars = np.array([[[[1., 2.], [3., 4.]], [[5., 6.], [7., 8.]]]], dtype='float64')
        lres = LayeredTableResults(0, ['lay'], np.array([0, 1]), nelements,
                                   lscalars, ['m0', 'm1'], data_formats=['%.2f'])
        ic_l1, ic_l2 = gui2.add_results([('Test', [('l1', lres), ('l2', lres)])])
        gui2.result_cases[ic_l1] = (lres, (0, (0, 0, 0, 'lay')))
        gui2.result_cases[ic_l2] = (lres, (0, (0, 0, 1, 'lay')))
        ic_lsum = calc2.calculate(f'2 * r{ic_l1} + r{ic_l2}', 'lay_sum', show=False)
        lsum_obj, (lsi, lsn) = gui2.result_cases[ic_lsum]
        self.assertEqual(type(lsum_obj).__name__, 'LayeredTableResults')
        np.testing.assert_allclose(lsum_obj.get_fringe_result(lsi, lsn), [4., 16.], atol=1e-14)
        with self.assertRaises(ValueError):
            calc2.calculate(f'r{ic_l1} + eid', 'bad_lay', show=False)

        # VectorGuiResult
        vecs1 = np.arange(nnodes * 3, dtype='float64').reshape(nnodes, 3)
        vecs2 = np.ones((nnodes, 3), dtype='float64')
        vg1 = VectorGuiResult(0, 'v1', 'v1', 'node', vecs1, xyz=gui2.xyz_cid0, deflects=True)
        vg2 = VectorGuiResult(0, 'v2', 'v2', 'node', vecs2, xyz=gui2.xyz_cid0, deflects=True)
        ic_v1, ic_v2 = gui2.add_results([('TestV', [('v1', vg1), ('v2', vg2)])])
        ic_vsum = calc2.calculate(f'r{ic_v1} + 2 * r{ic_v2}', 'vsum', show=False)
        vsum_obj, (vsi, vsn) = gui2.result_cases[ic_vsum]
        self.assertEqual(type(vsum_obj).__name__, 'VectorGuiResult')
        self.assertTrue(vsum_obj.deflects(vsi, vsn))
        np.testing.assert_allclose(vsum_obj.vectors, vecs1 + 2 * vecs2, atol=1e-14)
        with self.assertRaises(ValueError):
            calc2.calculate(f'r{ic_v1} + x', 'bad_v', show=False)

        # VectorTable: DisplacementResults & ForceTableResults
        vt_d1 = DisplacementResults(0, ['d1'], ['d1'], gui2.xyz_cid0, vecs1, None, [1.0], data_formats=['%g'])
        vt_d2 = DisplacementResults(0, ['d2'], ['d2'], gui2.xyz_cid0, vecs2, None, [1.0], data_formats=['%g'])
        vt_f1 = ForceTableResults(0, ['f1'], ['f1'], vecs1, None, [1.0], data_formats=['%g'])
        ic_td1, ic_td2, ic_tf1 = gui2.add_results(
            [('TestVT', [('td1', vt_d1), ('td2', vt_d2), ('tf1', vt_f1)])])
        ic_tdsum = calc2.calculate(f'r{ic_td1} - r{ic_td2}', 'td_diff', show=False)
        tdsum_obj, (tdi, tdn) = gui2.result_cases[ic_tdsum]
        self.assertEqual(type(tdsum_obj).__name__, 'DisplacementResults')
        np.testing.assert_allclose(tdsum_obj.dxyz, vecs1 - vecs2, atol=1e-14)
        with self.assertRaises(ValueError):
            calc2.calculate(f'r{ic_td1} + r{ic_tf1}', 'bad_vt', show=False)
        with self.assertRaises(ValueError):
            calc2.calculate(f'r{ic_td1} + x', 'bad_vt2', show=False)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
