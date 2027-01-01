"""
tests the Load Case Combination plugin (nastran and nastranv)
"""
import os
import shutil
import tempfile
import unittest

import numpy as np
from qtpy.QtCore import QMimeData, QPoint, QPointF, Qt, QUrl
from qtpy.QtGui import QDragEnterEvent, QDropEvent

import pyNastran
from pyNastran.op2.op2 import read_op2
from pyNastran.gui.headless import create_headless_gui, load_model, load_results
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import PlateStrainStressResults
from pyNastran.gui.menus.load_combination.load_combination import (
    FACTOR, HEADERS, NAME, SOURCE,
    CombinationSpec, GeneratedCase, combine_gui_subcases, combine_into_gui,
    default_file_names, default_title, expand_factors, extract_loaded_subcases,
    get_file_labels, parse_equation, read_combinations_csv,
    read_combinations_json, read_static_subcases, validate_file_name,
    write_combinations_csv, write_combinations_json)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')
BDF_FILENAME = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
OP2_FILENAME = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')
LABEL = 'static_solid_shell_bar.op2'
LABEL2 = 'static_solid_shell_bar.op2 (2)'


class TestLoadCombination(unittest.TestCase):
    def test_load_combination_helpers(self):
        """
        Tests names, equation parsing, titles, CSV/JSON I/O, and expansion
        """
        # file names: lowercased and unique
        self.assertEqual(default_file_names(['a.op2', 'b.op2']),
                         {'a.op2': 'file1', 'b.op2': 'file2'})
        self.assertEqual(default_file_names(['a.op2', 'b.op2'], existing={'a.op2': 'Wing'}),
                         {'a.op2': 'wing', 'b.op2': 'file1'})
        self.assertEqual(validate_file_name('  Wing_1 '), 'wing_1')
        for bad in ['', '   ', 'gen', 'GEN', '1file', 'a-b', 'a:b', 'a b']:
            with self.assertRaises(ValueError):
                validate_file_name(bad)

        # titles
        self.assertEqual(
            default_title({('a.op2', 1): 1.5, ('a.op2', 2): 1.0},
                          file_names={'a.op2': 'file1'}),
            '1.5*file1:sc1 + 1*file1:sc2')
        self.assertEqual(
            default_title({('a.op2', 1): 1.5, ('b.op2', 1): 1.0}, nfiles=2,
                          file_names={'a.op2': 'file1', 'b.op2': 'file2'}),
            '1.5*file1:sc1 + 1*file2:sc1')
        self.assertEqual(default_title({('Generated 4', 4): 2.0}), '2*gen:sc4')

        labels = get_file_labels([os.path.join('x', 'a.op2'), os.path.join('y', 'a.op2'),
                                  os.path.join('y', 'b.op2')])
        self.assertEqual(list(labels), ['a.op2', 'a.op2 (2)', 'b.op2'])

        # equation parsing (1 file with subcase 1)
        subcases1 = {('a.op2', 1): 'SUBCASE 1'}
        names1 = {'a.op2': 'file1'}
        self.assertEqual(parse_equation('10*SC1', subcases1, names1), {('a.op2', 1): 10.0})
        self.assertEqual(parse_equation('10*File1:SC1', subcases1, names1), {('a.op2', 1): 10.0})
        self.assertEqual(parse_equation('-SC1 / 2', subcases1, names1), {('a.op2', 1): -0.5})
        self.assertEqual(parse_equation('sc1 - sc1', subcases1, names1), {})
        # SC2 is invalid when only SUBCASE 1 exists
        with self.assertRaisesRegex(ValueError, "unknown subcase 'sc2'"):
            parse_equation('10*SC2', subcases1, names1)
        with self.assertRaisesRegex(ValueError, "unknown file name 'file2'"):
            parse_equation('file2:sc1', subcases1, names1)
        with self.assertRaisesRegex(ValueError, 'standalone constant'):
            parse_equation('sc1 + 5', subcases1, names1)
        with self.assertRaisesRegex(ValueError, 'nonlinear'):
            parse_equation('sc1 * sc1', subcases1, names1)
        with self.assertRaisesRegex(ValueError, 'division by zero'):
            parse_equation('sc1 / 0', subcases1, names1)

        # equation parsing (2 files: prefix is always required, even for unique subcase ids)
        subcases2 = {('a.op2', 1): '1G', ('b.op2', 1): '1G', ('b.op2', 5): '5G',
                     ('Generated 2', 2): 'comb'}
        names2 = {'a.op2': 'file1', 'b.op2': 'file2'}
        for unqualified in ('2*SC1', '2*SC5', '3*sc2'):
            with self.assertRaisesRegex(ValueError, 'file prefix is required'):
                parse_equation(unqualified, subcases2, names2)
        self.assertEqual(
            parse_equation('1.5*file1:SC1 - 0.5*file2:sc1 + 2*(gen:sc2)', subcases2, names2),
            {('a.op2', 1): 1.5, ('b.op2', 1): -0.5, ('Generated 2', 2): 2.0})
        # duplicate file names rejected
        with self.assertRaisesRegex(ValueError, 'duplicate file name'):
            parse_equation('file1:sc1', subcases2, {'a.op2': 'file1', 'b.op2': 'FILE1'})

        # generated case expansion
        generated = {4: GeneratedCase('g4', '1.5*file1:sc1 + 1*file1:sc2',
                                      {('a.op2', 1): 1.5, ('a.op2', 2): 1.0})}
        expanded = expand_factors({('Generated 4', 4): 2.0, ('a.op2', 1): 1.0,
                                   ('a.op2', 2): -2.0}, generated)
        self.assertEqual(expanded, {('a.op2', 1): 4.0})

        # CSV / JSON round-trip
        specs = [
            CombinationSpec(2, '10x', '10*file1:sc1'),
            CombinationSpec(3, '', '2*gen:sc2'),
        ]
        with tempfile.TemporaryDirectory() as dirname:
            csv_path = os.path.join(dirname, 'combos.csv')
            write_combinations_csv(csv_path, specs)
            files_map, loaded_csv = read_combinations_csv(csv_path)
            self.assertEqual(files_map, {})
            self.assertEqual(loaded_csv, specs)

            json_path = os.path.join(dirname, 'combos.json')
            write_combinations_json(json_path, specs, file_names={'a.op2': 'file1'})
            files_map, loaded_json = read_combinations_json(json_path)
            self.assertEqual(files_map, {'file1': 'a.op2'})
            self.assertEqual(loaded_json, specs)

    def test_load_combination_gui(self):
        """
        Tests the Load Case Combination dialog, equation-driven factors,
        Name column editing, multi-file disambiguation, and CSV/JSON I/O + drop
        """
        base = read_op2(OP2_FILENAME, combine=True, build_dataframe=False, debug=None)
        disp0 = base.displacements[1].data
        stress0 = base.op2_results.stress.cquad4_stress[1].data

        for geometry_format in ['nastran', 'nastranv']:
            gui = create_headless_gui(400, 300, default_settings=True)
            load_model(gui, BDF_FILENAME, OP2_FILENAME, input_format=geometry_format)
            model, subcases = read_static_subcases(OP2_FILENAME, gui.log)
            self.assertEqual(list(subcases), [1])
            models = {LABEL: model}

            ncases0 = len(gui.result_cases)
            combined = combine_into_gui(gui, models, {(LABEL, 1): 2.0}, 2)
            self.assertGreater(len(gui.result_cases), ncases0, msg=geometry_format)
            disp = _get_result(combined.displacements, 2).data
            np.testing.assert_allclose(disp, 2. * disp0, rtol=1e-5, atol=1e-12)
            stress = _get_result(combined.op2_results.stress.cquad4_stress, 2).data
            # oxx, omax, von_mises scale; angle doesn't
            for icol in [1, 5, 7]:
                np.testing.assert_allclose(stress[..., icol], 2. * stress0[..., icol],
                                           rtol=1e-5, atol=1e-3)
            np.testing.assert_allclose(stress[..., 4], stress0[..., 4], atol=1e-3)

            with self.assertRaises(ValueError):
                combine_into_gui(gui, models, {(LABEL, 1): 0.0}, 3)
            with self.assertRaises(ValueError):
                combine_into_gui(gui, models, {(LABEL, 1): 1.0}, 1)

            # the dialog: Name column, no Use column, equation-driven Factor preview
            window = gui.modules['load_combination'].set_menu()
            self.assertEqual(window.table.columnCount(), len(HEADERS))
            self.assertEqual(list(window.subcases), [(LABEL, 1)])
            self.assertEqual(window.table.item(0, NAME).text(), 'file1')
            self.assertEqual(window.table.item(0, FACTOR).text(), '')
            self.assertEqual(window.subcase_spin.value(), 2)

            # SC2 is invalid when only SUBCASE 1 exists
            window.set_equation('10*SC2')
            self.assertEqual(window.table.item(0, FACTOR).text(), '')
            self.assertFalse(window.on_combine())

            # valid equation updates Factor column and combines
            window.set_equation('1.5*SC1')
            self.assertEqual(window.table.item(0, FACTOR).text(), '1.5')
            self.assertEqual(window.get_factors(), {(LABEL, 1): 1.5})
            ncases1 = len(gui.result_cases)
            self.assertTrue(window.on_combine())
            self.assertGreater(len(gui.result_cases), ncases1)
            self.assertEqual(list(window.subcases), [(LABEL, 1), ('Generated 2', 2)])
            self.assertEqual(window.table.item(1, NAME).text(), 'gen')
            self.assertEqual(window.table.item(1, SOURCE).text(), 'Generated 2 = 1.5*file1:sc1')
            self.assertEqual(window.subcase_spin.value(), 3)

            # a combination of a combination
            window.set_equation('2*gen:SC2')
            self.assertEqual(window.table.item(1, FACTOR).text(), '2')
            self.assertTrue(window.on_combine())
            self.assertEqual(window.generated[3].factors, {(LABEL, 1): 3.0})
            self.assertEqual(window.generated[3].equation, '2*gen:sc2')

            # renaming file1 -> wing (lowercased automatically)
            window.table.item(0, NAME).setText('Wing')
            self.assertEqual(window.file_names[LABEL], 'wing')
            self.assertEqual(window.table.item(0, NAME).text(), 'wing')

            # a 2nd results file with the same name and a subcase 1
            with tempfile.TemporaryDirectory() as dirname:
                op2_filename2 = os.path.join(dirname, os.path.basename(OP2_FILENAME))
                shutil.copyfile(OP2_FILENAME, op2_filename2)
                load_results(gui, op2_filename2)
                self.assertTrue(window.update_results())
                self.assertEqual(list(window.subcases),
                                 [(LABEL, 1), (LABEL2, 1), ('Generated 2', 2), ('Generated 3', 3)])
                self.assertEqual(window.file_names[LABEL], 'wing')
                self.assertEqual(window.file_names[LABEL2], 'file1')
                self.assertEqual(window.subcase_spin.value(), 4)

                # duplicate name edit is rejected and reverted
                window.table.item(1, NAME).setText('WING')
                self.assertEqual(window.file_names[LABEL2], 'file1')
                self.assertEqual(window.table.item(1, NAME).text(), 'file1')

                # unqualified SC1 is now ambiguous
                window.set_equation('1*SC1')
                self.assertFalse(window.on_combine())

                # qualified names work
                window.set_equation('1*wing:sc1 + 2*file1:sc1')
                window.title_edit.setText('')
                ncases2 = len(gui.result_cases)
                self.assertTrue(window.on_combine())
                self.assertGreater(len(gui.result_cases), ncases2)
                self.assertEqual(window.generated[4].title, '1*wing:sc1 + 2*file1:sc1')
                added5 = combine_gui_subcases(
                    gui, window.loaded_subcases, window.generated[4].factors, 5)
                self.assertGreater(len(added5), 0)
                disp_objs5 = [gui.result_cases[ic][0] for ic in added5
                              if isinstance(gui.result_cases[ic][0], DisplacementResults)]
                self.assertTrue(disp_objs5)
                np.testing.assert_allclose(disp_objs5[0].case.data, 3. * disp0, rtol=1e-5, atol=1e-12)
                plate_objs5 = [gui.result_cases[ic][0] for ic in added5
                               if isinstance(gui.result_cases[ic][0], PlateStrainStressResults)
                               and gui.result_cases[ic][0].is_stress]
                self.assertTrue(plate_objs5)
                cquad4_case5 = [c for c in plate_objs5[0].cases
                                if c.element_type in (33, 144)][0]
                for icol in [1, 5, 7]:
                    np.testing.assert_allclose(cquad4_case5.data[..., icol], 3. * stress0[..., icol],
                                               rtol=1e-5, atol=1e-3)
                np.testing.assert_allclose(cquad4_case5.data[..., 4], stress0[..., 4], atol=1e-3)

                # save CSV and JSON from the dialog
                csv_path = os.path.join(dirname, 'saved.csv')
                json_path = os.path.join(dirname, 'saved.json')
                self.assertTrue(window.save_combinations_file(csv_path))
                self.assertTrue(window.save_combinations_file(json_path))

                # drag-and-drop a CSV file onto the dialog
                drop_csv = os.path.join(dirname, 'drop.csv')
                write_combinations_csv(drop_csv, [
                    CombinationSpec(10, 'dropped', '2*wing:sc1 + 3*file1:sc1'),
                ])
                mime = QMimeData()
                mime.setUrls([QUrl.fromLocalFile(drop_csv)])
                pos = QPoint(10, 10)
                drag_event = QDragEnterEvent(pos, Qt.CopyAction, mime, Qt.LeftButton, Qt.NoModifier)
                window.dragEnterEvent(drag_event)
                self.assertTrue(drag_event.isAccepted())
                try:
                    drop_event = QDropEvent(
                        QPointF(pos), Qt.CopyAction, mime, Qt.LeftButton, Qt.NoModifier)
                except TypeError:
                    drop_event = QDropEvent(
                        pos, Qt.CopyAction, mime, Qt.LeftButton, Qt.NoModifier)
                window.dropEvent(drop_event)
                self.assertTrue(drop_event.isAccepted())
                self.assertIn(10, window.generated)
                self.assertEqual(window.generated[10].title, 'dropped')

                # load JSON file with a new subcase id
                load_json = os.path.join(dirname, 'load.json')
                write_combinations_json(load_json, [
                    CombinationSpec(11, 'from_json', '4*wing:sc1'),
                ], file_names=window.file_names)
                self.assertEqual(window.load_combinations_file(load_json), 1)
                self.assertIn(11, window.generated)
                self.assertEqual(window.generated[11].factors, {(LABEL, 1): 4.0})

                # mismatched results (a node is missing) are an error, not NaN
                sc2_entries = window.loaded_subcases[(LABEL2, 1)].entries
                disp_icase2 = next(ic for path, ic in sc2_entries.items()
                                   if 'Displacement' in path[-1])
                disp2 = gui.result_cases[disp_icase2][0].case
                disp2.data = disp2.data[:, :-1, :]
                disp2.node_gridtype = disp2.node_gridtype[:-1, :]
                with self.assertRaisesRegex(ValueError, 'mismatched results:'):
                    combine_gui_subcases(
                        gui, window.loaded_subcases, {(LABEL, 1): 1.0, (LABEL2, 1): 1.0}, 12)
                window.set_equation('wing:sc1 + file1:sc1')
                ncases3 = len(gui.result_cases)
                self.assertFalse(window.on_combine())
                self.assertEqual(len(gui.result_cases), ncases3)
                self.assertNotIn(window.subcase_spin.value(), window.generated)
            window.close()

    def test_no_disk_reparse_and_h5_nod(self):
        """
        Verifies that LoadCombinationWindow uses already-loaded GUI objects
        (never re-reading files from disk) and natively supports .op2, .h5,
        and Patran .nod files.
        """
        base = read_op2(OP2_FILENAME, combine=True, build_dataframe=False, debug=None)
        disp0 = base.displacements[1].data
        stress0 = base.op2_results.stress.cquad4_stress[1].data

        # 1. OP2: delete the file from disk BEFORE opening Load Case Combination
        with tempfile.TemporaryDirectory() as dirname:
            tmp_op2 = os.path.join(dirname, 'ephemeral.op2')
            shutil.copyfile(OP2_FILENAME, tmp_op2)
            gui = create_headless_gui(400, 300, default_settings=True)
            load_model(gui, BDF_FILENAME, tmp_op2, input_format='nastran')
            os.remove(tmp_op2)
            self.assertFalse(os.path.exists(tmp_op2))

            window = gui.modules['load_combination'].set_menu()
            self.assertIsNotNone(window)
            self.assertEqual(list(window.subcases), [('ephemeral.op2', 1)])
            window.set_equation('2.5*sc1')
            ncases0 = len(gui.result_cases)
            self.assertTrue(window.on_combine())
            added = sorted(set(gui.result_cases) - set(range(ncases0)))
            disp_objs = [gui.result_cases[ic][0] for ic in added
                         if isinstance(gui.result_cases[ic][0], DisplacementResults)]
            self.assertTrue(disp_objs)
            np.testing.assert_allclose(disp_objs[0].case.data, 2.5 * disp0, rtol=1e-5, atol=1e-12)
            window.close()

        # 2. H5: load real Nastran .h5 (nastranv geometry+results), delete from disk, and combine
        h5_src = os.path.join(MODEL_PATH, 'static_solid_shell_bar.h5')
        if os.path.exists(h5_src):
            with tempfile.TemporaryDirectory() as dirname:
                h5_filename = os.path.join(dirname, 'model_results.h5')
                shutil.copyfile(h5_src, h5_filename)
                gui = create_headless_gui(400, 300, default_settings=True)
                load_model(gui, h5_filename, None, input_format='nastranv')
                os.remove(h5_filename)  # also prove .h5 is not re-read

                window = gui.modules['load_combination'].set_menu()
                self.assertIsNotNone(window)
                self.assertEqual(list(window.subcases), [('model_results.h5', 1)])
                h5_plate_icase = next(
                    ic for ic in window.loaded_subcases[('model_results.h5', 1)].entries.values()
                    if isinstance(gui.result_cases[ic][0], PlateStrainStressResults)
                    and gui.result_cases[ic][0].is_stress)
                h5_cquad4_0 = [c for c in gui.result_cases[h5_plate_icase][0].cases
                               if c.element_type in (33, 144)][0].data.copy()
                window.set_equation('3*sc1')
                ncases0 = len(gui.result_cases)
                self.assertTrue(window.on_combine())
                added = sorted(set(gui.result_cases) - set(range(ncases0)))
                disp_objs = [gui.result_cases[ic][0] for ic in added
                             if isinstance(gui.result_cases[ic][0], DisplacementResults)]
                self.assertTrue(disp_objs)
                np.testing.assert_allclose(disp_objs[0].case.data, 3. * disp0, rtol=1e-4, atol=1e-12)
                plate_objs = [gui.result_cases[ic][0] for ic in added
                              if isinstance(gui.result_cases[ic][0], PlateStrainStressResults)
                              and gui.result_cases[ic][0].is_stress]
                self.assertTrue(plate_objs)
                cquad4_case = [c for c in plate_objs[0].cases
                               if c.element_type in (33, 144)][0]
                for icol in [1, 2, 3]:
                    np.testing.assert_allclose(cquad4_case.data[..., icol], 3. * h5_cquad4_0[..., icol],
                                               rtol=1e-4, atol=1e-2)
                self.assertTrue(np.all(np.isfinite(cquad4_case.data[..., 5])))
                self.assertTrue(np.all(np.isfinite(cquad4_case.data[..., 7])))
                window.close()

        # 3. Patran .nod: load two .nod files and combine them
        with tempfile.TemporaryDirectory() as dirname:
            gui = create_headless_gui(400, 300, default_settings=True)
            load_model(gui, BDF_FILENAME, None, input_format='nastran')
            nids = gui.node_ids
            nod1 = os.path.join(dirname, 'case1.nod')
            nod2 = os.path.join(dirname, 'case2.nod')
            _write_patran_nod(nod1, nids, lambda k: (float(k + 1), 10.0))
            _write_patran_nod(nod2, nids, lambda k: (2.0, float(k + 1)))
            load_results(gui, nod1)
            load_results(gui, nod2)

            window = gui.modules['load_combination'].set_menu()
            self.assertIsNotNone(window)
            self.assertEqual(list(window.subcases), [('case1.nod', 1), ('case2.nod', 1)])
            window.set_equation('1.5*file1:sc1 - 0.5*file2:sc1')
            ncases0 = len(gui.result_cases)
            self.assertTrue(window.on_combine())
            added = sorted(set(gui.result_cases) - set(range(ncases0)))
            self.assertEqual(len(added), 2)
            col0 = gui.result_cases[added[0]][0].scalar
            col1 = gui.result_cases[added[1]][0].scalar
            expected0 = 1.5 * np.arange(1, len(nids) + 1, dtype='float64') - 0.5 * 2.0
            expected1 = 1.5 * 10.0 - 0.5 * np.arange(1, len(nids) + 1, dtype='float64')
            np.testing.assert_allclose(col0, expected0, rtol=1e-5, atol=1e-6)
            np.testing.assert_allclose(col1, expected1, rtol=1e-5, atol=1e-6)
            window.close()


def _write_patran_nod(filename: str, nids: np.ndarray, values_fn) -> None:
    """Writes a minimal 2-column Patran .nod file and companion .res_tmpl."""
    base = os.path.splitext(filename)[0]
    with open(base + '.res_tmpl', 'w', encoding='ascii') as tmpl:
        tmpl.write('KEYLOC = 0\n\n')
        tmpl.write('TYPE = scalar\nCOLUMN = 1\nPRI = Field\nSEC = Col1\n\n')
        tmpl.write('TYPE = scalar\nCOLUMN = 2\nPRI = Field\nSEC = Col2\n\n')
        tmpl.write('TYPE = END\n')
    nnodes = len(nids)
    with open(filename, 'w', encoding='ascii') as fobj:
        fobj.write('Patran NOD test\n')
        fobj.write(f'{nnodes:8d}       0 0.000000E+00       0       2\n')
        fobj.write('Subtitle 1\n')
        fobj.write('Subtitle 2\n')
        for k, nid in enumerate(nids):
            v0, v1 = values_fn(k)
            fobj.write(f'{int(nid):8d}{v0:13.6E}{v1:13.6E}\n')


def _get_result(res_dict: dict, subcase_id: int):
    """the result of a subcase (int or 7-part tuple key)"""
    for key, obj in res_dict.items():
        if (key[0] if isinstance(key, tuple) else key) == subcase_id:
            return obj
    raise KeyError(subcase_id)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
