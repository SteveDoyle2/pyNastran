"""tests the automatic Nastran element groups (no vtk)"""
import os
import tempfile
import unittest

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.bdf_interface.model_group import ModelGroup
from pyNastran.bdfv.bdf import BDF as BDFV
from pyNastran.converters.nastran.gui.element_groups import (
    get_element_groups, get_element_groups_and_categories,
    UNGROUPED_NAME, get_id_groups, get_model_browser_categories,
    get_bdf_element_type_groups, get_bdf_include_file_groups, get_bdf_include_file_children,
    get_bdf_property_names, get_bdf_material_names,
    get_bdfv_property_names, get_bdfv_material_names)

#: a deck with an INCLUDE: 2 CQUAD4s in the main deck; a CTRIA3 (2 materials)
#: and a CELAS2 (no property/material) in the include
MAIN_DECK = """SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
GRID,5,,2.,0.,0.
GRID,6,,2.,1.,0.
CQUAD4,10,1,1,2,3,4
CQUAD4,11,1,2,5,6,3
PSHELL,1,1,0.1
MAT1,1,1.e7,,0.3
INCLUDE 'tmp_part2.inc'
ENDDATA
"""
INCLUDE_DECK = """CTRIA3,20,2,1,3,4
PSHELL,2,1,0.1,2
MAT1,2,1.e7,,0.3
CELAS2,30,1000.,5,1,6,1
"""


class TestElementGroups(unittest.TestCase):
    def test_ungrouped_elements(self):
        """
        Tests the 'Ungrouped Elements' group (exact 0-based indices)

         - unnamed properties/materials still get groups ('PID 1', 'MID 7 MAT1')
         - elements with no property/material/'$ group:' group (pid=0 and
           mid=0, e.g., CONM2/CELAS2) go into 'Ungrouped Elements'
         - nothing ungrouped -> no group
         - everything ungrouped -> no group (it'd be the 'main' group)
         - a '$ group:' takes its elements out of the ungrouped ones
         - a '$ group:' named 'Ungrouped Elements' keeps its name; the
           automatic one is renamed
        """
        log = SimpleLogger(level='error')
        element_ids = np.array([10, 20, 30, 40, 50])
        pids = np.array([1, 1, 0, 2, 0])
        mids = np.array([[7], [7], [0], [0], [0]])
        groups = get_element_groups(element_ids, pids, mids,
                                    property_names={2: 'PSHELL'}, material_names={7: 'MAT1'},
                                    model_groups={}, log=log)
        self.assertEqual(list(groups), ['PID 1', 'PID 2 PSHELL', 'MID 7 MAT1', UNGROUPED_NAME])
        np.testing.assert_array_equal(groups[UNGROUPED_NAME], [2, 4])

        pids_all = np.array([1, 1, 3, 2, 3])
        groups = get_element_groups(element_ids, pids_all, mids, {}, {}, {}, log)
        self.assertNotIn(UNGROUPED_NAME, groups)

        zeros = np.zeros(5, dtype='int64')
        groups = get_element_groups(element_ids, zeros, zeros[:, np.newaxis], {}, {}, {}, log)
        self.assertEqual(groups, {})

        # a '$ group:' takes its elements out of the ungrouped ones
        model_groups = {'masses': ModelGroup('masses', elements=[(30, 30, 1)])}
        groups = get_element_groups(element_ids, pids, mids, {}, {}, model_groups, log)
        np.testing.assert_array_equal(groups['masses'], [2])
        np.testing.assert_array_equal(groups[UNGROUPED_NAME], [4])

        # a '$ group:' with the same name keeps it
        model_groups = {UNGROUPED_NAME: ModelGroup(UNGROUPED_NAME, elements=[(10, 10, 1)])}
        groups = get_element_groups(element_ids, pids, mids, {}, {}, model_groups, log)
        np.testing.assert_array_equal(groups[UNGROUPED_NAME], [0])
        np.testing.assert_array_equal(groups[UNGROUPED_NAME + ' (group)'], [2, 4])


    def test_id_groups(self):
        """
        Tests get_id_groups (exact 0-based indices)

         - an element with two ids (MID1 != MID2) is in both groups
         - ids <= 0 aren't groups
         - more than nlimit ids -> no groups
        """
        log = SimpleLogger(level='error')
        mids = np.array([[1, 2], [1, 0], [0, 0]])
        groups = get_id_groups('MID', mids, {1: 'MAT1: steel'}, log)
        self.assertEqual(list(groups), ['MID 1 MAT1: steel', 'MID 2'])
        np.testing.assert_array_equal(groups['MID 1 MAT1: steel'], [0, 1])
        np.testing.assert_array_equal(groups['MID 2'], [0])
        self.assertEqual(get_id_groups('MID', mids, {}, log, nlimit=1), {})

    def test_model_browser_categories(self):
        """
        Tests the Model Browser categories of a deck with an INCLUDE
        (exact 0-based indices)

         - Property/Material get 'No Property'/'No Material' items, so every
           element is in an item
         - Element Type is the card type
         - Include File is the file the element is in (relative to the main
           deck); an unknown id is 'Unknown'
         - a model without file names (built in memory) has no Include File items
         - the lax card parser (used by the GUI) sets card.ifile like the strict one
        """
        log = SimpleLogger(level='error')
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_main.bdf')
            with open(bdf_filename, 'w') as bdf_file:
                bdf_file.write(MAIN_DECK)
            with open(os.path.join(dirname, 'tmp_part2.inc'), 'w') as inc_file:
                inc_file.write(INCLUDE_DECK)
            model = read_bdf(bdf_filename, xref=False, log=log)

            # the GUI's lax parser also records the file (CTRIA3 is a
            # _card_parser_prepare card, PSHELL is a _card_parser card)
            model_lax = BDF(log=log)
            model_lax.is_strict_card_parser = False
            model_lax.read_bdf(bdf_filename, xref=False)
            self.assertEqual(model_lax.elements[20].ifile, 1)
            self.assertEqual(model_lax.properties[2].ifile, 1)
            self.assertEqual(model_lax.elements[10].ifile, 0)

        element_ids = np.array([10, 20, 11, 30, 99])  # unsorted, like the GUI; 99 is unknown
        type_groups = get_bdf_element_type_groups(model, element_ids)
        self.assertEqual(sorted(type_groups), ['CELAS2', 'CQUAD4', 'CTRIA3', 'Unknown'])
        np.testing.assert_array_equal(type_groups['CQUAD4'], [0, 2])
        np.testing.assert_array_equal(type_groups['Unknown'], [4])

        file_groups = get_bdf_include_file_groups(model, element_ids)
        self.assertEqual(sorted(file_groups), ['Unknown', 'tmp_main.bdf', 'tmp_part2.inc'])
        np.testing.assert_array_equal(file_groups['tmp_main.bdf'], [0, 2])
        np.testing.assert_array_equal(file_groups['tmp_part2.inc'], [1, 3])

        self.assertEqual(get_bdf_include_file_children(model),
                         {'tmp_main.bdf': ['tmp_part2.inc']})
        model.active_filenames = []
        self.assertEqual(get_bdf_include_file_groups(model, element_ids), {})
        self.assertEqual(get_bdf_include_file_children(model), {})

        pids = np.array([1, 2, 1, 0, 0])
        mids = np.array([[1, 0], [1, 2], [1, 0], [0, 0], [0, 0]])
        categories = get_model_browser_categories(
            element_ids, pids, mids, {}, {}, {}, log)
        self.assertEqual(list(categories['Property']), ['PID 1', 'PID 2', 'No Property'])
        np.testing.assert_array_equal(categories['Property']['No Property'], [3, 4])
        self.assertEqual(list(categories['Material']), ['MID 1', 'MID 2', 'No Material'])
        np.testing.assert_array_equal(categories['Material']['MID 2'], [1])
        np.testing.assert_array_equal(categories['Material']['No Material'], [3, 4])
        self.assertEqual(categories['Model Group'], {})

    def test_include_file_children(self):
        """
        Tests get_bdf_include_file_children with nested INCLUDEs (exact)

         - main INCLUDEs a.inc and c.inc; a.inc INCLUDEs sub/b.inc
         - a parent lists its nested children (main -> a, b, c)
         - names are relative to the main deck (sub/b.inc), like the groups
         - files without INCLUDEs aren't keys
        """
        log = SimpleLogger(level='error')
        with tempfile.TemporaryDirectory() as dirname:
            os.makedirs(os.path.join(dirname, 'sub'))
            files = {
                'tmp_main.bdf': 'SOL 103\nCEND\nBEGIN BULK\nINCLUDE a.inc\n'
                                'INCLUDE c.inc\nGRID,1,,0.,0.,0.\nENDDATA\n',
                'a.inc': 'INCLUDE sub/b.inc\nGRID,2,,1.,0.,0.\n',
                os.path.join('sub', 'b.inc'): 'GRID,3,,2.,0.,0.\n',
                'c.inc': 'GRID,4,,3.,0.,0.\n',
            }
            for filename, text in files.items():
                with open(os.path.join(dirname, filename), 'w') as file_obj:
                    file_obj.write(text)
            model = read_bdf(os.path.join(dirname, 'tmp_main.bdf'), xref=False, log=log)
        b_inc = os.path.join('sub', 'b.inc')
        children = get_bdf_include_file_children(model)
        self.assertEqual(children, {'tmp_main.bdf': ['a.inc', 'c.inc', b_inc],
                                    'a.inc': [b_inc]})

    def test_femap_and_patran_comment_names_bdf_and_bdfv(self):
        """
        Tests that BDF (Nastran) and vectorized BDF (NastranV) produce the exact
        same property/material group names and Model Browser categories for both
        Femap and Patran formatted comments.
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
        log = SimpleLogger(level='error')
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'femap_patran_opti.bdf')
            with open(bdf_filename, 'w') as bdf_file:
                bdf_file.write(deck)
            model_bdf = read_bdf(bdf_filename, xref=False, log=log)
            model_bdfv = BDFV(log=log)
            model_bdfv.read_bdf(bdf_filename)

        prop_names_bdf = get_bdf_property_names(model_bdf)
        mat_names_bdf = get_bdf_material_names(model_bdf)
        prop_names_bdfv = get_bdfv_property_names(model_bdfv)
        mat_names_bdfv = get_bdfv_material_names(model_bdfv)

        expected_props = {
            1: 'PSHELL: femap_skin',
            2: 'PSHELL: patran_plate',
            3: 'PSHELL: opti_panel',
        }
        expected_mats = {
            1: 'MAT1: Al_7075',
            2: 'MAT1: Aluminum_Patran',
            3: 'MAT1: Al Alloy (Elastic)',
        }
        self.assertEqual(prop_names_bdf, expected_props)
        self.assertEqual(mat_names_bdf, expected_mats)
        self.assertEqual(prop_names_bdfv, expected_props)
        self.assertEqual(mat_names_bdfv, expected_mats)

        element_ids = np.array([10, 20, 30])
        pids = np.array([1, 2, 3])
        mids = np.array([[1], [2], [3]])
        groups, categories = get_element_groups_and_categories(
            element_ids, pids, mids, prop_names_bdf, mat_names_bdf, {}, log)
        self.assertEqual(
            list(groups),
            ['PID 1 PSHELL: femap_skin', 'PID 2 PSHELL: patran_plate',
             'PID 3 PSHELL: opti_panel',
             'MID 1 MAT1: Al_7075', 'MID 2 MAT1: Aluminum_Patran',
             'MID 3 MAT1: Al Alloy (Elastic)'])
        self.assertEqual(
            list(categories['Property']),
            ['PID 1 PSHELL: femap_skin', 'PID 2 PSHELL: patran_plate',
             'PID 3 PSHELL: opti_panel'])
        self.assertEqual(
            list(categories['Material']),
            ['MID 1 MAT1: Al_7075', 'MID 2 MAT1: Aluminum_Patran',
             'MID 3 MAT1: Al Alloy (Elastic)'])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
