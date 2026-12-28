"""
tests the Contact / Glue display (nastran and nastranv)
"""
import os
import tempfile
import unittest

import numpy as np

import pyNastran
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.menus.contact_display.contact_display import (
    get_element_faces, CONTACT_HIGHLIGHT_NAME)

PKG_PATH = pyNastran.__path__[0]
CONTACT_DECK = os.path.join(PKG_PATH, '..', 'models', 'contact', '2bars_shell_s-contact.dat')

#: glue: plate 1 (BSURF 1) to plates 2-3 (BCPROP 2 -> PSHELL 2) and a CHEXA face (BSURFS 3)
GLUE_DECK = """SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
GRID,5,,2.,0.,0.
GRID,6,,2.,1.,0.
GRID,7,,0.,0.,1.
GRID,8,,1.,0.,1.
GRID,9,,1.,1.,1.
GRID,10,,0.,1.,1.
CQUAD4,1,1,1,2,3,4
CQUAD4,2,2,2,5,6,3
CTRIA3,3,2,1,2,8
CHEXA,4,3,1,2,3,4,7,8
,9,10
PSHELL,1,1,0.1
PSHELL,2,1,0.1
PSOLID,3,1
MAT1,1,1.0e7,,0.3
BSURF,1,1
BCPROP,2,2
BSURFS,3,,,,4,7,8,9
BGSET,10,1,2,0.1,,,,,
,,1,3
ENDDATA
"""


class TestContactDisplay(unittest.TestCase):
    def test_get_element_faces(self):
        """
        Tests get_element_faces (exact)

         - a shell is its corners
         - a solid face through 3 grids; every face without the grids
         - grids that aren't on one face -> no face
        """
        quad = get_element_faces('CQUAD4', np.array([1, 2, 3, 4]))
        self.assertEqual([face.tolist() for face in quad], [[1, 2, 3, 4]])
        hexa = np.array([1, 2, 3, 4, 7, 8, 9, 10])
        faces = get_element_faces('CHEXA', hexa, np.array([7, 8, 9]))
        self.assertEqual([face.tolist() for face in faces], [[7, 8, 9, 10]])
        self.assertEqual(len(get_element_faces('CHEXA', hexa)), 6)
        self.assertEqual(len(get_element_faces('CTETRA', np.array([1, 2, 3, 4]))), 4)
        self.assertEqual(get_element_faces('CHEXA', hexa, np.array([1, 9, 3])), [])

    def test_contact_display_gui(self):
        """
        Tests the Contact / Glue dialog on both formats (exact)

         - glue deck: BGSET 10 has 2 pairs (1->2, 1->3); BSURF 1 is 1 face,
           BCPROP 2 is the 2 PSHELL 2 shells, BSURFS 3 is the CHEXA top face
           (nastran; nastranv has no G1-G3, so all 6 faces)
         - Show All draws every face; Show Selected one pair; Clear removes them
         - NX contact deck: BCTSET 101 (BSURF shells -> BSURFS solid faces)
        """
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_glue.bdf')
            with open(bdf_filename, 'w') as bdf_file:
                bdf_file.write(GLUE_DECK)

            for geometry_format, nhexa_faces in [('nastran', 1), ('nastranv', 6)]:
                gui = create_headless_gui(400, 300, default_settings=True)
                gui.on_load_geometry(bdf_filename, geometry_format=geometry_format)
                contact = gui.contact_display_obj
                pairs = [(pair.kind, pair.set_id, pair.source_id, pair.target_id)
                         for pair in contact.pairs]
                self.assertEqual(pairs, [('glue', 10, 1, 2), ('glue', 10, 1, 3)],
                                 msg=geometry_format)
                self.assertEqual(len(contact.regions[1].faces), 1)
                self.assertEqual(contact.regions[2].element_ids.tolist(), [2, 3])
                self.assertEqual(len(contact.regions[3].faces), nhexa_faces)
                if geometry_format == 'nastran':
                    self.assertEqual(contact.regions[3].faces[0].tolist(), [7, 8, 9, 10])

                window = contact.show_menu()
                self.assertEqual(window.table.rowCount(), 2)
                self.assertEqual(window.table.item(1, 4).text(), str(1 + nhexa_faces))
                self.assertEqual(window.on_show_all(), 2 * 1 + 2 + nhexa_faces)
                self.assertIn(CONTACT_HIGHLIGHT_NAME, gui.mark_actions.highlights)
                window.table.selectRow(0)
                self.assertEqual(window.on_show_selected(), 1 + 2)
                window.label_checkbox.setChecked(True)
                self.assertEqual(window.on_show_selected(), 1 + 2)
                contact.clear_display()
                self.assertNotIn(CONTACT_HIGHLIGHT_NAME, gui.mark_actions.highlights)
                window.close()

        for geometry_format in ['nastran', 'nastranv']:
            gui = create_headless_gui(400, 300, default_settings=True)
            gui.on_load_geometry(CONTACT_DECK, geometry_format=geometry_format)
            contact = gui.contact_display_obj
            pairs = [(pair.kind, pair.set_id, pair.source_id, pair.target_id)
                     for pair in contact.pairs]
            self.assertEqual(pairs, [('contact', 101, 1, 2)], msg=geometry_format)
            self.assertEqual(contact.regions[1].card_type, 'BSURF')
            self.assertEqual(len(contact.regions[1].faces), 80)
            self.assertGreater(len(contact.regions[2].faces), 0)
            self.assertGreater(contact.show_pairs(), 80)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
