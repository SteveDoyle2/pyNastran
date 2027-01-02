from pathlib import Path
import unittest

import pyNastran

PKG_PATH = Path(pyNastran.__path__[0])
EXAMPLES_DIR = PKG_PATH / 'bdf' / 'cards' / 'aero' / 'examples'


class TestVectorZaeroGui(unittest.TestCase):
    def test_zaero_vectorized_gui(self):
        """Load ZAERO decks (structural+aero and pure-aero) into NastranV GUI."""
        from pyNastran.gui.testing_methods import FakeGUIMethods
        from pyNastran.bdfv.nastranv_io import NastranV

        class _ZaeroGUI(NastranV, FakeGUIMethods):
            def __init__(self):
                FakeGUIMethods.__init__(self, inputs={'debug': False})
                NastranV.__init__(self, self)
                self.build_fmts(['nastranv'], stop_on_failure=True)

        # 1. Structural + aero deck (auto-detected without passing mode)
        gui = _ZaeroGUI()
        gui.stop_on_failure = True
        gui.load_nastranv_geometry(str(EXAMPLES_DIR / 'flutter' / 'case1' / 'ha145e.inp'))
        self.assertTrue(gui.model.is_zaero)
        self.assertIn('caero', gui.alt_grids)
        self.assertGreater(gui.alt_grids['caero'].GetNumberOfCells(), 0)
        gui.cycle_results()
        gui.on_rcycle_results()

        # 2. Pure-aero deck with 0 GRID cards + CAERO7 + BODY7
        gui2 = _ZaeroGUI()
        gui2.stop_on_failure = True
        gui2.load_nastranv_geometry(str(EXAMPLES_DIR / 'gloads' / 'case2' / 'gbj_dgust.inp'))
        self.assertTrue(gui2.model.is_zaero)
        self.assertEqual(gui2.model.grid.n, 0)
        self.assertIn('caero', gui2.alt_grids)
        self.assertGreater(gui2.alt_grids['caero'].GetNumberOfCells(), 0)
        self.assertIn('zaero_body7', gui2.alt_grids)
        self.assertGreater(gui2.alt_grids['zaero_body7'].GetNumberOfCells(), 0)

        # 3. ASE deck with structural + CAERO7 + BODY7
        gui3 = _ZaeroGUI()
        gui3.stop_on_failure = True
        gui3.load_nastranv_geometry(str(EXAMPLES_DIR / 'ase' / 'case1' / 'cropase.inp'))
        self.assertTrue(gui3.model.is_zaero)
        self.assertIn('caero', gui3.alt_grids)
        self.assertGreater(gui3.alt_grids['caero'].GetNumberOfCells(), 0)
        self.assertIn('zaero_body7', gui3.alt_grids)
        self.assertGreater(gui3.alt_grids['zaero_body7'].GetNumberOfCells(), 0)
        gui3.cycle_results()
        gui3.on_rcycle_results()

        # 4. ASE deck with CAERO7 + AESURFZ control surfaces
        gui4 = _ZaeroGUI()
        gui4.stop_on_failure = True
        gui4.load_nastranv_geometry(str(EXAMPLES_DIR / 'ase' / 'case2' / 'gafa.inp'))
        self.assertTrue(gui4.model.is_zaero)
        self.assertIn('caero', gui4.alt_grids)
        aesurfz_actors = [k for k in gui4.alt_grids if k.startswith('aesurfz_')]
        self.assertGreater(len(aesurfz_actors), 0)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
