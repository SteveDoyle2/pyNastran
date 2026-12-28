from io import StringIO
from pathlib import Path
import unittest

import pyNastran
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.cards.aero.zaero_model import ZAERO, ZAERO_CARD_SPECS

PKG_PATH = Path(pyNastran.__path__[0])
EXAMPLES_DIR = PKG_PATH / 'bdf' / 'cards' / 'aero' / 'examples'


class TestVectorZaero(unittest.TestCase):
    def test_lazy_init_for_nastran_mode(self):
        """Standard MSC/NX models keep the lightweight Zona null-object."""
        model = BDF(debug=False, mode='msc')
        self.assertFalse(isinstance(model.zaero, ZAERO))
        self.assertFalse(model.zaero.has_cards)
        self.assertEqual(model.zaero.card_names, frozenset())

        model.set_as_zaero()
        self.assertIsInstance(model.zaero, ZAERO)
        self.assertTrue(model.is_zaero)
        self.assertIn('AEROZ', model.cards_to_read)
        self.assertIn('TRIM', model._card_parser)
        self.assertEqual(model._card_parser['TRIM'][0].__name__, 'TRIM_ZAERO')

    def test_zaero_read_and_write_examples(self):
        """Read, validate, and write all 11 real ZAERO example decks."""
        example_files = [
            EXAMPLES_DIR / 'flutter' / 'case1' / 'ha145e.inp',
            EXAMPLES_DIR / 'flutter' / 'case2' / 'crop.inp',
            EXAMPLES_DIR / 'flutter' / 'case3' / 'ha145fb.inp',
            EXAMPLES_DIR / 'flutter' / 'case4' / 'ha145g.inp',
            EXAMPLES_DIR / 'trim' / 'case1' / 'ha144d.inp',
            EXAMPLES_DIR / 'gloads' / 'case1' / 'kussner.inp',
            EXAMPLES_DIR / 'gloads' / 'case2' / 'gbj_dgust.inp',
            EXAMPLES_DIR / 'mloads' / 'case1' / 'm144open.inp',
            EXAMPLES_DIR / 'mloads' / 'case2' / 'm144clos.inp',
            EXAMPLES_DIR / 'ase' / 'case1' / 'cropase.inp',
            EXAMPLES_DIR / 'ase' / 'case2' / 'gafa.inp',
        ]
        for bdf_filename in example_files:
            with self.subTest(file=str(bdf_filename.relative_to(EXAMPLES_DIR))):
                model = read_bdf(bdf_filename, validate=True, xref=False,
                                 debug=False, mode='zaero')
                self.assertIsInstance(model.zaero, ZAERO)
                self.assertTrue(model.zaero.has_cards)
                self.assertGreater(len(model.zaero.card_counts()), 0)

                # Overridden Nastran cards must stay out of vectorized Nastran containers
                self.assertEqual(model.trim.n, 0)
                self.assertEqual(model.flutter.n, 0)
                self.assertEqual(model.spline1.n, 0)
                self.assertEqual(model.spline2.n, 0)
                self.assertEqual(model.spline3.n, 0)

                # Write succeeds and emits ZAERO sections
                buf = StringIO()
                model.write_bdf(buf, close=False)
                text = buf.getvalue()
                self.assertIn('$ZAERO ', text)

                # clear() resets every container in the registry
                model.zaero.clear()
                self.assertFalse(model.zaero.has_cards)
                self.assertEqual(model.zaero.card_counts(), {})

    def test_zaero_roundtrip(self):
        """Full read -> write -> read round-trip preserves all ZAERO & CAERO7 card counts."""
        bdf_filename = EXAMPLES_DIR / 'ase' / 'case1' / 'cropase.inp'
        model = read_bdf(bdf_filename, validate=True, xref=False,
                         debug=False, mode='zaero')
        counts_in = model.zaero.card_counts()
        self.assertGreater(len(counts_in), 5)

        buf = StringIO()
        model.write_bdf(buf, close=False)
        buf.seek(0)
        model2 = read_bdf(buf, validate=True, xref=False,
                          debug=False, mode='zaero')
        self.assertEqual(model2.zaero.card_counts(), counts_in)
        self.assertEqual(model2.caero7.n, model.caero7.n)

    def test_registry_specs_unique_card_names(self):
        names = [spec.card_name for spec in ZAERO_CARD_SPECS]
        self.assertEqual(len(names), len(set(names)))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
