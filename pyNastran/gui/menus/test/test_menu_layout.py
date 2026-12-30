"""tests pyNastran.gui.menus.menu_layout (no Qt)"""
import unittest

from pyNastran.gui.menus.menu_layout import check_layout, clean_separators, get_menu_key


class TestMenuLayout(unittest.TestCase):
    def test_menu_layout(self) -> None:
        """
        Tests the menu layout helpers (exact checks, no tolerances):
         - get_menu_key: built-in names in any case/with '&' -> the key;
           'main' -> 'window'; other text is a new menu, kept as is
         - clean_separators: leading/trailing/repeated '' are dropped
         - check_layout: dicts of lists of str/submenus pass; others raise TypeError
        """
        self.assertEqual(get_menu_key('&View'), 'view')
        self.assertEqual(get_menu_key('&Model'), 'model')
        self.assertEqual(get_menu_key('TOOLBAR'), 'toolbar')
        self.assertEqual(get_menu_key('main'), 'window')
        self.assertEqual(get_menu_key('My Tools'), 'My Tools')

        self.assertEqual(clean_separators(['', 'a', '', '', 'b', '']), ['a', '', 'b'])
        self.assertEqual(clean_separators(['', '']), [])
        self.assertEqual(clean_separators([['Sub', 'a'], '', 'b']), [['Sub', 'a'], '', 'b'])

        layout = {'view': ['a', '', ['Sub', 'b', 'c']], 'My Menu': []}
        self.assertIs(check_layout(layout), layout)
        for bad in (['view'], {'view': ('a',)}, {'': []}, {'view': [1]},
                    {'view': [[]]}, {'view': [['Sub', 2]]}):
            with self.subTest(bad=bad):
                with self.assertRaises(TypeError):
                    check_layout(bad)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
