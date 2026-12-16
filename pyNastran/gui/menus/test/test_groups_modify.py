"""no special requirements"""
import colorsys
import unittest
import numpy as np

from pyNastran.gui.menus.groups_modify.groups import (
    Group, NodeGroup, _get_collapsed_text, get_random_group_colors,
    relative_luminance, contrast_ratio)
from pyNastran.gui.menus.groups_modify.utils import get_groups_sorted_by_name

class TestGroupsModify(unittest.TestCase):
    def test_groups_1(self):
        nodes_dict = {'node_str': '', 'nodes_pound': '100',}
        data = {
            'font_size' : 8,
            0 : Group(name='main', element_str='1:#', elements_pound='103', **nodes_dict, editable=False),
            1 : Group(name='wing', element_str='1:10', elements_pound='103', **nodes_dict, editable=True),
            2 : Group(name='fuselage1', element_str=[3, 33], elements_pound='103', **nodes_dict, editable=True),
            3 : Group(name='fuselage2', element_str='50:60', elements_pound='103', **nodes_dict, editable=True),
            4 : Group(name='fuselage3', element_str='50:60', elements_pound='103', node_str=[1,2,3], nodes_pound='103', editable=True),
        }
        assert np.array_equal(data[1].element_ids, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
        assert np.array_equal(data[4].node_ids, [1, 2, 3])
        str(data[4])

        data[3].element_ids = np.array([24, 29, 28], dtype='int32')
        assert np.array_equal(data[3].element_ids, [24, 28, 29])
        data[3].node_ids = np.array([4, 9, 8], dtype='int32')
        assert np.array_equal(data[3].node_ids, [4, 8, 9])

        groups = get_groups_sorted_by_name(data)
        assert groups == ['main', 'wing',
                          'fuselage1', 'fuselage2', 'fuselage3',], groups

    def test_groups_2(self):
        data = {
            'font_size': 8,
            0: NodeGroup(name='main', node_str='1:#', nodes_pound='103', editable=False),
            1: NodeGroup(name='wing', node_str='1:10', nodes_pound='103', editable=True),
            2: NodeGroup(name='fuselage1', node_str='50:60', nodes_pound='103', editable=True),
            3: NodeGroup(name='fuselage2', node_str='50:60', nodes_pound='103', editable=True),
            4: NodeGroup(name='fuselage3', node_str='50:60', nodes_pound='103', editable=True),
            5: NodeGroup(name='fuselage13', node_str=[1,2,3], nodes_pound='103', editable=True),
        }
        assert np.array_equal(data[1].node_ids, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
        assert np.array_equal(data[5].node_ids, [1, 2, 3])
        data[5].node_ids = np.array([4, 9, 8], dtype='int32')
        assert np.array_equal(data[5].node_ids, [4, 8, 9])
        print(data[5])
        str(data[4])

        groups = get_groups_sorted_by_name(data)
        assert groups == ['main', 'wing',
                          'fuselage1', 'fuselage2', 'fuselage3', 'fuselage13'], groups

    def test_random_group_colors(self):
        """
        Tests get_random_group_colors

         - n colors, each RGB in [0, 1] and accepted by Group.set_display
         - the same seed gives the same colors (exact)
         - golden-ratio hue stepping: hues of neighboring colors differ by
           >= 0.2 (of the color wheel), so they're distinguishable
        """
        colors = get_random_group_colors(12, rng=np.random.default_rng(42))
        self.assertEqual(len(colors), 12)
        group = Group(name='wing', element_str='1:10', elements_pound='103',
                      node_str='', nodes_pound='100')
        for color in colors:
            self.assertEqual(len(color), 3)
            self.assertTrue(all(0.0 <= colori <= 1.0 for colori in color), color)
            group.set_display(color=color)
            self.assertEqual(group.color, color)

        colors2 = get_random_group_colors(12, rng=np.random.default_rng(42))
        self.assertEqual(colors, colors2)

        hues = [colorsys.rgb_to_hsv(*color)[0] for color in colors]
        for hue1, hue2 in zip(hues[:-1], hues[1:]):
            dhue = abs(hue2 - hue1)
            dhue = min(dhue, 1.0 - dhue)
            self.assertGreaterEqual(dhue, 0.2)
        self.assertEqual(get_random_group_colors(0), [])

    def test_random_group_colors_background(self):
        """
        Tests that get_random_group_colors avoids the background colors

         - white, black, and the default gray (light slate gray) backgrounds:
           every color has a luminance contrast >= min_contrast=1.6
         - the hue is kept (so the groups stay distinguishable); tol=1e-6
         - pure yellow on white fails (contrast ~1.07) -> the check matters
         - black -> white gradient (can't pass both): no crash, colors are
           valid, and the worst-case contrast is the best possible (~2.0)
        """
        self.assertAlmostEqual(contrast_ratio(relative_luminance((1., 1., 1.)),
                                              relative_luminance((0., 0., 0.))), 21.0)
        self.assertLess(contrast_ratio(relative_luminance((1., 1., 0.)),
                                       relative_luminance((1., 1., 1.))), 1.1)

        white = (1.0, 1.0, 1.0)
        black = (0.0, 0.0, 0.0)
        gray = (119/255., 136/255., 153/255.)
        for background in (white, black, gray):
            colors0 = get_random_group_colors(40, rng=np.random.default_rng(3))
            colors = get_random_group_colors(40, rng=np.random.default_rng(3),
                                             avoid_colors=[background])
            lum_background = relative_luminance(background)
            for color0, color in zip(colors0, colors):
                contrast = contrast_ratio(relative_luminance(color), lum_background)
                self.assertGreaterEqual(contrast, 1.6, (background, color))
                hue0 = colorsys.rgb_to_hsv(*color0)[0]
                hue = colorsys.rgb_to_hsv(*color)[0]
                self.assertAlmostEqual(hue0, hue, delta=1e-6)

        colors = get_random_group_colors(10, rng=np.random.default_rng(3),
                                         avoid_colors=[black, white])
        for color in colors:
            self.assertTrue(all(0.0 <= colori <= 1.0 for colori in color), color)
            lum = relative_luminance(color)
            worst = min(contrast_ratio(lum, 0.0), contrast_ratio(lum, 1.0))
            self.assertGreater(worst, 1.5)


if __name__ == '__main__':
    unittest.main()
