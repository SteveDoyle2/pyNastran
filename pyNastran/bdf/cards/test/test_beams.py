"""
tests:
  - CBEAM, PBEAM, PBEAML, PBCOMP, PBMSECT
  - CBEAM3, PBEAM3

"""
import os
import tempfile
import unittest
from typing import Optional
from itertools import count

import numpy as np

try:
    import matplotlib
    IS_MATPLOTLIB = True
except ModuleNotFoundError:  # pragma: no cover
    IS_MATPLOTLIB = False

if IS_MATPLOTLIB:
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

from pyNastran.bdf.bdf import BDF, BDFCard, PBEAM, PBEND, PBMSECT, PBRSECT, read_bdf
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.cards.test.utils import save_load_deck, IS_H5PY
from pyNastran.bdf.cards.properties.bars import get_beam_sections
from pyNastran.bdf.mesh_utils.mass_properties import mass_properties, mass_properties_nsm


class TestBeams(unittest.TestCase):

    def test_3d_section_axis_placement(self):
        """
        The 3D PBARL/PBEAML sections (pyNastranGUI, *_faces) put the element
        axis where Nastran does: the centroid for a CBAR (origin='centroid')
        and the shear center for a CBEAM (origin='shear_center').  Also: an
        in-memory model (add_* cards) reports its CBEAMs from
        get_card_ids_by_card_types (card_count is only set by read_bdf).

        Tolerances
        ----------
        - outline area vs PBARL.Area(): rel 1e-12 (ROD/TUBE are 17-gons: 3%)
        - every solid rectangle of the shear-center model is inside the
          outline (orientation of the drawn section vs the solved one)
        - centroid/shear center at the origin: 1e-12 of the largest DIM
        - CHAN: textbook e = 3 b^2 tf / (6 b tf + h tw) from the web
          midline (tw != tf), abs 1e-12
        """
        from pyNastran.bdf.cards.elements.beam_connectivity import (
            move_section_origins, _polygon_centroid, chan_faces)
        from pyNastran.bdf.cards.properties.bars import (
            _section_rectangles_walls, section_shear_center)
        from pyNastran.converters.nastran.gui.beams3d import BEAM_SETUP_MAP

        def polygon_area(yz: np.ndarray) -> float:
            y = yz[:, 0]
            z = yz[:, 1]
            return abs((y * np.roll(z, -1) - np.roll(y, -1) * z).sum()) / 2.

        def is_inside(yz: np.ndarray, point: np.ndarray) -> bool:
            """even-odd ray casting"""
            y, z = point
            inside = False
            for (y1, z1), (y2, z2) in zip(yz, np.roll(yz, -1, axis=0)):
                if (z1 > z) != (z2 > z):
                    if y < y1 + (z - z1) * (y2 - y1) / (z2 - z1):
                        inside = not inside
            return inside

        sections = {
            'ROD': [0.05], 'TUBE': [0.05, 0.04], 'BAR': [0.05, 0.1],
            'BOX': [0.1, 0.2, 0.01, 0.01],
            'I': [0.2, 0.1, 0.12, 0.01, 0.015, 0.02],
            'I1': [0.045, 0.01, 0.17, 0.2],
            'H': [0.1, 0.02, 0.2, 0.03],
            'CHAN': [0.08, 0.15, 0.012, 0.006],
            'CHAN1': [0.05, 0.004, 0.12, 0.14],
            'T': [0.1, 0.2, 0.015, 0.01],
            'T1': [0.2, 0.1, 0.01, 0.015],
            'T2': [0.05, 0.03, 0.01, 0.008],
            'L': [0.15, 0.08, 0.006, 0.01],
            'Z': [0.045, 0.01, 0.17, 0.2],
            'HEXA': [0.02, 0.1, 0.06],
            'HAT': [0.06, 0.004, 0.08, 0.02],
        }
        assert set(sections) == set(BEAM_SETUP_MAP), set(BEAM_SETUP_MAP) - set(sections)
        model = BDF(debug=None)
        model.add_mat1(1, 7e10, 2.7e10, None)
        for pid, (beam_type, dim) in enumerate(sections.items(), start=1):
            atol = 1e-12 * max(dim)
            unused_faces, points1, points2 = BEAM_SETUP_MAP[beam_type](dim, dim)
            area = model.add_pbarl(pid, 1, beam_type, dim).Area()
            if beam_type not in ('ROD', 'TUBE', 'BOX'):  # single perimeter
                outline = points1[:, 1:] - _polygon_centroid(points1[:, 1:])
                assert np.allclose(polygon_area(outline), area, rtol=1e-12), beam_type
            if beam_type not in ('ROD', 'TUBE', 'BAR', 'BOX', 'H', 'I1', 'Z', 'HEXA'):
                rects = np.array(_section_rectangles_walls(beam_type, dim)[0])
                rect_area = (rects[:, 1] - rects[:, 0]) * (rects[:, 3] - rects[:, 2])
                yc = (rect_area * (rects[:, 0] + rects[:, 1])).sum() / (2. * area)
                zc = (rect_area * (rects[:, 2] + rects[:, 3])).sum() / (2. * area)
                for y0, y1, z0, z1 in rects:
                    for fy, fz in ((0.5, 0.5), (0.1, 0.1), (0.9, 0.9), (0.1, 0.9), (0.9, 0.1)):
                        point = [y0 + fy * (y1 - y0) - yc, z0 + fz * (z1 - z0) - zc]
                        assert is_inside(outline, point), (beam_type, point)

            for origin in ('centroid', 'shear_center'):
                p1, p2 = move_section_origins(beam_type, points1, points2, dim, dim, origin=origin)
                expected = [0., 0.]
                if origin == 'shear_center':
                    # centroid relative to the shear center
                    expected = -section_shear_center(beam_type, dim)
                for points in (p1, p2):
                    if beam_type in ('ROD', 'TUBE', 'BAR', 'BOX'):
                        # doubly symmetric; the circles repeat their first point
                        centroid = (points[:, 1:].min(axis=0) + points[:, 1:].max(axis=0)) / 2.
                    else:
                        centroid = _polygon_centroid(points[:, 1:])
                    assert np.allclose(centroid, expected, rtol=0., atol=atol), (
                        beam_type, origin, centroid, expected)

        # CHAN on a CBEAM: the shear center is e behind the web midline
        bflange, hall, tweb, tflange = dim = [0.08, 0.15, 0.012, 0.006]
        b = bflange - tweb / 2.
        h = hall - tflange
        e = 3. * b**2 * tflange / (6. * b * tflange + h * tweb)
        xform = np.eye(3)
        zero = np.zeros(3)
        unused_faces, points = chan_faces(zero, np.array([1., 0., 0.]), xform, dim, dim,
                                          origin='shear_center')
        np.testing.assert_allclose(points[:, 2].min(), e - tweb / 2., atol=1e-12)
        np.testing.assert_allclose(points[:, 2].max(), e - tweb / 2. + bflange, atol=1e-12)
        np.testing.assert_allclose([points[:, 1].min(), points[:, 1].max()],
                                   [-hall / 2., hall / 2.], atol=1e-12)
        with self.assertRaises(ValueError):
            chan_faces(zero, zero, xform, dim, dim, origin='bad')

        model = BDF(debug=None)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_cbeam(10, 1, [1, 2], [0., 1., 0.], None)
        out = model.get_card_ids_by_card_types(['CBAR', 'CBEAM'])
        self.assertEqual(out, {'CBAR': [], 'CBEAM': [10]})
    """
    tests:
      - CBEAM, PBEAM, PBEAML, PBCOMP, PBMSECT
      - CBEAM3, PBEAM3

    """
    def test_pbeam_continuation(self):
        """a buggy PBEAM unless you add a trailing +"""
        nastran_model = BDF()
        pbeam = nastran_model.add_pbeam(
            1001, 1,
            [0., 1.],
            ['YES', 'YES'],
            [10., 10.],
            [50., 50.],
            [55., 55.],
            [0., 0.],
            [30., 30.])
        print(pbeam)
        #print(pbeam.write_card_16())
        x = 1

    def test_pbeam_01(self):
        """tests a nasty PBEAM"""
        lines = [
            'PBEAM,39,6,2.9,3.5,5.97',
            '     ,  , ,2.0,-4.0',
            '     ,YES,1.0,5.3,56.2,78.6',
            '     ,   ,   ,2.5,-5.0',
            '     ,   ,   ,1.1,    ,2.1,,0.21',
            '     ,   ,   ,   ,    ,0.5,,0.0',
        ]
        bdf = BDF(debug=False)
        card = bdf._process_card(lines)
        #print(print_card_8(card))
        cardi = BDFCard(card)
        card2 = PBEAM.add_card(cardi)
        fields = card2.raw_fields()

        lines_expected = [
            'PBEAM         39       6     2.9     3.5    5.97      0.      0.      0.',
            '              0.      0.      2.     -4.      0.      0.      0.      0.',
            '             YES      1.     5.3    56.2    78.6      0.      0.      0.',
            '              0.      0.     2.5     -5.      0.      0.      0.      0.',
            '              1.      1.     1.1      0.     2.1     2.1     .21     .21',
            '              0.      0.      0.      0.      .5      0.      0.      0.'
        ]
        self._compare(fields, lines_expected)

    def _compare(self, fields, lines_expected):
        msg = print_card_8(fields).rstrip()
        lines_actual = msg.rstrip().split('\n')
        msg_a = '\n%s\n\n%s\n' % ('\n'.join(lines_expected), msg)
        msg_a += 'nlines_actual=%i nlines_expected=%i' % (len(lines_actual), len(lines_expected))
        self.assertEqual(len(lines_actual), len(lines_expected), msg_a)
        for i, actual, expected in zip(count(), lines_actual, lines_expected):
            actual = str(actual)
            expected = str(expected)
            msg = msg_a + '\ni=%s' % i + '\nactual   = %r\n' % actual
            msg += 'expected = %r' % expected
            self.assertEqual(actual, expected, msg)

    def test_pbeam_02(self):
        """tests a nasty PBEAM"""
        bdf = BDF(debug=False)
        lines = [
            'PBEAM,39,6,2.9,3.5,5.97',
            '     ,  , ,2.0,-4.0',
            '     ,YES,1.0,5.3,56.2,78.6',
            '     ,   ,   ,2.5,-5.0',
            #'     ,YES,1.0,5.3,56.2,78.6',
            #'     ,   ,   ,2.5,-5.0',
            #'     ,YES,1.0,5.3,56.2,78.6',
            #'     ,   ,   ,2.5,-5.0',
            '     ,   ,   ,1.1,    ,2.1,,0.21',
            '     ,   ,   ,   ,    ,0.5,,0.0',
        ]

        card = bdf._process_card(lines)
        cardi = BDFCard(card)
        card2 = PBEAM.add_card(cardi)
        fields = card2.raw_fields()

        lines_expected = [
            'PBEAM         39       6     2.9     3.5    5.97      0.      0.      0.',
            '              0.      0.      2.     -4.      0.      0.      0.      0.',
            '             YES      1.     5.3    56.2    78.6      0.      0.      0.',
            '              0.      0.     2.5     -5.      0.      0.      0.      0.',
            #'             YES      1.     5.3    56.2    78.6      0.      0.      0.',
            #'              0.      0.     2.5     -5.      0.      0.      0.      0.',
            #'             YES      1.     5.3    56.2    78.6      0.      0.      0.',
            #'              0.      0.     2.5     -5.      0.      0.      0.      0.',
            '              1.      1.     1.1      0.     2.1     2.1     .21     .21',
            '              0.      0.      0.      0.      .5      0.      0.      0.'
        ]
        self._compare(fields, lines_expected)

    def test_pbeam_03(self):
        """tests a nasty PBEAM"""
        bdf = BDF(debug=False)
        lines = [
            'PBEAM,39,6,2.9,3.5,5.97',
            '     ,  , ,2.0,-4.0',
            '     ,YES,1.0,5.3,56.2,78.6',
            '     ,   ,   ,2.5,-5.0',
            '     ,   ,   ,1.1,    ,2.1,,0.21',
            '     ,   ,   ,   ,    ,0.5,,0.0',
        ]

        card = bdf._process_card(lines)
        cardi = BDFCard(card)
        card2 = PBEAM.add_card(cardi)
        fields = card2.raw_fields()

        lines_expected = [
            'PBEAM         39       6     2.9     3.5    5.97      0.      0.      0.',
            '              0.      0.      2.     -4.      0.      0.      0.      0.',
            '             YES      1.     5.3    56.2    78.6      0.      0.      0.',
            '              0.      0.     2.5     -5.      0.      0.      0.      0.',
            '              1.      1.     1.1      0.     2.1     2.1     .21     .21',
            '              0.      0.      0.      0.      .5      0.      0.      0.',
        ]
        self._compare(fields, lines_expected)

    def test_pbeam_04(self):
        """tests a nasty PBEAM"""
        bdf = BDF(debug=False)
        lines = [
            'PBEAM,39,6,2.9,3.5,5.97',
            '     ,  , ,2.0,-4.0',
            '     ,   ,   ,1.1,    ,2.1,,0.21',
            '     ,   ,   ,   ,    ,0.5,,0.0',
        ]

        card = bdf._process_card(lines)
        cardi = BDFCard(card)
        card2 = PBEAM.add_card(cardi)
        fields = card2.raw_fields()
        lines_expected = [
            'PBEAM         39       6     2.9     3.5    5.97      0.      0.      0.',
            '              0.      0.      2.     -4.      0.      0.      0.      0.',
            '              1.      1.     1.1      0.     2.1     2.1     .21     .21',
            '              0.      0.      0.      0.      .5      0.      0.      0.',
        ]
        self._compare(fields, lines_expected)

    def test_pbeam_05(self):
        """tests a nasty PBEAM"""
        bdf = BDF(debug=False)
        lines = [
            'PBEAM,39,6,2.9,3.5,5.97',
            '     ,  , ,2.0,-4.0',
        ]

        card = bdf._process_card(lines)
        #print(print_card_8(card))
        cardi = BDFCard(card)
        card2 = PBEAM.add_card(cardi)
        fields = card2.raw_fields()
        #msg = print_card_8(fields)

        lines_expected = [
            'PBEAM         39       6     2.9     3.5    5.97      0.      0.      0.',
            '              0.      0.      2.     -4.      0.      0.      0.      0.',
            '              1.      1.      0.      0.      0.      0.      0.      0.',
            '              0.      0.      0.      0.      0.      0.      0.      0.',
        ]
        self._compare(fields, lines_expected)

    def test_pbeam_06(self):
        """tests a nasty PBEAM"""
        bdf = BDF(debug=False)
        lines = [
            'PBEAM   1       1       1.      60.     1.                              PBEAM1',
            '+BEAM1  5.              -5.                                             PBEAM2',
            '+BEAM2  YES     1.      2.      240.                                    PBEAM3',
            '+BEAM3  10.             -10.                                            PBEAM4',
            '+BEAM4                  -.666667',
        ]

        card = bdf._process_card(lines)
        cardi = BDFCard(card)
        card2 = PBEAM.add_card(cardi)
        fields = card2.raw_fields()

        lines_expected = [
            'PBEAM          1       1      1.     60.      1.      0.      0.      0.',
            '              5.      0.     -5.      0.      0.      0.      0.      0.',
            '             YES      1.      2.    240.      1.      0.      0.      0.',
            '             10.      0.    -10.      0.      0.      0.      0.      0.',
            '              1.      1.-.666667      0.      0.      0.      0.      0.',
            '              0.      0.      0.      0.      0.      0.      0.      0.',
        ]
        self._compare(fields, lines_expected)

    def test_pbeam_07(self):
        """tests a nasty PBEAM"""
        bdf = BDF(debug=False)
        lines = [
            'PBEAM   100     100     1.00    10.     1.0                             +Z1',
            '+Z1     NO      1.0                                                     +Z4',
            '+Z4     0.0     0.0',
        ]
        card = bdf._process_card(lines)
        cardi = BDFCard(card)
        PBEAM.add_card(cardi)

        #if 0:
            #fields = card2.raw_fields()
            #msg = print_card_8(fields)

            #lines_actual = msg.rstrip().split('\n')
            #msg = '\n%s\n\n%s' % ('\n'.join(lines_expected), msg)
            #msg += 'nlines_actual=%i nlines_expected=%i' % (len(lines_actual), len(lines_expected))
            #self.assertEqual(len(lines_actual), len(lines_expected), msg)
            #for actual, expected in zip(lines_actual, lines_expected):
                #msg =  '\nactual   = %r\n' % actual
                #msg += 'expected = %r' % expected
                #self.assertEqual(actual, expected, msg)

    def test_pbeam_08(self):
        """tests a nasty PBEAM"""
        bdf = BDF(debug=False)
        lines = [
            'PBEAM*   4570049         4570010        .12             2.56-4          *    HRY',
            '*    HRY.005625                         8.889-4         6.4444-7        *    HRZ',
            '*    HRZ-.04            -.75            .04             -.75            *    HSA',
            '*    HSA.04             .75             -.04            .75             *    HSB',
            '*    HSB YES            1.              .12             2.56-4          *    HSC',
            '*    HSC.005625                         8.889-4         6.4444-7        *    HSD',
            '*    HSD-.04            -.75            .04             -.75            *    HSE',
            '*    HSE.04             .75             -.04            .75             *    HSF',
            '*    HSF.853433         .849842                                         *    HSG',
            '*    HSG',
        ]
        lines_expected = [
            'PBEAM*           4570049         4570010             .12         .000256',
            '*                .005625                        .0008889    .00000064444',
            '*                   -.04            -.75             .04            -.75',
            '*                    .04             .75            -.04             .75',
            '*                    YES              1.             .12         .000256',
            '*                .005625                        .0008889    .00000064444',
            '*                   -.04            -.75             .04            -.75',
            '*                    .04             .75            -.04             .75',
            '*                .853433         .849842',
            '*',
        ]

        card = bdf._process_card(lines)
        cardi = BDFCard(card)
        card2 = PBEAM.add_card(cardi)

        fields = card2.raw_fields()
        msg = print_card_8(fields)
        size = 16
        msg = card2.write_card(size, 'dummy')

        lines_actual = msg.rstrip().split('\n')
        msg_a = '\n%s\n\n%s' % ('\n'.join(lines_expected), msg)
        msg_a += 'nlines_actual=%i nlines_expected=%i' % (
            len(lines_actual), len(lines_expected))
        self.assertEqual(len(lines_actual), len(lines_expected), msg)
        for actual, expected in zip(lines_actual, lines_expected):
            actual = str(actual)
            expected = str(expected)
            msg = msg_a + '\nactual   = %r\n' % actual
            msg += 'expected = %r' % expected
            self.assertEqual(actual, expected, msg)

    def test_pbeam_09(self):
        """tests a nasty PBEAM"""
        bdf = BDF(debug=False)
        fields = [
            u'PBEAM', 4570049, 4570010, 0.12, 0.000256, 0.005625, None, 0.0008889, 6.4444e-07,
            -0.04, -0.75, 0.04, -0.75, 0.04, 0.75, -0.04, 0.75,
            'YES', 1.0, 0.12, 0.000256, 0.005625, 0.000256, None, 0.0008889,
            6.4444e-07, -0.04, -0.75, 0.04, -0.75, 0.04, 0.75, -0.04,
            0.853433, 0.849842
        ]
        #fields = [u'PBAR', 1510998, 1520998, 0.0, 4.9000000000000006e-14,
        #4.9000000000000006e-14, 0.0, 0.0, None, 0.0, 0.0, 0.0, 0.0,
        #0.0, 0.0, 0.0, 0.0, None, None, 0.0]
        card = print_card_8(fields)
        #print(card)
        card = print_card_8(fields)
        lines = card.split('\n')
        card = bdf._process_card(lines)
        cardi = BDFCard(card)
        #with self.assertRaises(AssertionError):  # A=0, I12=0, K1=0
        pbeam = PBEAM.add_card(cardi)
        pbeam.repr_fields()
        assert fields == fields

    def test_pbeam_10(self):
        """
        The number of continuation lines on a PBEAM for a NO/YESA is 0.
        The number of continuation lines on a PBEAM for a YES is 1.
        """
        model = BDF(debug=False)

        # correct - standard NO with full list of values
        lines = [
            'PBEAM          1       1 5.094+7 289940.1.6043+7         271610. 3.73058',
            '            0.',
            '              NO     1.0 .7489+7 238250.1.3182+7   1.-12 223170.3.458069',
            '              0.      0.           .872    .718',
            '              0.  .33936      0. .31983',
        ]
        #lines_expected = lines
        model.add_card(lines, 'PBEAM', is_list=False)

        # correct - 2nd continuation line
        lines = [
            'PBEAM          2       1 5.094+7 289940.1.6043+7         271610. 3.73058',
            '+',
            '              NO     1.0 .7489+7 238250.1.3182+7   1.-12 223170.3.458069',
            '              0.      0.           .872    .718',
            '              0.  .33936      0. .31983',
        ]
        #lines_expected = lines
        model.add_card(lines, 'PBEAM', is_list=False)

        # BAD x/xb value of 1.4 (should be 0 to 1.0)
        lines = [
            'PBEAM          2       1 5.094+7 289940.1.6043+7         271610. 3.73058',
            '+',
            '              NO     1.4 .7489+7 238250.1.3182+7   1.-12 223170.3.458069',
            '              0.      0.           .872    .718',
            '              0.  .33936      0. .31983',
        ]
        #lines_expected = lines
        with self.assertRaises(AssertionError):
            model.add_card(lines, 'PBEAM', is_list=False)

        # error - 3 lines after NO
        lines = [
            'PBEAM          3       1 5.094+7 289940.1.6043+7         271610. 3.73058',
            '            0.',
            '              NO     1.0 .7489+7 238250.1.3182+7   1.-12 223170.3.458069',
            '            0.',
            '              0.      0.           .872    .718',
            '              0.  .33936      0. .31983',
        ]
        with self.assertRaises(RuntimeError):
            model.add_card(lines, 'PBEAM', is_list=False)

        # correct - skipped 2nd line
        lines = [
            'PBEAM          4       1 5.094+7 289940.1.6043+7         271610. 3.73058',
            '              NO     1.0 .7489+7 238250.1.3182+7   1.-12 223170.3.458069',
            '              0.      0.           .872    .718',
            '              0.  .33936      0. .31983',
        ]
        #lines_expected = lines
        model.add_card(lines, 'PBEAM', is_list=False)

        # correct - skipped 2nd line and last line
        lines = [
            'PBEAM          5       1 5.094+7 289940.1.6043+7         271610. 3.73058',
            '              NO     1.0 .7489+7 238250.1.3182+7   1.-12 223170.3.458069',
            '              0.      0.           .872    .718',
        ]
        #lines_expected = lines
        model.add_card(lines, 'PBEAM', is_list=False)

        # correct - skipped 2nd line and last 2 lines
        lines = [
            'PBEAM          6       1 5.094+7 289940.1.6043+7         271610. 3.73058',
            '              NO     1.0 .7489+7 238250.1.3182+7   1.-12 223170.3.458069',
        ]
        #lines_expected = lines
        model.add_card(lines, 'PBEAM', is_list=False)

        # correct - single line
        lines = [
            'PBEAM          7       1 5.094+7 289940.1.6043+7         271610. 3.73058',
        ]
        #lines_expected = lines
        model.add_card(lines, 'PBEAM', is_list=False)

    def test_pbeam_11(self):
        """tests a nasty PBEAM"""
        model = BDF(debug=False)
        lines = [
            #'PBEAM         1       1    1.e8    1.e8    1.e8              10.      1.',
            #'             NO      1.    3.e5    3.e8    3.e8              10.      1.',
            'PBEAM          1       1    1.+8    1.+8    1.+8             10.      1.',
            '              NO      1. 300000.    3.+8    3.+8             10.      1.',
        ]
        model.add_card(lines, 'PBEAM', is_list=False)
        lines_expected = [
            'PBEAM          1       1    1.+8    1.+8    1.+8             10.      1.',
            '+',
            '              NO      1. 300000.    3.+8    3.+8             10.      1.',
        ]
        prop = model.properties[1]
        #print(prop.raw_fields())
        lines_actual = prop.write_card().split('\n')
        msg_a = ''
        for line_expected, line_actual in zip(lines_expected, lines_actual):
            #assert line_expected == line_actual, line_actual
            actual = str(line_actual)
            expected = str(line_expected)
            msg = msg_a + '\nactual   = %r\n' % actual
            msg += 'expected = %r' % expected
            self.assertEqual(actual, expected, msg)

    def test_pbeaml_01(self):
        model = BDF(debug=False)
        model.validate()

        fields = [
            'PBEAML', '622', '623', None, 'BAR', None, None, None, None,
            '.238', '.238', None,
            'NO', '.166', '.238', '.238', None,
            'NO', '.510', '.126', '.126', None,
            'NO', '.565', '.117', '.117', None,
            'NO', '.619', '.126', '.126', None,
            'NO', '.963', '.238', '.238', None,
            'NO', '1.0', '.238', '.238', None,
            'NO']
        model.add_card(fields, fields[0])

        fields = [
            'PBEAML', '623', '623', None, 'BAR', None, None, None, None,
            '.238', '.238', None,
            'NO', '.166', '.238', '.238', None,
            'NO', '.510', '.126', '.126', None,
            'NO', '.565', '.117', '.117', None,
            'NO', '.619', '.126', '.126', None,
            'NO', '.963', '.238', '.238', None,
            'NO', '1.0', '.238', '.238', None,
        ]
        model.add_card(fields, fields[0])

        #fields = [
            #'PBEAML', 625, 624,   None, 'BAR',  None,  None,  None,  None,
                    #0.238, 0.238, None, 'NO',   0.166, 0.238, 0.238, None,
                    #'NO',  0.51,  0.126, 0.126, None,  'NO',  0.565, 0.177,
                    #0.117, None, 'NO',   0.619, 0.126, 0.126, None,  'NO',
                    #0.963, 0.238, 0.238, None,  'NO',  1.0,   0.238, 0.238,
                    #None, 'NO',
        #]
        #model.add_card(fields, fields[0])

        model.pop_parse_errors()
        str(model.properties[622])
        str(model.properties[623])

    def test_pbeaml_02(self):
        model = BDF(debug=False)
        pid = 1
        mid = 1
        xxb = [0.]
        so = 'YES'
        area = 1.0
        i1 = 1.0
        i2 = 1.0
        i12 = 0.0
        j = 1.0
        pbeam = model.add_pbeam(
            pid, mid, xxb, so, area, i1, i2, i12, j, nsm=None,
            c1=None, c2=None, d1=None, d2=None,
            e1=None, e2=None, f1=None, f2=None,
            k1=1., k2=1., s1=0., s2=0.,
            nsia=0., nsib=None,
            cwa=0., cwb=None,
            m1a=0., m2a=0.,
            m1b=None, m2b=None,
            n1a=0., n2a=0.,
            n1b=None, n2b=3.0, comment='')
        str(pbeam)
        #'PBEAM          1       1      1.      1.      1.              1.'
        #'+'
        #'+'
        #'                                                                      3.'

        pid += 1
        pbeam = model.add_pbeam(
            pid, mid, xxb, so, area, i1, i2, i12, j, nsm=None,
            c1=None, c2=None, d1=None, d2=None,
            e1=None, e2=None, f1=None, f2=None,
            k1=1., k2=1., s1=0., s2=0.,
            nsia=0., nsib=None,
            cwa=0., cwb=None,
            m1a=0., m2a=0.,
            m1b=None, m2b=None,
            n1a=0., n2a=0.,
            n1b=2.0, n2b=None, comment='')
        str(pbeam)

        pid += 1
        pbeam = model.add_pbeam(
            pid, mid, xxb, so, area, i1, i2, i12, j, nsm=None,
            c1=None, c2=None, d1=None, d2=None,
            e1=None, e2=None, f1=None, f2=None,
            k1=1., k2=1., s1=0., s2=0.,
            nsia=0., nsib=None,
            cwa=0., cwb=None,
            m1a=0., m2a=0.,
            m1b=1.1, m2b=2.2,
            n1a=0., n2a=0.,
            n1b=None, n2b=None, comment='')
        str(pbeam)
        x = 1

    def test_cbeam_01(self):
        """modification of test_pbeam_05"""
        model = BDF(debug=False)
        lines = ['PBEAM,3,6,2.9,3.5,5.97,0.4,3.14',
                 '     , , ,2.0,-4.0',]
        model.add_card(lines, 'PBEAM', is_list=False)

        lines = ['CBEAM         10       3      1       2      0.01.000000     0.0']
        model.add_card(lines, 'CBEAM', is_list=False)

        mid = 6
        E = 1.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [0., 0., 0.])
        model.cross_reference()

        cbeam = model.Element(10)
        #cbeam = model.elements[10]
        #print("Area = ", cbeam.Area())
        #print("I11 = ", cbeam.I11())
        #print("I22 = ", cbeam.I22())
        #print("I12 = ", cbeam.I12())
        #print("J = ", cbeam.J())

        #print("Area = ", cbeam.Area())
        #print("I11 = ", cbeam.I1())
        #print("I22 = ", cbeam.I2())
        #print("I12 = ", cbeam.I12())
        #print("J = ", cbeam.J())
        node_ids = cbeam.node_ids
        assert node_ids == [1, 2], node_ids
        self.assertEqual(cbeam.Area(), 2.9)
        self.assertEqual(cbeam.I11(), 3.5)
        self.assertEqual(cbeam.I22(), 5.97)
        self.assertEqual(cbeam.I12(), 0.4)
        self.assertEqual(cbeam.J(), 3.14)

    def test_cbeam_g0(self):
        """modification of test_cbeam_01"""
        model = BDF(debug=False)
        lines = ['PBEAM,200,6,2.9,3.5,5.97,0.4,3.14',
                 '     , , ,2.0,-4.0',]
        model.add_card(lines, 'PBEAM', is_list=False)

        eid = 100
        pid = 200
        nids = [10, 20]
        x = None
        g0 = 30
        cbeam = model.add_cbeam(
            eid, pid, nids, x, g0, offt='GGG', bit=None, pa=0,
            pb=0, wa=None, wb=None, sa=0,
            sb=0, comment='')
        with self.assertRaises(RuntimeError):
            cbeam.Mid()
        with self.assertRaises(RuntimeError):
            cbeam.E()
        with self.assertRaises(RuntimeError):
            cbeam.G()
        with self.assertRaises(RuntimeError):
            cbeam.Nu()
        with self.assertRaises(RuntimeError):
            cbeam.Rho()
        with self.assertRaises(RuntimeError):
            cbeam.Area()
        # with self.assertRaises(RuntimeError):
        #     cbeam.I1()
        # with self.assertRaises(RuntimeError):
        #     cbeam.I2()
        # with self.assertRaises(RuntimeError):
        #     cbeam.I12()
        # with self.assertRaises(RuntimeError):
        #     cbeam.J()
        with self.assertRaises(RuntimeError):
            cbeam.Centroid()
        with self.assertRaises(RuntimeError):
            cbeam.MassPerLength()
        with self.assertRaises(RuntimeError):
            cbeam.Nsm()
        with self.assertRaises(RuntimeError):
            cbeam.Mass()

        mid = 6
        E = 1.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(20, [1., 0., 0.])
        model.add_grid(30, [0., 1., 0.])
        model.cross_reference()

        save_load_deck(model)

    def test_cbeam_pbeaml(self):
        """CBEAM/PBEAML"""
        model = BDF(debug=False)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [0., 1., 0.])

        mid = 1
        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=1.)

        #---------------------------------------------------------------
        eid = 1
        pid = 101
        nids = [1, 2]
        x = [0., 0., 1.]
        g0 = None
        unused_cbeam1 = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                        pa=0, pb=0, wa=None, wb=None,
                                        sa=0, sb=0, comment='CBEAM')
        beam_type = 'BOX'
        xxb = [0.]
        dims = [[1., 2., 0.1, 0.1], [1., 2., 0.1, 0.1]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 2
        pid = 102
        x = None
        g0 = 3
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        beam_type = 'BOX'
        xxb = [0.]
        dims = [[1., 2., 0.1, 0.1]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 3
        pid = 103
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        beam_type = 'BAR'
        xxb = [0.]
        dims = [[2., 3.]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 4
        pid = 104
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        beam_type = 'ROD'
        xxb = [0.]
        dims = [[2.]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 5
        pid = 105
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        beam_type = 'TUBE'
        xxb = [0.]
        dims = [[2., 1.]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 6
        pid = 106
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        beam_type = 'L'
        xxb = [0.]
        dims = [[2., 2., 0.1, 0.1]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 7
        pid = 107
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        beam_type = 'T'
        xxb = [0.]
        dims = [[1., 2., 0.1, 0.2]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 8
        pid = 108
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        beam_type = 'T1'
        xxb = [0.]
        dims = [[1., 2., 0.2, 0.1]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 9
        pid = 109
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        beam_type = 'T2'
        xxb = [0.]
        dims = [[1., 2., 0.2, 0.1]]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, nsm=None,
                                  so=None, comment='PBEAML')
        #---------------------------------------------------------------
        eid = 10
        pid = 110
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=42, pb=5, wa=None, wb=None,
                                sa=0, sb=0, comment='CBEAM')
        assert cbeam.is_offt is True, cbeam.is_offt
        assert cbeam.is_bit is False, cbeam.is_bit

        #pid : int
            #property id
        #mid : int
            #material id
        #xxb : list[float]
            #The percentage locations along the beam [0., ..., 1.]
        #so : list[str]
            #YES, YESA, NO
        #area : list[float]
            #area
        #i1, i2, i12, j : list[float]
            #moments of inertia
        #nsm : list[float]
            #nonstructural mass per unit length
        #c1/c2, d1/d2, e1/e2, f1/f2 : list[float]
           #the y/z locations of the stress recovery points
           #c1 - point C.y
           #c2 - point C.z
        xxb = [0.]
        so = [2.]
        area = [3.]
        i1 = [4.]
        i2 = [5.]
        i12 = [0.6]
        j = [7.]
        nsm = [0.08]

        c1 = [0.]
        c2 = [0.]
        d1 = [0.]
        d2 = [0.]
        e1 = [0.]
        e2 = [0.]
        f1 = [0.]
        f2 = [0.]
        unused_pbeam = model.add_pbeam(
            pid, mid, xxb, so, area, i1, i2, i12, j, nsm,
            c1, c2, d1, d2,
            e1, e2, f1, f2,
            k1=1., k2=1., s1=0., s2=0.,
            nsia=0., nsib=None, cwa=0., cwb=None,
            m1a=0., m2a=0., m1b=None, m2b=None,
            n1a=0., n2a=0., n1b=None, n2b=None,
            #m1a=0., m2a=None, m1b=0., m2b=None,
            #n1a=0., n2a=None, n1b=0., n2b=None,
            comment='pbeam')
        #print(pbeam)
        #---------------------------------------------------------------

        model.validate()
        model.pop_parse_errors()
        model.pop_xref_errors()
        pbeaml.raw_fields()
        pbeaml.write_card_16()
        model._verify_bdf(xref=False)

        #----------------
        model.cross_reference()

        model._verify_bdf(xref=True)
        mass_properties(model)
        pids_to_area = model.get_area_breakdown(property_ids=None, sum_bar_area=False)
        for pid, area in sorted(pids_to_area.items()):
            assert area > 0., 'pid=%s area=%s' % (pid, area)

        pids_to_mass, _mass_type_to_mass = model.get_mass_breakdown(property_ids=None)
        for pid, mass in sorted(pids_to_mass.items()):
            assert mass > 0., 'pid=%s mass=%s' % (pid, mass)

        #--------------------
        model.uncross_reference()
        model._verify_bdf(xref=False)
        model.safe_cross_reference()
        model.uncross_reference()

    def test_cbeam_bit(self):
        """tests an BIT field on the CBEAM"""
        model = BDF(debug=False)

        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])

        eid = 1
        pid = 1
        bit = 42
        nids = [1, 2]
        x = [0., 0., 1.]
        g0 = None
        bit = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt=None, bit=bit, pa=0,
                                pb=0, wa=None, wb=None, sa=0,
                                sb=0, comment='')
        with self.assertRaises(RuntimeError):
            cbeam.validate()
        del model.elements[eid]

        bit = 12
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt=None, bit=bit, pa=0,
                                pb=0, wa=None, wb=None, sa=0,
                                sb=0, comment='')
        with self.assertRaises(AssertionError):
            cbeam.raw_fields()
        del model.elements[eid]

        bit = 42.
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt=None, bit=bit, pa=0,
                                pb=0, wa=None, wb=None, sa=0,
                                sb=0, comment='')
        assert cbeam.is_offt is False, cbeam.is_offt
        assert cbeam.is_bit is True, cbeam.is_bit
        mid = 1
        beam_type = 'BAR'
        dim = [1., 2.]  # area = 2.0
        nsm = 1.
        xxb = [0., 1.]
        dims = [dim, dim]
        model.add_pbeaml(pid, mid, beam_type, xxb, dims, so=None,
                         nsm=[1.0],
                         group='MSCBML0',
                         comment='')

        pid += 1

        so = ['YES', 'YESA', 'NO', 'YES']
        xxb = [0., 0.5, 0.75, 1.]
        area = [1., 2., 3., 4.]
        i1 = [2., 3., 4., 5.]
        i2 = [3., 4., .5, .6]
        i12 = [0.1, 0.2, 0.3, 0.4]
        j = [5., 6., 6.5, 7.0]
        nsm = None
        pbeam = model.add_pbeam(pid, mid, xxb, so, area, i1, i2, i12, j, nsm,
                                c1=None, c2=None, d1=None, d2=None,
                                e1=None, e2=None, f1=None, f2=None,
                                k1=1., k2=1., s1=0., s2=0.,
                                nsia=0., nsib=None, cwa=0., cwb=None,
                                m1a=0., m2a=0., m1b=None, m2b=None,
                                n1a=0., n2a=0., n1b=None, n2b=None,
                                comment='')
        str(pbeam)

        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=1.)
        save_load_deck(model, run_mass_properties=False, run_test_bdf=False)

    def test_pbeaml_single_station(self):
        """tests a PBEAML with 1 station (based on a bad error message)"""
        model = BDF(debug=False, log=None, mode='msc')
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])

        eid = 1
        pid = 1
        mid = 1
        beam_type = 'ROD'
        d = 20  # [mm]
        dimensions = [d / 2]
        with self.assertRaises(TypeError):
            pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb='', dims=dimensions)
        with self.assertRaises(TypeError):
            pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb=[0.], dims=dimensions)

        # corrected
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb=[0.], dims=[dimensions])
        pbeaml.validate()

        E = 3.0e7
        G = None
        nu = 0.3
        rho = 0.333
        model.add_mat1(mid, E, G, nu, rho=rho)

        x = [0., 1., 0.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, [1, 2], x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None, sa=0, sb=0, comment='')
        model.cross_reference()

        L = 1.
        expected_area = np.pi * d ** 2 / 4.
        expected_mass = rho * expected_area * L
        assert np.allclose(pbeaml.Area(), expected_area)
        assert np.allclose(cbeam.Mass(), expected_mass)

    def test_beam_mass_01(self):
        """tests a CBEAM/PBEAM and gets the mass_properties"""
        model = BDF(debug=False)
        #model.case_control_deck = CaseControlDeck(case_control_lines)
        spc = ['SPC1', 123456, 123456, 1]
        grid1 = ['GRID', 1, None, 0., 0., 0.]
        grid2 = ['GRID', 2, None, 1., 0., 0.]
        #grid3 = ['GRID', 3, None, 1., 0., 0.]
        force = ['FORCE', 100, 1, 0, 2., 3., 4.]

        pid = 11
        cbeam = [
            'CBEAM', 10, pid, 1, 2, 0., 1., 0., None,
        ]
        mid = 12
        nsm_offset_a = [0., 0., 0.]
        nsm_offset_b = [0., 50., 0.]
        k1 = k2 = None
        area1 = 2.0
        area2 = 1.0
        rho = 3.
        nsm_a = 0.
        nsm_b = 0.
        nu = 0.3
        pbeam = ([
            'PBEAM', pid, mid,
            area1, 2.1, 1.2, 1.3, None, nsm_a,
            None, None, None, None, None, None, None, None,

            'YES', 1.0, area2, 2.1, 1.2, 1.3, None, nsm_b,
            None, None, None, None, None, None, None, None,

            # 100s are the NSIa, NSIb (moment of inertia per unit length)
            k1, k2, None, None, 100., 100., None, None] +

                 # Nones are neutral axis offset
                 nsm_offset_a + nsm_offset_b + [None, None, None, None])
        #print('\n' + print_card_8(pbeam))

        mat1 = ['MAT1', 12, 3.0e7, None, nu, rho]
        model.add_card(grid1, 'GRID')
        model.add_card(grid2, 'GRID')
        #model.add_card(grid3, 'GRID')
        model.add_card(cbeam, 'CBEAM')
        model.add_card(pbeam, 'PBEAM')
        model.add_card(mat1, 'MAT1')
        model.add_card(spc, 'SPC1')
        model.add_card(force, 'FORCE')
        model.cross_reference()
        #print(model.properties[11])

        unused_mass, unused_cg, unused_I = mass_properties(
            model, element_ids=None, mass_ids=None,
            reference_point=None,
            sym_axis=None,
            scale=None)
        #print('cg* =', cg)
        L = 1.0
        # model.log.warning(f"A1={area1} A2={area2} nsm1={nsm_a} nsm2={nsm_b}")
        area = (area1 + area2) / 2.
        nsm = (nsm_a + nsm_b) / 2.
        mass_per_length = area * rho + nsm
        mass_per_length_expected = rho * area  # for nsm = 0
        # print(f'mass_per_length_expected={mass_per_length_expected}')
        assert np.allclose(mass_per_length, mass_per_length_expected)

        unused_mass = L * mass_per_length

        mass_a = L / 2. * (area1 * rho + nsm_a)
        mass_b = L / 2. * (area2 * rho + nsm_b)
        mass_total_expected = mass_a + mass_b
        # model.log.warning(f'mass_total_expected = {mass_total_expected}')
        #xcg = (0.0 * mass_a + 1.0 * mass_b) / (mass_a + mass_b)

        #print(mass_a, mass_b, xcg, mass_a + mass_b)
        #print('mass =', mass)
        #cbeam = CBEAM()
        cbeam = model.elements[10]
        pbeam = model.properties[11]
        cg = cbeam.center_of_mass()
        centroid = cbeam.Centroid()
        assert pbeam.Nu() == nu, 'pbeam.Nu()=%s nu=%s' % (pbeam.Nu(), nu)
        assert pbeam.Rho() == rho, 'pbeam.Rho()=%s rho=%s' % (pbeam.Rho(), rho)
        assert np.allclose(cbeam.Length(), 1.0), cbeam.Length()
        assert np.allclose(cg[0], 0.5), 'cg=%s' % cg
        assert np.allclose(centroid[0], 0.5), 'centroid=%s' % centroid

        assert np.allclose(cbeam.Mass(), mass_total_expected), cbeam.Mass()
        assert np.allclose(cbeam.MassPerLength(), mass_per_length_expected), (cbeam.MassPerLength(), mass_per_length_expected)
        # assert np.allclose(cbeam.Mass(), 10.25), cbeam.Mass()
        #assert np.allclose(mass, 10.25), mass

        with open('pbeam12.bdf', 'w') as bdf_file:
            case_control_lines = (
                'SOL 101\n'
                'CEND\n'
                'SUBCASE 1\n'
                '    STRESS(PLOT,SORT1,REAL) = ALL\n'
                '    SPC = 123456\n'
                '    LOAD = 100\n'
                'BEGIN BULK\n'
                'PARAM,GRDPNT,0\n'
                'PARAM,POST,-1\n'
                'PARAM   POSTEXT YES\n'
            )
            bdf_file.write(case_control_lines)
            model.write_bdf(bdf_file, enddata=True)

        model2 = BDF(debug=False)
        model2.read_bdf('pbeam12.bdf')

        #if not os.path.exists('pbeam12.op2') and 0:  # pragma: no cover
            #os.system('nastran scr=yes bat=no old=no pbeam12.bdf')
        os.remove('pbeam12.bdf')

        #if 0:  # pragma: no cover
            #from pyNastran.op2.op2 import OP2
            #op2 = OP2()
            #op2.read_op2('pbeam12.op2')
            ##os.remove('pbeam12.op2')
            #gpw = op2.grid_point_weight
            #op2_mass = gpw.mass.max()
            #assert op2_mass == mass, 'op2_mass=%s mass=%s' % (op2_mass, mass)
            #print('op2_mass=%s mass=%s' % (op2_mass, mass))
            #op2_cg = gpw.cg
            #cg = np.array([0.5, 0., 0.], dtype='float32')
            #print('cg =', op2_cg)

    def test_pbeam_nsm(self):
        """tests a PBEAM with nonstructural mass"""
        model = BDF(debug=False)
        pid = 1
        mid = 1
        nsm = [1., 1.]
        xxb = [0., 1.]
        so = ['YES', 'YES']

        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        x = [0., 1., 0.]
        g0 = None

        area = [2.0, 2.0]
        i1 = i2 = j = [0.1, 0.1]
        i12 = [0.01, 0.01]
        c1 = c2 = d1 = d2 = e1 = e2 = f1 = f2 = [0., 0.]
        pbeam_a1 = model.add_pbeam(pid, mid, xxb, so, area, i1, i2, i12, j, nsm,
                                   c1, c2, d1, d2,
                                   e1, e2, f1, f2,
                                   k1=1., k2=1.,
                                   s1=0., s2=0.,
                                   nsia=0., nsib=None,
                                   cwa=0., cwb=None,
                                   m1a=0., m2a=0., m1b=None, m2b=None,
                                   n1a=0., n2a=0., n1b=None, n2b=None,
                                   comment='')

        nsm = [1., 1.]
        pid_pbeam_nsm = 30
        pbeam_b1 = model.add_pbeam(
            pid_pbeam_nsm, mid, xxb, so, area, i1, i2, i12, j, nsm,
            c1, c2, d1, d2,
            e1, e2, f1, f2,
            k1=1., k2=1.,
            s1=0., s2=0.,
            nsia=10., nsib=10.,
            cwa=0., cwb=None,
            # cg location at A/B (1.,1.)
            m1a=1., m2a=1.,
            m1b=None, m2b=None,
            # neutral axis at A/B (0., 0.)
            n1a=0., n2a=0.,
            n1b=None, n2b=None,
            comment='')
        eid = 42
        cbeam = model.add_cbeam(
            eid, pid_pbeam_nsm, [1, 2], x, g0, offt='GGG', bit=None,
            pa=0, pb=0, wa=None, wb=None, sa=0, sb=0, comment='')

        pbeam_a1.validate()
        pbeam_b1.validate()

        E = 1.0
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu)
        #----------------
        card_lines = [
            'PBEAM          2       1             BAR',
            '              1.      2.      1.',
        ]
        model.add_card(card_lines, 'PBEAML', comment='', is_list=False,
                       has_none=True)
        model.pop_parse_errors()
        pbeam_a2 = model.properties[2]
        #------------------
        model.cross_reference()
        model.pop_xref_errors()

        #-----------------------------------------
        #xyz1, xyz2 = cbeam.get_xyz()
        is_failed, (v, ihat, yhat, zhat, wa, wb) = cbeam.get_axes(model)

        ihat_expected = [1., 0., 0.]
        yhat_expected = [0., 1., 0.]  # x
        zhat_expected = [0., 0., 1.]  # i x y

        assert np.allclose(v, x), f'v={v} expected={x}'
        assert np.allclose(ihat, ihat_expected), f'v={ihat} expected={ihat_expected}'
        assert np.allclose(yhat, yhat_expected), f'v={yhat} expected={yhat_expected}'
        assert np.allclose(zhat, zhat_expected), f'v={zhat} expected={zhat_expected}'
        # ----------------------------------------
        assert pbeam_a1.Nsm() == 1.0
        assert pbeam_a1.Area() == 2.0

        # mass/L = area*rho + nsm
        assert pbeam_a1.MassPerLength() == 1.0
        assert pbeam_b1.MassPerLength() == 1.0, pbeam_b1.MassPerLength() # should be 10

        mass, cg1, unused_inertia = mass_properties(
            model, element_ids=eid,
            mass_ids=None,
            reference_point=None,
            sym_axis=None,
            scale=None)
        assert mass == 1.0, mass
        #print('cg1=%s' % cg)
        assert np.allclose(cg1, [0.5, 1., 1.]), cg1

        mass, cg2, unused_inertia = mass_properties_nsm(
            model, element_ids=eid, mass_ids=None,
            nsm_id=None,
            reference_point=None,
            sym_axis=None,
            scale=None,
            xyz_cid0_dict=None,
            debug=False)
        #print('mass =', mass)
        #print('cg2=%s' % cg2)
        assert mass == 1.0, mass
        assert np.allclose(cg2, [0.5, 1., 1.]), cg2

        # area = 2.0
        mat1.rho = 10.0
        assert pbeam_a1.MassPerLength() == 21.0, pbeam_a1.MassPerLength()
        assert pbeam_a2.MassPerLength() == 21.0, pbeam_a2.MassPerLength()

        save_load_deck(model)

    def test_pbeaml_nsm(self):
        """tests the PBEAML with non structural mass"""
        model = BDF(debug=False)
        pid = 1
        mid = 1
        beam_type = 'BAR'
        dim = [1., 2.]  # area = 2.0
        unused_nsm = 1.
        xxb = [0., 1.]
        dims = [dim, dim]
        pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, so=None,
                                  nsm=[1.0],
                                  group='MSCBML0',
                                  comment='')
        E = 1.0
        G = None
        nu = 0.3
        mat1 = model.add_mat1(mid, E, G, nu)
        #----------------
        card_lines = [
            'PBEAML         2       1             BAR',
            '              1.      2.      1.',
        ]
        model.add_card(card_lines, 'PBEAML', comment='', is_list=False,
                       has_none=True)
        model.pop_parse_errors()
        pbeaml2 = model.properties[2]
        #------------------
        model.cross_reference()

        assert pbeaml.Nsm() == 1.0
        assert pbeaml.Area() == 2.0

        # mass/L = area*rho + nsm
        assert pbeaml.MassPerLength() == 1.0

        # area = 2.0
        mat1.rho = 10.0
        assert pbeaml.MassPerLength() == 21.0, pbeaml.MassPerLength()
        assert pbeaml2.MassPerLength() == 21.0, pbeaml2.MassPerLength()

        eid = 1
        nids = [1, 2]
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [0., 0., 1.])
        x = None
        g0 = 3
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG',
                                bit=None, pa=0, pb=0, wa=None, wb=None, sa=0, sb=0, comment='')
        model.uncross_reference()
        model.cross_reference()

        cg = cbeam.center_of_mass()
        centroid = cbeam.Centroid()
        assert np.allclose(cg, [0.5, 0., 0.]), cg
        assert np.allclose(centroid, [0.5, 0., 0.]), centroid
        save_load_deck(model)

    def test_pbeam_opt(self):
        """tests a PBEAM with DVPREL1"""
        model = BDF(debug=False)
        pid = 1
        mid = 1
        nsm = [1., 1.]
        xxb = [0., 1.]
        so = ['YES', 'YES']

        area = [2.0, 2.0]
        i1 = i2 = j = [0.1, 0.1]
        i12 = [0.01, 0.01]
        c1 = c2 = d1 = d2 = e1 = e2 = f1 = f2 = [0., 0.]
        pbeam = model.add_pbeam(pid, mid, xxb, so, area, i1, i2, i12, j, nsm,
                                c1, c2, d1, d2,
                                e1, e2, f1, f2,
                                k1=1., k2=1.,
                                s1=0., s2=0.,
                                nsia=0., nsib=None,
                                cwa=0., cwb=None,
                                m1a=0., m2a=0., m1b=None, m2b=None,
                                n1a=0., n2a=0., n1b=None, n2b=None,
                                comment='')
        pbeam.validate()

        E = 1.0
        G = None
        nu = 0.3
        unused_mat1 = model.add_mat1(mid, E, G, nu)
        prop_type = 'PBEAM'

        desvar_id = 1
        xinit = 1.0
        label = 'VAR1'
        model.add_desvar(desvar_id, label, xinit, xlb=-1e20, xub=1e20,
                         delx=None, ddval=None,
                         comment='')
        desvar_id = 2
        label = 'VAR2'
        model.add_desvar(desvar_id, label, xinit, xlb=-1e20, xub=1e20,
                         delx=None, ddval=None,
                         comment='')
        for i in range(15):
            oid = i + 1
            pname_fid = -8 - i
            if pname_fid in [-11, -12, -13, -22, -23]:
                continue
            dvids = desvar_id
            coeffs = 1.0
            model.add_dvprel1(oid, prop_type, pid, pname_fid, dvids, coeffs,
                              p_min=None, p_max=1e20,
                              c0=0.0, validate=True,
                              comment='')
        oid = 20
        dependent_desvar = 1
        independent_desvars = 2
        coeffs = 1.0
        model.add_dlink(oid, dependent_desvar, independent_desvars, coeffs,
                        c0=0., cmult=1., comment='')
        model.cross_reference()
        model.update_model_by_desvars()
        save_load_deck(model, run_save_load_hdf5=True)

    def test_pbcomp(self):
        """tests a PBCOMP"""
        model = BDF(debug=False)
        pid = 100
        mid = 101
        y = [0., 1.]
        z = [0., 1.]
        c = [0., 1.]
        mids = [mid, mid]
        pbcomp = model.add_pbcomp(pid, mid, y, z, c, mids, area=0.0,
                                  i1=0.0, i2=0.0, i12=0.0, j=0.0, nsm=0.0,
                                  k1=1.0, k2=1.0, m1=0.0, m2=0.0, n1=0.0, n2=0.0,
                                  symopt=0, comment='pbcomp')
        pbcomp.validate()
        pbcomp.raw_fields()
        pbcomp.write_card()
        pbcomp.write_card(size=16)

        eid = 10
        nids = [1, 5]
        x = [0., 0., 1.]
        g0 = None
        cbeam = model.add_cbeam(eid, pid, nids, x, g0, offt='GGG', bit=None,
                                pa=0, pb=0, wa=None, wb=None, sa=0, sb=0,
                                comment='')
        cbeam.raw_fields()
        cbeam.write_card_16()

        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu)

        model.add_grid(1, [0., 0., 0.])
        model.add_grid(5, [1., 0., 0.])
        model.validate()
        model.pop_parse_errors()
        model.cross_reference()
        model.pop_xref_errors()
        save_load_deck(model, run_convert=False, run_renumber=False)

    def test_beamor(self):
        """tests a BEAMOR"""
        model = BDF(debug=False)
        n1 = 10
        n2 = 20
        model.add_grid(n1, [0., 0., 0.])
        model.add_grid(n2, [1., 0., 0.])

        pid = 2
        mid = 1
        beam_type = 'BAR'
        dim = [1., 2.]  # area = 2.0
        unused_nsm = 1.
        xxb = [0., 1.]
        dims = [dim, dim]
        unused_pbeaml = model.add_pbeaml(pid, mid, beam_type, xxb, dims, so=None,
                                         nsm=[1.0],
                                         group='MSCBML0',
                                         comment='')

        E = 3.0e7
        G = None
        nu = 0.3
        model.add_mat1(mid, E, G, nu, rho=1.)

        card_lines = ['BEAMOR', None, pid, None, None, 0.6, 2.9, -5.87, 'GOG']
        model.add_card(card_lines, 'BEAMOR', comment='BEAMOR', is_list=True,
                       has_none=True)

        eid = 1
        card_lines = ['CBEAM', eid, pid, n1, n2]
        model.add_card(card_lines, 'CBEAM', comment='', is_list=True,
                       has_none=True)
        model.pop_parse_errors()

    def test_pbeam3(self):
        """tests a PBEAM3"""
        model = BDF(debug=False)
        pid = 10
        mid = 11
        A = 1.0
        iz = 2.0
        iy = 3.0
        iyz = 0.4
        j = 5.0
        #form = 'GS'
        #options = {'OUTP' : 2}
        #pbrsect = model.add_pbrsect(pid, mid, form, options, comment='pbrsect')
        pbeam3 = model.add_pbeam3(pid, mid, A, iz, iy, iyz, j, nsm=0.,
                                  cy=0., cz=0., dy=0., dz=0., ey=0., ez=0., fy=0., fz=0.,
                                  comment='pbeam3')
        model.add_mat1(mid, 3.0e7, None, 0.3, rho=0.2)

        pbeam3.validate()
        #pbeam3.raw_fields()
        pbeam3.write_card()
        pbeam3.write_card(size=16)
        model.cross_reference()
        model.pop_xref_errors()

        pbeam3.write_card()
        pbeam3.write_card(size=16)

        model.uncross_reference()
        pbeam3.write_card()
        pbeam3.write_card(size=16)

    def test_pbrsect(self):
        """tests a PBRSECT"""
        model = BDF(debug=False)
        pid = 2
        mid = 3
        model.add_mat1(mid, 3.0e7, None, 0.3, rho=0.2)

        outp_id = 10
        ids = [1, 2]
        model.add_point(1, [0., 0., 0.], cp=0, comment='point')
        model.add_point(2, [1., 0., 0.], cp=0, comment='point')
        model.add_set1(outp_id, ids, is_skin=False, comment='')

        form = 'GS'
        options = []
        pbrsect = model.add_pbrsect(pid, mid, form, options, comment='pbrsect')
        with self.assertRaises(AssertionError):
            pbrsect.validate()

        #------------------------------------
        form = 'GS'
        options = [
            ['OUTP', 10],
            ['INP', 20],
        ]
        pbrsect = model.add_pbrsect(pid, mid, form, options, comment='pbrsect')
        pbrsect.validate()
        pbrsect.write_card()

        #------------------------------------
        card = [
            'PBRSECT 4       3       GS',
            '        OUTP=10,INP=20',
        ]
        PBRSECT.add_card(card, comment='')

        #------------------------------------
        card = [
            'PBRSECT 4\t3\tGS',
            '        OUTP=10,INP=20',
        ]
        PBRSECT.add_card(card, comment='')

        #------------------------------------
        card = [
            'PBRSECT 4       3       GS',
            '        OUTP=10,BRP=20,T=1.0,T(11)=1.2, NSM=0.01',
        ]
        pbrsect = PBRSECT.add_card(card, comment='')
        #pbrsect.cross_reference(model)

        #------------------------------------
        card = [
            'PBRSECT 5       3       CP',
            '        OUTP=10,BRP=20,T=1.0,T(11)=[1.2,PT=(123,204)], NSM=0.01',
        ]
        pbrsect = PBRSECT.add_card(card, comment='')
        pbrsect.write_card()

    def test_pbrsect_1(self):
        model = BDF(debug=False, log=None, mode='msc')
        mid = 10
        model.add_mat1(mid, 3.0e7, None, 0.3, rho=0.2)

        #POINT   201             0.5     0.5
        #POINT   202             10.5    0.5
        #POINT   203             19.5    0.5
        #POINT   204             19.5    18.9
        #POINT   205             10.5    18.9
        #POINT   206             0.5     18.9
        #POINT   224             10.5    10.0
        model.add_point(201, [0.5, 0.5, 0.])
        model.add_point(202, [10.5, 0.5, 0.])
        model.add_point(203, [19.5, 0.5, 0.])
        model.add_point(204, [19.5, 18.9, 0.])
        model.add_point(205, [10.5, 18.9, 0.])
        model.add_point(206, [0.5, 18.9, 0.])
        model.add_point(224, [10.5, 10.0, 0.])

        #SET1    201     201     THRU    206
        #SET1    202     202     224     205
        model.add_set1(201, [201, 202, 203, 204, 205, 206])
        set_card = model.add_set1(202, [202, 224, 205])
        assert set_card.ids == [202, 224, 205]

        pid = 32
        form = 'CP'
        options = [
            ['OUTP', 201],
            ['T', 1.0],
            ['BRP', 202],
            ['T(11)', '[2.0, PT=(202,224)]'],
            ['T(12)', '[4.0, PT=(224,205)]'],
        ]
        model.add_pbrsect(pid, mid, form, options)
        model.cross_reference()
        #PBRSECT 32      10      CP
            #OUTP=201,T=1.0,BRP=202,
            #T(11)=[2.0,PT=(202,224)],T(12)=[1.2,PT=(224,205)]

        #model2 = BDF(debug=True, log=None, mode='msc')
        #model2.read_bdf(r'C:\MSC.Software\MSC.Nastran\msc20051\nast\tpl\zbr3.dat')
        if IS_MATPLOTLIB:
            for pid, prop in model.properties.items():
                prop.plot(model, show=False)
            plt.close()

    def test_pbrsect_2(self):
        model = BDF(debug=False)
        pid = 2
        mid = 3
        model.add_mat1(mid, 3.0e7, None, 0.3, rho=0.2)
        model.add_point(1001, [0., 0., 0.])
        model.add_point(1002, [22.5, 0., 0.])
        model.add_point(1003, [22.5, 45., 0.])
        model.add_point(1004, [0., 45., 0.])
        model.add_point(1005, [45., 0., 0.])
        model.add_point(1006, [45., 45., 0.])
        #point, 1001,,   0.,   0.
        #point, 1002,,  22.5,  0.
        #point, 1003,,  22.5, 45.
        #point, 1004,,   0.,  45.
        #point, 1005,,  45.,   0.
        #point, 1006,,  45.,  45.
        model.add_set1(1000, [1001, 1002, 1003, 1004])
        model.add_set1(2000, [1002, 1005])
        model.add_set1(3000, [1003, 1006])
        set3 = model.add_set3(3001, 'POINT', [1006, 1001])
        assert set3.ids == [1006, 1001]
        #set3, 1000, point, 1001, 1002, 1003, 1004
        #set3, 2000, point, 1002, 1005
        #set3, 3000, point, 1003, 1006
        options = [
            ['OUTP', 1000],
            ['BRP(1)', 2000],
            ['BRP(2)', 3000],
            ['T(1)', 5.],
        ]
        prop = model.add_pbmsect(pid, mid, 'OP', options)

        #pbmsect, 100, 200, op
            #outp=1000, brp(1)=2000, brp(2)=3000
            #t(1)=5.
        model.cross_reference()
        if IS_MATPLOTLIB:
            prop.plot(model, show=False)
            plt.close()

    def test_pbmsect_2(self):
        """
        PBMSECT bulk data entry is utilized to describe the shape of I section
        and PARAM,ARBMSTYP is used to control the selection of formulation.
        Note that default value for PARAM,ARBMSTYP select VKI formulation
        to compute sectional properties of arbitrary cross section with
        isotropic material. However, PARAM,ARBMSTYP,TIMISHEN must be present
        in the bulk data section if PBMSECT entry with Core and/or Layer
        keywords exists in the deck.

        ftp://ftp.uni-siegen.de/lokales/div/MSC/mdnastran_r3_doc_application.pdf
        """
        model = BDF(debug=False)
        pid = 2
        mid = 3
        model.add_mat1(mid, 3.0e7, None, 0.3, rho=0.2)
        # to select VAM
        #PARAM,ARBMSTYPE,TIMOSHEN

        #$ Composite case
        #PBMSECT 32 1 OP 0.015
        #OUTP=101,C=101,brp=103,c(1)=[201,pt=(15,34)]
        #---------------------
        #$ Section profile
        model.add_point(1, [-0.5, .23, 0.])
        model.add_point(2, [0.00, .23, 0.])
        model.add_point(3, [0.50, .23, 0.])
        model.add_point(4, [-0.5, -.23, 0.])
        model.add_point(5, [0.00, -.23, 0.])
        model.add_point(6, [0.50, -.23, 0.])
        #point 1 -0.50 0.23
        #point 2 0.00 0.23
        #point 3 0.50 0.23
        #point 4 -0.50 -0.23
        #point 5 0.00 -0.23
        #point 6 0.50 -0.23

        #.......2.......3.......4.......5.......6.......7.......8.......9.......10.....
        model.add_set1(101, [1, 2, 5, 6])
        model.add_set1(201, [2, 3])
        model.add_set1(102, [5, 4])
        #SET1 101 1 2 5 6
        #SET1 201 2 3
        #SET1 102 5 4

        # Ply properties
        #.......2.......3.......4.......5.......6.......7.......8.......9.......10.....
        #$MAT8 501 20.59e6 1.42e6 0.42 0.89e6 0.89e6 0.89e6
        #$MAT1 501 1.+7 .3

        # isotropic case using T keyword
        options = [
            ['OUTP', 101],
            ['T', 0.04],
            ['BRP(1)', 201],
            ['BRP(3)', 102],
        ]
        prop1 = model.add_pbmsect(pid, mid, 'OP', options)
        #PBMSECT 31 1 OP
        #OUTP=101,t=0.04,BRP(1)=201,BRP(3)=102

        # isotropic case using C and MAT1
        options = [
            ['OUTP', 101],
            ['CORE', 301],
            ['CORE(1)', '[101,PT=(1,2)]'],
            ['CORE(2)', '[202,PT=(5,6)]'],
            ['BRP(1)', 201],
            ['CORE(3)', '[201,PT=(2,3)]'],
            ['BRP(3)', 102],
            ['C(3)', '[102,PT=(5,4)]'],
        ]
        prop2 = model.add_pbmsect(pid+1, mid, 'OP', options)
        str(prop1)
        str(prop2)
        model.cross_reference()
        #PBMSECT 32 OP +
        #OUTP=101,CORE=301,CORE(1)=[101,PT=(1,2)],CORE(2)=[202,PT=(5,6)],+
        #BRP(1)=201,CORE(3)=[201,PT=(2,3)], +
        #BRP(3)=102,CORE(3)=[102,PT=(5,4)]

        if IS_MATPLOTLIB:
            prop1.plot(model, figure_id=pid, show=False)
            #plt.close()
            prop2.plot(model, figure_id=pid+1, show=False)
            #plt.close()
        #save_load_deck(model, run_convert=False, run_remove_unused=False)

    def test_pbmsect_1(self):
        model = BDF(debug=False, log=None, mode='msc')
        mid = 10
        model.add_mat1(mid, 3.0e7, None, 0.3, rho=0.2)

        model.add_point(111, [0.0, 0.00, 0.,])
        model.add_point(112, [20., 0.00, 0.,])
        model.add_point(113, [20., 19.4, 0.,])
        model.add_point(114, [0.0, 19.4, 0.,])
        model.add_point(125, [1.0, 1.00, 0.,])
        model.add_point(126, [10., 1.00, 0.,])
        model.add_point(127, [10., 18.4, 0.,])
        model.add_point(128, [1.0, 18.4, 0.,])
        model.add_point(132, [11., 1.00, 0.,])
        model.add_point(133, [19., 1.00, 0.,])
        model.add_point(134, [19., 18.4, 0.,])
        model.add_point(135, [11., 18.4, 0.,])
        #POINT   111             0.0     0.0
        #POINT   112             20.0    0.0
        #POINT   113             20.0    19.4
        #POINT   114             0.0     19.4
        #POINT   125             1.0     1.0
        #POINT   126             10.0    1.0
        #POINT   127             10.0    18.4
        #POINT   128             1.0     18.4
        #POINT   132             11.0    1.0
        #POINT   133             19.0    1.0
        #POINT   134             19.0    18.4
        #POINT   135             11.0    18.4

        model.add_set1(111, [111, 'THRU', 114])
        model.add_set1(122, [128, 127, 126, 125, 128])
        model.add_set1(133, [132, 133, 134, 135])
        #SET1    111     111     THRU    114
        #SET1    122     128     127     126     125     128
        #SET1    133     132     133     134     135

        options = [
            ['OUTP', 111],
            ['INP', 122],
            ['INP', 133],
        ]
        pid = 31
        form = 'GS'
        prop = model.add_pbmsect(pid, mid, form, options)
        model.cross_reference()
        #print(prop)
        if IS_MATPLOTLIB:
            prop.plot(model, figure_id=2, show=False)
            plt.close()
        #pbmsect  31     10      GS
            #OUTP=111,inp=122,inp=133
        #DESVAR  31      DBOXGS	15.0	0.01	60.0
        #DVPREL1	112	pbmsect	31      W
            #31      1.0

    def test_pbmsect(self):
        model = BDF(debug=False)
        pid = 2
        mid = 3
        model.add_mat1(mid, 3.0e7, None, 0.3, rho=0.2)

        #PBMSECT 32      10      OP
            #OUTP=101,T=0.1,brp=102,brp=103,brp=104,nsm=0.015

        outp_id = 10
        ids = [1, 2]
        model.add_point(1, [0., 0., 0.], cp=0, comment='point')
        model.add_point(2, [1., 0., 0.], cp=0, comment='point')
        model.add_set1(outp_id, ids, is_skin=False, comment='')

        form = 'GS'
        options = [
            ['OUTP', outp_id],
        ]
        pbmsect = model.add_pbmsect(pid, mid, form, options, comment='pbmsect')
        model.cross_reference()
        if IS_MATPLOTLIB:
            #pbmsect.cross_reference(model)
            pbmsect.plot(model, show=False)
            plt.close()


        pbmsect.validate()
        pbmsect.write_card()
        card = [
            'PBMSECT 4       3       GS',
            '        OUTP=10,INP=20',
        ]
        PBMSECT.add_card(card, comment='')

        card = [
            'PBMSECT 4\t3\tGS',
            '        OUTP=10,INP=20',
        ]
        PBMSECT.add_card(card, comment='')

        card = [
            'PBMSECT 4       3       GS',
            '        OUTP=10,BRP=20,T=1.0,T(11)=1.2, NSM=0.01',
        ]
        pbmsect = PBMSECT.add_card(card, comment='')
        # doesn't work because missing SET=20 (from BRP=20)
        #pbmsect.cross_reference(model)

        line = 'OUTP=10,BRP=20,T=1.0,T(11)=[1.2,PT=(123,204)], NSM=0.01'
        sections = get_beam_sections(line)
        msg = '\nsections: %s\n' % sections
        msg += "expected: [u'OUTP=10', u'BRP=20', u'T=1.0', u'T(11)=[1.2,PT=(123,204)', 'NSM=0.01']"
        assert sections == ['OUTP=10', 'BRP=20', 'T=1.0', 'T(11)=[1.2,PT=(123,204)]', 'NSM=0.01'], msg

        card = [
            'PBMSECT 5       3       CP',
            '        OUTP=10,BRP=20,T=1.0,T(11)=[1.2,PT=(123,204)], NSM=0.01',
        ]
        pbmsect = PBMSECT.add_card(card, comment='')
        pbmsect.write_card()

    def test_get_update_cbeam(self):
        #CBEAM       3001    3001    3007    3034     -1.      0.      0.
        model = BDF(debug=True, log=None, mode='msc')
        eid = 3001
        pid = 3001
        nids = [3007, 3034]
        g0 = None
        x = [1., 2., 3.]
        wa = [4., 5., 6.]
        wb = [7., 8., 9.]
        cbeam = model.add_cbeam(
            eid, pid, nids, x, g0, offt='GGG', bit=None,
            pa=0, pb=0, wa=wa, wb=wb, sa=0, sb=0, comment='')
        #print(cbeam)
        # x
        assert cbeam.get_field(5) == 1.
        assert cbeam.get_field(6) == 2.
        assert cbeam.get_field(7) == 3.
        cbeam.update_field(5, -1.)
        cbeam.update_field(6, -2.)
        cbeam.update_field(7, -3.)
        assert cbeam.get_field(5) == -1.
        assert cbeam.get_field(6) == -2.
        assert cbeam.get_field(7) == -3.

        # wa - 11-13
        assert cbeam.get_field(11) == 4.
        assert cbeam.get_field(12) == 5.
        assert cbeam.get_field(13) == 6.
        cbeam.update_field(11, -4.)
        cbeam.update_field(12, -5.)
        cbeam.update_field(13, -6.)
        assert cbeam.get_field(11) == -4.
        assert cbeam.get_field(12) == -5.
        assert cbeam.get_field(13) == -6.

        # wb - 14-16
        assert cbeam.get_field(14) == 7.
        assert cbeam.get_field(15) == 8.
        assert cbeam.get_field(16) == 9.
        cbeam.update_field(14, -7.)
        cbeam.update_field(15, -8.)
        cbeam.update_field(16, -9.)
        assert cbeam.get_field(14) == -7.
        assert cbeam.get_field(15) == -8.
        assert cbeam.get_field(16) == -9.
        #print(cbeam)

    @unittest.skipIf(not IS_H5PY, "No h5py")
    def test_cbeam_cbar_hdf5_orientation(self):
        """
        The hdf5 round trip keeps the CBAR/CBEAM orientation fields.

        Tests (exact): CBEAM offt/bit/x/g0 and CBAR offt/x/g0.  ``x == np.nan``
        is always False, so the loader used to drop CBEAM offt (-> None, with
        bit=nan) and keep x=[nan, nan, nan] when g0 was used.
        """
        model = BDF(debug=None)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [0., 1., 0.])
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.add_pbeam(10, 1, [0.], ['C'], [1.], [1.], [1.], [0.], [1.], [0.])
        model.add_pbar(20, 1, A=1., i1=1., i2=1., j=1.)
        model.add_cbeam(1, 10, [1, 2], [0., 0., 1.], None, offt='GOO')
        model.add_cbeam(2, 10, [1, 2], None, 3, offt=None, bit=2.5)
        model.add_cbar(3, 20, [1, 2], [0., 0., 1.], None, offt='BGG')
        model.add_cbar(4, 20, [1, 2], None, 3)
        with tempfile.TemporaryDirectory() as dirname:
            # the hdf5 exporter writes the cards in card_count, which is
            # filled by reading a deck (not by add_card)
            bdf_filename = os.path.join(dirname, 'tmp_cbeam_cbar_orientation.bdf')
            hdf5_filename = os.path.join(dirname, 'tmp_cbeam_cbar_orientation.h5')
            model.write_bdf(bdf_filename)
            model1 = read_bdf(bdf_filename, debug=None)
            model1.export_hdf5_filename(hdf5_filename)
            model2 = BDF(debug=None)
            model2.load_hdf5_filename(hdf5_filename)

        def _x(elem) -> Optional[list[float]]:
            """x=None and x=[None, None, None] both mean g0 is used"""
            if elem.x is None or all(xi is None for xi in elem.x):
                return None
            return list(elem.x)

        for eid in [1, 2, 3, 4]:
            elem1 = model1.elements[eid]
            elem2 = model2.elements[eid]
            assert elem2.offt == elem1.offt, (eid, elem2.offt, elem1.offt)
            assert elem2.g0 == elem1.g0, (eid, elem2.g0, elem1.g0)
            assert _x(elem2) == _x(elem1), (eid, elem2.x, elem1.x)
            if elem1.type == 'CBEAM':
                assert elem2.bit == elem1.bit, (eid, elem2.bit, elem1.bit)
        assert model2.elements[1].offt == 'GOO'
        assert model2.elements[2].bit == 2.5

class TestBend(unittest.TestCase):
    def test_cbend_geom1_plot(self):
        model = BDF(debug=False)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(11, [2., 0., 0.])
        model.add_grid(12, [1., -2., 0.])
        eid = 2
        pid = 3
        nids = [10, 11]
        g0 = 12
        geom = 2
        x = None
        cbend = model.add_cbend(eid, pid, nids, g0, x, geom, comment='cbend')

        mid = 2
        A = 1.0
        i1 = 2.0
        i2 = 3.0
        j = 4.0
        pbend1 = PBEND.add_beam_type_1(
            pid, mid, A, i1, i2, j,
            rb=None, theta_b=None,
            c1=0., c2=0., d1=0., d2=0., e1=0., e2=0., f1=0., f2=0.,
            k1=None, k2=None, nsm=0.,
            rc=0., zc=0., delta_n=0., comment='pbend1')
        model.properties[pid] = pbend1
        cbend.cross_reference(model)
        #cbend.plot()

    @unittest.skipUnless(IS_MATPLOTLIB, 'matplotlib is required')
    def test_cbend_geom3_plot(self):
        model = BDF(debug=False)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(11, [2., 0., 0.])
        model.add_grid(12, [1., -2., 0.])
        eid = 2
        pid = 3
        nids = [10, 11]
        g0 = 12
        geom = 3
        x = None
        cbend = model.add_cbend(eid, pid, nids, g0, x, geom, comment='cbend')

        mid = 2
        A = 1.0
        i1 = 2.0
        i2 = 3.0
        j = 4.0
        pbend1 = PBEND.add_beam_type_1(
            pid, mid, A, i1, i2, j,
            rb=3.0, theta_b=None,
            c1=0., c2=0., d1=0., d2=0., e1=0., e2=0., f1=0., f2=0.,
            k1=None, k2=None, nsm=0.,
            rc=0., zc=0., delta_n=0., comment='pbend1')
        model.properties[pid] = pbend1
        cbend.cross_reference(model)
        cbend.plot()

    def test_cbend_a(self):
        """tests a CBEND"""
        model = BDF(debug=False)

        eid = 7
        pid = 10
        nids = [2, 3]
        g0 = 5
        x = None
        geom = 1
        cbend = model.add_cbend(eid, pid, nids, g0, x, geom, comment='cbend')
        model.add_grid(2, [0., 0., 0.])
        model.add_grid(3, [0., 0., 0.])
        model.add_grid(5, [0., 0., 0.])
        #pbend = model.add_pbend(pid, mid, beam_type, A, i1, i2, j,
                                #c1, c2, d1, d2, e1, e2, f1, f2,
                                #k1, k2, nsm, rc, zc, delta_n, fsi,
                                #rm, t, p, rb, theta_b, comment='')

        cbend.validate()
        cbend.raw_fields()
        cbend.write_card()
        cbend.write_card(size=16)

        model.validate()
        model._verify_bdf(xref=False)
        model.pop_parse_errors()
        #model.cross_reference()
        #model.pop_xref_errors()

        #model._verify_bdf(xref=True)
        #model.uncross_reference()

    def test_cbend_b(self):
        model = BDF(debug=False)
        model.add_grid(10, [1., 0., 0.])
        model.add_grid(11, [.707, .707, 0.])
        model.add_grid(12, [0., 1., 0.])
        eid = 2
        pid = 3
        nids = [10, 11]
        g0 = 12
        geom = 1

        mid = 100

        # The center of curvature lies on the line AO (or its
        # extension) or vector v.
        #
        #      0
        #     /
        #    +
        #   / \
        #  A   R   B
        #    ------
        #      --   <---- curve A-B
        #
        x = None
        cbend = model.add_cbend(eid, pid, nids, g0, x, geom, comment='cbend')

        A = 1.0
        i1 = 2.0
        i2 = 3.0
        j = 4.0
        pbend1 = PBEND.add_beam_type_1(
            pid, mid, A, i1, i2, j,
            rb=None, theta_b=None,
            c1=0., c2=0., d1=0., d2=0., e1=0., e2=0., f1=0., f2=0.,
            k1=None, k2=None, nsm=0.,
            rc=0., zc=0., delta_n=0., comment='pbend1')

        fsi = 1
        rm = 0.2
        t = 0.4
        #p = 0.5
        #rb = 0.6
        #theta_b = 0.7
        pbend2 = PBEND.add_beam_type_2(
            pid, mid, fsi, rm, t,
            p=None, rb=None, theta_b=None,
            nsm=0., rc=0., zc=0., comment='')
        model.properties[pid] = pbend1

        #model.add_pbend(pid, mid, beam_type, A, i1, i2, j,
                        #c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
                        #nsm, rc, zc, delta_n, fsi, rm, t, p, rb, theta_b, comment='')
        model.add_mat1(mid, 3.0e7, None, 0.3, rho=0.2)
        model.validate()
        model.cross_reference()
        model.pop_xref_errors()

        model.uncross_reference()

        cbend.write_card()
        cbend.write_card(size=16)

        pbend1.write_card()
        pbend1.write_card(size=16)

        pbend2.write_card()
        pbend2.write_card(size=16)
        save_load_deck(model, punch=True, run_convert=False, run_renumber=False)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
