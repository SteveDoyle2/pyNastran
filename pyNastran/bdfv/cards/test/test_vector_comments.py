"""tests the vectorized BDF keeps card comments (read -> write -> read)"""
from io import StringIO
import unittest
from pathlib import Path

import pyNastran
from pyNastran.bdf.bdf import BDF as BDF_, read_bdf
from pyNastran.bdf.bdf_interface.test.test_model_group import check_groups_after_begin_bulk
from pyNastran.dev.bdf_vectorized3.bdf import BDF

MODEL_PATH = Path(pyNastran.__path__[0]) / '..' / 'models'

DECK = """SOL 101
CEND
BEGIN BULK
$ grid one
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
$ grid three
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
$ the quad
CQUAD4,10,2,1,2,3,4
$ Femap Property 2 : skin
PSHELL,2,1,0.1,1
$ Femap Property 3 : stringer
PBAR,3,1,1.0,1.0,1.0
CBAR,20,3,1,2,0.,0.,1.
$ the mass
CONM2,30,3,,1.0
$ Femap Material 1 : Al
MAT1,1,3.0e7,,0.3
$ spc a
SPC1,100,123456,1
$ spc b
SPC1,100,123456,2
ENDDATA
"""

#: comment -> the card on the line after it
EXPECTED_NEXT_CARD = {
    '$ grid one': 'GRID           1',
    '$ grid three': 'GRID           3',
    '$ the quad': 'CQUAD4        10',
    '$ Femap Property 2 : skin': 'PSHELL         2',
    '$ Femap Property 3 : stringer': 'PBAR           3',
    '$ the mass': 'CONM2         30',
    '$ Femap Material 1 : Al': 'MAT1           1',
    '$ spc a': 'SPC1         100',
}


class TestVectorComments(unittest.TestCase):
    def test_comments_round_trip(self):
        """
        Tests card comments survive read -> write -> read and are written
        directly above their own card:
         - GRID/CQUAD4/PSHELL/MAT1 (kept before) and PBAR/CONM2/SPC1 (dropped before)
         - uncommented cards between commented ones stay in place
         - two SPC1 cards with the same id keep both comments (one block)

        Exact: comment text, the card after each comment, comment dicts
        """
        model = BDF(debug=None)
        model.read_bdf(StringIO(DECK))
        assert model.pbar.comment == {3: ' Femap Property 3 : stringer\n'}, model.pbar.comment
        assert model.conm2.comment == {30: ' the mass\n'}, model.conm2.comment

        msg = _write(model)
        lines = msg.splitlines()
        for comment, next_card in EXPECTED_NEXT_CARD.items():
            assert comment in lines, (comment, msg)
            inext = lines.index(comment) + 1
            while lines[inext].startswith('$'):  # the 2nd SPC1 comment
                inext += 1
            assert lines[inext].startswith(next_card), (comment, lines[inext])
        assert lines.count('$ grid one') == 1, msg

        model2 = BDF(debug=None)
        model2.read_bdf(StringIO(msg))
        for card_name in ['grid', 'cquad4', 'pshell', 'pbar', 'cbar', 'conm2', 'mat1', 'spc1']:
            comment1 = getattr(model, card_name).comment
            comment2 = getattr(model2, card_name).comment
            assert _strip(comment1) == _strip(comment2), (card_name, comment1, comment2)

    def test_comments_add(self):
        """
        Tests the ``model.add_*`` comments are kept and written above their
        card (PBAR/CONM2 dropped them before; POINT keyed them by row)

        Exact: the card after each comment
        """
        model = BDF(debug=None)
        model.add_grid(1, [0., 0., 0.])
        model.add_mat1(1, 3.0e7, None, 0.3, comment='Femap Material 1 : Al')
        model.add_pbar(3, 1, area=1.0, comment='Femap Property 3 : stringer')
        model.add_conm2(30, 1, 1.0, comment='the mass')
        model.add_point(10, [0., 0., 0.])
        model.add_point(20, [1., 0., 0.], comment='point 20')
        model.setup()
        lines = _write(model).splitlines()
        for comment, next_card in [('$Femap Material 1 : Al', 'MAT1           1'),
                                   ('$Femap Property 3 : stringer', 'PBAR           3'),
                                   ('$the mass', 'CONM2         30'),
                                   ('$point 20', 'POINT         20')]:
            assert comment in lines, (comment, lines)
            assert lines[lines.index(comment) + 1].startswith(next_card), comment

    def test_femap_comments_wingbox(self):
        """
        Tests the wingbox Femap property/material titles are written above
        their cards (PBUSH, PSHELL, MAT1)

        Exact: the 7 titles and the card after each
        """
        model = BDF(debug=None)
        model.read_bdf(MODEL_PATH / 'wingbox' / 'wingbox_stitched_together-000.bdf')
        lines = _write(model).splitlines()
        titles = {
            '$ Femap Property 1 : stiff_bush': 'PBUSH          1',
            '$ Femap Property 2 : skin': 'PSHELL         2',
            '$ Femap Property 3 : spar_web': 'PSHELL         3',
            '$ Femap Property 4 : spar_flange': 'PSHELL         4',
            '$ Femap Property 5 : grounding_bush': 'PBUSH          5',
            '$ Femap Material 1 : Al_7075_T73': 'MAT1           1',
            '$ Femap Material 2 : Al_7050': 'MAT1           2',
        }
        for title, next_card in titles.items():
            assert lines.count(title) == 1, title
            assert lines[lines.index(title) + 1].startswith(next_card), title

    def test_model_groups_round_trip(self):
        """
        Tests the wingbox '$ group:' comments survive vectorized read -> write
        -> BDF read and are written at the top of the bulk data

        Exact: group text (vs. the BDF)
        """
        bdf_filename = MODEL_PATH / 'wingbox' / 'wingbox_stitched_together-000.bdf'
        expected = {name: group.write()
                    for name, group in read_bdf(bdf_filename, debug=None).model_groups.items()}

        model = BDF(debug=None)
        model.read_bdf(bdf_filename)
        actual = {name: group.write() for name, group in model.model_groups.items()}
        assert actual == expected

        msg = _write(model)
        check_groups_after_begin_bulk(msg, len(expected))
        model2 = BDF_(debug=None)
        model2.read_bdf(StringIO(msg))
        actual2 = {name: group.write() for name, group in model2.model_groups.items()}
        assert actual2 == expected


def _write(model: BDF) -> str:
    bdf_file = StringIO()
    model.write_bdf(bdf_file, close=False)
    return bdf_file.getvalue()


def _strip(comment_dict: dict) -> dict:
    """{1: ' grid one\\n'} -> {1: 'grid one'} (the '$' and spacing aren't kept exactly)"""
    return {int(key): ' '.join(value.replace('$', ' ').split())
            for key, value in comment_dict.items()}


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
