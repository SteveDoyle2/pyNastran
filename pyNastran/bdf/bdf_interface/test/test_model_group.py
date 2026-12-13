"""tests the '$ group:' comments (``ModelGroup``); the vectorized BDF is in test_vector_comments.py"""
import unittest
from io import StringIO
from pathlib import Path

import pyNastran
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.bdf_interface.model_group import ModelGroup

MODEL_PATH = Path(pyNastran.__path__[0]) / '..' / 'models'
WINGBOX_BDF_FILENAME = MODEL_PATH / 'wingbox' / 'wingbox_stitched_together-000.bdf'


class TestModelGroup(unittest.TestCase):
    def test_model_group_write(self):
        """
        Tests ``ModelGroup.write``:
         - the line reads back to the same group
         - the field order is fixed (is_visible, elements, nodes, ...)
         - a name with a semicolon can't be written

        Exact: text and ids
        """
        line = "group: name='Skin'; nodes=1:5 9; elements=1:10:2; is_visible=False"
        group = ModelGroup.create_from_line(line.split(':', 1)[1])
        text = group.write()
        assert text == "$ group: name='Skin'; is_visible=False; elements=1:10:2; nodes=1:5,9\n", text

        group2 = ModelGroup.create_from_line(text.split(':', 1)[1])
        assert group2.write() == text

        bad = ModelGroup('a;b', elements=[(1, 1, 1)])
        with self.assertRaises(AssertionError):
            bad.write()

    def test_model_group_round_trip(self):
        """
        Tests the wingbox '$ group:' comments survive read -> write -> read
        and are written at the top of the bulk data (the vectorized BDF is
        tested in test_vector_comments.py)

        Exact: group names and text
        """
        model = read_bdf(WINGBOX_BDF_FILENAME, debug=None)
        assert len(model.model_groups) == 10, list(model.model_groups)
        expected = {name: group.write() for name, group in model.model_groups.items()}

        bdf_file = StringIO()
        model.write_bdf(bdf_file, close=False)
        msg = bdf_file.getvalue()
        check_groups_after_begin_bulk(msg, len(expected))

        model2 = BDF(debug=None)
        model2.read_bdf(StringIO(msg))
        actual = {name: group.write() for name, group in model2.model_groups.items()}
        assert actual == expected


def check_groups_after_begin_bulk(msg: str, ngroups: int) -> None:
    """the group lines are in the bulk data, before the first GRID"""
    lines = msg.splitlines()
    ibulk = lines.index('BEGIN BULK')
    igroups = [i for i, line in enumerate(lines) if line.startswith('$ group:')]
    igrid = next(i for i, line in enumerate(lines) if line.startswith('GRID'))
    assert len(igroups) == ngroups, igroups
    assert ibulk < min(igroups) and max(igroups) < igrid, (ibulk, igroups, igrid)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
