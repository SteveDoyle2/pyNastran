"""
Tests BDF.write_bdfs: edit a deck that has INCLUDE files and write it back into
the same file structure: next version beside the originals (the default,
versioning='bump', or versioning='_v4'), in place, into a new folder, or with a
suffix.

The deck tree is written by the tests into a temporary folder::

    main.bdf                  executive/case control, PARAM, EIGRL, DAMPING
      INCLUDE 'mesh/nodes.bdf'      GRID (CP=5), CORD2R, EPOINT
        INCLUDE 'mesh/more_nodes.inc'  GRID (nested include, path from main)
      INCLUDE 'mesh/elements.bdf'   CQUAD4, RBE2, CONM2
      INCLUDE 'props.bdf'           PSHELL, MAT1, SPC1, SET1, DESVAR, DVPREL1
"""
import os
import shutil
import tempfile
import unittest
from collections import Counter
from io import StringIO
from typing import Any

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.bdf_interface.write_mesh_file import (
    MAIN_DECK_ONLY_ATTRS, _card_ifile, _is_card, next_version_filename)

LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

MAIN_BDF = """SOL 103
CEND
TITLE = write_bdfs test
SUBCASE 1
  METHOD = 10
  SPC = 1
  DISPLACEMENT = ALL
BEGIN BULK
PARAM,POST,-1
EIGRL,10,,,6
DAMPING,30,0.02
INCLUDE 'mesh/nodes.bdf'
INCLUDE 'mesh/elements.bdf'
INCLUDE 'props.bdf'
ENDDATA
"""
NODES_BDF = """CORD2R,5,,0.,0.,1.,0.,0.,2.,
,1.,0.,1.
GRID,1,5,0.,0.,0.
GRID,2,5,1.,0.,0.
EPOINT,101,102
INCLUDE 'mesh/more_nodes.inc'
"""
MORE_NODES_INC = """GRID,3,5,1.,1.,0.
GRID,4,5,0.,1.,0.
GRID,5,,0.5,0.5,1.
GRID,7,,9.,9.,9.
"""
ELEMENTS_BDF = """CQUAD4,10,1,1,2,3,4
RBE2,20,5,123456,1,2,3,4
CONM2,30,5,,2.0
"""
PROPS_BDF = """PSHELL,1,1,0.1
MAT1,1,7.0e10,,0.3,2700.
SPC1,1,123456,1
SET1,40,1,2,3
DESVAR,1,THICK,0.1,0.01,1.0
DVPREL1,1,PSHELL,1,T,,,,,
,1,1.0
"""
FILES = {
    'main.bdf': MAIN_BDF,
    os.path.join('mesh', 'nodes.bdf'): NODES_BDF,
    os.path.join('mesh', 'more_nodes.inc'): MORE_NODES_INC,
    os.path.join('mesh', 'elements.bdf'): ELEMENTS_BDF,
    'props.bdf': PROPS_BDF,
}


def write_deck_tree(dirname: str) -> str:
    """Writes the test deck tree into dirname; returns the main deck path."""
    for rel_filename, text in FILES.items():
        filename = os.path.join(dirname, rel_filename)
        os.makedirs(os.path.dirname(filename), exist_ok=True)
        with open(filename, 'w') as bdf_file:
            bdf_file.write(text)
    return os.path.join(dirname, 'main.bdf')


def cards_by_file(model: BDF) -> Counter:
    """Counter of (card type, file relative to the main deck) over every card."""
    main_dirname = os.path.dirname(os.path.abspath(model.active_filenames[0]))
    counter: Counter = Counter()
    seen: set[int] = set()

    def walk(value: Any) -> None:
        if _is_card(value):
            if id(value) not in seen:
                seen.add(id(value))
                filename = os.path.abspath(model.active_filenames[_card_ifile(value)])
                counter[(value.type, os.path.relpath(filename, main_dirname))] += 1
        elif isinstance(value, dict):
            for valuei in value.values():
                walk(valuei)
        elif isinstance(value, list):
            for valuei in value:
                walk(valuei)

    for key, value in model.__dict__.items():
        if key in ('writer', 'superelement_models') or key in MAIN_DECK_ONLY_ATTRS:
            continue
        walk(value)
    return counter


def _strip_version(counter: Counter, version: str) -> Counter:
    """cards_by_file keys with ``<stem><version><ext>`` renamed to ``<stem><ext>``"""
    out: Counter = Counter()
    for (card_type, rel_filename), count in counter.items():
        stem, ext = os.path.splitext(rel_filename)
        assert stem.endswith(version), rel_filename
        out[(card_type, stem[:-len(version)] + ext)] = count
    return out


def read_text(filename: str) -> str:
    with open(filename, 'r') as bdf_file:
        return bdf_file.read()


class TestWriteBdfs(unittest.TestCase):
    """write_bdfs on a deck with nested INCLUDE files"""

    def setUp(self) -> None:
        self.log = SimpleLogger(level=LOG_LEVEL)
        self._tmp = tempfile.TemporaryDirectory()
        self.dirname = self._tmp.name
        self.main_filename = write_deck_tree(os.path.join(self.dirname, 'orig'))

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _read(self, bdf_filename: str) -> BDF:
        return read_bdf(bdf_filename, log=self.log)

    def test_out_dirname(self) -> None:
        """
        Edit a node and an element, write the tree into a new folder.

        Tests (exact unless noted):
         * every card type is in the same relative file as in the original
           (cards_by_file), including the cards the old write_bdfs dropped
           (EIGRL, DAMPING, CORD2R, SET1, DESVAR, DVPREL1) or crashed on (EPOINT)
         * the edited GRID/CQUAD4 values are in the new files (GRID xyz atol=1e-12)
         * the original files are byte-for-byte unchanged
         * INCLUDE paths point into the new folder; no '$ INCLUDE processed' lines
         * the returned map lists every file
        """
        model = self._read(self.main_filename)
        expected = cards_by_file(model)
        assert ('EIGRL', 'main.bdf') in expected, expected
        assert ('EPOINT', os.path.join('mesh', 'nodes.bdf')) in expected, expected

        model.nodes[3].xyz[2] = 0.25
        # a cross-referenced element writes nodes_ref, so re-link after the edit
        elem = model.elements[10]
        elem.uncross_reference()
        elem.nodes = [1, 2, 4, 3]
        elem.cross_reference(model)
        out_dirname = os.path.join(self.dirname, 'new')
        out_files_map = model.write_bdfs(out_dirname=out_dirname)

        for rel_filename, text in FILES.items():
            new_filename = os.path.join(out_dirname, rel_filename)
            assert os.path.exists(new_filename), new_filename
            orig_filename = os.path.join(self.dirname, 'orig', rel_filename)
            assert read_text(orig_filename) == text, orig_filename
            assert out_files_map[os.path.abspath(orig_filename)] == os.path.abspath(new_filename)
            assert '$ INCLUDE processed' not in read_text(new_filename), new_filename

        main_text = read_text(os.path.join(out_dirname, 'main.bdf'))
        assert 'orig' not in main_text and '..' not in main_text, main_text

        model2 = self._read(os.path.join(out_dirname, 'main.bdf'))
        assert cards_by_file(model2) == expected, (cards_by_file(model2), expected)
        np.testing.assert_allclose(model2.nodes[3].xyz, [1., 1., 0.25], atol=1e-12)
        assert model2.elements[10].node_ids == [1, 2, 4, 3], model2.elements[10].node_ids
        assert model2.case_control_deck.subcases[1].get_int_parameter('METHOD') == 10

    def test_overwrite(self) -> None:
        """
        Edit and overwrite the original files twice.

        Tests (exact): the edit is in the original file it was read from, the
        cards stay in their files, and a second overwrite without edits is
        byte-for-byte identical (no growing comments / INCLUDE lines).
        """
        model = self._read(self.main_filename)
        expected = cards_by_file(model)
        model.properties[1].t = 0.2
        model.write_bdfs(overwrite=True)

        props_filename = os.path.join(self.dirname, 'orig', 'props.bdf')
        assert 'PSHELL' in read_text(props_filename)
        assert 'PSHELL' not in read_text(self.main_filename)

        model2 = self._read(self.main_filename)
        assert model2.properties[1].t == 0.2, model2.properties[1].t
        assert cards_by_file(model2) == expected

        texts = {fname: read_text(fname) for fname in model2.active_filenames}
        model2.write_bdfs(overwrite=True)
        texts2 = {fname: read_text(fname) for fname in model2.active_filenames}
        assert texts2 == texts

    def test_suffix_and_new_cards(self) -> None:
        """
        suffix='_new' next to the originals; a card added in code goes to the
        main deck and a deleted card is gone from its INCLUDE file.

        Tests (exact): the _new files exist beside the originals, the originals
        are unchanged, GRID 6 (added) is in main_new.bdf, GRID 7 (deleted) is
        gone, the other cards keep their files. (GRID 7 deleted, RBE2 deleted)
        """
        model = self._read(self.main_filename)
        expected = cards_by_file(model)
        model.add_grid(6, [2., 2., 2.])
        del model.nodes[7]
        del model.rigid_elements[20]
        model.write_bdfs(suffix='_new')

        orig_dirname = os.path.join(self.dirname, 'orig')
        for rel_filename, text in FILES.items():
            assert read_text(os.path.join(orig_dirname, rel_filename)) == text
            stem, ext = os.path.splitext(rel_filename)
            assert os.path.exists(os.path.join(orig_dirname, f'{stem}_new{ext}'))

        model2 = self._read(os.path.join(orig_dirname, 'main_new.bdf'))
        expected[('GRID', 'main.bdf')] += 1
        expected[('GRID', os.path.join('mesh', 'more_nodes.inc'))] -= 1
        expected[('RBE2', os.path.join('mesh', 'elements.bdf'))] -= 1
        renamed = Counter()
        for (card_type, rel_filename), count in cards_by_file(model2).items():
            stem, ext = os.path.splitext(rel_filename)
            assert stem.endswith('_new'), rel_filename
            renamed[(card_type, stem[:-4] + ext)] = count
        expected = Counter({key: value for key, value in expected.items() if value})
        assert renamed == expected, (renamed, expected)

    def test_size16_and_file_objects(self) -> None:
        """
        size=16 into StringIO objects via out_files_map.

        Tests: the GRID coordinates survive the 16-character fields exactly
        (1/3 written by write_bdfs and read back, atol=1e-14 vs size 8's ~1e-7);
        INCLUDE statements for unmapped files keep the original paths.
        """
        model = self._read(self.main_filename)
        model.nodes[1].xyz[0] = 1. / 3.
        nodes_filename = os.path.abspath(model.active_filenames[1])
        main_file = StringIO()
        nodes_file = StringIO()
        model.write_bdfs({model.active_filenames[0]: main_file,
                          nodes_filename: nodes_file},
                         size=16, close=False)
        nodes_text = nodes_file.getvalue()
        assert 'GRID*' in nodes_text, nodes_text
        model_nodes = BDF(log=self.log)
        bulk = ''.join(line for line in nodes_text.splitlines(keepends=True)
                       if not line.startswith('INCLUDE'))
        model_nodes.read_bdf(StringIO(bulk), punch=True, xref=False)
        assert abs(model_nodes.nodes[1].xyz[0] - 1. / 3.) < 1e-14, model_nodes.nodes[1].xyz
        assert 'INCLUDE' in main_file.getvalue()

    def test_next_version(self) -> None:
        """
        The default write_bdfs() (versioning='bump'): every file gets its next
        version beside the original (model.bdf -> model_v2.bdf -> model_v3.bdf).

        Tests (exact):
         * first write: <name>_v2 for every file; the originals are unchanged;
           INCLUDEs in main_v2.bdf point at the _v2 files; cards stay in their
           (renamed) files
         * reading main_v2.bdf and writing again gives _v3
         * an existing version is skipped, not overwritten (props_v4.bdf made by
           hand -> props.bdf's next version from v3 is v5)
        """
        orig_dirname = os.path.join(self.dirname, 'orig')
        model = self._read(self.main_filename)
        expected = cards_by_file(model)
        model.nodes[1].xyz[2] = 0.5
        out_files_map = model.write_bdfs()
        for rel_filename, text in FILES.items():
            stem, ext = os.path.splitext(rel_filename)
            orig_filename = os.path.abspath(os.path.join(orig_dirname, rel_filename))
            assert read_text(orig_filename) == text
            assert out_files_map[orig_filename] == os.path.join(orig_dirname, f'{stem}_v2{ext}')

        main_v2 = os.path.join(orig_dirname, 'main_v2.bdf')
        main_text = read_text(main_v2)
        assert "props_v2.bdf'" in main_text and "props.bdf'" not in main_text, main_text
        model2 = self._read(main_v2)
        assert model2.nodes[1].xyz[2] == 0.5
        assert _strip_version(cards_by_file(model2), '_v2') == expected

        with open(os.path.join(orig_dirname, 'props_v4.bdf'), 'w') as bdf_file:
            bdf_file.write('$ made by hand\n')
        out_files_map2 = model2.write_bdfs()
        assert out_files_map2[os.path.abspath(main_v2)] == os.path.join(orig_dirname, 'main_v3.bdf')
        props_v2 = os.path.abspath(os.path.join(orig_dirname, 'props_v2.bdf'))
        assert out_files_map2[props_v2] == os.path.join(orig_dirname, 'props_v3.bdf')
        assert read_text(os.path.join(orig_dirname, 'props_v4.bdf')) == '$ made by hand\n'
        model3 = self._read(os.path.join(orig_dirname, 'main_v3.bdf'))
        assert _strip_version(cards_by_file(model3), '_v3') == expected

        # props_v3 now exists; v4 is the hand-made file -> v5
        assert next_version_filename(props_v2) == os.path.join(orig_dirname, 'props_v5.bdf')

    def test_versioning_explicit(self) -> None:
        """
        versioning='_v4': every file gets _v4, whatever its current version.

        Tests (exact):
         * main.bdf + includes -> *_v4; the INCLUDEs point at the _v4 files and
           the cards stay in their files
         * writing '_v4' again raises FileExistsError and leaves the files alone
         * versioning='bump' after that gives _v5 (skips nothing: v5 is free)
         * bad values ('v4', '_v1', 'latest') raise ValueError; versioning with
           overwrite=True raises ValueError
        """
        orig_dirname = os.path.join(self.dirname, 'orig')
        model = self._read(self.main_filename)
        expected = cards_by_file(model)
        out_files_map = model.write_bdfs(versioning='_v4')
        for rel_filename in FILES:
            stem, ext = os.path.splitext(rel_filename)
            orig_filename = os.path.abspath(os.path.join(orig_dirname, rel_filename))
            assert out_files_map[orig_filename] == os.path.join(orig_dirname, f'{stem}_v4{ext}')
        main_v4 = os.path.join(orig_dirname, 'main_v4.bdf')
        text_v4 = read_text(main_v4)
        model4 = self._read(main_v4)
        assert _strip_version(cards_by_file(model4), '_v4') == expected

        with self.assertRaises(FileExistsError):
            model.write_bdfs(versioning='_v4')
        assert read_text(main_v4) == text_v4

        out_files_map5 = model4.write_bdfs(versioning='bump')
        assert out_files_map5[os.path.abspath(main_v4)] == os.path.join(orig_dirname, 'main_v5.bdf')

        for versioning in ('v4', '_v1', 'latest'):
            with self.assertRaises(ValueError):
                model.write_bdfs(versioning=versioning)
        with self.assertRaises(ValueError):
            model.write_bdfs(versioning='bump', overwrite=True)

    def test_next_version_filename(self) -> None:
        """
        next_version_filename naming rules (exact): unversioned -> _v2,
        _v9 -> _v10, a non-integer version is not a version.
        """
        dirname = os.path.join(self.dirname, 'names')
        cases = [
            ('model.bdf', 'model_v2.bdf'),
            ('model_v2.bdf', 'model_v3.bdf'),
            ('model_v9.dat', 'model_v10.dat'),
            ('model_v2a.bdf', 'model_v2a_v2.bdf'),
            ('wing_v1.inc', 'wing_v2.inc'),
        ]
        for name, expected in cases:
            new_filename = next_version_filename(os.path.join(dirname, name))
            assert new_filename == os.path.join(os.path.abspath(dirname), expected), (name, new_filename)

    def test_errors(self) -> None:
        """
        Tests: two output modes raise ValueError; a map with none of the deck's
        files raises RuntimeError; a model that was not read from a file raises
        RuntimeError. A map with only one INCLUDE writes just that file.
        """
        model = self._read(self.main_filename)
        with self.assertRaises(ValueError):
            model.write_bdfs(overwrite=True, suffix='_new')
        with self.assertRaises(RuntimeError):
            model.write_bdfs({os.path.join(self.dirname, 'other.bdf'): StringIO()})
        props_file = StringIO()
        props_filename = [fname for fname in model.active_filenames
                          if fname.endswith('props.bdf')][0]
        model.write_bdfs({props_filename: props_file}, close=False)
        props_text = props_file.getvalue()
        assert 'PSHELL' in props_text and 'GRID' not in props_text, props_text
        assert 'SOL 103' not in props_text, props_text
        model_code = BDF(log=self.log)
        model_code.add_grid(1, [0., 0., 0.])
        with self.assertRaises(RuntimeError):
            model_code.write_bdfs(suffix='_new')

    def test_model_decks(self) -> None:
        """
        write_bdfs(out_dirname=...) on decks from models/ (one per feature area:
        aero/optimization/acoustics/include tree).

        Tests (exact): each card type lands in the same relative file, same count.
        """
        model_path = os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models')
        bdf_filenames = [
            os.path.join(model_path, 'bwb', 'bwb_saero.bdf'),
            os.path.join(model_path, 'aero', 'f16_ma41.bdf'),
            os.path.join(model_path, 'sol_101_elements', 'static_solid_shell_bar.bdf'),
            os.path.join(model_path, 'fsi', 'fsi.bdf'),
            os.path.join(model_path, 'nx', 'acoustic', 'acoustic_duct_loads108.bdf'),
            os.path.join(os.path.dirname(pyNastran.__file__), 'bdf', 'test', 'unit',
                         'include_bug', 'main_input.bdf'),
        ]
        for bdf_filename in bdf_filenames:
            if not os.path.exists(bdf_filename):
                continue
            model = read_bdf(bdf_filename, log=self.log, xref=False)
            out_dirname = os.path.join(self.dirname, 'models')
            shutil.rmtree(out_dirname, ignore_errors=True)
            out_files_map = model.write_bdfs(out_dirname=out_dirname)
            main_filename2 = out_files_map[os.path.abspath(model.active_filenames[0])]
            model2 = read_bdf(main_filename2, log=self.log, xref=False)
            assert cards_by_file(model2) == cards_by_file(model), bdf_filename


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
