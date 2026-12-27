"""
Tests the OP2 geometry readers on 64-bit NX OP2s (PARAM,OP2FMT,64).

Each model is written with pyNastran's ``write_op2`` in both 32-bit (size=4)
and 64-bit (size=8) formats, then read back and compared card-by-card.
"""
import tempfile
import unittest
from pathlib import Path

from cpylog import SimpleLogger
import pyNastran
from pyNastran.bdf.cards.base_card import BaseCard
from pyNastran.op2.op2_geom import OP2Geom, read_op2_geom

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'

# card ids are compared exactly; floats to RTOL because the 32-bit file
# stores float32 values (e.g., 0.3 -> 0.30000001192...)
RTOL = 1e-5

# values below this are integer flags read with a float view
# (e.g., PBEND DELTAN=1 -> 1.4e-45 in 32-bit and 4.9e-324 in 64-bit)
DENORMAL = 1e-30


def _read_geom(op2_filename: Path) -> OP2Geom:
    """reads the geometry of an OP2 (results are skipped)"""
    log = SimpleLogger(level='error')
    # only the geometry is tested; grid_point_weight is a cheap result
    # table, so the other result tables are skipped
    model = read_op2_geom(op2_filename, xref=False, log=log, debug=None,
                          include_results=['grid_point_weight'])
    return model


def _get_cards(model: OP2Geom) -> dict[str, list[BaseCard]]:
    """
    Gets every card of the model sorted by card type.

    Notes
    -----
    Walks the dict attributes of the model (nodes, elements, loads, ...),
    whose values are cards or lists of cards (loads, spcs, ...).
    """
    cards: dict[str, list[BaseCard]] = {}
    for name, value in vars(model).items():
        if not isinstance(value, dict) or name.startswith('_'):
            continue
        for key in sorted(value, key=str):
            objs = value[key]
            if not isinstance(objs, list):
                objs = [objs]
            for obj in objs:
                if isinstance(obj, BaseCard) and hasattr(obj, 'type'):
                    cards.setdefault(obj.type, []).append(obj)
    return cards


def _sort_key(card: BaseCard) -> str:
    """
    Sort key for cards of the same type (floats to 4 significant digits).

    Notes
    -----
    NX doesn't always write a record in the same order in the 32-bit and
    64-bit OP2 (e.g., two PLOADs with the same SID).
    """
    fields = [f'{value:.4g}' if isinstance(value, float) else str(value)
              for value in card.raw_fields()]
    return ' '.join(fields)


def _fields_equal(fields32: list, fields64: list) -> bool:
    """compares the raw fields of a card (ints/strings exactly, floats to RTOL)"""
    if len(fields32) != len(fields64):
        return False
    for value32, value64 in zip(fields32, fields64):
        if isinstance(value32, float) or isinstance(value64, float):
            try:
                value32 = float(value32)
                value64 = float(value64)
            except (TypeError, ValueError):
                return False
            if abs(value32) < DENORMAL and abs(value64) < DENORMAL:
                continue
            if abs(value64 - value32) > RTOL * max(abs(value32), abs(value64)):
                return False
        elif isinstance(value32, str) or isinstance(value64, str):
            if str(value32).strip() != str(value64).strip():
                return False
        elif isinstance(value32, list) or isinstance(value64, list):
            if not _fields_equal(list(value32), list(value64)):
                return False
        elif value32 != value64:
            return False
    return True


class TestGeomOP2Fmt64(unittest.TestCase):
    """compares the geometry of 32-bit and 64-bit (PARAM,OP2FMT,64) NX OP2s"""

    def _compare_32_vs_64(self, name: str, model: OP2Geom, tmpdir: Path) -> None:
        model.set_as_nx()
        op2_filename32 = tmpdir / f'{name}_32.op2'
        op2_filename64 = tmpdir / f'{name}_64.op2'
        model.write_op2(op2_filename32, size=4)
        model.write_op2(op2_filename64, size=8)

        model32 = _read_geom(op2_filename32)
        model64 = _read_geom(op2_filename64)

        count32 = {key: value for key, value in model32.card_count.items()
                   if key != 'PARAM'}
        count64 = {key: value for key, value in model64.card_count.items()
                   if key != 'PARAM'}
        self.assertEqual(count32, count64, msg=f'{name}: card_count')

        cards32 = _get_cards(model32)
        cards64 = _get_cards(model64)
        self.assertEqual(sorted(cards32), sorted(cards64), msg=f'{name}: card types')
        for card_type, objs32 in cards32.items():
            if card_type == 'PARAM':  # PARAM,OP2FMT differs by design
                continue
            objs64 = cards64[card_type]
            self.assertEqual(len(objs32), len(objs64), msg=f'{name}: {card_type}')
            for obj32, obj64 in zip(sorted(objs32, key=_sort_key),
                                    sorted(objs64, key=_sort_key)):
                fields32 = obj32.raw_fields()
                fields64 = obj64.raw_fields()
                self.assertTrue(
                    _fields_equal(fields32, fields64),
                    msg=f'{name}: {card_type}\n32: {fields32}\n64: {fields64}')

    def test_geom_op2fmt64(self):
        """
        Writes 32-bit (size=4) and 64-bit (size=8) OP2s from tracked models
        and a synthetic model covering additional cards, then reads both with
        read_op2_geom and checks that:
          - the 64-bit read doesn't raise
          - card_count is the same (except PARAM)
          - each card has the same raw fields (ints/strings exact, floats RTOL=1e-5)
        """
        relpaths = [
            'elements/static_elements.op2',
            'elements/modal_random_elements_nx.op2',
            'elements/time_thermal_elements.op2',
            'aero/2_mode_flutter/0012_flutter.op2',
            'aero/freedlm/freedlm.op2',
            'nx/acoustic/acoustic_box_aml_femao108.op2',
            'nx/acoustic/acoustic_duct_loads108.op2',
            'other/ehbus69.op2',
        ]
        log = SimpleLogger(level='error')
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir_path = Path(tmpdir)
            for rel in relpaths:
                name = Path(rel).stem
                with self.subTest(name=name):
                    model = read_op2_geom(
                        MODEL_PATH / rel, xref=False, log=log, debug=None,
                        include_results=['grid_point_weight'])
                    self._compare_32_vs_64(name, model, tmpdir_path)

            # Synthetic model for cards not covered by the tracked OP2s above
            with self.subTest(name='synthetic_cards'):
                synth = OP2Geom(mode='nx', log=log, debug=None)
                for nid, xyz in (
                    (1, [0., 0., 0.]), (2, [1., 0., 0.]),
                    (3, [1., 1., 0.]), (4, [0., 1., 0.]),
                ):
                    synth.add_grid(nid, xyz)
                synth.add_spoint([101, 102])
                synth.add_epoint([201])
                synth.add_mat1(1, 3.0e7, None, 0.3, rho=0.28)
                synth.add_mat4(2, k=10.0, cp=1.0, rho=0.1)
                synth.add_mathp(3, a10=1.0, a01=0.5, d1=0.01)
                synth.add_pshell(1, mid1=1, t=0.1)
                synth.add_plplane(2, 3)
                synth.add_cquad4(1, 1, [1, 2, 3, 4])
                synth.add_cquad(2, 2, [1, 2, 3, 4, None, None, None, None, None])
                synth.add_plotel(10, [1, 2])
                synth.add_cmass3(20, 10, [101, 102])
                synth.add_pmass(10, 1.5)
                synth.add_cmass4(21, 2.5, [101, 102])
                synth.add_phbdy(30, af=1.0)
                synth.add_chbdyg(31, 'AREA4', [1, 2, 3, 4])
                synth.add_chbdyp(32, 30, 'LINE', 1, 2)
                synth.add_pconv(33, mid=2)
                synth.add_conv(31, 33, [101, 0, 0, 0])
                synth.add_radm(34, 0.8, [0.8])
                synth.add_force2(40, 2, 50.0, 1, 2, 3, 4)
                synth.add_pload2(40, 10.0, [1])
                synth.add_spc(50, [1], ['123456'], [0.0])
                synth.add_spcd(40, [2], ['1'], [0.01])
                synth.add_suport1(51, [3], ['123'])
                synth.add_eigrl(60, v1=0.0, v2=100.0, nd=5)
                synth.add_delay(61, [1], [1], [0.05])
                synth.add_tload2(62, 40, delay=61, T1=0.0, T2=1.0, frequency=10.0)
                synth.add_tabrnd1(63, [1.0, 10.0], [0.1, 0.2])
                synth.add_randps(64, 1, 1, x=1.0, y=0.0, tid=63)
                synth.add_diverg(65, 5, [0.5, 0.8])
                synth.add_monpnt2('MP2', 'test', 'STRESS', 'CQUAD4', 'SXX', 1)
                self._compare_32_vs_64('synthetic_cards', synth, tmpdir_path)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
