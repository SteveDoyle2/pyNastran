"""
Tests the OP2 geometry readers on 64-bit NX OP2s (PARAM,OP2FMT,64).

Each model in models/op2fmt64 is a pair of OP2s written by the same deck:
``<name>.op2`` (PARAM,OP2FMT,32) and ``<name>_op2fmt64.op2`` (PARAM,OP2FMT,64).
The geometry of the 64-bit file is compared to the geometry of the 32-bit file.
"""
import unittest
from pathlib import Path

from cpylog import SimpleLogger
import pyNastran
from pyNastran.bdf.cards.base_card import BaseCard
from pyNastran.op2.op2_geom import OP2Geom, read_op2_geom

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models' / 'op2fmt64'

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

    def test_geom_op2fmt64(self):
        """
        Reads the 32-bit and 64-bit OP2 of each deck with read_op2_geom and
        checks that:
          - the 64-bit read doesn't raise
          - card_count is the same (except PARAM; OP2FMT differs by design)
          - each card has the same raw fields:
             - ints/strings: exact
             - floats: relative tolerance RTOL=1e-5 (float32 vs float64);
               values below 1e-30 (integer flags read as floats) are equal

        Cards covered (64-bit readers that were fixed):
         - geom_static: MONPNT2, SPCD, SPC
         - geom_accel: ACCEL
         - geom_cord3g: CORD3G
         - geom_desc: DESC (logged; the 32-bit DESC record is empty)
         - geom_thermal_view: CHBDYG, CHBDYP, PHBDY, VIEW, RADM, PLOTEL, CONV, PCONV
         - geom_cmass: CMASS3, CMASS4
         - geom_force2: FORCE2
         - geom_pload2: PLOAD2
         - acoustic_femao: AMLREG, MICPNT
         - hyperelastic_quad: PLPLANE
         - beam_meffmass: EIGRL, SPCD, TABRND1, RANDPS, TLOAD2, DELAY
         - flutter_pk: AERO, MKAERO1, FLFACT, FLUTTER, SPLINE1
         - trim_aero: AECOMP, AELINK, DIVERG, MONPNT1, SUPORT1, SPLINE1
         - static_elements_nx: PLOTEL, PBEND, EPOINT, FORCE1, FORCE2,
           MOMENT1, MOMENT2, PLOAD, PTUBE, CDAMP3, CDAMP4, PVISC
         - modal_random_elements_nx: RANDPS, TABRND1
         - time_thermal_elements: CONV, PCONV, CHBDYE
        """
        names = [
            'geom_static', 'geom_accel', 'geom_cord3g', 'geom_desc',
            'geom_thermal_view', 'geom_cmass', 'geom_force2', 'geom_pload2',
            'acoustic_femao', 'hyperelastic_quad',
            'beam_meffmass', 'flutter_pk', 'trim_aero', 'static_elements_nx',
            'modal_random_elements_nx', 'time_thermal_elements',
        ]
        nchecked = 0
        for name in names:
            op2_filename32 = MODEL_PATH / f'{name}.op2'
            op2_filename64 = MODEL_PATH / f'{name}_op2fmt64.op2'
            if not op2_filename32.exists() or not op2_filename64.exists():
                continue
            with self.subTest(name=name):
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
                nchecked += 1
        if nchecked == 0:
            self.skipTest(f'no OP2 pairs found in {MODEL_PATH}')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
