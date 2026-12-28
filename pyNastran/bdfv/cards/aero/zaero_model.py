from __future__ import annotations
from dataclasses import dataclass
from functools import partial
from typing import Any, Callable, Optional, TYPE_CHECKING

from pyNastran.bdf.bdf_interface.utils import sorteddict

from pyNastran.bdf.cards.aero.zaero_cards.zaero_sets import SETADD
from pyNastran.bdf.cards.aero.zaero_cards.atm import (
    ATMOS, FIXMATM, FIXHATM, FIXMACH, FIXMDEN,
)
from pyNastran.bdf.cards.aero.zaero_cards.spline import (
    SPLINE1_ZAERO, SPLINE2_ZAERO, SPLINE3_ZAERO, SPLINEM,
)
from pyNastran.bdf.cards.aero.zaero_cards.geometry import (
    PANLST1, PANLST2, PANLST3, SEGMESH,
    BODY7, PAFOIL7, PAFOIL8, AESURFZ, AESLINK,
)
from pyNastran.bdf.cards.aero.zaero_cards.plot import (
    PLTAERO, PLTMODE, PLTVG, PLTFLUT, PLTTIME,
    PLTCP, PLTMIST, PLTSURF, PLTBODE, PLTTRIM,
)
from pyNastran.bdf.cards.aero.zaero_cards.flutter import FLUTTER_ZAERO, MKAEROZ
from pyNastran.bdf.cards.aero.zaero_cards.trim import TRIM_ZAERO, TRIMVAR, TRIMLNK
from pyNastran.bdf.cards.aero.zaero_cards.manuever import (
    MLOADS, EXTINP, EXTOUT, TRIMFNC, ACTU, LOADMOD, RBRED,
)
from pyNastran.bdf.cards.aero.zaero_cards.gust import GLOADS, DGUST, CGUST
from pyNastran.bdf.cards.aero.zaero_cards.ase import (
    ASE, ASECONT, ASESNSR, ASESNS1, CJUNCT, CONCT, TFSET,
    MIMOSS, SISOTF, SENSET, SURFSET, CNCTSET, ASEGAIN, GAINSET,
    AEROLAG, MIMOTF, SENSR, GAIN, SUMBLK, DEADBN, DELAY_ZAERO,
    FILTFL, LIMTR,
)
from pyNastran.bdf.cards.aero.zaero_cards.bdf_tables import (
    TABLED1_ZAERO, TABDMP1_ZAERO,
)
from pyNastran.bdf.cards.aero.zaero_cards.dmi import DMIL
from pyNastran.bdf.cards.aero.zaero_cards.cards import (
    MLDPRNT, MLDSTAT, MINSTAT, MLDTRIM, MLDCOMD, MLDTIME,
    AEROZ, ACOORD, ATTACH, EXTFILE, CONMLST, CPFACT, APCONST,
    SPLINE0, PBODY7, TRIMFLT, ASEOUT, CMARGIN, OUTPUT4, CROSPSD,
    FOILSEC, GENGUST, MFTGUST, DMIS, CELLWNG, CELLBOX, INPCFD, OMITCFD,
    WT1AJJ, WT1FRC, WT2AJJ, WTUCP, TRIMOBJ, TRIMCON, APCNSND, APCNSCP,
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike


@dataclass(frozen=True)
class ZaeroCardSpec:
    """Declarative specification for a ZAERO card stored on ``BDF.zaero``."""
    card_name: str
    cls: type
    attr: str
    key: str | Callable[[Any], Any] | None = None
    storage: str = 'dict'            # 'dict' | 'dict_list' | 'singleton'
    duplicate: str = 'error'         # 'error' | 'warn_skip' | 'auto_increment'
    section: str = 'OTHER'
    overrides_nastran: bool = False


def _dmil_key(card: DMIL) -> tuple[str, int, int]:
    return (card.name, card.row, card.col)


# Single source of truth for all unvectorized ZAERO cards on BDF.zaero.
# CAERO7 is handled by the vectorized model.caero7 (exposed via zaero.caero7).
ZAERO_CARD_SPECS: tuple[ZaeroCardSpec, ...] = (
    # --- GENERAL / ATMOSPHERE ---
    ZaeroCardSpec('AEROZ', AEROZ, 'aeroz', None, storage='singleton', section='GENERAL'),
    ZaeroCardSpec('ACOORD', ACOORD, 'acoord', 'cid', section='GENERAL'),
    ZaeroCardSpec('ATMOS', ATMOS, 'atmos', 'atmos_id', section='GENERAL'),
    ZaeroCardSpec('FIXMATM', FIXMATM, 'flutter_table', 'sid', section='GENERAL'),
    ZaeroCardSpec('FIXHATM', FIXHATM, 'flutter_table', 'sid', section='GENERAL'),
    ZaeroCardSpec('FIXMACH', FIXMACH, 'flutter_table', 'sid', section='GENERAL'),
    ZaeroCardSpec('FIXMDEN', FIXMDEN, 'flutter_table', 'sid', section='GENERAL'),

    # --- GEOMETRY ---
    ZaeroCardSpec('BODY7', BODY7, 'body7', 'eid', section='GEOMETRY'),
    ZaeroCardSpec('PBODY7', PBODY7, 'pbody7', 'pid', section='GEOMETRY'),
    ZaeroCardSpec('SEGMESH', SEGMESH, 'segmesh', 'pid', section='GEOMETRY'),
    ZaeroCardSpec('PAFOIL7', PAFOIL7, 'pafoil', 'pid', section='GEOMETRY'),
    ZaeroCardSpec('PAFOIL8', PAFOIL8, 'pafoil', 'pid', section='GEOMETRY'),
    ZaeroCardSpec('PANLST1', PANLST1, 'panlsts', 'eid', storage='dict_list', section='GEOMETRY'),
    ZaeroCardSpec('PANLST2', PANLST2, 'panlsts', 'eid', storage='dict_list', section='GEOMETRY'),
    ZaeroCardSpec('PANLST3', PANLST3, 'panlsts', 'eid', storage='dict_list', section='GEOMETRY'),
    ZaeroCardSpec('AESURFZ', AESURFZ, 'aesurfz', 'aesid', section='GEOMETRY'),
    ZaeroCardSpec('AESLINK', AESLINK, 'aeslink', 'label', section='GEOMETRY'),
    ZaeroCardSpec('ATTACH', ATTACH, 'attach', 'attach_id', section='GEOMETRY'),
    ZaeroCardSpec('FOILSEC', FOILSEC, 'foilsec', 'card_id', duplicate='auto_increment', section='GEOMETRY'),
    ZaeroCardSpec('CELLWNG', CELLWNG, 'cellwng', 'card_id', duplicate='auto_increment', section='GEOMETRY'),
    ZaeroCardSpec('CELLBOX', CELLBOX, 'cellbox', 'card_id', duplicate='auto_increment', section='GEOMETRY'),

    # --- SPLINES ---
    ZaeroCardSpec('SPLINE0', SPLINE0, 'spline0', 'eid', section='SPLINES'),
    ZaeroCardSpec('SPLINE1', SPLINE1_ZAERO, 'splines', 'eid', section='SPLINES', overrides_nastran=True),
    ZaeroCardSpec('SPLINE2', SPLINE2_ZAERO, 'splines', 'eid', section='SPLINES', overrides_nastran=True),
    ZaeroCardSpec('SPLINE3', SPLINE3_ZAERO, 'splines', 'eid', section='SPLINES', overrides_nastran=True),
    ZaeroCardSpec('SPLINEM', SPLINEM, 'splinem', None, storage='singleton', section='SPLINES'),

    # --- FLUTTER ---
    ZaeroCardSpec('MKAEROZ', MKAEROZ, 'mkaeroz', 'sid', section='FLUTTER'),
    ZaeroCardSpec('FLUTTER', FLUTTER_ZAERO, 'flutter', 'sid', section='FLUTTER', overrides_nastran=True),

    # --- TRIM ---
    ZaeroCardSpec('TRIM', TRIM_ZAERO, 'trim', 'sid', section='TRIM', overrides_nastran=True),
    ZaeroCardSpec('TRIMVAR', TRIMVAR, 'trimvar', 'var_id', section='TRIM'),
    ZaeroCardSpec('TRIMLNK', TRIMLNK, 'trimlnk', 'link_id', section='TRIM'),
    ZaeroCardSpec('TRIMFNC', TRIMFNC, 'trimfnc', 'trimfnc_id', section='TRIM'),
    ZaeroCardSpec('TRIMFLT', TRIMFLT, 'trimflt', 'trimflt_id', section='TRIM'),
    ZaeroCardSpec('TRIMOBJ', TRIMOBJ, 'trimobj', 'card_id', duplicate='auto_increment', section='TRIM'),
    ZaeroCardSpec('TRIMCON', TRIMCON, 'trimcon', 'card_id', duplicate='auto_increment', section='TRIM'),

    # --- GUST ---
    ZaeroCardSpec('GLOADS', GLOADS, 'gloads', 'gloads_id', section='GUST'),
    ZaeroCardSpec('DGUST', DGUST, 'dgust', 'dgust_id', section='GUST'),
    ZaeroCardSpec('CGUST', CGUST, 'cgust', 'cgust_id', section='GUST'),
    ZaeroCardSpec('GENGUST', GENGUST, 'gengust', 'card_id', duplicate='auto_increment', section='GUST'),
    ZaeroCardSpec('MFTGUST', MFTGUST, 'mftgust', 'card_id', duplicate='auto_increment', section='GUST'),

    # --- MLOADS / TRANSIENT ---
    ZaeroCardSpec('MLOADS', MLOADS, 'mloads', 'mloads_id', section='MLOADS'),
    ZaeroCardSpec('MLDSTAT', MLDSTAT, 'mldstat', 'mldstat_id', section='MLOADS'),
    ZaeroCardSpec('MINSTAT', MINSTAT, 'minstat', 'minstat_id', section='MLOADS'),
    ZaeroCardSpec('MLDTRIM', MLDTRIM, 'mldtrim', 'mldtrim_id', section='MLOADS'),
    ZaeroCardSpec('MLDCOMD', MLDCOMD, 'mldcomd', 'mldcomd_id', section='MLOADS'),
    ZaeroCardSpec('MLDTIME', MLDTIME, 'mldtime', 'mldtime_id', section='MLOADS'),
    ZaeroCardSpec('MLDPRNT', MLDPRNT, 'mldprnt', 'mldprnt_id', duplicate='warn_skip', section='MLOADS'),
    ZaeroCardSpec('EXTINP', EXTINP, 'extinp', 'extinp_id', section='MLOADS'),
    ZaeroCardSpec('EXTOUT', EXTOUT, 'extout', 'extout_id', section='MLOADS'),
    ZaeroCardSpec('LOADMOD', LOADMOD, 'loadmod', 'loadmod_id', section='MLOADS'),
    ZaeroCardSpec('RBRED', RBRED, 'rbred', 'sid', section='MLOADS'),
    ZaeroCardSpec('ACTU', ACTU, 'actu', 'actu_id', section='MLOADS'),

    # --- ASE ---
    ZaeroCardSpec('ASE', ASE, 'ase', 'ase_id', section='ASE'),
    ZaeroCardSpec('ASECONT', ASECONT, 'asecont', 'asecont_id', section='ASE'),
    ZaeroCardSpec('ASESNSR', ASESNSR, 'asesnsr', 'asesnsr_id', section='ASE'),
    ZaeroCardSpec('ASESNS1', ASESNS1, 'asesns1', 'asesns1_id', section='ASE'),
    ZaeroCardSpec('ASEGAIN', ASEGAIN, 'asegain', 'asegain_id', section='ASE'),
    ZaeroCardSpec('GAINSET', GAINSET, 'gainset', 'gainset_id', section='ASE'),
    ZaeroCardSpec('MIMOSS', MIMOSS, 'mimoss', 'mimoss_id', section='ASE'),
    ZaeroCardSpec('MIMOTF', MIMOTF, 'mimotf', 'mimotf_id', section='ASE'),
    ZaeroCardSpec('SISOTF', SISOTF, 'sisotf', 'sisotf_id', section='ASE'),
    ZaeroCardSpec('CJUNCT', CJUNCT, 'cjunct', 'cjunct_id', section='ASE'),
    ZaeroCardSpec('CONCT', CONCT, 'conct', 'conct_id', section='ASE'),
    ZaeroCardSpec('TFSET', TFSET, 'tfset', 'tfset_id', section='ASE'),
    ZaeroCardSpec('SENSET', SENSET, 'senset', 'senset_id', section='ASE'),
    ZaeroCardSpec('CNCTSET', CNCTSET, 'cnctset', 'cnctset_id', section='ASE'),
    ZaeroCardSpec('SURFSET', SURFSET, 'surfset', 'surfset_id', section='ASE'),
    ZaeroCardSpec('AEROLAG', AEROLAG, 'aerolag', 'aerolag_id', section='ASE'),
    ZaeroCardSpec('SENSR', SENSR, 'sensr', 'sensr_id', section='ASE'),
    ZaeroCardSpec('GAIN', GAIN, 'gain', 'gain_id', section='ASE'),
    ZaeroCardSpec('SUMBLK', SUMBLK, 'sumblk', 'sumblk_id', section='ASE'),
    ZaeroCardSpec('DEADBN', DEADBN, 'deadbn', 'deadbn_id', section='ASE'),
    ZaeroCardSpec('DELAY', DELAY_ZAERO, 'delay_zaero', 'delay_id', section='ASE', overrides_nastran=True),
    ZaeroCardSpec('FILTFL', FILTFL, 'filtfl', 'filtfl_id', section='ASE'),
    ZaeroCardSpec('LIMTR', LIMTR, 'limtr', 'limtr_id', section='ASE'),
    ZaeroCardSpec('CMARGIN', CMARGIN, 'cmargin', 'cmargin_id', section='ASE'),
    ZaeroCardSpec('ASEOUT', ASEOUT, 'aseout', 'card_id', duplicate='auto_increment', section='ASE'),

    # --- TABLES ---
    ZaeroCardSpec('TABLED1', TABLED1_ZAERO, 'tabled1', 'tid', section='TABLES', overrides_nastran=True),
    ZaeroCardSpec('TABDMP1', TABDMP1_ZAERO, 'tabdmp1', 'tid', section='TABLES', overrides_nastran=True),

    # --- PLOTS ---
    ZaeroCardSpec('PLTAERO', PLTAERO, 'pltaero', 'set_id', section='PLOTS'),
    ZaeroCardSpec('PLTMODE', PLTMODE, 'pltmode', 'set_id', section='PLOTS'),
    ZaeroCardSpec('PLTVG', PLTVG, 'pltvg', 'set_id', section='PLOTS'),
    ZaeroCardSpec('PLTSURF', PLTSURF, 'pltsurf', 'set_id', section='PLOTS'),
    ZaeroCardSpec('PLTMIST', PLTMIST, 'pltmist', 'set_id', section='PLOTS'),
    ZaeroCardSpec('PLTBODE', PLTBODE, 'pltbode', 'set_id', duplicate='warn_skip', section='PLOTS'),
    ZaeroCardSpec('PLTCP', PLTCP, 'pltcp', 'set_id', storage='dict_list', section='PLOTS'),
    ZaeroCardSpec('PLTFLUT', PLTFLUT, 'pltflut', 'set_id', storage='dict_list', section='PLOTS'),
    ZaeroCardSpec('PLTTIME', PLTTIME, 'plttime', 'set_id', storage='dict_list', section='PLOTS'),
    ZaeroCardSpec('PLTTRIM', PLTTRIM, 'plttrim', 'set_id', storage='dict_list', section='PLOTS'),

    # --- OTHER ---
    ZaeroCardSpec('SETADD', SETADD, 'setadd', 'setadd_id', section='OTHER'),
    ZaeroCardSpec('EXTFILE', EXTFILE, 'extfile', 'extfile_id', section='OTHER'),
    ZaeroCardSpec('DMIL', DMIL, 'dmil', _dmil_key, section='OTHER'),
    ZaeroCardSpec('DMIS', DMIS, 'dmis', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('CONMLST', CONMLST, 'conmlst', 'conmlst_id', section='OTHER'),
    ZaeroCardSpec('CPFACT', CPFACT, 'cpfact', 'cpfact_id', section='OTHER'),
    ZaeroCardSpec('APCONST', APCONST, 'apconst', 'sid', section='OTHER'),
    ZaeroCardSpec('OUTPUT4', OUTPUT4, 'output4', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('CROSPSD', CROSPSD, 'crospsd', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('INPCFD', INPCFD, 'inpcfd', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('OMITCFD', OMITCFD, 'omitcfd', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('WT1AJJ', WT1AJJ, 'wt1ajj', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('WT1FRC', WT1FRC, 'wt1frc', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('WT2AJJ', WT2AJJ, 'wt2ajj', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('WTUCP', WTUCP, 'wtucp', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('APCNSND', APCNSND, 'apcnsnd', 'card_id', duplicate='auto_increment', section='OTHER'),
    ZaeroCardSpec('APCNSCP', APCNSCP, 'apcnscp', 'card_id', duplicate='auto_increment', section='OTHER'),
)

# Unique (attr, storage, section) groups in deterministic registry order.
def _unique_storage_groups() -> tuple[tuple[str, str, str], ...]:
    seen: set[str] = set()
    groups: list[tuple[str, str, str]] = []
    for spec in ZAERO_CARD_SPECS:
        if spec.attr not in seen:
            seen.add(spec.attr)
            groups.append((spec.attr, spec.storage, spec.section))
    return tuple(groups)


_STORAGE_GROUPS: tuple[tuple[str, str, str], ...] = _unique_storage_groups()
ZAERO_CARD_NAMES: frozenset[str] = frozenset(spec.card_name for spec in ZAERO_CARD_SPECS)


class ZAERO:
    """Self-contained ZAERO sub-model for ``bdfv.BDF``.

    All unvectorized ZAERO cards (including ZAERO overrides of Nastran card
    names like TRIM, FLUTTER, SPLINE1-3, DELAY, TABLED1, TABDMP1) are driven
    by :data:`ZAERO_CARD_SPECS`, eliminating per-card boilerplate across init,
    parsing, clearing, validation, and writing.
    """

    card_names: frozenset[str] = ZAERO_CARD_NAMES

    def __init__(self, model: BDF) -> None:
        self.model = model
        self._init_storage()

    def _init_storage(self) -> None:
        for attr, storage, _section in _STORAGE_GROUPS:
            if storage == 'singleton':
                setattr(self, attr, None)
            else:
                setattr(self, attr, {})

    def clear(self) -> None:
        """Clears every ZAERO card container."""
        self._init_storage()

    @property
    def caero7(self):
        """Alias to the vectorized ``model.caero7`` container."""
        return self.model.caero7

    @property
    def has_cards(self) -> bool:
        """True if any unvectorized ZAERO card has been stored."""
        for attr, storage, _section in _STORAGE_GROUPS:
            val = getattr(self, attr)
            if storage == 'singleton':
                if val is not None:
                    return True
            elif val:
                return True
        return False

    def _add_card_object(self, spec: ZaeroCardSpec, card: Any) -> None:
        """Generic object-adder driven by :class:`ZaeroCardSpec`."""
        if spec.storage == 'singleton':
            old = getattr(self, spec.attr)
            assert old is None, f'Duplicate singleton {spec.card_name}:\nnew={card}\nold={old}'
            setattr(self, spec.attr, card)
            return

        key = spec.key(card) if callable(spec.key) else getattr(card, spec.key)
        container = getattr(self, spec.attr)

        if spec.storage == 'dict_list':
            container.setdefault(key, []).append(card)
            return

        if key in container:
            if spec.duplicate == 'warn_skip':
                self.model.log.warning(f'skipping duplicate {spec.card_name} key={key!r}\n{card}')
                return
            if spec.duplicate == 'auto_increment':
                key = len(container) + 1
            else:
                raise AssertionError(
                    f'Duplicate {spec.card_name} key={key!r}:\nnew={card}\nold={container[key]}'
                )
        container[key] = card

    def update_for_zaero(self) -> None:
        """Registers ZAERO cards into ``model._card_parser`` and ``model.cards_to_read``.

        Note that ``BDF._add_card_helper`` checks ``_card_parser`` before
        ``_card_parser_prepare``, so overridden Nastran card names (TRIM,
        FLUTTER, SPLINE1-3, DELAY, TABLED1, TABDMP1) route to ``model.zaero``
        without removing entries that ``BDF.parse_cards()`` expects in
        ``_card_parser_prepare``.
        """
        model = self.model
        for spec in ZAERO_CARD_SPECS:
            adder = partial(self._add_card_object, spec)
            model._card_parser[spec.card_name] = (spec.cls, adder)
        model.cards_to_read.update(ZAERO_CARD_NAMES)

    def iter_cards(self):
        """Yields every stored unvectorized ZAERO card in registry order."""
        for attr, storage, _section in _STORAGE_GROUPS:
            val = getattr(self, attr)
            if storage == 'singleton':
                if val is not None:
                    yield val
            elif storage == 'dict_list':
                for cards in val.values():
                    yield from cards
            else:
                yield from val.values()

    def validate(self) -> None:
        """Calls ``validate()`` on every stored ZAERO card that defines it."""
        for card in self.iter_cards():
            if hasattr(card, 'validate'):
                card.validate()

    def write_bdf(self, bdf_file: TextIOLike,
                  size: int = 8, is_double: bool = False,
                  sort_cards: bool = True) -> None:
        """Writes all stored unvectorized ZAERO cards grouped by section."""
        if not self.has_cards:
            return
        last_section: Optional[str] = None
        for attr, storage, section in _STORAGE_GROUPS:
            val = getattr(self, attr)
            if storage == 'singleton':
                if val is None:
                    continue
                if section != last_section:
                    bdf_file.write(f'$ZAERO {section}\n')
                    last_section = section
                bdf_file.write(val.write_card(size=size, is_double=is_double))
            elif storage == 'dict_list':
                if not val:
                    continue
                if section != last_section:
                    bdf_file.write(f'$ZAERO {section}\n')
                    last_section = section
                for _key, cards in sorteddict(val, sort_cards):
                    for card in cards:
                        bdf_file.write(card.write_card(size=size, is_double=is_double))
            else:
                if not val:
                    continue
                if section != last_section:
                    bdf_file.write(f'$ZAERO {section}\n')
                    last_section = section
                for _key, card in sorteddict(val, sort_cards):
                    bdf_file.write(card.write_card(size=size, is_double=is_double))

    def card_counts(self) -> dict[str, int]:
        """Returns ``{card.type: count}`` for all stored ZAERO cards."""
        counts: dict[str, int] = {}
        for card in self.iter_cards():
            counts[card.type] = counts.get(card.type, 0) + 1
        return counts

    def __repr__(self) -> str:
        counts = self.card_counts()
        if not counts:
            return '<ZAERO (empty)>'
        summary = ', '.join(f'{k}={v}' for k, v in sorted(counts.items()))
        return f'<ZAERO: {summary}>'
