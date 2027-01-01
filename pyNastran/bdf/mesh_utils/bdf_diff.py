from __future__ import annotations
import json
import os
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np
from cpylog import SimpleLogger
from pyNastran.utils import PathLike
from pyNastran.bdf.bdf import read_bdf, BDF, CaseControlDeck, Subcase

scalar_obj_keys: list[str] = [
    'aero', 'aeros',
    #'axic', 'axif', # removed
    'cyax', 'baror', 'beamor',
    'acmodl', 'acmodpe', 'modtrak',
    'doptprm',
    'dtable', 'grdset', 'radset', 'seqgp',
    'mdlprm',
    'sol',
    # 'zona',
]

dict_cards = [
    'nodes', 'elements', 'rigid_elements', 'plotels', 'masses', 'properties',
    'pbusht', 'pdampt', 'pelast', 'properties_mass',
    'methods', 'cMethods',
    'materials', 'thermal_materials', 'creep_materials', 'hyperelastic_materials',
    'matcid', 'MATDMG',

    # aero
    'caeros', 'paeros', 'splines', 'sets', 'flfacts', 'flutters',
    'trims', 'csschds', 'gusts',
    'aecomps', 'aefacts', 'aelists', 'aeparams',
    'aestats', 'aesurf', 'aesurfs',
    'divergs', 'uxvec', 'dlinks',

    # contact
    'bconp', 'bcrparas', 'bctadds',
    'bctparas', 'bctsets', 'blseg', 'bsurf', 'bsurfs',
    'bgadds', 'bgsets', 'bctparms',
    'bcparas', 'bcprop', 'bgparm',
    'bfric', 'bcbodys',

    # bolts
    'bolt', 'boltld', 'boltfor', 'boltfrc', 'boltseq',

    # optimization
    'desvars', 'topvar', 'ddvals', 'dresps', 'dconadds',
    'dequations', 'dvprels', 'dvmrels', 'dvcrels', 'dscreen',
    'dmncon', 'dvtrels', 'group',

    # superelements
    'setree', 'senqset', 'sebulk', 'sebndry', 'release',
    'seloc', 'sempln', 'seconct', 'selabel', 'seexcld',
    'seelt', 'seload', 'csuper', 'csupext', 'se_sets',

    # acoustic
    'acplnw', 'amlreg', 'micpnt', 'matf10c', 'panels', 'aloads', 'iplanes',

    # parametric
    'pset', 'gmcurv', 'gmsurf', 'feedge', 'feface',

    # other
    'ao_element_flags',
    'cyjoin',
    'dareas', 'dampings', 'elists',
    'dmig', 'dmiji', 'dmij', 'dmik', 'dmi', 'dmiax', 'dti',
    'dphases', 'delays',
    'epoints',
    #'gridb',  # removed
    'nlparms', 'nlpcis',
    'normals',
    'nxstrats',
    'phbdys', 'points',
    'radcavs', 'radlsts', 'radmtx',
    'rotors', 'rotorgs',
    'spcoffs', 'spoints', 'suport1',
    'tables', 'tables_d', 'tables_m', 'tables_sdamping', 'random_tables',
    'tempds', 'tics',
    'tstepnls', 'tsteps',
    'view3ds', 'views', 'convection_properties',

    'MATT1', 'MATT2', 'MATT3',
    'MATT4', 'MATT5', 'MATT8', 'MATT9', 'MATT11',
    'MATS1', 'MATS3', 'MATS8',
]
# diffed, but not removed by bdf_diff_remove.apply_diff (every model has
# coord 0; PARAMs are keyed by name)
diff_only_dict_cards = ['coords', 'params']
seen = set()
dupes = [x for x in dict_cards if x in seen or seen.add(x)]
assert len(dupes) == 0, dupes
del seen, dupes

dict_int_list_obj_attrs: list[str] = [
    'spcs', 'spcadds',
    'mpcs', 'mpcadds',
    'loads', 'load_combinations',
    'dloads', 'dload_entries',
    'usets', 'se_usets',
    'nsms', 'nsmadds',
    'frequencies',
    'bcs', 'transfer_functions',
    'nolins', 'rcrosses', 'mfluids', 'acoustic_loads',
    'aelinks',
    'dconstrs', 'dvgrids',

    # parametric
    'pval',
]

list_obj_attrs: list[str] = [
    'suport', 'se_suport',
    'asets', 'bsets', 'csets', 'qsets', 'omits', 'rvdofs',
    'se_bsets', 'se_csets', 'se_qsets',
    'mkaeros', 'monitor_points',
    'aeforce', 'aepress', 'aedw',
]


@dataclass
class CardDiffSummary:
    """Summary of differences for a single card category."""
    name: str
    added_ids: list[Any] = field(default_factory=list)
    removed_ids: list[Any] = field(default_factory=list)
    modified_ids: list[Any] = field(default_factory=list)
    nadded: int = 0
    nremoved: int = 0
    nmodified: int = 0
    field_diffs: dict[Any, list[tuple[str, Any, Any]]] = field(default_factory=dict)

    @property
    def has_diff(self) -> bool:
        return (self.nadded + self.nremoved + self.nmodified) > 0

    def to_dict(self) -> dict[str, Any]:
        return {
            'name': self.name,
            'nadded': self.nadded,
            'nremoved': self.nremoved,
            'nmodified': self.nmodified,
            'added_ids': [_json_safe(x) for x in self.added_ids],
            'removed_ids': [_json_safe(x) for x in self.removed_ids],
            'modified_ids': [_json_safe(x) for x in self.modified_ids],
            'field_diffs': {
                str(k): [[fname, _json_safe(v1), _json_safe(v2)] for fname, v1, v2 in diffs]
                for k, diffs in self.field_diffs.items()
            },
        }


@dataclass
class BDFDiffResult:
    """Structured result of diffing two BDF (or bdfv.BDF) models."""
    added_cards: bool
    removed_cards: bool
    added_model: Any
    removed_model: Any
    categories: dict[str, CardDiffSummary] = field(default_factory=dict)
    bdf_filename1: str = ''
    bdf_filename2: str = ''
    added_bdf_filename: str = ''
    removed_bdf_filename: str = ''
    added_geometry: Any = None
    removed_geometry: Any = None
    modified_geometry: Any = None
    old_model: Any = None
    new_model: Any = None

    @property
    def has_diff(self) -> bool:
        return self.added_cards or self.removed_cards or any(
            c.has_diff for c in self.categories.values()
        )

    def summary(self, verbose: bool=False, max_ids: int=10) -> str:
        """Returns a formatted human-readable summary of the BDF diff."""
        lines = ['BDF Diff Summary', '=' * 52]
        if self.bdf_filename1 or self.bdf_filename2:
            lines.append(f'  old: {self.bdf_filename1}')
            lines.append(f'  new: {self.bdf_filename2}')
        active = [c for c in self.categories.values() if c.has_diff]
        if not active:
            lines.append('No differences found.')
            return '\n'.join(lines)

        lines.append(f'{"Category":<24s} {"Added":>8s} {"Removed":>8s} {"Modified":>8s}')
        lines.append('-' * 52)
        tot_add = tot_rem = tot_mod = 0
        for cat in active:
            lines.append(f'{cat.name:<24s} {cat.nadded:>8d} {cat.nremoved:>8d} {cat.nmodified:>8d}')
            tot_add += cat.nadded
            tot_rem += cat.nremoved
            tot_mod += cat.nmodified
        lines.append('-' * 52)
        lines.append(f'{"Total":<24s} {tot_add:>8d} {tot_rem:>8d} {tot_mod:>8d}')

        if verbose:
            lines.append('')
            for cat in active:
                lines.append(f'[{cat.name}]')
                if cat.added_ids:
                    lines.append(f'  added   ({cat.nadded}): {_format_id_list(cat.added_ids, max_ids)}')
                if cat.removed_ids:
                    lines.append(f'  removed ({cat.nremoved}): {_format_id_list(cat.removed_ids, max_ids)}')
                if cat.modified_ids:
                    lines.append(f'  modified({cat.nmodified}): {_format_id_list(cat.modified_ids, max_ids)}')
                if cat.field_diffs:
                    shown = 0
                    for key, diffs in cat.field_diffs.items():
                        if max_ids > 0 and shown >= max_ids:
                            rem = len(cat.field_diffs) - shown
                            lines.append(f'    ... ({rem} more modified entries)')
                            break
                        diff_str = ', '.join(
                            f'{fn}: {format_diff_value(v1)} -> {format_diff_value(v2)}'
                            for fn, v1, v2 in diffs)
                        lines.append(f'    id={key}: {diff_str}')
                        shown += 1
        return '\n'.join(lines)

    def to_dict(self) -> dict[str, Any]:
        return {
            'bdf_filename1': str(self.bdf_filename1),
            'bdf_filename2': str(self.bdf_filename2),
            'added_bdf_filename': str(self.added_bdf_filename),
            'removed_bdf_filename': str(self.removed_bdf_filename),
            'has_diff': self.has_diff,
            'added_cards': self.added_cards,
            'removed_cards': self.removed_cards,
            'categories': {
                name: cat.to_dict()
                for name, cat in self.categories.items()
                if cat.has_diff
            },
        }

    def write_json(self, json_filename: PathLike) -> None:
        with open(json_filename, 'w', encoding='utf-8') as f:
            json.dump(self.to_dict(), f, indent=2)


def format_float_eng(fv: float, sig: int=16) -> str:
    """
    Formats a finite float rounded to ``sig`` significant digits, stripping
    trailing zeros and using power-of-3 scientific notation for values
    outside ``[1e-3, 1e3)``.
    """
    if not np.isfinite(fv):
        return str(fv)
    if fv == 0.0:
        return '0.0'
    rounded = float(f'{fv:.{sig}g}')
    if rounded == 0.0:
        return '0.0'
    mag = abs(rounded)
    if 1e-3 <= mag < 1e3:
        return str(rounded)
    exp3 = int(np.floor(np.log10(mag) / 3.0)) * 3
    mant = float(f'{rounded / (10.0 ** exp3):.{sig}g}')
    if abs(mant) >= 1000.0:
        mant = float(f'{mant / 1000.0:.{sig}g}')
        exp3 += 3
    if exp3 == 0:
        return str(mant)
    return f'{mant}e{exp3:+d}'


def format_diff_value(val: Any) -> str:
    """Formats a BDF diff field value with 16-digit precision (7 for float32) and power-of-3 scientific notation."""
    if isinstance(val, (bool, np.bool_)):
        return repr(bool(val))
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    if isinstance(val, np.float32):
        return format_float_eng(float(val), sig=7)
    if isinstance(val, (float, np.floating)):
        return format_float_eng(float(val), sig=16)
    if isinstance(val, np.ndarray):
        return '[' + ', '.join(format_diff_value(x) for x in val.tolist()) + ']'
    if isinstance(val, list):
        return '[' + ', '.join(format_diff_value(x) for x in val) + ']'
    if isinstance(val, tuple):
        return '(' + ', '.join(format_diff_value(x) for x in val) + ')'
    return repr(val)


def _json_safe(val: Any) -> Any:
    if isinstance(val, (np.integer,)):
        return int(val)
    if isinstance(val, (np.floating,)):
        fval = float(val)
        return None if np.isnan(fval) else fval
    if isinstance(val, np.ndarray):
        return [_json_safe(x) for x in val.tolist()]
    if isinstance(val, (list, tuple)):
        return [_json_safe(x) for x in val]
    if isinstance(val, (int, float, str, bool)) or val is None:
        return val
    return str(val)


def _format_id_list(ids: list[Any], max_ids: int) -> str:
    if max_ids > 0 and len(ids) > max_ids:
        head = ', '.join(str(x) for x in ids[:max_ids])
        return f'{head}, ... (+{len(ids) - max_ids} more)'
    return ', '.join(str(x) for x in ids)


def _sorted_union_keys(d1: dict, d2: dict) -> list[Any]:
    keys = set(d1.keys()) | set(d2.keys())
    try:
        return sorted(keys)
    except TypeError:
        return sorted(keys, key=lambda x: (type(x).__name__, str(x)))


def _strip_trailing_none(fields: list[Any]) -> list[Any]:
    out = list(fields)
    while out and (out[-1] is None or out[-1] == ''):
        out.pop()
    return out


def _is_number(val: Any) -> bool:
    return isinstance(val, (int, float, np.number)) and not isinstance(val, bool)


def _values_equal(v1: Any, v2: Any, atol: float=0.0, rtol: float=0.0) -> bool:
    if v1 is None and v2 is None:
        return True
    if (v1 is None and isinstance(v2, str) and v2 == '') or (
            isinstance(v1, str) and v1 == '' and v2 is None):
        return True
    if _is_number(v1) and _is_number(v2):
        f1 = float(v1)
        f2 = float(v2)
        if np.isnan(f1) and np.isnan(f2):
            return True
        if atol > 0.0 or rtol > 0.0:
            return bool(np.isclose(f1, f2, rtol=rtol, atol=atol, equal_nan=True))
        return f1 == f2
    if isinstance(v1, np.ndarray) or isinstance(v2, np.ndarray):
        a1 = np.asarray(v1)
        a2 = np.asarray(v2)
        if a1.shape != a2.shape:
            return False
        if np.issubdtype(a1.dtype, np.number) and np.issubdtype(a2.dtype, np.number):
            if atol > 0.0 or rtol > 0.0:
                return bool(np.allclose(a1, a2, rtol=rtol, atol=atol, equal_nan=True))
            return bool(np.array_equal(a1, a2, equal_nan=True))
        return bool(np.array_equal(a1, a2))
    if isinstance(v1, str) and isinstance(v2, str):
        return v1.strip() == v2.strip()
    return bool(v1 == v2)


def _cards_equal(card1: Any, card2: Any, atol: float=0.0, rtol: float=0.0) -> bool:
    if atol == 0.0 and rtol == 0.0:
        try:
            if card1 == card2:
                return True
        except Exception:
            pass
    if hasattr(card1, 'raw_fields') and hasattr(card2, 'raw_fields'):
        f1 = _strip_trailing_none(card1.raw_fields())
        f2 = _strip_trailing_none(card2.raw_fields())
        if len(f1) != len(f2):
            return False
        return all(_values_equal(a, b, atol=atol, rtol=rtol) for a, b in zip(f1, f2))
    return _values_equal(card1, card2, atol=atol, rtol=rtol)


def _get_field_diffs(card1: Any, card2: Any,
                     atol: float=0.0, rtol: float=0.0) -> list[tuple[str, Any, Any]]:
    """Returns a list of ``(field_label, old_val, new_val)`` differences."""
    if not (hasattr(card1, 'raw_fields') and hasattr(card2, 'raw_fields')):
        if not _values_equal(card1, card2, atol=atol, rtol=rtol):
            return [('value', card1, card2)]
        return []
    f1 = _strip_trailing_none(card1.raw_fields())
    f2 = _strip_trailing_none(card2.raw_fields())
    n = max(len(f1), len(f2))
    diffs: list[tuple[str, Any, Any]] = []
    for i in range(n):
        v1 = f1[i] if i < len(f1) else None
        v2 = f2[i] if i < len(f2) else None
        if not _values_equal(v1, v2, atol=atol, rtol=rtol):
            label = 'type' if i == 0 else f'field[{i}]'
            diffs.append((label, v1, v2))
    return diffs


def _make_hashable(val: Any) -> Any:
    if isinstance(val, np.ndarray):
        return tuple(_make_hashable(x) for x in val.tolist())
    if isinstance(val, list):
        return tuple(_make_hashable(x) for x in val)
    if isinstance(val, dict):
        return tuple(sorted((_make_hashable(k), _make_hashable(v)) for k, v in val.items()))
    if isinstance(val, (float, np.floating)):
        fval = float(val)
        return ('nan',) if np.isnan(fval) else fval
    if isinstance(val, (int, np.integer)) and not isinstance(val, bool):
        return int(val)
    return val


def _canonical_card_key(card: Any) -> tuple:
    if hasattr(card, 'raw_fields'):
        return tuple(_make_hashable(x) for x in _strip_trailing_none(card.raw_fields()))
    return (_make_hashable(card),)


def _grid_global_xyz(model: BDF, grid: Any) -> np.ndarray:
    """Computes global (CID 0) XYZ of a GRID without mutating the model."""
    cp = grid.cp
    xyz = np.asarray(grid.xyz, dtype='float64')
    if cp == 0 or cp is None:
        return xyz
    # Walk coordinate chain recursively if needed
    coord = model.coords[cp]
    xyz_g = coord.transform_node_to_global(xyz)
    rid = coord.rid
    while rid != 0 and rid is not None:
        parent = model.coords[rid]
        xyz_g = parent.transform_node_to_global(xyz_g)
        rid = parent.rid
    return xyz_g


def _grids_equal_global(old_model: BDF, new_model: BDF,
                        old_grid: Any, new_grid: Any,
                        atol: float=0.0, rtol: float=0.0) -> tuple[bool, list[tuple[str, Any, Any]]]:
    diffs: list[tuple[str, Any, Any]] = []
    if getattr(old_grid, 'type', None) != 'GRID' or getattr(new_grid, 'type', None) != 'GRID':
        eq = _cards_equal(old_grid, new_grid, atol=atol, rtol=rtol)
        return eq, ([] if eq else _get_field_diffs(old_grid, new_grid, atol=atol, rtol=rtol))

    xyz1 = _grid_global_xyz(old_model, old_grid)
    xyz2 = _grid_global_xyz(new_model, new_grid)
    if not _values_equal(xyz1, xyz2, atol=atol, rtol=rtol):
        diffs.append(('xyz_global', xyz1.tolist(), xyz2.tolist()))
    for attr in ('cd', 'ps', 'seid'):
        v1 = getattr(old_grid, attr, None)
        v2 = getattr(new_grid, attr, None)
        if not _values_equal(v1, v2, atol=atol, rtol=rtol):
            diffs.append((attr, v1, v2))
    return len(diffs) == 0, diffs


def _diff_card_list(old_list: list[Any], new_list: list[Any],
                    atol: float=0.0, rtol: float=0.0) -> tuple[list[Any], list[Any]]:
    """Multiset diff of two lists of BDF cards, supporting optional float tolerance."""
    added_group: list[Any] = []
    removed_group: list[Any] = []

    if atol == 0.0 and rtol == 0.0:
        old_cards: dict[tuple, list[Any]] = defaultdict(list)
        new_cards: dict[tuple, list[Any]] = defaultdict(list)
        for old_card in old_list:
            old_cards[_canonical_card_key(old_card)].append(old_card)
        for new_card in new_list:
            new_cards[_canonical_card_key(new_card)].append(new_card)

        keys = set(old_cards.keys()) | set(new_cards.keys())
        for key in keys:
            if key not in old_cards:
                added_group.extend(new_cards[key])
            elif key not in new_cards:
                removed_group.extend(old_cards[key])
            else:
                nold = len(old_cards[key])
                nnew = len(new_cards[key])
                added_group.extend(new_cards[key][nold:])
                removed_group.extend(old_cards[key][nnew:])
        return added_group, removed_group

    # Tolerance-aware greedy matching (bucketed by card type for speed)
    old_by_type: dict[str, list[Any]] = defaultdict(list)
    new_by_type: dict[str, list[Any]] = defaultdict(list)
    for c in old_list:
        old_by_type[getattr(c, 'type', type(c).__name__)].append(c)
    for c in new_list:
        new_by_type[getattr(c, 'type', type(c).__name__)].append(c)

    for ctype in set(old_by_type) | set(new_by_type):
        olist = old_by_type.get(ctype, [])
        nlist = new_by_type.get(ctype, [])
        if not olist:
            added_group.extend(nlist)
            continue
        if not nlist:
            removed_group.extend(olist)
            continue
        matched_new = [False] * len(nlist)
        for oc in olist:
            found = False
            for j, nc in enumerate(nlist):
                if not matched_new[j] and _cards_equal(oc, nc, atol=atol, rtol=rtol):
                    matched_new[j] = True
                    found = True
                    break
            if not found:
                removed_group.append(oc)
        for j, nc in enumerate(nlist):
            if not matched_new[j]:
                added_group.append(nc)
    return added_group, removed_group


def diff_bdfs(bdf_filename1: PathLike | BDF,
              bdf_filename2: PathLike | BDF,
              added_bdf_filename: PathLike='',
              removed_bdf_filename: PathLike='',
              skip_cards: list[str] | None=None,
              punch: bool=False,
              encoding: Optional[str]=None,
              atol: float=0.0,
              rtol: float=0.0,
              compare_global_xyz: bool=False,
              write_files: bool=True,
              size: int=8,
              is_double: bool=False,
              log=None) -> BDFDiffResult:
    """
    Diffs two BDF files or in-memory ``BDF`` models and returns a ``BDFDiffResult``.

    Parameters
    ----------
    bdf_filename1 : PathLike | BDF
        Old/baseline BDF filename or ``BDF`` model.
    bdf_filename2 : PathLike | BDF
        New/comparison BDF filename or ``BDF`` model.
    added_bdf_filename : PathLike; default=''
        Output path for added/new-version cards. Defaults to ``<base1>.added<ext1>``
        when ``bdf_filename1`` is a path.
    removed_bdf_filename : PathLike; default=''
        Output path for removed/old-version cards. Defaults to ``<base2>.removed<ext2>``
        when ``bdf_filename2`` is a path.
    skip_cards : list[str] | None; default=None
        Card names to skip when reading BDF files.
    punch : bool; default=False
        Whether input files are punch files (no executive/case control deck).
    encoding : str | None; default=None
        File encoding for reading/writing BDFs.
    atol : float; default=0.0
        Absolute floating-point tolerance for card comparisons.
    rtol : float; default=0.0
        Relative floating-point tolerance for card comparisons.
    compare_global_xyz : bool; default=False
        If True, compare GRID nodes in global (CID 0) coordinates rather than
        requiring identical ``cp`` and local ``xyz``.
    write_files : bool; default=True
        If True, write ``added_bdf_filename`` and ``removed_bdf_filename``.
    size : int; default=8
        Output BDF field width (8 or 16).
    is_double : bool; default=False
        Whether to write double precision fields (requires ``size=16``).
    log : SimpleLogger | None; default=None
        Optional logger.

    Returns
    -------
    result : BDFDiffResult
        Structured diff summary plus ``added_model`` and ``removed_model``.
    """
    if isinstance(bdf_filename1, BDF):
        old_model = bdf_filename1
        name1 = str(getattr(old_model, 'bdf_filename', '') or '<BDF1>')
    else:
        name1 = str(bdf_filename1)
        old_model = read_bdf(bdf_filename1, xref=False, punch=punch,
                             encoding=encoding, log=log, skip_cards=skip_cards)

    if isinstance(bdf_filename2, BDF):
        new_model = bdf_filename2
        name2 = str(getattr(new_model, 'bdf_filename', '') or '<BDF2>')
    else:
        name2 = str(bdf_filename2)
        new_model = read_bdf(bdf_filename2, xref=False, punch=punch,
                             encoding=encoding, log=log, skip_cards=skip_cards)

    log = log if log is not None else old_model.log

    if write_files:
        if added_bdf_filename == '':
            if not isinstance(bdf_filename1, BDF):
                base1, ext1 = os.path.splitext(str(bdf_filename1))
                added_bdf_filename = base1 + '.added' + ext1
            else:
                added_bdf_filename = 'diff.added.bdf'
        if removed_bdf_filename == '':
            if not isinstance(bdf_filename2, BDF):
                base2, ext2 = os.path.splitext(str(bdf_filename2))
                removed_bdf_filename = base2 + '.removed' + ext2
            else:
                removed_bdf_filename = 'diff.removed.bdf'

    removed_model = BDF(log=log)
    added_model = BDF(log=log)
    categories: dict[str, CardDiffSummary] = {}

    added_cards = False
    removed_cards = False
    added_cards, removed_cards = _save_executive_control(
        old_model, new_model,
        added_model, removed_model,
        added_cards, removed_cards,
        categories=categories,
    )
    added_cards, removed_cards = _save_case_control(
        old_model, new_model,
        added_model, removed_model,
        added_cards, removed_cards,
        categories=categories,
    )
    added_cards, removed_cards = _save_scalars(
        old_model, new_model,
        added_model, removed_model,
        scalar_obj_keys,
        added_cards, removed_cards,
        atol=atol, rtol=rtol,
        categories=categories,
    )
    added_cards, removed_cards = _save_dict_list_cards(
        old_model, new_model,
        added_model, removed_model,
        dict_int_list_obj_attrs,
        added_cards, removed_cards,
        atol=atol, rtol=rtol,
        categories=categories,
    )
    added_cards, removed_cards = _save_dict_cards(
        old_model, new_model,
        added_model, removed_model,
        dict_cards + diff_only_dict_cards,
        added_cards, removed_cards,
        atol=atol, rtol=rtol,
        compare_global_xyz=compare_global_xyz,
        categories=categories,
    )
    added_cards, removed_cards = _save_list_cards(
        old_model, new_model,
        added_model, removed_model,
        list_obj_attrs,
        added_cards, removed_cards,
        atol=atol, rtol=rtol,
        categories=categories,
    )

    if write_files:
        if not added_cards:
            log.warning(f'added_bdf={added_bdf_filename} is empty...')
        added_model.write_bdf(added_bdf_filename, encoding=encoding,
                              size=size, is_double=is_double)
        if not removed_cards:
            log.warning(f'removed_bdf={removed_bdf_filename} is empty...')
        removed_model.write_bdf(removed_bdf_filename, encoding=encoding,
                                size=size, is_double=is_double)

    return BDFDiffResult(
        added_cards=added_cards,
        removed_cards=removed_cards,
        added_model=added_model,
        removed_model=removed_model,
        categories=categories,
        bdf_filename1=name1,
        bdf_filename2=name2,
        added_bdf_filename=str(added_bdf_filename),
        removed_bdf_filename=str(removed_bdf_filename),
    )


def get_diff_bdfs(bdf_filename1: PathLike | BDF,
                  bdf_filename2: PathLike | BDF,
                  added_bdf_filename: PathLike='',
                  removed_bdf_filename: PathLike='',
                  skip_cards: list[str] | None=None,
                  log=None,
                  punch: bool=False,
                  encoding: Optional[str]=None,
                  atol: float=0.0,
                  rtol: float=0.0,
                  compare_global_xyz: bool=False,
                  write_files: bool=True,
                  size: int=8,
                  is_double: bool=False) -> tuple[bool, bool, BDF, BDF]:
    """
    Diffs two BDFs and returns ``(added_cards, removed_cards, added_model, removed_model)``.
    """
    res = diff_bdfs(
        bdf_filename1, bdf_filename2,
        added_bdf_filename=added_bdf_filename,
        removed_bdf_filename=removed_bdf_filename,
        skip_cards=skip_cards,
        punch=punch,
        encoding=encoding,
        atol=atol,
        rtol=rtol,
        compare_global_xyz=compare_global_xyz,
        write_files=write_files,
        size=size,
        is_double=is_double,
        log=log,
    )
    return res.added_cards, res.removed_cards, res.added_model, res.removed_model


def _save_executive_control(old_model: BDF, new_model: BDF,
                            added_model: BDF, removed_model: BDF,
                            added: bool, removed: bool,
                            categories: Optional[dict[str, CardDiffSummary]]=None) -> tuple[bool, bool]:
    old_lines = [line.strip() for line in getattr(old_model, 'executive_control_lines', []) if line.strip()]
    new_lines = [line.strip() for line in getattr(new_model, 'executive_control_lines', []) if line.strip()]
    if old_lines == new_lines:
        return added, removed

    old_set = set(old_lines)
    new_set = set(new_lines)
    only_new = [l for l in new_lines if l not in old_set]
    only_old = [l for l in old_lines if l not in new_set]
    if only_new:
        added_model.executive_control_lines = only_new
        added = True
    if only_old:
        removed_model.executive_control_lines = only_old
        removed = True
    if categories is not None and (only_new or only_old):
        categories['executive_control'] = CardDiffSummary(
            name='executive_control',
            added_ids=only_new,
            removed_ids=only_old,
            nadded=len(only_new),
            nremoved=len(only_old),
        )
    return added, removed


def _save_case_control(old_model: BDF, new_model: BDF,
                       added_model: BDF, removed_model: BDF,
                       added: bool, removed: bool,
                       categories: Optional[dict[str, CardDiffSummary]]=None) -> tuple[bool, bool]:
    old_ccd = old_model.case_control_deck
    new_ccd = new_model.case_control_deck
    old_subcases = old_ccd.subcases if old_ccd is not None else {}
    new_subcases = new_ccd.subcases if new_ccd is not None else {}
    if not old_subcases and not new_subcases:
        return added, removed

    isubcases = _sorted_union_keys(old_subcases, new_subcases)
    added_subcases = {}
    removed_subcases = {}
    summary = CardDiffSummary(name='case_control')

    for isubcase in isubcases:
        if isubcase not in old_subcases:
            added_subcases[isubcase] = new_subcases[isubcase]
            summary.added_ids.append(isubcase)
            summary.nadded += 1
            continue
        old_subcase = old_subcases[isubcase]
        if isubcase not in new_subcases:
            removed_subcases[isubcase] = old_subcase
            summary.removed_ids.append(isubcase)
            summary.nremoved += 1
            continue

        new_subcase = new_subcases[isubcase]
        if old_subcase == new_subcase:
            continue
        diffs = _save_subcase(isubcase, old_subcase, new_subcase,
                              added_subcases, removed_subcases)
        if diffs:
            summary.modified_ids.append(isubcase)
            summary.nmodified += 1
            summary.field_diffs[isubcase] = diffs

    if len(added_subcases):
        added = True
        added_case_control = CaseControlDeck([])
        if 0 not in added_subcases:
            added_subcases[0] = Subcase(id=0)
        added_case_control.subcases = added_subcases
        added_model.case_control_deck = added_case_control
    if len(removed_subcases):
        removed = True
        removed_case_control = CaseControlDeck([])
        if 0 not in removed_subcases:
            removed_subcases[0] = Subcase(id=0)
        removed_case_control.subcases = removed_subcases
        removed_model.case_control_deck = removed_case_control
    if categories is not None and summary.has_diff:
        categories['case_control'] = summary
    return added, removed


def _save_subcase(isubcase: int,
                  old_subcase: Subcase, new_subcase: Subcase,
                  added_subcases: dict[int, Subcase],
                  removed_subcases: dict[int, Subcase]) -> list[tuple[str, Any, Any]]:
    added_subcase = Subcase(id=isubcase)
    removed_subcase = Subcase(id=isubcase)
    old_params = old_subcase.params
    new_params = new_subcase.params
    keys = _sorted_union_keys(old_params, new_params)
    added_params = {}
    removed_params = {}
    diffs: list[tuple[str, Any, Any]] = []
    for key in keys:
        if key not in old_params:
            added_params[key] = new_params[key]
            diffs.append((str(key), None, new_params[key]))
            continue
        if key not in new_params:
            removed_params[key] = old_params[key]
            diffs.append((str(key), old_params[key], None))
            continue
        old_param = old_params[key]
        new_param = new_params[key]
        if old_param == new_param:
            continue
        if str(new_param) == str(old_param):
            continue

        added_params[key] = new_param
        removed_params[key] = old_param
        diffs.append((str(key), old_param, new_param))

    if added_params:
        added_subcase.params = added_params
        added_subcases[isubcase] = added_subcase
    if removed_params:
        removed_subcase.params = removed_params
        removed_subcases[isubcase] = removed_subcase
    return diffs


def _save_scalars(old_model: BDF, new_model: BDF,
                  added_model: BDF, removed_model: BDF,
                  scalars: list[str],
                  added_cards: bool, removed_cards: bool,
                  atol: float=0.0, rtol: float=0.0,
                  categories: Optional[dict[str, CardDiffSummary]]=None) -> tuple[bool, bool]:
    summary = CardDiffSummary(name='scalars')
    for card in scalars:
        old_value = getattr(old_model, card, None)
        new_value = getattr(new_model, card, None)
        if old_value is None and new_value is None:
            continue
        elif old_value is None:
            added_cards = True
            setattr(added_model, card, new_value)
            summary.added_ids.append(card)
            summary.nadded += 1
        elif new_value is None:
            removed_cards = True
            setattr(removed_model, card, old_value)
            summary.removed_ids.append(card)
            summary.nremoved += 1
        elif _cards_equal(old_value, new_value, atol=atol, rtol=rtol):
            continue
        else:
            setattr(added_model, card, new_value)
            setattr(removed_model, card, old_value)
            added_cards = True
            removed_cards = True
            summary.modified_ids.append(card)
            summary.nmodified += 1
            summary.field_diffs[card] = _get_field_diffs(old_value, new_value, atol=atol, rtol=rtol)
    if categories is not None and summary.has_diff:
        categories['scalars'] = summary
    return added_cards, removed_cards


def _save_dict_cards(old_model: BDF, new_model: BDF,
                     added_model: BDF, removed_model: BDF,
                     dict_cards: list[str],
                     added_cards: bool, removed_cards: bool,
                     atol: float=0.0, rtol: float=0.0,
                     compare_global_xyz: bool=False,
                     categories: Optional[dict[str, CardDiffSummary]]=None) -> tuple[bool, bool]:

    log = old_model.log
    for card in dict_cards:
        old_group = getattr(old_model, card, None)
        new_group = getattr(new_model, card, None)
        if not isinstance(old_group, dict) or not isinstance(new_group, dict):
            continue
        if not old_group and not new_group:
            continue
        added_group = getattr(added_model, card)
        removed_group = getattr(removed_model, card)
        # a new BDF already has coord 0
        nadded0 = len(added_group)
        nremoved0 = len(removed_group)
        summary = CardDiffSummary(name=card)

        all_ids = _sorted_union_keys(old_group, new_group)
        for idi in all_ids:
            if idi not in old_group:
                log.debug(f'{card} id={idi} not in old_group; added')
                added_group[idi] = new_group[idi]
                summary.added_ids.append(idi)
                summary.nadded += 1
            elif idi not in new_group:
                log.debug(f'{card} id={idi} not in new_group; removed')
                removed_group[idi] = old_group[idi]
                summary.removed_ids.append(idi)
                summary.nremoved += 1
            else:
                added_card = new_group[idi]
                removed_card = old_group[idi]
                # Some legacy entries in dict_cards (e.g., spcoffs) store list[card]
                if isinstance(added_card, list) and isinstance(removed_card, list):
                    a_list, r_list = _diff_card_list(removed_card, added_card, atol=atol, rtol=rtol)
                    if not a_list and not r_list:
                        continue
                    if a_list:
                        added_group[idi] = a_list
                    if r_list:
                        removed_group[idi] = r_list
                    summary.modified_ids.append(idi)
                    summary.nmodified += 1
                    continue

                if card == 'nodes' and compare_global_xyz:
                    is_eq, diffs = _grids_equal_global(
                        old_model, new_model, removed_card, added_card,
                        atol=atol, rtol=rtol)
                    if is_eq:
                        continue
                    log.debug(f'{card} id={idi} in both, but different (global xyz)')
                    added_group[idi] = added_card
                    removed_group[idi] = removed_card
                    summary.modified_ids.append(idi)
                    summary.nmodified += 1
                    summary.field_diffs[idi] = diffs
                    continue

                if _cards_equal(removed_card, added_card, atol=atol, rtol=rtol):
                    continue
                log.debug(f'{card} id={idi} in both, but different')
                added_group[idi] = added_card
                removed_group[idi] = removed_card
                summary.modified_ids.append(idi)
                summary.nmodified += 1
                summary.field_diffs[idi] = _get_field_diffs(
                    removed_card, added_card, atol=atol, rtol=rtol)
        if len(added_group) > nadded0:
            added_cards = True
        if len(removed_group) > nremoved0:
            removed_cards = True
        if categories is not None and summary.has_diff:
            categories[card] = summary
    return added_cards, removed_cards


def _save_dict_list_cards(old_model: BDF, new_model: BDF,
                          added_model: BDF, removed_model: BDF,
                          dict_list_cards: list[str],
                          added_cards: bool, removed_cards: bool,
                          atol: float=0.0, rtol: float=0.0,
                          categories: Optional[dict[str, CardDiffSummary]]=None) -> tuple[bool, bool]:

    for card in dict_list_cards:
        old_groups = getattr(old_model, card, None)
        new_groups = getattr(new_model, card, None)
        if not isinstance(old_groups, dict) or not isinstance(new_groups, dict):
            continue
        if not old_groups and not new_groups:
            continue
        added_groups = getattr(added_model, card)
        removed_groups = getattr(removed_model, card)
        summary = CardDiffSummary(name=card)

        all_ids = _sorted_union_keys(old_groups, new_groups)
        for idi in all_ids:
            if idi not in old_groups:
                added_groups[idi] = new_groups[idi]
                summary.added_ids.append(idi)
                summary.nadded += 1
                continue
            if idi not in new_groups:
                removed_groups[idi] = old_groups[idi]
                summary.removed_ids.append(idi)
                summary.nremoved += 1
                continue

            old_val = old_groups[idi]
            new_val = new_groups[idi]
            if not isinstance(old_val, list):
                old_val = [old_val]
            if not isinstance(new_val, list):
                new_val = [new_val]

            added_group, removed_group = _diff_card_list(
                old_val, new_val, atol=atol, rtol=rtol)

            if len(added_group):
                added_groups[idi] = added_group
            if len(removed_group):
                removed_groups[idi] = removed_group
            if len(added_group) or len(removed_group):
                summary.modified_ids.append(idi)
                summary.nmodified += 1

        if len(added_groups):
            added_cards = True
        if len(removed_groups):
            removed_cards = True
        if categories is not None and summary.has_diff:
            categories[card] = summary
    return added_cards, removed_cards


def _save_list_cards(old_model: BDF, new_model: BDF,
                     added_model: BDF, removed_model: BDF,
                     list_cards: list[str],
                     added_cards: bool, removed_cards: bool,
                     atol: float=0.0, rtol: float=0.0,
                     categories: Optional[dict[str, CardDiffSummary]]=None) -> tuple[bool, bool]:
    for card in list_cards:
        old_list = getattr(old_model, card, None)
        new_list = getattr(new_model, card, None)
        if not isinstance(old_list, list) or not isinstance(new_list, list):
            continue
        if not old_list and not new_list:
            continue
        added_group, removed_group = _diff_card_list(
            old_list, new_list, atol=atol, rtol=rtol)
        summary = CardDiffSummary(name=card)
        if added_group:
            getattr(added_model, card).extend(added_group)
            added_cards = True
            summary.nadded = len(added_group)
        if removed_group:
            getattr(removed_model, card).extend(removed_group)
            removed_cards = True
            summary.nremoved = len(removed_group)
        if categories is not None and summary.has_diff:
            categories[card] = summary
    return added_cards, removed_cards
