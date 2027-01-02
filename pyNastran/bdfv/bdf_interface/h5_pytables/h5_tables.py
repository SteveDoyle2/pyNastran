from __future__ import annotations
from typing import Callable, TYPE_CHECKING
import numpy as np
from tables import Group, Table

from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


_AXIS_MAP = {
    0: 'LINEAR',
    1: 'LOG',
}

_TABDMP1_TYPE_MAP = {
    '': 'G',
    'G': 'G',
    'CRIT': 'CRIT',
    'Q': 'Q',
}


def _map_axis(code: int) -> str:
    code_int = int(code)
    if code_int in _AXIS_MAP:
        return _AXIS_MAP[code_int]
    raise ValueError(f'unexpected table axis code={code_int!r}; expected 0 (LINEAR) or 1 (LOG)')


def _get_extrap(row: np.void, names: tuple[str, ...]) -> int:
    if 'EXTRAP' in names:
        return int(row['EXTRAP'])
    if 'FLAG' in names:
        return int(row['FLAG'])
    return 0


def _read_xy_pair(group: Group, names_candidates: tuple[tuple[str, str], ...]) -> tuple[np.ndarray, np.ndarray] | None:
    if 'XY' not in group:
        return None
    xy = group['XY'].read()
    col_names = xy.dtype.names or ()
    for x_col, y_col in names_candidates:
        if x_col in col_names and y_col in col_names:
            return xy[x_col], xy[y_col]
    raise KeyError(f'unexpected XY columns={col_names!r}; expected one of {names_candidates!r}')


def _load_h5_table1(model: BDF, group: Group, add_table: Callable) -> None:
    """
    Loads /NASTRAN/INPUT/TABLE/TABLED1 or TABLEM1 groups.

    IDENTITY: ID, CODEX, CODEY, POS, LEN, DOMAIN_ID (optional: EXTRAP/FLAG)
    XY:       X, Y
    """
    identity = group['IDENTITY'].read()
    names = identity.dtype.names or ()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        xy = group['XY'].read()
        x_all = xy['X']
        y_all = xy['Y']
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='float64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='float64')
        xaxis = _map_axis(row['CODEX'])
        yaxis = _map_axis(row['CODEY'])
        extrap = _get_extrap(row, names)
        add_table(tid, x, y, xaxis=xaxis, yaxis=yaxis, extrap=extrap)


def _load_h5_table2(model: BDF, group: Group, add_table: Callable) -> None:
    """
    Loads /NASTRAN/INPUT/TABLE/TABLED2 or TABLEM2 groups.

    IDENTITY: ID, X1, POS, LEN, DOMAIN_ID (optional: EXTRAP/FLAG)
    XY:       X, Y
    """
    identity = group['IDENTITY'].read()
    names = identity.dtype.names or ()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        xy = group['XY'].read()
        x_all = xy['X']
        y_all = xy['Y']
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='float64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='float64')
        extrap = _get_extrap(row, names)
        add_table(tid, float(row['X1']), x, y, extrap=extrap)


def _load_h5_table3(model: BDF, group: Group, add_table: Callable) -> None:
    """
    Loads /NASTRAN/INPUT/TABLE/TABLED3 or TABLEM3 groups.

    IDENTITY: ID, X1, X2, POS, LEN, DOMAIN_ID (optional: EXTRAP/FLAG)
    XY:       X, Y
    """
    identity = group['IDENTITY'].read()
    names = identity.dtype.names or ()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        xy = group['XY'].read()
        x_all = xy['X']
        y_all = xy['Y']
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='float64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='float64')
        extrap = _get_extrap(row, names)
        add_table(tid, float(row['X1']), float(row['X2']), x, y, extrap=extrap)


def _load_h5_table4(model: BDF, group: Group, add_table: Callable) -> None:
    """
    Loads /NASTRAN/INPUT/TABLE/TABLED4 or TABLEM4 groups.

    IDENTITY: ID, X1, X2, X3, X4, POS, LEN, DOMAIN_ID
    COEF:     A
    """
    identity = group['IDENTITY'].read()
    has_coef = bool((identity['LEN'] > 0).any())
    if has_coef:
        coef = group['COEF'].read()
        a_all = coef['A']
    else:
        a_all = np.empty(0, dtype='float64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        a = np.asarray(a_all[pos:pos + leni], dtype='float64')
        add_table(
            tid,
            float(row['X1']),
            float(row['X2']),
            float(row['X3']),
            float(row['X4']),
            a,
        )


def _load_h5_tables1(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/TABLE/TABLES1 group.

    IDENTITY: ID, [TYPE,] POS, LEN, DOMAIN_ID
    XY:       X, Y
    """
    identity = group['IDENTITY'].read()
    names = identity.dtype.names or ()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        pair = _read_xy_pair(group, (('X', 'Y'),))
        assert pair is not None
        x_all, y_all = pair
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='float64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='float64')
        table_type = int(row['TYPE']) if 'TYPE' in names else 1
        if table_type == 0:
            table_type = 1
        model.add_tables1(tid, x, y, Type=table_type)


def _load_h5_tablest(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/TABLE/TABLEST group.

    IDENTITY: ID, POS, LEN, DOMAIN_ID
    XY:       (X, Y) or (T, TID) or (TI, TIDI)
    """
    identity = group['IDENTITY'].read()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        pair = _read_xy_pair(group, (('X', 'Y'), ('T', 'TID'), ('TI', 'TIDI')))
        assert pair is not None
        x_all, y_all = pair
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='int64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='int64')
        model.add_tablest(tid, x, y)


def _load_h5_tableh1(model: BDF, group: Group) -> None:
    """Loads the /NASTRAN/INPUT/TABLE/TABLEH1 group."""
    identity = group['IDENTITY'].read()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        pair = _read_xy_pair(group, (('X', 'Y'),))
        assert pair is not None
        x_all, y_all = pair
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='float64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='float64')
        model.add_tableh1(tid, x, y)


def _load_h5_tableht(model: BDF, group: Group) -> None:
    """Loads the /NASTRAN/INPUT/TABLE/TABLEHT group."""
    identity = group['IDENTITY'].read()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        pair = _read_xy_pair(group, (('X', 'Y'), ('T', 'TID'), ('TI', 'TIDI')))
        assert pair is not None
        x_all, y_all = pair
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='int64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='int64')
        model.add_tableht(tid, x, y)


def _load_h5_tabdmp1(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/TABLE/TABDMP1 group.

    IDENTITY: ID, [TYPE,] POS, LEN, DOMAIN_ID
    XY:       (X, Y) or (F, G)
    """
    identity = group['IDENTITY'].read()
    names = identity.dtype.names or ()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        pair = _read_xy_pair(group, (('X', 'Y'), ('F', 'G')))
        assert pair is not None
        x_all, y_all = pair
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='float64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='float64')
        if 'TYPE' in names:
            raw_type = row['TYPE']
            if isinstance(raw_type, (bytes, np.bytes_)):
                type_str = raw_type.decode('latin1').strip()
            else:
                type_str = str(raw_type).strip()
            dmp_type = _TABDMP1_TYPE_MAP.get(type_str, type_str)
        else:
            dmp_type = 'G'
        model.add_tabdmp1(tid, x, y, Type=dmp_type)


def _load_h5_tabrnd1(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/TABLE/TABRND1 group.

    IDENTITY: ID, CODEX, CODEY, POS, LEN, DOMAIN_ID
    XY:       (X, Y) or (F, G)
    """
    identity = group['IDENTITY'].read()
    has_xy = bool((identity['LEN'] > 0).any())
    if has_xy:
        pair = _read_xy_pair(group, (('X', 'Y'), ('F', 'G')))
        assert pair is not None
        x_all, y_all = pair
    else:
        x_all = np.empty(0, dtype='float64')
        y_all = np.empty(0, dtype='float64')

    for row in identity:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        pos = int(row['POS'])
        leni = int(row['LEN'])
        x = np.asarray(x_all[pos:pos + leni], dtype='float64')
        y = np.asarray(y_all[pos:pos + leni], dtype='float64')
        xaxis = _map_axis(row['CODEX'])
        yaxis = _map_axis(row['CODEY'])
        model.add_tabrnd1(tid, x, y, xaxis=xaxis, yaxis=yaxis)


def _load_h5_tabrndg(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/TABLE/TABRNDG table.

    Columns: ID, TYPE, LU, WG, DOMAIN_ID
    """
    data = table.read()
    for row in data:
        tid = int(row['ID'])
        if tid >= 100_000_000:
            continue
        model.add_tabrndg(
            tid,
            int(row['TYPE']),
            float(row['LU']),
            float(row['WG']),
        )


def _load_h5_mkaero1(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/TABLE/MKAERO1 table.

    Columns: M1, K1, [U2,] M2, K2, ..., M8, K8, DOMAIN_ID
    """
    data = table.read()
    names = data.dtype.names or ()
    for row in data:
        machs: list[float] = []
        reduced_freqs: list[float] = []
        for i in range(1, 9):
            m_col = f'M{i}'
            k_col = f'K{i}'
            if m_col in names:
                mval = float(row[m_col])
                if np.isfinite(mval) and (mval > 0.0 or (i == 1 and mval == 0.0)):
                    machs.append(mval)
            if k_col in names:
                kval = float(row[k_col])
                if np.isfinite(kval) and kval > 0.0:
                    reduced_freqs.append(kval)
        if machs and reduced_freqs:
            model.add_mkaero1(machs, reduced_freqs)


def _load_h5_mkaero2(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/TABLE/MKAERO2 table.

    Columns: M1, K1, ..., M4, K4, DOMAIN_ID
    """
    data = table.read()
    names = data.dtype.names or ()
    for row in data:
        machs: list[float] = []
        reduced_freqs: list[float] = []
        for i in range(1, 5):
            m_col = f'M{i}'
            k_col = f'K{i}'
            if m_col in names and k_col in names:
                mval = float(row[m_col])
                kval = float(row[k_col])
                if np.isfinite(mval) and np.isfinite(kval) and kval > 0.0:
                    machs.append(mval)
                    reduced_freqs.append(kval)
        if machs and reduced_freqs:
            model.add_mkaero2(machs, reduced_freqs)


def load_h5_table(model: BDF, input_group: Group) -> None:
    """Loads the /NASTRAN/INPUT/TABLE group from an MSC-style HDF5 file."""
    log = model.log
    for h5_element in input_group._f_iter_nodes():
        if isinstance(h5_element, Group):
            table_name = get_group_name(h5_element)
            if table_name == 'TABLED1':
                _load_h5_table1(model, h5_element, model.add_tabled1)
            elif table_name == 'TABLED2':
                _load_h5_table2(model, h5_element, model.add_tabled2)
            elif table_name == 'TABLED3':
                _load_h5_table3(model, h5_element, model.add_tabled3)
            elif table_name == 'TABLED4':
                _load_h5_table4(model, h5_element, model.add_tabled4)
            elif table_name == 'TABLEM1':
                _load_h5_table1(model, h5_element, model.add_tablem1)
            elif table_name == 'TABLEM2':
                _load_h5_table2(model, h5_element, model.add_tablem2)
            elif table_name == 'TABLEM3':
                _load_h5_table3(model, h5_element, model.add_tablem3)
            elif table_name == 'TABLEM4':
                _load_h5_table4(model, h5_element, model.add_tablem4)
            elif table_name == 'TABLES1':
                _load_h5_tables1(model, h5_element)
            elif table_name == 'TABLEST':
                _load_h5_tablest(model, h5_element)
            elif table_name == 'TABLEH1':
                _load_h5_tableh1(model, h5_element)
            elif table_name == 'TABLEHT':
                _load_h5_tableht(model, h5_element)
            elif table_name == 'TABDMP1':
                _load_h5_tabdmp1(model, h5_element)
            elif table_name == 'TABRND1':
                _load_h5_tabrnd1(model, h5_element)
            else:
                log.warning(f'skipping {table_name} in load_h5_table')
        elif isinstance(h5_element, Table):
            table_name = get_group_name(h5_element)
            if table_name == 'TABRNDG':
                _load_h5_tabrndg(model, h5_element)
            elif table_name == 'MKAERO1':
                _load_h5_mkaero1(model, h5_element)
            elif table_name == 'MKAERO2':
                _load_h5_mkaero2(model, h5_element)
            else:
                log.warning(f'skipping {table_name} in load_h5_table')
        else:
            raise RuntimeError(h5_element)
