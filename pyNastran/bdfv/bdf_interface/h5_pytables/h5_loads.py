from __future__ import annotations
from typing import TYPE_CHECKING
from tables import Group, Table

from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


_PLOAD1_TYPE_MAP = {
    1: 'FX',
    2: 'FY',
    3: 'FZ',
    4: 'FXE',
    5: 'FYE',
    6: 'FZE',
    7: 'MX',
    8: 'MY',
    9: 'MZ',
    10: 'MXE',
    11: 'MYE',
    12: 'MZE',
}

_PLOAD1_SCALE_MAP = {
    1: 'LE',
    2: 'FR',
    3: 'LEPR',
    4: 'FRPR',
}

_DLOAD_TYPE_MAP = {
    0: 'LOAD',
    1: 'DISP',
    2: 'VELO',
    3: 'ACCE',
}


def _load_h5_force(model: BDF, table: Table) -> None:
    for row in table.read():
        model.add_force(
            int(row['SID']),
            int(row['G']),
            float(row['F']),
            row['N'].tolist(),
            cid=int(row['CID']),
        )


def _load_h5_force1(model: BDF, table: Table) -> None:
    for row in table.read():
        gi = row['GI']
        model.add_force1(
            int(row['SID']),
            int(row['G']),
            float(row['F']),
            int(gi[0]),
            int(gi[1]),
        )


def _load_h5_force2(model: BDF, table: Table) -> None:
    for row in table.read():
        gi = row['GI']
        model.add_force2(
            int(row['SID']),
            int(row['G']),
            float(row['F']),
            int(gi[0]),
            int(gi[1]),
            int(gi[2]),
            int(gi[3]),
        )


def _load_h5_moment(model: BDF, table: Table) -> None:
    for row in table.read():
        model.add_moment(
            int(row['SID']),
            int(row['G']),
            float(row['M']),
            row['N'].tolist(),
            cid=int(row['CID']),
        )


def _load_h5_moment1(model: BDF, table: Table) -> None:
    for row in table.read():
        gi = row['GI']
        model.add_moment1(
            int(row['SID']),
            int(row['G']),
            float(row['M']),
            int(gi[0]),
            int(gi[1]),
        )


def _load_h5_moment2(model: BDF, table: Table) -> None:
    for row in table.read():
        gi = row['GI']
        model.add_moment2(
            int(row['SID']),
            int(row['G']),
            float(row['M']),
            int(gi[0]),
            int(gi[1]),
            int(gi[2]),
            int(gi[3]),
        )


def _load_h5_pload(model: BDF, table: Table) -> None:
    for row in table.read():
        nodes = [int(g) for g in row['G'] if g != 0]
        model.add_pload(
            int(row['SID']),
            float(row['P']),
            nodes,
        )


def _load_h5_pload1(model: BDF, table: Table) -> None:
    for row in table.read():
        type_int = int(row['TYPE'])
        scale_int = int(row['SCALE'])
        load_type = _PLOAD1_TYPE_MAP.get(type_int)
        if load_type is None:
            raise NotImplementedError(f'PLOAD1 sid={row["SID"]} type={type_int}')
        scale = _PLOAD1_SCALE_MAP.get(scale_int)
        if scale is None:
            raise NotImplementedError(f'PLOAD1 sid={row["SID"]} scale={scale_int}')
        model.add_pload1(
            int(row['SID']),
            int(row['EID']),
            load_type,
            scale,
            float(row['X1']),
            float(row['P1']),
            x2=float(row['X2']),
            p2=float(row['P2']),
        )


def _load_h5_pload2(model: BDF, table: Table) -> None:
    for row in table.read():
        model.add_pload2(
            int(row['SID']),
            float(row['P']),
            [int(row['EID'])],
        )


def _load_h5_pload4(model: BDF, table: Table) -> None:
    for row in table.read():
        sorl = row['SORL'].decode('latin1').strip() or 'SURF'
        ldir = row['LDIR'].decode('latin1').strip() or 'NORM'
        model.add_pload4(
            int(row['SID']),
            [int(row['EID'])],
            row['P'].tolist(),
            g1=int(row['G1']),
            g34=int(row['G34']),
            cid=int(row['CID']),
            nvector=row['N'].tolist(),
            surf_or_line=sorl,
            line_load_dir=ldir,
        )


def _load_h5_sload(model: BDF, table: Table) -> None:
    for row in table.read():
        model.add_sload(
            int(row['SID']),
            [int(row['G'])],
            [float(row['F'])],
        )


def _load_h5_load(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/LOAD/LOAD group.

    IDENTITY: SID, S, SFACTORS_POS, SFACTORS_LEN, DOMAIN_ID
    SFACTORS: SI, LI
    """
    identity = group['IDENTITY'].read()
    sfactors = group['SFACTORS'].read() if (identity['SFACTORS_LEN'] > 0).any() else None
    for row in identity:
        sid = int(row['SID'])
        n = int(row['SFACTORS_LEN'])
        if sfactors is not None and n > 0:
            i0 = int(row['SFACTORS_POS'])
            sf = sfactors[i0:i0 + n]
            scale_factors = sf['SI'].tolist()
            load_ids = sf['LI'].tolist()
        else:
            scale_factors = []
            load_ids = []
        model.add_load(sid, float(row['S']), scale_factors, load_ids)


def _load_h5_dload(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/LOAD/DLOAD group.

    IDENTITY: SID, S, SL_LEN, SL_POS, DOMAIN_ID
    SL:       SI, LI
    """
    identity = group['IDENTITY'].read()
    sl = group['SL'].read() if (identity['SL_LEN'] > 0).any() else None
    for row in identity:
        sid = int(row['SID'])
        n = int(row['SL_LEN'])
        if sl is not None and n > 0:
            i0 = int(row['SL_POS'])
            sli = sl[i0:i0 + n]
            scale_factors = sli['SI'].tolist()
            load_ids = sli['LI'].tolist()
        else:
            scale_factors = []
            load_ids = []
        model.add_dload(sid, float(row['S']), scale_factors, load_ids)


def _load_h5_darea(model: BDF, table: Table) -> None:
    for row in table.read():
        model.add_darea(
            int(row['SID']),
            int(row['P']),
            str(int(row['C'])),
            float(row['A']),
        )


def _load_h5_rload2(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/LOAD/RLOAD2 table.

    Columns: SID, DAREA, DELAY, DPHASE, TB, TP, TYPE, T, PH, RB, RP, DOMAIN_ID
    """
    for row in table.read():
        delay_id = int(row['DELAY'])
        delay: int | float = float(row['T']) if (delay_id == 0 and row['T'] != 0.0) else delay_id
        dphase_id = int(row['DPHASE'])
        dphase: int | float = float(row['PH']) if (dphase_id == 0 and row['PH'] != 0.0) else dphase_id
        tb_id = int(row['TB'])
        tb: int | float = float(row['RB']) if (tb_id == 0 and row['RB'] != 0.0) else tb_id
        tp_id = int(row['TP'])
        tp: int | float = float(row['RP']) if (tp_id == 0 and row['RP'] != 0.0) else tp_id
        type_int = int(row['TYPE'])
        load_type = _DLOAD_TYPE_MAP.get(type_int, type_int)
        model.add_rload2(
            int(row['SID']),
            int(row['DAREA']),
            delay=delay,
            dphase=dphase,
            tb=tb,
            tphi=tp,
            load_type=load_type,
        )


def _load_h5_tload1(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/LOAD/TLOAD1 table.

    Columns: SID, DAREA, DELAY, TYPE, TID, U0, V0, T, F, DOMAIN_ID
    """
    for row in table.read():
        delay_id = int(row['DELAY'])
        delay: int | float = float(row['T']) if (delay_id == 0 and row['T'] != 0.0) else delay_id
        type_int = int(row['TYPE'])
        load_type = _DLOAD_TYPE_MAP.get(type_int, type_int)
        model.add_tload1(
            int(row['SID']),
            int(row['DAREA']),
            int(row['TID']),
            delay=delay,
            load_type=load_type,
            us0=float(row['U0']),
            vs0=float(row['V0']),
        )


def _load_h5_conv(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/LOAD/CONV table.

    Columns: EID, PCONID, FLMND, CNTRLND, TA(8,), WT(8,), DOMAIN_ID
    """
    for row in table.read():
        model.add_conv(
            int(row['EID']),
            int(row['PCONID']),
            row['TA'].tolist(),
            film_node=int(row['FLMND']),
            control_node=int(row['CNTRLND']),
        )


_LOAD_TABLE_LOADERS = {
    'FORCE': _load_h5_force,
    'FORCE1': _load_h5_force1,
    'FORCE2': _load_h5_force2,
    'MOMENT': _load_h5_moment,
    'MOMENT1': _load_h5_moment1,
    'MOMENT2': _load_h5_moment2,
    'PLOAD': _load_h5_pload,
    'PLOAD1': _load_h5_pload1,
    'PLOAD2': _load_h5_pload2,
    'PLOAD4': _load_h5_pload4,
    'SLOAD': _load_h5_sload,
    'DAREA': _load_h5_darea,
    'RLOAD2': _load_h5_rload2,
    'TLOAD1': _load_h5_tload1,
    'CONV': _load_h5_conv,
}

_LOAD_GROUP_LOADERS = {
    'LOAD': _load_h5_load,
    'DLOAD': _load_h5_dload,
}


def load_h5_load(model: BDF, input_group: Group) -> None:
    log = model.log
    for h5_element in input_group._f_iter_nodes():
        if isinstance(h5_element, Group):
            name = get_group_name(h5_element)
            loader = _LOAD_GROUP_LOADERS.get(name)
            if loader is not None:
                loader(model, h5_element)
            else:
                log.warning(f'skipping {name} in load_h5_load')
        elif isinstance(h5_element, Table):
            name = get_group_name(h5_element)
            loader = _LOAD_TABLE_LOADERS.get(name)
            if loader is not None:
                loader(model, h5_element)
            else:
                log.warning(f'skipping {name} in load_h5_load')
        else:
            raise RuntimeError(h5_element)
