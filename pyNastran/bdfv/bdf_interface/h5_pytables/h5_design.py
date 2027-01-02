from __future__ import annotations
from typing import TYPE_CHECKING
from tables import Group, Table

from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


def _load_h5_desvar(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/DESIGN/DESVAR table.

    Columns: ID, LABEL, XINIT, XLB, XUB, DELX, DVID, DOMAIN_ID
    """
    data = table.read()
    for row in data:
        delx = float(row['DELX'])
        ddval = int(row['DVID'])
        model.add_desvar(
            int(row['ID']),
            row['LABEL'].decode('latin1').strip(),
            float(row['XINIT']),
            xlb=float(row['XLB']),
            xub=float(row['XUB']),
            delx=delx if delx != 0.0 else None,
            ddval=ddval if ddval != 0 else None,
        )


def _load_h5_dvprel1(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/DESIGN/DVPREL1 group.

    IDENTITY: ID, TYPE, PID, FID, PMIN, PMAX, C0, PNAME, START, LEN, DOMAIN_ID
    RELATION: DVID, COEF
    """
    identity = group['IDENTITY'].read()
    relation = group['RELATION'].read() if (identity['LEN'] > 0).any() else None
    for row in identity:
        pname = row['PNAME'].decode('latin1').strip()
        fid = int(row['FID'])
        pname_fid = pname if pname else fid
        n = int(row['LEN'])
        if relation is not None and n > 0:
            i0 = int(row['START'])
            rel = relation[i0:i0 + n]
            desvar_ids = rel['DVID'].tolist()
            coeffs = rel['COEF'].tolist()
        else:
            desvar_ids = []
            coeffs = []
        p_min = float(row['PMIN'])
        if p_min <= -1.e34:
            p_min = None
        model.add_dvprel1(
            int(row['ID']),
            row['TYPE'].decode('latin1').strip(),
            int(row['PID']),
            pname_fid,
            desvar_ids,
            coeffs,
            p_min=p_min,
            p_max=float(row['PMAX']),
            c0=float(row['C0']),
        )


def _load_h5_dtable(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/DESIGN/DTABLE group.

    IDENTITY: START, LEN, DOMAIN_ID
    VALUES:   LABEL, VALUE, [VALUEI]
    """
    identity = group['IDENTITY'].read()
    if len(identity) == 0 or not (identity['LEN'] > 0).any():
        return
    values = group['VALUES'].read()
    default_values: dict[str, float] = {}
    for row in identity:
        i0 = int(row['START'])
        n = int(row['LEN'])
        for vrow in values[i0:i0 + n]:
            label = vrow['LABEL'].decode('latin1').strip()
            default_values[label] = float(vrow['VALUE'])
    if default_values:
        model.add_dtable(default_values)


def _load_h5_dconstr(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/DESIGN/DCONSTR table.

    Columns: DCID, RID, LALLOW, UALLOW, LOWFQ, HIGHFQ, DTYPE, DOMAIN_ID
    """
    data = table.read()
    for row in data:
        model.add_dconstr(
            int(row['DCID']),
            int(row['RID']),
            lid=float(row['LALLOW']),
            uid=float(row['UALLOW']),
            lowfq=float(row['LOWFQ']),
            highfq=float(row['HIGHFQ']),
        )


def _load_h5_dconadd(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/DESIGN/DCONADD group.

    IDENTITY: DCID, DCLIST_POS, DCLIST_LEN, DOMAIN_ID
    DCLIST:   DC
    """
    identity = group['IDENTITY'].read()
    dclist = group['DCLIST'].read() if (identity['DCLIST_LEN'] > 0).any() else None
    for row in identity:
        dcid = int(row['DCID'])
        n = int(row['DCLIST_LEN'])
        if dclist is not None and n > 0:
            i0 = int(row['DCLIST_POS'])
            dconstrs = dclist['DC'][i0:i0 + n].tolist()
        else:
            dconstrs = []
        model.add_dconadd(dcid, dconstrs)


def load_h5_design(model: BDF, input_group: Group) -> None:
    log = model.log
    for h5_element in input_group._f_iter_nodes():
        if isinstance(h5_element, Group):
            name = get_group_name(h5_element)
            if name == 'DVPREL1':
                _load_h5_dvprel1(model, h5_element)
            elif name == 'DTABLE':
                _load_h5_dtable(model, h5_element)
            elif name == 'DCONADD':
                _load_h5_dconadd(model, h5_element)
            else:
                log.warning(f'skipping {name} in load_h5_design')
        elif isinstance(h5_element, Table):
            name = get_group_name(h5_element)
            if name == 'DESVAR':
                _load_h5_desvar(model, h5_element)
            elif name == 'DCONSTR':
                _load_h5_dconstr(model, h5_element)
            else:
                log.warning(f'skipping {name} in load_h5_design')
        else:
            raise RuntimeError(h5_element)
