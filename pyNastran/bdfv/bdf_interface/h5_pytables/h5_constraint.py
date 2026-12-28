from __future__ import annotations
from typing import TYPE_CHECKING

#from .utils import get_group_name
from tables import Group, Table
from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


def _load_h5_spc1(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/CONSTRAINT/SPC1 group.

    May contain:
    - SPC1_G (Group): IDENTITY (SID, C, G_POS, G_LEN, DOMAIN_ID) + G (ID)
    - SPC1_THRU (Table): SID, C, FIRST, SECOND, DOMAIN_ID
    """
    if 'SPC1_G' in group:
        spc1_g = group['SPC1_G']
        identity = spc1_g['IDENTITY'].read()
        g_table = spc1_g['G'].read() if (identity['G_LEN'] > 0).any() else None
        for row in identity:
            sid = int(row['SID'])
            comp = int(row['C'])
            n = int(row['G_LEN'])
            if g_table is not None and n > 0:
                i0 = int(row['G_POS'])
                nids = g_table['ID'][i0:i0 + n].tolist()
            else:
                nids = []
            model.add_spc1(sid, comp, nids)
    if 'SPC1_THRU' in group:
        thrus = group['SPC1_THRU'].read()
        for row in thrus:
            sid = int(row['SID'])
            comp = int(row['C'])
            first = int(row['FIRST'])
            second = int(row['SECOND'])
            nids = list(range(first, second + 1))
            model.add_spc1(sid, comp, nids)


def _load_h5_spcd(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/CONSTRAINT/SPCD table.

    Columns: SID, G, C, D, DOMAIN_ID
    """
    data = table.read()
    for row in data:
        model.add_spcd(
            int(row['SID']),
            [int(row['G'])],
            [int(row['C'])],
            [float(row['D'])],
        )


def load_h5_constraint(model: BDF, input_group: Group):
    log = model.log
    for h5_element in input_group._f_iter_nodes():
        if isinstance(h5_element, (Group, Table)):
            #name = h5_node.name
            ## TODO: janky way to get the name
            name = get_group_name(h5_element)
            #log.info(f'loading {name}')

            # groups
            if name == 'SPC1':
                _load_h5_spc1(model, h5_element)
            elif name == 'SPCD':
                _load_h5_spcd(model, h5_element)
            elif name == 'SPCADD':
                identity = h5_element['IDENTITY'].read()
                spcs = h5_element['S'].read()
                #log.info(f'SPCADD identity={identity} spcs={spcs}')
                #print('  identity', identity.dtype)
                #print('  spcs', spcs.dtype)
                # [('SID', '<i8'), ('S_POS', '<i8'), ('S_LEN', '<i8'), ('DOMAIN_ID', '<i8')]
                # [('S', '<i8')]
                sids = identity['SID']
                i0s = identity['S_POS']
                ns = identity['S_LEN']
                spc_ids = spcs['S']
                for sid, i0, n in zip(sids, i0s, ns):
                    spcsi = spc_ids[i0:i0+n].tolist()
                    assert len(spcsi) == n, (spcsi, n)
                    model.spcadd.add(sid, spcsi)

            # tables
            elif name == 'TEMP':
                # [('SID', '<i8'), ('G', '<i8'), ('T', '<f8'), ('DOMAIN_ID', '<i8')]
                assert len(h5_element.dtype) == 4, h5_element.dtype
                table = h5_element.read()
                #log.info(f'{name} table={table}')
                for sid, nid, temp, domain_id in table:
                    model.add_temp(sid, {nid: temp})
            elif name == 'TEMPD':
                # [('SID', '<i8'), ('T', '<f8'), ('DOMAIN_ID', '<i8')]
                assert len(h5_element.dtype) == 3, h5_element.dtype
                table = h5_element.read()
                #log.info(f'{name} table={table}')
                for sid, temp, domain_id in table:
                    model.add_tempd(sid, temp)
            else:
                log.warning(f'skipping {name} in load_h5_constraint')
                #for h5_elementi in h5_element._f_iter_nodes():
                #    log.debug(f'  {h5_elementi}')
        elif isinstance(h5_element, Table):
            name = get_group_name(h5_element)
            log.warning(f'skipping {name} in load_h5_constraint')
        else:
            raise RuntimeError(h5_element)
        continue
        data = h5_element.read()
        print(data)
        name = h5_element.name
        print(f'loading {name}')
        #material_id = data['MID']
        #nmaterials = len(material_id)

        if name == 'SPC1':
            mat = model.mat1
            _load_mat1(mat, data, material_id, nmaterials)
        else:  # pragma: no cover
            raise NotImplementedError(name)
        material_id = material_id
        mat.n = nmaterials
        try:
            mat.write()
        except:  # pragma: no cover
            print(mat.get_stats())
            raise
        x = 1
    x = 2


def _load_mat1(mat: MAT1, data, material_id, nmaterials: int):
    # dtype([('MID', '<i8'), ('E', '<f8'), ('G', '<f8'), ('NU', '<f8'),
    # ('RHO', '<f8'), ('A', '<f8'), ('TREF', '<f8'), ('GE', '<f8'),
    # ('ST', '<f8'), ('SC', '<f8'), ('SS', '<f8'), ('MCSID', '<i8'),
    # ('DOMAIN_ID', '<i8')])
    E = data['E']
    G = data['G']
    nu = data['NU']
    rho = data['RHO']
    alpha = data['A']
    tref = data['TREF']
    ge = data['GE']
    St = data['ST']
    Sc = data['SC']
    Ss = data['SS']
    mcsid = data['MCSID']
    mat._save(material_id, E, G, nu, rho, alpha, tref, ge,
              Ss, St, Sc, mcsid)
