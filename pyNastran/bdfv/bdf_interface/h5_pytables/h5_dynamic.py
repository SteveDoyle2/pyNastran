from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np

#from .utils import get_group_name
from tables import Group, Node, File, Table
from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


def _load_h5_eigb(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/EIGB table.

    Columns: SID, METHOD, L1, L2, NEP, NDP, NDN, NORM, G, C, DOMAIN_ID
    """
    data = table.read()
    for row in data:
        method = row['METHOD'].decode('latin1').strip() or None
        norm = row['NORM'].decode('latin1').strip() or 'MAX'
        g = int(row['G'])
        c = int(row['C'])
        if norm != 'POINT':
            g = g if g != 0 else None
            c = str(c) if c != 0 else None
        else:
            c = str(c)
        model.add_eigb(
            int(row['SID']),
            method,
            float(row['L1']),
            float(row['L2']),
            int(row['NEP']),
            int(row['NDP']),
            int(row['NDN']),
            norm,
            g,
            c,
        )


def _load_h5_eigrl(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/EIGRL group.

    IDENTITY: SID, V1, V2, ND, MSGLVL, MAXSET, SHFSCL, FLAG1, FLAG2,
              NORM, ALPH, FREQS_POS, FREQS_LEN, DOMAIN_ID

    Notes
    -----
    - FLAG1/FLAG2 = -1 means V1/V2 were blank (V1/V2 are stored as 0.0).
    - MAXSET=0, SHFSCL=0.0, ALPH=0.0 are treated as blank.
    - ND=0 is treated as blank.
    - TODO: the FREQS (Fi) segment frequencies are not supported by the
      EIGRL card class, so they are dropped with a warning.
    """
    log = model.log
    identity = group['IDENTITY'].read()
    for row in identity:
        sid = int(row['SID'])
        v1 = None if row['FLAG1'] == -1 else float(row['V1'])
        v2 = None if row['FLAG2'] == -1 else float(row['V2'])
        nd = int(row['ND'])
        maxset = int(row['MAXSET'])
        shfscl = float(row['SHFSCL'])
        alpha = float(row['ALPH'])
        norm = row['NORM'].decode('latin1').strip()
        options = []
        values = []
        if alpha != 0.0:
            options.append('ALPH')
            values.append(alpha)
        if row['FREQS_LEN'] > 0:
            log.warning(f'skipping EIGRL sid={sid} FREQS (Fi); '
                        f'nfreqs={row["FREQS_LEN"]}')
        model.add_eigrl(
            sid, v1=v1, v2=v2,
            nd=nd if nd != 0 else None,
            msglvl=int(row['MSGLVL']),
            maxset=maxset if maxset != 0 else None,
            shfscl=shfscl if shfscl != 0.0 else None,
            norm=norm if norm else None,
            options=options, values=values)


def _load_h5_eigc(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/EIGC group.

    IDENTITY: SID, METHOD, NORM, G, C, E, ND1, REGION_POS, REGION_LEN, DOMAIN_ID
    REGION:   assumed to match the OP2 EIGC continuation
              (AAJ, WAJ, ABJ, WBJ, LJ, NEJ, NDJ)

    Notes
    -----
    - ND1=0 is treated as blank.
    - NX 2412 writes ND1=0 for ``EIGC,99,HESS,,,,,4`` (ND0=4 is lost in the h5).
    - TODO: REGION layout is unverified (no example); if the column
      names differ, the regions are skipped with a warning.
    """
    log = model.log
    identity = group['IDENTITY'].read()
    region_names = ('AAJ', 'WAJ', 'ABJ', 'WBJ', 'LJ', 'NEJ', 'NDJ')
    region = None
    if (identity['REGION_LEN'] > 0).any():
        region = group['REGION'].read()
        if not all(namei in region.dtype.names for namei in region_names):
            log.warning(f'skipping EIGC REGION; unexpected dtype={region.dtype}')
            region = None

    for row in identity:
        sid = int(row['SID'])
        method = row['METHOD'].decode('latin1').strip()
        norm = row['NORM'].decode('latin1').strip()
        nd1 = int(row['ND1'])
        alpha_a = []
        omega_a = []
        alpha_b = []
        omega_b = []
        ljs = []
        nejs = []
        ndjs = []
        if region is not None and row['REGION_LEN'] > 0:
            i0 = row['REGION_POS']
            regioni = region[i0:i0+row['REGION_LEN']]
            alpha_a = regioni['AAJ'].tolist()
            omega_a = regioni['WAJ'].tolist()
            alpha_b = regioni['ABJ'].tolist()
            omega_b = regioni['WBJ'].tolist()
            ljs = regioni['LJ'].tolist()
            nejs = regioni['NEJ'].tolist()
            ndjs = regioni['NDJ'].tolist()
        if method == 'ISRR':
            model.add_eigc(
                sid, method, float(row['E']),
                nd1 if nd1 != 0 else None,
                norm=norm if norm else 'MAX',
                grid=int(row['G']), component=int(row['C']),
                shift_r1=alpha_a, shift_i1=omega_a,
                isrr_flag=nejs, nd1=ndjs)
        else:
            model.add_eigc(
                sid, method, float(row['E']),
                nd1 if nd1 != 0 else None,
                norm=norm if norm else 'MAX',
                grid=int(row['G']), component=int(row['C']),
                alphaAjs=alpha_a, omegaAjs=omega_a,
                alphaBjs=alpha_b, omegaBjs=omega_b,
                LJs=ljs, NEJs=nejs, NDJs=ndjs)


_FREQ3_TYPE_MAP = {
    '': 'LINEAR',
    'LINE': 'LINEAR',
    'LINEAR': 'LINEAR',
    'LOG': 'LOG',
}


def _load_h5_freq(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/FREQ group.

    IDENTITY: SID, FREQS_POS, FREQS_LEN, DOMAIN_ID
    FREQS:    F
    """
    identity = group['IDENTITY'].read()
    freqs_table = group['FREQS'].read() if (identity['FREQS_LEN'] > 0).any() else None
    for row in identity:
        sid = int(row['SID'])
        nfreqs = int(row['FREQS_LEN'])
        if freqs_table is not None and nfreqs > 0:
            i0 = int(row['FREQS_POS'])
            freqs = freqs_table['F'][i0:i0 + nfreqs].tolist()
        else:
            freqs = []
        model.add_freq(sid, freqs)


def _load_h5_freq1(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/FREQ1 table.

    Columns: SID, F1, DF, NDF, DOMAIN_ID
    """
    data = table.read()
    for row in data:
        model.add_freq1(
            int(row['SID']),
            float(row['F1']),
            float(row['DF']),
            ndf=int(row['NDF']),
        )


def _load_h5_freq2(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/FREQ2 table.

    Columns: SID, F1, F2, NF, DOMAIN_ID
    """
    data = table.read()
    for row in data:
        model.add_freq2(
            int(row['SID']),
            float(row['F1']),
            float(row['F2']),
            nf=int(row['NF']),
        )


def _load_h5_freq3(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/FREQ3 table.

    Columns: SID, F1, F2, TYPE, NEF, BIAS, DOMAIN_ID

    Notes
    -----
    - TYPE is stored as S4 in HDF5, so 'LINEAR' is truncated to b'LINE'.
    - BIAS corresponds to the FREQ3 ``cluster`` field.
    """
    data = table.read()
    for row in data:
        freq_type_raw = row['TYPE'].decode('latin1').strip()
        freq_type = _FREQ3_TYPE_MAP.get(freq_type_raw, freq_type_raw)
        model.add_freq3(
            int(row['SID']),
            float(row['F1']),
            f2=float(row['F2']),
            Type=freq_type,
            nef=int(row['NEF']),
            cluster=float(row['BIAS']),
        )


def _load_h5_freq4(model: BDF, table: Table) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/FREQ4 table.

    Columns: SID, F1, F2, TYPE, FSPD, NFM, DOMAIN_ID
    """
    data = table.read()
    for row in data:
        model.add_freq4(
            int(row['SID']),
            f1=float(row['F1']),
            f2=float(row['F2']),
            fspread=float(row['FSPD']),
            nfm=int(row['NFM']),
        )


def _load_h5_freq5(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/DYNAMIC/FREQ5 group.

    IDENTITY:  SID, F1, F2, FRACTIONS_POS, FRACTIONS_LEN, DOMAIN_ID
    FRACTIONS: FRI
    """
    identity = group['IDENTITY'].read()
    fractions_table = (
        group['FRACTIONS'].read()
        if (identity['FRACTIONS_LEN'] > 0).any()
        else None
    )
    for row in identity:
        sid = int(row['SID'])
        nfrac = int(row['FRACTIONS_LEN'])
        if fractions_table is not None and nfrac > 0:
            i0 = int(row['FRACTIONS_POS'])
            fractions = fractions_table['FRI'][i0:i0 + nfrac].tolist()
        else:
            fractions = []
        model.add_freq5(
            sid,
            fractions,
            f1=float(row['F1']),
            f2=float(row['F2']),
        )


def load_h5_dynamic(model: BDF, input_group: Group):
    log = model.log
    for h5_element in input_group._f_iter_nodes():
        if isinstance(h5_element, Group):
            #name = h5_node.name
            ## TODO: janky way to get the name
            name = get_group_name(h5_element)

            # groups
            if name == 'SPC1':
                assert len(h5_element.dtype) == 8, h5_element.dtype
                grids = h5_element['SPC1_G']
                thrus = h5_element['SPC1_THRU'].read()
                log.warning(f'skipping {name} in load_h5_dynamic; grids={grids} thrus={thrus}')
                #for h5_elementi in h5_element._f_iter_nodes():
                #    print(f'loading {h5_elementi}')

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
            elif name == 'EIGRL':
                _load_h5_eigrl(model, h5_element)
            elif name == 'EIGC':
                _load_h5_eigc(model, h5_element)
            elif name == 'FREQ':
                _load_h5_freq(model, h5_element)
            elif name == 'FREQ5':
                _load_h5_freq5(model, h5_element)
            else:
                log.warning(f'skipping {name} in load_h5_dynamic')
        elif isinstance(h5_element, Table):
            name = get_group_name(h5_element)
            if name == 'EIGB':
                _load_h5_eigb(model, h5_element)
            elif name == 'FREQ1':
                _load_h5_freq1(model, h5_element)
            elif name == 'FREQ2':
                _load_h5_freq2(model, h5_element)
            elif name == 'FREQ3':
                _load_h5_freq3(model, h5_element)
            elif name == 'FREQ4':
                _load_h5_freq4(model, h5_element)
            else:
                log.warning(f'skipping {name} in load_h5_dynamic')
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
