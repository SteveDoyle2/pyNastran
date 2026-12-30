from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np

#from .utils import get_group_name
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF, MAT1, MAT2, MAT4, MAT5, MAT8
    from tables import Group


def load_h5_material(model: BDF, input_group: Group):
    for h5_element in input_group._f_iter_nodes():
        name = h5_element.name
        #print(f'loading {name}')
        data = h5_element.read()
        material_id = data['MID']
        nmaterials = len(material_id)

        if name == 'MAT1':
            mat = model.mat1
            _load_mat1(mat, data, material_id, nmaterials)
            from pyNastran.bdfv.bdf_interface.h5_pytables.utils import apply_optional_h5_columns
            apply_optional_h5_columns(mat, material_id, data)
        elif name == 'MAT2':
            mat = model.mat2
            # dtype([('MID', '<i8'), ('G11', '<f8'), ('G12', '<f8'), ('G13', '<f8'),
            #        ('G22', '<f8'), ('G23', '<f8'), ('G33', '<f8'), ('RHO', '<f8'),
            #        ('A1', '<f8'), ('A2', '<f8'), ('A12', '<f8'), ('TREF', '<f8'),
            #        ('GE', '<f8'), ('ST', '<f8'), ('SC', '<f8'), ('SS', '<f8'),
            #        ('MCSID', '<i8'), ('DOMAIN_ID', '<i8')])
            G11 = data['G11']
            G12 = data['G12']
            G13 = data['G13']
            G22 = data['G22']
            G23 = data['G23']
            G33 = data['G33']
            rho = data['RHO']
            alpha = np.column_stack([
                data['A1'], data['A2'], data['A12']])
            alpha2 = np.hstack([
                data['A1'].reshape(nmaterials, 1),
                data['A2'].reshape(nmaterials, 1),
                data['A12'].reshape(nmaterials, 1),
            ])
            assert np.allclose(alpha, alpha2)
            tref = data['TREF']
            St = data['ST']
            Sc = data['SC']
            Ss = data['SS']
            ge = data['GE']
            mcsid = data['MCSID']
            mat._save(material_id, G11, G12, G13, G22, G23, G33, rho,
                      alpha, tref, ge, Ss, St, Sc, mcsid, ge_matrix=None)
        elif name == 'MAT4':
            mat = model.mat4
            #('MID', 'K', 'CP', 'RHO', 'H', 'MU', 'HGEN', 'REFENTH', 'TCH', 'TDELTA', 'QLAT', 'DOMAIN_ID')
            k = data['K']
            cp = data['CP']
            rho = data['RHO']
            H = data['H']
            mu = data['MU']
            hgen = data['HGEN']
            ref_enthalpy = data['REFENTH']
            tch = data['TCH']
            tdelta = data['TDELTA']
            qlat = data['QLAT']
            mat._save(material_id, k, cp, rho, H, mu, hgen, ref_enthalpy,
                      tch, tdelta, qlat)
        elif name == 'MAT8':
            mat = model.mat8
            _load_mat8(mat, data, material_id, nmaterials)
        else:  # pragma: no cover
            raise NotImplementedError(name)
        material_id = material_id
        mat.n = nmaterials
        try:
            mat.write()
        except Exception:  # pragma: no cover  # dump card stats, then re-raise
            model.log.error(mat.get_stats())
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


def _load_mat8(mat: MAT8, data, material_id, nmaterials: int):
    # dtype([('MID', '<i8'), ('E1', '<f8'), ('E2', '<f8'), ('NU12', '<f8'),
    #        ('G12', '<f8'), ('G1Z', '<f8'), ('G2Z', '<f8'), ('RHO', '<f8'),
    #        ('A1', '<f8'), ('A2', '<f8'), ('TREF', '<f8'), ('XT', '<f8'),
    #        ('XC', '<f8'), ('YT', '<f8'), ('YC', '<f8'), ('S', '<f8'),
    #        ('GE', '<f8'), ('F12', '<f8'), ('STRN', '<f8'), ('DOMAIN_ID', '<i8')])

    E1 = data['E1']
    E2 = data['E2']
    nu12 = data['NU12']
    G12 = data['G12']
    G1z = data['G1Z']
    G2z = data['G2Z']
    rho = data['RHO']
    alpha = np.column_stack([data['A1'], data['A2'], ])
    alpha2 = np.hstack([
        data['A1'].reshape(nmaterials, 1),
        data['A2'].reshape(nmaterials, 1),
    ])
    assert np.allclose(alpha, alpha2)
    tref = data['TREF']
    Xt = data['XT']
    Xc = data['XC']
    Yt = data['YT']
    Yc = data['YC']
    S = data['S']
    ge = data['GE']
    f12 = data['F12']
    strn = data['STRN']
    mat._save(material_id, E1, E2, G12, G1z, G2z, nu12,
              rho, alpha, tref, ge, Xt, Xc, Yt, Yc, S, f12, strn)
