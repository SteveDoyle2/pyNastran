from typing import Any
import numpy as np
from cpylog import SimpleLogger
from pyNastran.bdfv.cards.base_card import searchsorted_filter

def get_density_from_property(property_id: np.ndarray,
                              allowed_properties: list[Any]) -> np.ndarray:
    assert len(allowed_properties) > 0, allowed_properties
    nproperties = len(property_id)
    rho = np.full(nproperties, np.nan, dtype='float64')
    for prop in allowed_properties:
        i_lookup, i_all = searchsorted_filter(prop.property_id, property_id, msg='')
        if len(i_lookup) == 0:
            continue

        # we're at least using some properties
        rhoi = prop.rho()
        rho[i_lookup] = rhoi[i_all]
    return rho

def get_density_from_material(material_id: np.ndarray,
                              allowed_materials: list[Any],
                              debug: bool=False) -> np.ndarray:
    assert len(allowed_materials) > 0, allowed_materials
    nmaterials = len(material_id)
    if nmaterials == 0:
        raise RuntimeError(f'material_id={material_id}')

    material_id_check = np.zeros(nmaterials, dtype='int32')
    rho = np.full(nmaterials, np.nan, dtype='float64')
    if debug:  # pragma: no cover
        print(f'material_id = {material_id}')
    for mat in allowed_materials:
        mat_material_ids = mat.material_id
        if debug:  # pragma: no cover
            print('mat.material_id = ', mat.material_id)
            print('mat.rho = ', mat.rho)
            #print('i_lookup = ', i_lookup)

        i_lookup, i_all = searchsorted_filter(mat_material_ids, material_id)
        if len(i_all) == 0:
            continue
        if debug:  # pragma: no cover
            print('i_lookup = ', i_lookup)
            print('i_all = ', i_all)

        material_id_check[i_lookup] = mat_material_ids[i_all]
        if debug:  # pragma: no cover
            print('material_id_check = ', material_id_check)
            print('mat_material_ids = ', mat_material_ids)

        # MAT10C: complex density -> use the real part
        rhoi = mat.real_density() if mat.type == 'MAT10C' else mat.rho
        rho[i_lookup] = rhoi[i_all]
        #if debug:  # pragma: no cover
            #print('material_id_check = ', material_id_check)
            #print('mat_material_ids = ', mat_material_ids)
            #x = 1
            #  Exception: AssertionError: mass/area=[0.26646691]
            #  PCOMP          2
            #      1.4330029      0.     YES       11.205997     45.     YES
            #      11.999867    -45.     YES       11.463921     90.     YES
            #      2      1.      0.     YES       2      1.      0.     YES
            #      1      1.     90.     YES       1      1.    -45.     YES
            #      1      1.     45.     YES       1      1.      0.     YES
            #
            #  mids=[1 1 1 1 2 2 1 1 1 1]
    return rho

def get_mass_from_property(property_id: np.ndarray,
                           allowed_properties: list[Any]) -> np.ndarray:
    assert len(allowed_properties) > 0, allowed_properties
    nproperties = len(property_id)

    mass = np.full(nproperties, np.nan, dtype='float64')
    for prop in allowed_properties:
        i_lookup, i_all = searchsorted_filter(prop.property_id, property_id)
        if len(i_all) == 0:
            continue

        # PBUSH can't have nan mass if it's defined
        prop_mass_og = prop.mass()
        prop_mass = prop_mass_og.copy()
        inan = np.where(np.isnan(prop_mass))
        prop_mass[inan] = 0.0

        # we're at least using some properties
        mass[i_lookup] = prop_mass[i_all]
    return mass

def get_material_id_from_property(property_id: np.ndarray,
                                  allowed_properties: list[Any],
                                  material_filter: np.ndarray) -> np.ndarray:
    assert len(allowed_properties) > 0, allowed_properties
    nproperties = len(property_id)
    mids_list = []
    for prop in allowed_properties:
        i_lookup, i_all = searchsorted_filter(prop.property_id, property_id)
        if len(i_all) == 0:
            continue

        if hasattr(prop, 'material_id'):
            is_in = np.isin(prop.material_id, material_filter)
            if len(prop.property_id) == len(prop.material_id):
                if np.any(is_in):
                    mids_list.append(prop.material_id)
            #else:
                # PCOMP
                #is_in =
                #mids_list.append(prop.material_id)
        elif hasattr(prop, 'material_ids'):
            if len(prop.property_id) == len(prop.material_ids):
                is_ins = np.isin(prop.material_ids, material_filter)
                is_in = np.any(is_ins, axis=1)
                mids_list.append(is_in)
            #else:
                #???
        else:
            print('get_material_id_from_property', prop.type)
            #pass
    if len(mids_list):
        mids = np.hstack(mids_list)
    else:
        mids = np.ones(nproperties, dtype='bool')
    return mids

def basic_mass_material_id(property_id: np.ndarray,
                           allowed_properties: list[Any], msg: str='') -> np.ndarray:
    """Intended for elements that can only have a single material id"""
    assert len(allowed_properties) > 0, allowed_properties
    material_id = np.full(len(property_id), np.nan, dtype='float64')
    for prop in allowed_properties:
        i_lookup, i_all = searchsorted_filter(prop.property_id, property_id, msg=msg)
        if len(i_lookup) == 0:
            continue
        material_id[i_lookup] = prop.material_id[i_all]
    return material_id

def expanded_mass_material_id(element_id: np.ndarray,
                              property_id: np.ndarray,
                              allowed_properties: list[Any],
                              msg: str='') -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Intended for elements that can have multiple material ids (e.g., PCOMP)"""
    assert len(allowed_properties) > 0, allowed_properties
    element_ids_list = []
    property_ids_list = []
    material_ids_list = []

    for prop in allowed_properties:
        i_lookup, i_all = searchsorted_filter(prop.property_id, property_id, msg=msg)
        if len(i_lookup) == 0:
            continue
        nproperties = len(prop.property_id)

        element_idi = element_id[i_lookup]
        property_idi1 = property_id[i_lookup]
        property_idi, mass_midi = prop.expanded_mass_material_id()
        if len(mass_midi) == nproperties:
            # [eid, pid, mid]
            #material_id[i_lookup]
            property_idi2 = property_idi[i_all]
            assert np.array_equal(property_idi1, property_idi2)

            # one row per element (not one per property)
            property_idi = property_idi2
            material_idi = mass_midi[i_all]
        else:
            element_idi, property_idi, mass_midi = prop.expanded_mass_material_id_lookup(
                element_idi, property_idi1,
            )
            material_idi = mass_midi

        element_ids_list.append(element_idi)
        property_ids_list.append(property_idi)
        material_ids_list.append(material_idi)
        #x = 1

    element_id = np.hstack(element_ids_list)
    property_id = np.hstack(property_ids_list)
    material_id = np.hstack(material_ids_list)
    return element_id, property_id, material_id


def check_partial_midside_nodes(element_type: str,
                                element_id: np.ndarray,
                                nodes: np.ndarray,
                                nnode_base: int,
                                log: SimpleLogger,
                                is_version_dependent: bool=False) -> None:
    """Warns on partial midside nodes (not recommended; version-dependent for shells)."""
    if len(element_id) == 0:
        return
    nnode = nodes.shape[1]
    midside_nodes = nodes[:, nnode_base:]
    nmid = midside_nodes.shape[1]
    if nmid == 0:
        return
    nzero = np.count_nonzero(midside_nodes == 0, axis=1)
    is_partial = (nzero > 0) & (nzero < nmid)
    if np.any(is_partial):
        bad_eids = element_id[is_partial]
        bad_nnodes = nnode - nzero[is_partial]
        if is_version_dependent:
            msg = (
                f'Partial midside nodes on {element_type} are Nastran version-dependent '
                f'(some versions support them, others do not; not recommended, '
                f'use {nnode_base} or {nnode} nodes); '
                f'eids={bad_eids[:10].tolist()}, nnodes={bad_nnodes[:10].tolist()}'
            )
        else:
            msg = (
                f'Partial midside nodes on {element_type} are not recommended '
                f'(use {nnode_base} or {nnode} nodes); '
                f'eids={bad_eids[:10].tolist()}, nnodes={bad_nnodes[:10].tolist()}'
            )
        log.warning(msg)
