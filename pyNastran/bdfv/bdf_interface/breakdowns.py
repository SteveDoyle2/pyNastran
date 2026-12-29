from __future__ import annotations
from collections import defaultdict
from typing import Any, TYPE_CHECKING
import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF

NO_LENGTH = {
    'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
    'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CDAMP5',
    'CVISC', 'CGAP', 'CBUSH',
    'CQUAD4', 'CQUAD8', 'CQUADR', 'CQUAD', 'CSHEAR',
    'CTRIA3', 'CTRIA6', 'CTRIAR',
    'CHEXA', 'CPENTA', 'CPYRAM', 'CTETRA',
    'CPENTCZ', 'CHEXCZ', 'CIFPENT', 'CIFHEX',
    'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4', 'CONM1', 'CONM2',
    'CQUADX4', 'CQUADX8', 'CQUADX', 'CTRIAX', 'CTRIAX6',
    'CPLSTS3', 'CPLSTS4', 'CPLSTS6', 'CPLSTS8',
    'CPLSTN3', 'CPLSTN4', 'CPLSTN6', 'CPLSTN8',
    'GENEL', 'CAABSF', 'CHACAB', 'CHACBR',
    'CTRAX3', 'CTRAX4', 'CTRAX6',
}
NO_AREA = {
    'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
    'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CDAMP5',
    'CVISC', 'CGAP', 'CBUSH', 'CBUSH1D',
    'CHEXA', 'CPENTA', 'CPYRAM', 'CTETRA',
    'CPENTCZ', 'CHEXCZ', 'CIFPENT', 'CIFHEX',
    'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4', 'CONM1', 'CONM2',
    'CFAST',
    'GENEL',
    'CHACAB', 'CHACBR',
}
NO_VOLUME = {
    'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
    'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CDAMP5',
    'CVISC', 'CGAP', 'CBUSH', 'CBUSH1D',
    'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4', 'CONM1', 'CONM2',
    #'CQUADX4', 'CQUADX8', 'CQUADX', 'CTRIAX', 'CTRIAX6', # not really
    'CFAST',
    'GENEL', 'CAABSF',
}
NO_MASS = {
    'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
    'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CDAMP5',
    'CVISC', 'CGAP', 'CBUSH', 'CBUSH1D',
    #'CQUADX4', 'CQUADX8', 'CQUADX', 'CTRIAX', 'CTRIAX6', # not really
    'CFAST',
    'GENEL', 'CAABSF',
}

def get_mass_breakdown(model: BDF, stop_if_no_mass: bool=True) -> tuple[dict[int, float],
                                                                        dict[str, float]]:
    """
    Returns
    -------
    pids_to_mass : dict {int : float, ...}
        Map from property id to mass.
    mass_type_to_mass : dict {str : float, ...}
        Map from mass id to mass for mass elements.

    """
    pid_to_mass = defaultdict(float)
    mass_type_to_mass = {}
    element_cards = [element for element in model.element_cards
                     if element.n > 0]
    #mass_by_material_type = {}
    for card in element_cards:
        if card.n == 0 or card.type in NO_MASS:
            continue
        mass = card.mass()
        if card.type in {'CONROD', 'CTRIAX6'}:
            pid = -1 # np.full(card.element_id.shape, -1, dtype='int32')
            pid_to_mass[pid] += mass.sum()
            continue
        elif card.type in {'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4', 'CONM1', 'CONM2'}:
            mass_type_to_mass[card.type] = mass.sum()
            continue
        pid = card.property_id
        for pidi, massi in zip(pid, mass):
            pid_to_mass[pidi] += massi
    pid_to_mass = dict(pid_to_mass)
    if stop_if_no_mass and len(pid_to_mass) == 0 and len(pid_to_mass) == 0 and len(mass_type_to_mass) == 0:
        elements_str = ', '.join([str(element.type) for element in element_cards
                                if element.n > 0 ])
        raise RuntimeError(f'No elements with mass found\nelements = [{elements_str}]')

    #if detailed:
        #return pids_to_mass, pids_to_mass_nonstructural, mass_type_to_mass
    #return pids_to_mass, mass_type_to_mass
    return pid_to_mass, mass_type_to_mass

def get_length_breakdown(model: BDF, property_ids=None, stop_if_no_length: bool=True):
    """
    Gets a breakdown of the length by property region.

    Returns
    -------
    pids_to_length : dict[int pid] : float length
        the pid to length dictionary

    TODO: What about CONRODs?

    """
    pids_to_length = defaultdict(float)
    for element in model.element_cards:
        if element.n == 0 or element.type in NO_LENGTH:
            continue
        length = element.length()
        property_id = element.property_id
        for pid, lengthi in zip(property_id, length):
            pids_to_length[pid] += lengthi
    if stop_if_no_length and len(pids_to_length) == 0:
        raise RuntimeError('No elements with length found')
    return dict(pids_to_length)

def get_area_breakdown(model: BDF,
                       property_ids=None,
                       stop_if_no_area: bool=True,
                       sum_bar_area: bool=True) -> dict[int, float]:
    """
    Gets a breakdown of the area by property region.

    Parameters
    ----------
    model: BDF
        a BDF object
    property_ids : list[int] / int
        list of property ID
    stop_if_no_area : bool; default=True
        prevents crashing if there are no elements
    sum_bar_area : bool; default=True
        sum the areas for CBAR/CBEAM/CROD/CONROD/CTUBE elements
        True : get the area of the model by property id (e.g., A=A_pid*Nelements)
        False : only get the cross sectional properties (e.g., A=A_pid)

    Returns
    -------
    pids_to_area : dict[int pid] : float area
        the pid to area dictionary

    TODO: What about CONRODs?
        #'PBRSECT', 'PBCOMP', 'PBMSECT', 'PBEAM3', 'PBEND', 'PCOMPS',

    """
    pids_to_area = defaultdict(float)
    for element in model.element_cards:
        if element.n == 0 or element.type in NO_AREA:
            continue
        area = element.area()
        property_id = element.property_id
        for pid, areai in zip(property_id, area):
            pids_to_area[pid] += areai
    if stop_if_no_area and len(pids_to_area) == 0:
        raise RuntimeError('No elements with area found')
    return dict(pids_to_area)

    #skip_props = {
        #'PSOLID', 'PLPLANE', 'PPLANE', 'PELAS',
        #'PDAMP', 'PBUSH', 'PBUSH1D', 'PBUSH2D',
        #'PELAST', 'PDAMPT', 'PBUSHT', 'PDAMP5',
        #'PFAST', 'PGAP', 'PRAC2D', 'PRAC3D', 'PCONEAX', 'PLSOLID',
        #'PCOMPS', 'PCOMPLS', 'PVISC', 'PBCOMP', 'PBEND',

        ## lines - should be included
        #'PBEND', # 'PBEAM3',

        ## acoustic
        #'PACABS', 'PAABSF', 'PACBAR',
    #}
    #bar_properties = {
        #'PBAR', 'PBARL', 'PBEAM', 'PBEAML', 'PROD', 'PTUBE', 'PBEAM3'}

    #pid_eids = model.get_element_ids_dict_with_pids(
        #property_ids, stop_if_no_eids=stop_if_no_area,
        #msg=' which is required by get_area_breakdown')
    #pids_to_area = {}
    #for pid, eids in pid_eids.items():
        #prop = model.properties[pid]
        #areas = []
        #if prop.type in {'PSHELL', 'PCOMP', 'PSHEAR', 'PCOMPG', }:
            #for eid in eids:
                #elem = model.elements[eid]
                #if elem.type in {'CQUADX'}:
                    #continue
                #try:
                    #areas.append(elem.Area())
                #except AttributeError:  # pragma: no cover
                    #print(prop)
                    #print(elem)
                    #raise
        #elif prop.type in bar_properties:
            #for eid in eids:
                #elem = model.elements[eids[0]]
                #area = elem.Area()
                #if sum_bar_area:
                    #neids = len(eids)
                    #areas = [area * neids]
                #else:
                    #areas = [area]
        #elif prop.type in skip_props:
            #pass
        #elif prop.type in {'PBRSECT', 'PBMSECT'}:
            #model.log.warning('skipping:\n%s' % prop)
            #continue
        #else:  # pragma: no cover
            #raise NotImplementedError(prop)
        #if areas:
            #pids_to_area[pid] = sum(areas)

    #has_area = len(pids_to_area)
    #if not has_area:
        #msg = 'No elements with area were found'
        #model.log.warning(msg)
        #if stop_if_no_area:
            #raise RuntimeError(msg)
    #return pids_to_area

def get_volume_breakdown(model: BDF,
                         property_ids=None,
                         stop_if_no_volume=True,
                         ) -> dict[int, float]:
    #pid_eids = model.get_element_ids_dict_with_pids(
        #property_ids, stop_if_no_eids=stop_if_no_volume,
        #msg=' which is required by get_volume_breakdown')

    #no_volume = {
        #'PLPLANE', 'PPLANE', 'PELAS',
        #'PDAMP', 'PBUSH', 'PBUSH1D', 'PBUSH2D',
        #'PELAST', 'PDAMPT', 'PBUSHT', 'PDAMP5',
        #'PFAST', 'PGAP', 'PRAC2D', 'PRAC3D', 'PCONEAX',
        #'PVISC', 'PBCOMP', 'PBEND',

        ## lines - should be included
        #'PBEND', 'PBEAM3',


        ## acoustic
        #'PACABS', 'PAABSF', 'PACBAR',
    #}
    bar_properties = {
        'PBAR', 'PBARL', 'PBEAM', 'PBEAML', 'PROD', 'PTUBE', # 'PBEAM3'
    }

    pids_to_volume = defaultdict(float)
    #skipped_eid_pid = set()
    for element in model.element_cards:
        if element.n == 0 or element.type in NO_VOLUME:
            continue
        volume = element.volume()
        property_id = element.property_id
        for pid, volumei in zip(property_id, volume):
            pids_to_volume[pid] += volumei
    if stop_if_no_volume and len(pids_to_volume) == 0:
        raise RuntimeError('No elements with volume found')
    return dict(pids_to_volume)


_MASS_CARD_TYPES = {'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4', 'CONM1', 'CONM2'}
_NO_QUANTITY_BY_NAME = {
    'mass': NO_MASS,
    'area': NO_AREA,
    'volume': NO_VOLUME,
    'length': NO_LENGTH,
}


def _pid_to_first_mid(model: BDF) -> dict[int, int]:
    """Maps each property_id in a vectorized BDF to its first material_id (0 if none)."""
    pid_to_mid: dict[int, int] = {}
    for prop in model.property_cards:
        if prop.n == 0 or not hasattr(prop, 'property_id'):
            continue
        pids = prop.property_id
        mids = getattr(prop, 'material_id', None)
        if mids is None:
            continue
        mids = np.asarray(mids)
        if mids.ndim == 2 and len(mids) == len(pids):
            # e.g. PSHELL (n, 4): take first positive MID per row
            for pid, row in zip(pids.tolist(), mids):
                pos = row[row > 0]
                pid_to_mid[int(pid)] = int(pos[0]) if len(pos) else 0
        elif mids.ndim == 1 and len(mids) == len(pids):
            for pid, mid in zip(pids.tolist(), mids.tolist()):
                pid_to_mid[int(pid)] = int(mid) if mid > 0 else 0
        elif mids.ndim == 1 and hasattr(prop, 'ilayer'):
            # e.g. PCOMP / PCOMPG / PCOMPS: ilayer is (n, 2) start/end indices
            ilayer = prop.ilayer
            for pid, (i0, i1) in zip(pids.tolist(), ilayer.tolist()):
                row = mids[i0:i1]
                pos = row[row > 0]
                pid_to_mid[int(pid)] = int(pos[0]) if len(pos) else 0
    return pid_to_mid


def get_quantity_breakdown(
    model: BDF,
    quantity: str = 'mass',
    group_by: str = 'property',
    apply_wtmass: bool = True,
) -> dict[str, Any]:
    """
    Vectorized mass, area, volume, or length breakdown with centroids/CGs
    grouped by property, material, or element_type.

    Parameters
    ----------
    model : BDF
        a vectorized BDF model (already read / setup)
    quantity : str; default='mass'
        'mass', 'area', 'volume', or 'length'
    group_by : str; default='property'
        'property', 'material' (first MID of the property), or 'element_type'
    apply_wtmass : bool; default=True
        multiply mass by PARAM,WTMASS when quantity='mass'

    Returns
    -------
    result : dict
        - ``quantity`` : str
        - ``group_by`` : str
        - ``wtmass`` : float (1.0 when quantity != 'mass' or apply_wtmass=False)
        - ``total`` : float
        - ``centroid`` : (3,) float ndarray (NaN if total == 0)
        - ``nskipped_elements`` : int
        - ``groups`` : dict[str, dict] mapping label ->
          ``{'value': float, 'moment': (3,) ndarray, 'centroid': (3,) ndarray, 'count': int}``
    """
    if group_by not in ('property', 'material', 'element_type'):
        raise ValueError("group_by must be 'property', 'material', or 'element_type'")
    if quantity not in _NO_QUANTITY_BY_NAME:
        raise ValueError("quantity must be 'mass', 'area', 'volume', or 'length'")

    skip_types = _NO_QUANTITY_BY_NAME[quantity]
    wtmass = float(model.wtmass) if (quantity == 'mass' and apply_wtmass) else 1.0
    pid_to_mid = _pid_to_first_mid(model) if group_by == 'material' else {}

    groups: dict[str, dict[str, Any]] = {}
    nskipped = 0

    for card in model.element_cards:
        if card.n == 0:
            continue
        is_mass_card = card.type in _MASS_CARD_TYPES
        if is_mass_card and quantity != 'mass':
            continue
        if card.type in skip_types:
            nskipped += int(card.n)
            continue

        getter = getattr(card, quantity, None)
        centroid_fn = getattr(card, 'center_of_mass', None) if quantity == 'mass' else None
        if centroid_fn is None:
            centroid_fn = getattr(card, 'centroid', None)
        if getter is None or centroid_fn is None:
            nskipped += int(card.n)
            continue
        try:
            values = np.asarray(getter(), dtype='float64') * wtmass
            centroids = np.asarray(centroid_fn(), dtype='float64')
        except (AttributeError, NotImplementedError, TypeError, ValueError, KeyError, RuntimeError):
            nskipped += int(card.n)
            continue

        if values.shape != (card.n,) or centroids.shape != (card.n, 3):
            nskipped += int(card.n)
            continue

        keep = np.isfinite(values) & (values != 0.0) & np.all(np.isfinite(centroids), axis=1)
        if not np.any(keep):
            continue
        values = values[keep]
        centroids = centroids[keep]
        moments = values[:, np.newaxis] * centroids

        if is_mass_card or group_by == 'element_type':
            label = card.type
            grp = groups.setdefault(label, {'value': 0.0, 'moment': np.zeros(3), 'count': 0})
            grp['value'] += float(values.sum())
            grp['moment'] += moments.sum(axis=0)
            grp['count'] += int(len(values))
            continue

        if group_by == 'property':
            if hasattr(card, 'property_id'):
                pids = np.asarray(card.property_id, dtype='int64')[keep]
            else:
                pids = np.zeros(len(values), dtype='int64')
            upids, inv, counts = np.unique(pids, return_inverse=True, return_counts=True)
            val_sums = np.bincount(inv, weights=values)
            mom_sums = np.column_stack([
                np.bincount(inv, weights=moments[:, j]) for j in range(3)
            ])
            for pid, vsum, msum, cnt in zip(upids.tolist(), val_sums, mom_sums, counts.tolist()):
                label = f'PID {pid}'
                grp = groups.setdefault(label, {'value': 0.0, 'moment': np.zeros(3), 'count': 0})
                grp['value'] += float(vsum)
                grp['moment'] += msum
                grp['count'] += int(cnt)
        else:  # group_by == 'material'
            if hasattr(card, 'material_id') and not hasattr(card, 'property_id'):
                mids = np.asarray(card.material_id, dtype='int64')[keep]
            elif hasattr(card, 'property_id'):
                pids = np.asarray(card.property_id, dtype='int64')[keep]
                mids = np.array([pid_to_mid.get(int(p), 0) for p in pids], dtype='int64')
            else:
                mids = np.zeros(len(values), dtype='int64')
            umids, inv, counts = np.unique(mids, return_inverse=True, return_counts=True)
            val_sums = np.bincount(inv, weights=values)
            mom_sums = np.column_stack([
                np.bincount(inv, weights=moments[:, j]) for j in range(3)
            ])
            for mid, vsum, msum, cnt in zip(umids.tolist(), val_sums, mom_sums, counts.tolist()):
                label = f'MID {mid}'
                grp = groups.setdefault(label, {'value': 0.0, 'moment': np.zeros(3), 'count': 0})
                grp['value'] += float(vsum)
                grp['moment'] += msum
                grp['count'] += int(cnt)

    total = float(sum(g['value'] for g in groups.values()))
    total_moment = sum((g['moment'] for g in groups.values()), np.zeros(3, dtype='float64'))
    total_centroid = total_moment / total if total else np.full(3, np.nan)
    for grp in groups.values():
        grp['centroid'] = grp['moment'] / grp['value'] if grp['value'] else np.full(3, np.nan)

    return {
        'quantity': quantity,
        'group_by': group_by,
        'wtmass': wtmass,
        'total': total,
        'centroid': total_centroid,
        'nskipped_elements': nskipped,
        'groups': groups,
    }

    #for pid, eids in pid_eids.items():
        #prop = model.properties[pid]
        #volumes = []
        #if prop.type == 'PSHELL':
            ## TODO: doesn't support PSHELL differential thicknesses
            #thickness = prop.t
            #areas = []
            #for eid in eids:
                #elem = model.elements[eid]
                #if elem.type in ['CQUADX']:
                    #continue
                #areas.append(elem.Area())
            #volumesi = [area * thickness for area in areas]
            #volumes.extend(volumesi)
        #elif prop.type in ['PCOMP', 'PCOMPG',]:
            #areas = []
            #for eid in eids:
                #elem = model.elements[eid]
                #areas.append(elem.Area())
            #thickness = prop.Thickness()
            #volumesi = [area * thickness for area in areas]
            #volumes.extend(volumesi)
        #elif prop.type in bar_properties:
            ## TODO: Do I need to consider the offset on length effects for a CBEAM?
            #lengths = []
            #for eid in eids:
                #elem = model.elements[eid]
                #length = elem.Length()
                #lengths.append(length)
            #area = prop.Area()
            #volumesi = [area * length for length in lengths]
            #volumes.extend(volumesi)
        #elif prop.type in ['PBEAM3']:
            #for eid in eids:
                #elem = model.elements[eid]
                #volumei = elem.Volume()
                #volumes.append(volumei)
        #elif prop.type in ['PSOLID', 'PCOMPS', 'PCOMPLS', 'PLSOLID']:
            #for eid in eids:
                #elem = model.elements[eid]
                #if elem.type in ['CTETRA', 'CPENTA', 'CHEXA']:
                    #volumes.append(elem.Volume())
                #else:
                    #key = (elem.type, prop.type)
                    #if key not in skipped_eid_pid:
                        #skipped_eid_pid.add(key)
                        #model.log.debug('skipping volume %s' % str(key))
        #elif prop.type == 'PSHEAR':
            #thickness = prop.t
            #areas = []
            #for eid in eids:
                #elem = model.elements[eid]
                #areas.append(elem.Area())
            #volumesi = [area * thickness for area in areas]
            #volumes.extend(volumesi)
        #elif prop.type in no_volume:
            #pass
        #elif prop.type in ['PBRSECT', 'PBMSECT']:
            #model.log.warning('skipping:\n%s' % prop)
            #continue
        #else:  # pragma: no cover
            #raise NotImplementedError(prop)
        #if volumes:
            #pids_to_volume[pid] = sum(volumes)

    #has_volume = len(pids_to_volume)
    #if not has_volume:
        #msg = 'No elements with volume were found'
        #model.log.warning(msg)
        #if stop_if_no_volume:
            #raise RuntimeError(msg)
    #return pids_to_volume
