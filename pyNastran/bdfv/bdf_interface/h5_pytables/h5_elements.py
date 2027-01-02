from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np

from .utils import get_group_name, get_attributes
if TYPE_CHECKING:  # pragma: no cover
    #from pyNastran.bdfv.cards.aero.aero import CAERO1
    from pyNastran.bdfv.cards.elements.mass import CONM2
    from pyNastran.bdfv.cards.elements.rod import CONROD, CROD, CTUBE
    from pyNastran.bdfv.cards.elements.spring import CELAS1, CELAS2, CELAS3, CELAS4
    from pyNastran.bdfv.cards.elements.damper import CDAMP1, CDAMP2, CDAMP3, CDAMP4, CDAMP5, CGAP, CVISC
    from pyNastran.bdfv.cards.elements.shear import CSHEAR
    from pyNastran.bdfv.cards.elements.bar import CBAR
    from pyNastran.bdfv.cards.elements.beam import CBEAM
    from pyNastran.bdfv.cards.elements.shell import (
        CQUAD4, CQUAD8, CQUADR, CQUAD,
        CTRIA3, CTRIA6, CTRIAR)
    from pyNastran.bdfv.cards.elements.plot import PLOTEL, PLOTEL3, PLOTEL4, PLOTEL6, PLOTEL8
    from pyNastran.bdfv.bdf import BDF
    from tables import Group, Table


def load_h5_table(model: BDF, input_group: Group):
    name = '???'
    log = model.log
    for h5_element in input_group._f_iter_nodes():
        if h5_element._c_classid == 'GROUP':
            table_name = get_group_name(h5_element)
            
            #assert len(h5_element) == 2, h5_element
            #print(table_name, h5_element)
            if table_name == 'TABLED1':
                # [(  42, 0, 0,  0, 4, 1)
                #  (8003, 0, 0,  4, 9, 1)
                #  (8004, 0, 0, 13, 9, 1)]
                #print(identity)
                # /NASTRAN/INPUT//TABLE/TABLED1/IDENTITY
                # /NASTRAN/INPUT//TABLE/TABLED1/XY
                #asdf
                pass
            if table_name in {'TABLED1', 'TABLED2', 'TABLED3'}:
                xy = h5_element['XY'].read()
                identity = h5_element['IDENTITY'].read()
            elif table_name in {'TABLED4', 'TABLEM4'}:
                coef = h5_element['COEF'].read()
                identity = h5_element['IDENTITY'].read()
            elif table_name in {'TABLEM1', 'TABLEM2', 'TABLEM3'}:
                xy = h5_element['XY'].read()
                identity = h5_element['IDENTITY'].read()
                #for h5_elementi in h5_element._f_iter_nodes():
                #    print(h5_elementi)
                #pass
            else:
                log.warning(f'skipping {table_name} in _load_h5_table header')
            continue
        table_name = h5_element.name
        data = h5_table.read()

        skip_elements = {
            #'CAERO2', 'CAERO3', 'CAERO4', 'CAERO5',
        }
        if element_name in skip_elements:
            if hasattr(model, element_name.lower()):
                raise NotImplementedError(element_name)
            log.warning(f'skipping {element_name} in _load_h5_element')
            continue
        else:
            log.warning(f'skipping {table_name} in _load_h5_table')
            continue
        data['DOMAIN_ID']
        #elem.domain_id = data['DOMAIN_ID']
        #elem.n = nelements
        #elem.write()
    return

def load_h5_element(model: BDF, input_group: Group):
    name = '???'
    log = model.log
    for h5_element in input_group._f_iter_nodes():
        if h5_element._c_classid == 'GROUP':
            class_name = get_group_name(h5_element)
            if class_name == 'RBE2':
                _load_h5_rbe2(model, h5_element)
            else:
                log.warning(f'skipping {class_name} in _load_h5_element')
            continue

        element_name = h5_element.name
        #print(f'checking {element_name}')
        data = h5_element.read()
        element_id = data['EID']
        nelements = len(element_id)

        #attributes = get_attributes(data)
        #assert len(attributes) == 1, attributes
        #version = attributes['version'][0]  # 20200

        skip_elements = {
            'CAERO2', 'CAERO3', 'CAERO4', 'CAERO5',
        }
        if element_name in skip_elements:
            if hasattr(model, element_name.lower()):
                raise NotImplementedError(element_name)
            log.warning(f'skipping {element_name} in _load_h5_element')
            continue

        elif element_name in {'CQUAD4', 'CQUAD8', 'CQUADR',
                              'CTRIA3', 'CTRIA6', 'CTRIAR'}:
            #model.log.info(f'loading {element_name}')
            #print(f'loading {element_name}')
            # CQUAD4 -> self.cquad4
            elem = getattr(model, element_name.lower())
            _load_h5_shell(elem, element_id, data)
        elif element_name == 'CQUAD':
            elem = model.cquad
            _load_h5_cquad(elem, element_id, data)
        elif element_name == 'CONM2':
            elem = _load_h5_conm2(model, data, element_id)
            #elem._save()
        elif element_name == 'CONROD':
            elem = model.conrod
            _load_h5_conrod(elem, data, element_id)
        elif element_name == 'CROD':
            elem = model.crod
            _load_h5_crod_ctube_cshear(elem, data, element_id)
        elif element_name == 'CTUBE':
            elem = model.ctube
            _load_h5_crod_ctube_cshear(elem, data, element_id)
        elif element_name == 'CSHEAR':
            elem = model.cshear
            _load_h5_crod_ctube_cshear(elem, data, element_id)
        elif element_name == 'CBAR':
            elem = model.cbar
            _load_h5_cbar(elem, data, element_id)
        elif element_name == 'CBEAM':
            elem = model.cbeam
            _load_h5_cbeam(elem, data, element_id)
        elif element_name == 'PLOTEL':
            elem = model.plotel
            _load_h5_plotel(elem, data, element_id)

        elif element_name in {'CHEXA', 'CPENTA', 'CTETRA'}:
            elem = getattr(model, element_name.lower())
            property_id = data['PID']
            nodes = data['G']
            elem._save(element_id, property_id, nodes)
            #elem.write()
        elif element_name in 'CELAS1':
            elem = model.celas1
            _read_celas1_cdamp1(name, data, elem)
        elif element_name == 'CELAS2':
            elem = model.celas2
            _read_celas2(name, data, elem)
        elif element_name == 'CELAS3':
            elem = model.celas3
            _read_celas3_cdamp3(name, data, elem)
        elif element_name == 'CELAS4':
            elem = model.celas4
            _read_celas4(name, data, elem)
        elif element_name == 'CDAMP1':
            elem = model.cdamp1
            _read_celas1_cdamp1(name, data, elem)
        elif element_name == 'CDAMP2':
            elem = model.cdamp2
            _read_cdamp2(name, data, elem)
        elif element_name == 'CDAMP3':
            elem = model.cdamp3
            _read_celas3_cdamp3(name, data, elem)
        elif element_name == 'CDAMP4':
            elem = model.cdamp4
            _read_cdamp4(name, data, elem)
        elif element_name == 'CHBDYE':
            elem = model.chbdye
            _read_chbdye(name, data, elem)
        elif element_name == 'CVISC':
            elem = model.cvisc
            _read_cvisc(name, data, elem)
        elif element_name == 'CAERO1':
            _load_h5_caero1(model, data)
            continue
        elif element_name == 'RBAR':
            _load_h5_rbar(model, data)
            continue
        else:
            log.warning(f'skipping {element_name} in _load_h5_element')
            #print(f'skipping {element_name} in _load_h5_element')
            continue
        elem.domain_id = data['DOMAIN_ID']
        elem.n = nelements
        try:
            elem.write()
        except RuntimeError:
            log.error(elem.get_stats())
            raise
    return
    #for (element_name, h5_element) in input_group._v_children.items():
        #if element_name in {'RBE2', 'RBE3'}:
            #print(f'skipping {element_name}')
            #model.log.warning(f'skipping {element_name}')
            #continue

        #data = h5_element.read()

        #data.dtype
        #x = 1
    #y = 1

def _load_h5_conm2(model: BDF, data, element_id) -> CONM2:
    assert len(data.dtype) == 11, (data.dtype, len(data.dtype))
    elem = model.conm2
    # dtype([('EID', '<i8'), ('G', '<i8'), ('CID', '<i8'), ('M', '<f8'),
    #        ('X1', '<f8'), ('X2', '<f8'), ('X3', '<f8'), ('I1', '<f8'), ('I2', '<f8', (2,)),
    #        ('I3', '<f8', (3,)), ('DOMAIN_ID', '<i8')])
    nelements = len(element_id)
    node_id = data['G']
    coord_id = data['CID']
    mass = data['M']
    xyz_offset = np.stack([data['X1'], data['X2'], data['X3']], axis=1)
    inertia = np.column_stack([
        data['I1'], data['I2'], data['I3']])
    inertia2 = np.hstack([
        data['I1'].reshape(nelements, 1),
        data['I2'].reshape(nelements, 2),
        data['I3'].reshape(nelements, 3),
    ])
    assert np.allclose(inertia, inertia2)
    elem._save(element_id, mass, coord_id, node_id, xyz_offset, inertia)
    return elem

def _load_h5_crod_ctube_cshear(elem: CROD | CTUBE | CSHEAR, data, element_id):
    """
    array([(14, 3, [20, 24], 1), (15, 3, [21, 25], 1)],
      dtype=[('EID', '<i8'), ('PID', '<i8'), ('G', '<i8', (2,)), ('DOMAIN_ID', '<i8')])

    array([(22, 8, [19, 20, 24, 23], 1)],
      dtype=[('EID', '<i8'), ('PID', '<i8'), ('G', '<i8', (4,)), ('DOMAIN_ID', '<i8')])
    """
    assert len(data.dtype) == 4, (data.dtype, len(data.dtype))
    #nelements = len(element_id)
    element_id = element_id
    property_id = data['PID']
    node_id = data['G']
    elem._save(element_id, property_id, node_id)
    return elem

def _load_h5_plotel(elem: PLOTEL, data, element_id):
    """
    array([(22, [19, 20, 24, 23], 1)],
      dtype=[('EID', '<i8'), ('G', '<i8', (4,)), ('DOMAIN_ID', '<i8')])
    """
    assert len(data.dtype) == 3, (data.dtype, len(data.dtype))
    #nelements = len(element_id)
    element_id = element_id
    node_id = data['G']
    elem._save(element_id, node_id)
    return elem

def _load_h5_conrod(elem: CONROD, data, element_id):
    """
    array([(26, 22, 30, 1, 1., 2., 0., 0., 1)],
      dtype=[('EID', '<i8'), ('G1', '<i8'), ('G2', '<i8'), ('MID', '<i8'),
      ('A', '<f8'), ('J', '<f8'), ('C', '<f8'), ('NSM', '<f8'), ('DOMAIN_ID', '<i8')])
    """
    assert len(data.dtype) == 9, (data.dtype, len(data.dtype))
    #nelements = len(element_id)
    element_id = element_id
    material_id = data['MID']
    A = data['A']
    J = data['J']
    c = data['C']
    nsm = data['NSM']
    node_id = np.column_stack([data['G1'], data['G2']])
    elem._save(element_id, material_id, node_id, A, J, c, nsm)
    return elem

def _load_h5_cbar(elem: CBAR, data, element_id):
    """
    array([(13, 1, 19, 23, 1, 0., 1., 0., 0, 0, 0, 0., 0., 0., 0., 0., 0., 1)],
      dtype=[('EID', '<i8'), ('PID', '<i8'), ('GA', '<i8'), ('GB', '<i8'),
      ('FLAG', '<i8'), ('X1', '<f8'), ('X2', '<f8'), ('X3', '<f8'),
      ('GO', '<i8'), ('PA', '<i8'), ('PB', '<i8'),
      ('W1A', '<f8'), ('W2A', '<f8'), ('W3A', '<f8'),
      ('W1B', '<f8'), ('W2B', '<f8'), ('W3B', '<f8'),
      ('DOMAIN_ID', '<i8')])
    """
    assert len(data.dtype) >= 18, (data.dtype, len(data.dtype))
    #nelements = len(element_id)
    element_id = element_id
    property_id = data['PID']
    nodes = np.column_stack([data['GA'], data['GB'], ])
    wa = np.column_stack([data['W1A'], data['W2A'], data['W3A'], ])
    wb = np.column_stack([data['W1B'], data['W2B'], data['W3B'], ])
    g0 = data['GO']
    x = np.column_stack([data['X1'], data['X2'], data['X3'], ])

    pa = data['PA']
    pb = data['PB']
    flag = data['FLAG']

    offt = np.full(len(element_id), '', dtype='|U3')
    for uflag in np.unique(flag):
        iflag = (uflag == flag)
        if np.all(flag == 1):
            offt[iflag] = 'GGG'
        else:  # pragma: no cover
            raise NotImplementedError(flag)

    #node_id = data['G']
    elem._save(element_id, property_id, nodes, g0, x,
               offt, pa, pb, wa, wb)
    from pyNastran.bdfv.bdf_interface.h5_pytables.utils import apply_optional_h5_columns
    apply_optional_h5_columns(elem, element_id, data)
    #elem.coord_id = data['CID']
    #elem._mass = data['M']
    #elem.xyz_offset = np.stack([data['X1'], data['X2'], data['X3']], axis=1)
    #elem.inertia = np.hstack([
        #data['I1'].reshape(nelements, 1),
        #data['I2'].reshape(nelements, 2),
        #data['I3'].reshape(nelements, 3),
    #])
    return elem

def _load_h5_cbeam(elem: CBEAM, data, element_id):
    """
    array([(12, 5, 18, 22, 0, 0, [0., 1., 0.], 0, 1, 0, 0, [0., 0., 0.], [0., 0., 0.], 1)],
    dtype=[('EID', '<i8'), ('PID', '<i8'), ('GA', '<i8'), ('GB', '<i8'),
    ('SA', '<i8'), ('SB', '<i8'), ('X', '<f8', (3,)), ('G0', '<i8'),
    ('F', '<i8'), ('PA', '<i8'), ('PB', '<i8'),
    ('WA', '<f8', (3,)), ('WB', '<f8', (3,)), ('DOMAIN_ID', '<i8')])
    """
    assert len(data.dtype) == 14, (data.dtype, len(data.dtype))
    #nelements = len(element_id)
    element_id = element_id
    property_id = data['PID']
    #node_id = data['G']

    nodes = np.column_stack([data['GA'], data['GB'], ])
    wa = data['WA']
    wb = data['WB']
    g0 = data['G0']
    x = data['X']

    pa = data['PA']
    pb = data['PB']
    sa = data['SA']
    sb = data['SB']
    flag = data['F']

    offt = np.full(len(element_id), '', dtype='|U3')
    for uflag in np.unique(flag):
        iflag = (uflag == flag)
        if uflag == 1:
            offt[iflag] = 'GGG'
        else:  # pragma: no cover
            raise NotImplementedError(uflag)

    bit = np.full(len(element_id), -1, dtype='int32')
    elem._save(element_id, property_id, nodes,
               offt, bit,
               g0, x,
               pa, pb, wa, wb, sa, sb)
    #elem.coord_id = data['CID']
    #elem._mass = data['M']
    #elem.xyz_offset = np.stack([data['X1'], data['X2'], data['X3']], axis=1)
    #elem.inertia = np.hstack([
        #data['I1'].reshape(nelements, 1),
        #data['I2'].reshape(nelements, 2),
        #data['I3'].reshape(nelements, 3),
    #])
    return elem

def _load_h5_cquad(elem: CQUAD, element_id, data):
    from pyNastran.bdfv.bdf_interface.h5_pytables.utils import apply_optional_h5_columns
    property_id = data['PID']
    nodes = data['G']
    theta = data['THETA']
    mcid = data['MCID']
    elem._save(element_id, property_id, nodes, theta, mcid)
    apply_optional_h5_columns(elem, element_id, data)
    elem.n = len(element_id)
    elem.domain_id = data['DOMAIN_ID']
    return elem

def _load_h5_shell(elem: CQUAD4, element_id, data):
    assert len(data.dtype) >= 9, (data.dtype, len(data.dtype))
    # dtype([('EID', '<i8'), ('PID', '<i8'), ('G', '<i8', (4,)), ('THETA', '<f8'),
    #        ('ZOFFS', '<f8'), ('TFLAG', '<i8'), ('T', '<f8', (4,)),
    #        ('MCID', '<i8'), ('DOMAIN_ID', '<i8')])
    property_id = data['PID']
    nodes = data['G']
    theta = data['THETA']
    element_id = data['EID']
    mcid = data['MCID']
    zoffset = data['ZOFFS']
    tflag = data['TFLAG']
    T = data['T']
    elem._save(element_id, property_id, nodes,
               zoffset=zoffset, theta=theta, mcid=mcid, tflag=tflag, T=T)
    from pyNastran.bdfv.bdf_interface.h5_pytables.utils import apply_optional_h5_columns
    apply_optional_h5_columns(elem, element_id, data)


def _read_celas1_cdamp1(name: str, group: Table,
                        elem: CELAS1 | CDAMP1) -> None:
    """
    ('EID', 'PID', 'G1', 'G2', 'C1', 'C2', 'DOMAIN_ID')
    """
    assert len(group.dtype) == 7, (group.dtype, len(group.dtype))
    element_id = group['EID']
    property_id = group['PID']
    G1 = group['G1']
    G2 = group['G2']
    C1 = group['C1']
    C2 = group['C2']
    nodes = np.column_stack([G1, G2])
    components = np.column_stack([C1, C2])
    #assert NIDS.shape[1] == 2, NIDS.shape
    #DOMAIN_ID = group['DOMAIN_ID']
    #for eid, pid, nids, c1, c2 in zip(EID, PID, NIDS, C1, C2):
        #obj = geom_model.add_celas1(eid, pid, nids, c1=c1, c2=c2, comment='')
        #obj.validate()
    elem._save(element_id, property_id, nodes, components)

def _read_celas2(name: str, group: Table,
                 elem: CELAS2) -> None:
    """
    ('EID', 'K', 'G1', 'G2', 'C1', 'C2', 'DOMAIN_ID')
    dtype=[('EID', '<i8'), ('K', '<f8'), ('G1', '<i8'), ('G2', '<i8'), ('C1', '<i8'), ('C2', '<i8'),
           ('GE', '<f8'), ('S', '<f8'), ('DOMAIN_ID', '<i8')])
    """
    assert len(group.dtype) == 9, (group.dtype, len(group.dtype))
    element_id = group['EID']
    k = group['K']
    G1 = group['G1']
    G2 = group['G2']
    C1 = group['C1']
    C2 = group['C2']
    s = group['S']
    ge = group['GE']
    nodes = np.column_stack([G1, G2])
    components = np.column_stack([C1, C2])
    #assert NIDS.shape[1] == 2, NIDS.shape
    #DOMAIN_ID = group['DOMAIN_ID']
    #for eid, k, nids, c1, c2 in zip(EID, K, NIDS, C1, C2):
        #obj = geom_model.add_celas2(eid, k, nids, c1=c1, c2=c2, comment='')
        #obj.validate()
    elem._save(element_id, nodes, components, k, ge, s)

def _read_celas3_cdamp3(name: str, group: Table,
                        elem: CELAS3 | CDAMP3) -> None:
    assert len(group.dtype) == 5, (group.dtype, len(group.dtype))
    element_id = group['EID']
    property_id = group['PID']
    G1 = group['S1']
    G2 = group['S2']
    spoints = np.stack([G1, G2], axis=1)
    #assert NIDS.shape[1] == 2, NIDS.shape
    #DOMAIN_ID = group['DOMAIN_ID']
    #for eid, pid, nids in zip(EID, PID, NIDS):
        #obj = geom_model.add_celas3(eid, pid, nids, comment='')
        #obj.validate()
    elem._save(element_id, property_id, spoints)

def _read_celas4(name: str, group: Table,
                 elem: CELAS4) -> None:
    assert len(group.dtype) == 5, (group.dtype, len(group.dtype))
    element_id = group['EID']
    k = group['K']
    G1 = group['S1']
    G2 = group['S2']
    spoints = np.stack([G1, G2], axis=1)
    #assert spoints.shape[1] == 2, spoints.shape
    #DOMAIN_ID = group['DOMAIN_ID']
    #for eid, k, nids in zip(EID, K, NIDS):
        #obj = geom_model.add_celas4(eid, k, nids)
        #obj.validate()
    elem._save(element_id, k, spoints)

#def read_cdamp1(name: str, group: Table, elem: CDAMP1) -> None:
    #('EID', 'PID', 'G1', 'G2', 'C1', 'C2', 'DOMAIN_ID')
    #element_id = group['EID']
    #property_id = group['PID']
    #G1 = group['G1']
    #G2 = group['G2']
    #C1 = group['C1']
    #C2 = group['C2']
    #nodes = np.column_stack([G1, G2])
    #components = np.column_stack([C1, C2])
    #assert NIDS.shape[1] == 2, NIDS.shape
    #DOMAIN_ID = group['DOMAIN_ID']
    #for eid, pid, nids, c1, c2 in zip(EID, PID, NIDS, C1, C2):
        #obj = geom_model.add_cdamp1(eid, pid, nids, c1=c1, c2=c2, comment='')
        #obj.validate()
    #elem._save(element_id, property_id, nodes, components)

def _read_cdamp2(name: str, group: Table,
                 elem: CDAMP2) -> None:
    """
    ('EID', 'B', 'G1', 'G2', 'C1', 'C2', 'DOMAIN_ID')
    """
    assert len(group.dtype) == 7, (group.dtype, len(group.dtype))
    element_id = group['EID']
    b = group['B']
    G1 = group['G1']
    G2 = group['G2']
    C1 = group['C1']
    C2 = group['C2']
    nodes = np.column_stack([G1, G2])
    components = np.column_stack([C1, C2])
    assert nodes.shape[1] == 2, nodes.shape
    #DOMAIN_ID = group['DOMAIN_ID']
    #for eid, b, nids, c1, c2 in zip(EID, B, NIDS, C1, C2):
        #obj = geom_model.add_cdamp2(eid, b, nids, c1=c1, c2=c2, comment='')
        #obj.validate()
    elem._save(element_id, nodes, components, b)

#def read_cdamp3(name: str, group: Table, elem: CDAMP3) -> None:
    #assert len(group.dtype) == 5, (group.dtype, len(group.dtype))
    #element_id = group['EID']
    #property_id = group['PID']
    #G1 = group['S1']
    #G2 = group['S2']
    #spoints = np.stack([G1, G2], axis=1)
    #assert spoints.shape[1] == 2, spoints.shape
    #DOMAIN_ID = group['DOMAIN_ID']
    #elem._save(element_id, property_id, spoints)
    #for eid, pid, nids in zip(EID, PID, NIDS):
        #obj = geom_model.add_cdamp3(eid, pid, nids, comment='')
        #obj.validate()

def _read_cdamp4(name: str, group: Table,
                 elem: CDAMP4) -> None:
    assert len(group.dtype) == 5, (group.dtype, len(group.dtype))
    element_id = group['EID']
    b = group['B']
    G1 = group['S1']
    G2 = group['S2']
    spoints = np.column_stack([G1, G2])
    assert spoints.shape[1] == 2, spoints.shape
    #DOMAIN_ID = group['DOMAIN_ID']
    #for eid, b, nids in zip(EID, B, NIDS):
        #obj = geom_model.add_cdamp4(eid, b, nids)
        #obj.validate()
    elem._save(element_id, b, spoints)

def _read_cvisc(name: str, group: Table, elem: CVISC) -> None:
    """
    ('EID', 'PID', 'G1', 'G2', 'C1', 'C2', 'DOMAIN_ID')
    ('EID', 'PID', 'G', 'DOMAIN_ID')
    """
    element_id = group['EID']
    property_id = group['PID']
    if len(group.dtype) == 4:
        nodes = group['G']
        elem._save(element_id, property_id, nodes)
    else:
        assert len(group.dtype) == 7, (group.dtype, len(group.dtype))
        G1 = group['G1']
        G2 = group['G2']
        C1 = group['C1']
        C2 = group['C2']
        nodes = np.column_stack([G1, G2])
        components = np.column_stack([C1, C2])
        elem._save(element_id, property_id, nodes, components)

def _read_chbdye(name: str, group: Table, elem: CHBDYE) -> None:
    """
    [('EID', '<i8'), ('EID2', '<i8'), ('SIDE', '<i8'), ('IVIEWF', '<i8'),
    ('IVIEWB', '<i8'), ('RADMIDF', '<i8'), ('RADMIDB', '<i8'), ('DOMAIN_ID', '<i8')]
    """
    #print(group)
    assert len(group.dtype) == 8, group.dtype
    element_id = np.column_stack([group['EID'], group['EID2']])
    side = group['SIDE']
    iview = np.column_stack([group['IVIEWF'], group['IVIEWB']])
    radmid = np.column_stack([group['RADMIDF'], group['RADMIDB']])

    DOMAIN_ID = group['DOMAIN_ID']
    #for eid, pid, nids, c1, c2 in zip(EID, PID, NIDS, C1, C2):
        #obj = geom_model.add_celas1(eid, pid, nids, c1=c1, c2=c2, comment='')
        #obj.validate()
    elem._save(element_id, side, iview, radmid)


def _load_h5_caero1(model: BDF, data: np.ndarray) -> None:
    """
    Loads the /NASTRAN/INPUT/ELEMENT/CAERO1 table.

    Columns: EID, PID, CP, NSPAN, NCHORD, LSPAN, LCHORD, IGID,
             X1, Y1, Z1, X12, X4, Y4, Z4, X43, DOMAIN_ID
    """
    for row in data:
        p1 = np.array([float(row['X1']), float(row['Y1']), float(row['Z1'])], dtype='float64')
        p4 = np.array([float(row['X4']), float(row['Y4']), float(row['Z4'])], dtype='float64')
        model.add_caero1(
            int(row['EID']),
            int(row['PID']),
            int(row['IGID']),
            p1,
            float(row['X12']),
            p4,
            float(row['X43']),
            cp=int(row['CP']),
            nspan=int(row['NSPAN']),
            lspan=int(row['LSPAN']),
            nchord=int(row['NCHORD']),
            lchord=int(row['LCHORD']),
        )


def _format_h5_dof(val: int) -> str:
    ival = int(val)
    return '' if ival == 0 else str(ival)


def _load_h5_rbar(model: BDF, data: np.ndarray) -> None:
    """
    Loads the /NASTRAN/INPUT/ELEMENT/RBAR table.

    Columns: EID, GA, GB, CNA, CNB, CMA, CMB, ALPHA, DOMAIN_ID
    """
    for row in data:
        model.add_rbar(
            int(row['EID']),
            [int(row['GA']), int(row['GB'])],
            _format_h5_dof(row['CNA']),
            _format_h5_dof(row['CNB']),
            _format_h5_dof(row['CMA']),
            _format_h5_dof(row['CMB']),
            alpha=float(row['ALPHA']),
        )


def _load_h5_rbe2(model: BDF, group: Group) -> None:
    """
    Loads the /NASTRAN/INPUT/ELEMENT/RBE2 group.

    IDENTITY: EID, GN, CM, GM_POS, GM_LEN, ALPHA, DOMAIN_ID
    GM:       ID
    """
    identity = group['IDENTITY'].read()
    gm_table = group['GM'].read() if (identity['GM_LEN'] > 0).any() else None
    for row in identity:
        n = int(row['GM_LEN'])
        if gm_table is not None and n > 0:
            i0 = int(row['GM_POS'])
            gmi = gm_table['ID'][i0:i0 + n].tolist()
        else:
            gmi = []
        model.add_rbe2(
            int(row['EID']),
            int(row['GN']),
            _format_h5_dof(row['CM']),
            gmi,
            alpha=float(row['ALPHA']),
        )

