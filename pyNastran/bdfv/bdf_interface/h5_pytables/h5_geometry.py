from __future__ import annotations
import os
from typing import TYPE_CHECKING
import numpy as np
from numpy.lib import recfunctions as rfn  # random numpy package to merge arrays...
try:
    import tables
except ImportError:
    print('pytables was not found; no h5 support.  Run ">>> pip install tables"\n'
          'Do you have h5py installed?  That can cause conflicts.')
    raise

try:
    from tables import open_file, Group, Node, File
except ImportError:
    print('pytables was not found; no h5 support.  Run ">>> pip install tables"\n'
          'Do you have h5py installed?  That can cause conflicts.')
    print(f'tables.__path__ = {tables.__path__}')
    raise

from pyNastran.bdfv.bdf_interface.h5_pytables.h5_nodes import load_h5_node
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_coords import load_h5_coord
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_parameter import load_h5_parameter
#from pyNastran.bdfv.bdf_interface.h5_pytables.h5_partition import load_h5_partition
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_properties import load_h5_property
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_materials import load_h5_material
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_constraint import load_h5_constraint
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_elements import load_h5_element
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_tables import load_h5_table
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_dynamic import load_h5_dynamic
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_design import load_h5_design
from pyNastran.bdfv.bdf_interface.h5_pytables.h5_loads import load_h5_load
from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name, load_h5_files
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


def read_h5_geometry(model: BDF, h5_filename: str,
                     root_path: str='/'):
    assert os.path.exists(h5_filename), h5_filename
    input_path = root_path.rstrip('/') + '/NASTRAN/INPUT'
    with open_file(h5_filename, mode="r", title="", root_uep="/", filters=None) as h5_file:
        read_geometry_from_h5(model, h5_file, input_path)


def read_geometry_from_h5(model: BDF, h5_file: File, input_path: str):
    inputi = h5_file.get_node(input_path)
    log = model.log
    for h5_node_ in inputi._f_iter_nodes():
        #print(f'node {h5_node_}')
        #h5_node_._c_classid = 'GROUP'

        #if isinstance(h5_node_, np.ndarray):
            #h5_node = h5_node_.read()
            #name = h5_node_.name
        if isinstance(h5_node_, Group):
            #name = h5_node.name
            ## TODO: janky way to get the name
            name = get_group_name(h5_node_)

            if name in {'DYNAMIC', }:
                #log.warning(f' - name {name!r}')
                load_h5_dynamic(model, h5_node_)
                continue
            elif name == 'ELEMENT':
                load_h5_element(model, h5_node_)
                continue
            elif name == 'NODE':
                load_h5_node(model, h5_node_)
                continue
            elif name == 'PROPERTY':
                load_h5_property(model, h5_node_)
                continue
            elif name == 'MATERIAL':
                load_h5_material(model, h5_node_)
                continue
            elif name == 'COORDINATE_SYSTEM':
                load_h5_coord(model, h5_node_)
                continue
            elif name == 'CONSTRAINT':
                load_h5_constraint(model, h5_node_)
                #log.warning(f'skipping h5group name={name}')
                continue
            elif name == 'DESIGN':
                load_h5_design(model, h5_node_)
                continue
            elif name == 'LOAD':
                load_h5_load(model, h5_node_)
                continue
            elif name == 'TABLE':
                load_h5_table(model, h5_node_)
                continue
            elif name == 'PARAMETER':
                load_h5_parameter(model, h5_node_)
                continue
            #elif name == 'PARTITION':
                #load_h5_partition(model, h5_node_)
                #continue
            log.warning(f'skipping h5group name={name!r}')
            continue
        elif isinstance(h5_node_, Node):
            name = h5_node_.name
            if name == 'FILES':
                load_h5_files(model, h5_node_)
                continue
            h5_node = h5_node_.read()
            assert isinstance(h5_node, np.ndarray), h5_node
            if name == 'DOMAINS':
                continue
        else:
            raise NotImplementedError(h5_node_)
        log.warning(f' - name {name!r}')
        # DOMAINS

    #  this only gets the folders, but not the files/nodes/tables/arrays
    #  (these terms all mean the same thing)
    #
    # the problem is NODE, which is a folder, doesn't show up in this...
    if 0:
        for (input_group_key, input_group) in inputi._v_children.items():  #  good
        #for node in inputi.walk_groups():
            print(f'child {input_group_key!r}')
            #if input_group_key == 'NODE':
                #x = 1
            if input_group_key == 'ELEMENT':
                #_load_h5_element(model, input_group) # good
                pass

            #elif input_group_key == 'MATERIAL':

            #elif input_group_key == 'PROPERTY':
            #elif input_group_key == 'DYNAMIC':
                #pass
            #elif input_group_key == 'PARAMETER':
                #pass
            #elif input_group_key == 'DOMAINS':
                #pass
            else:
                print(f'INPUT input_group_key={input_group_key!r}')
            #'PARAMETER' (Group), 'PROPERTY' (Group), 'DOMAINS' (Table)]
    model.coord.setup()
    model.log.info('finished loading h5 file')
