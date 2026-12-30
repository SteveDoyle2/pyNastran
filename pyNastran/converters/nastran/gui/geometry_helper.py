# pylint: disable=C0103
"""
defines NastranGuiAttributes, which defines
GUI specific geometry functions that don't involve PyQt/VTK
this is no longer true...but should be
"""
from __future__ import annotations
from collections import defaultdict
from typing import cast, Optional, TYPE_CHECKING

import numpy as np
from numpy.linalg import norm
from pyNastran.gui.vtk_common_core import vtkPoints, VTK_FLOAT
from pyNastran.gui.vtk_interface import vtkHexahedron, vtkUnstructuredGrid, VTK_POLYHEDRON

from cpylog import SimpleLogger
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.cards.elements.beam_connectivity import (
    rod_faces, tube_faces, chan1_faces,
    bar_faces, box_faces, i_faces, t_faces, t1_faces, t2_faces,
    h_faces, i1_faces, chan_faces, l_faces, z_faces,
    hexa_faces, hat_faces, bend_faces,
)
from pyNastran.bdf.cards.elements.bars import rotate_v_wa_wb
from pyNastran.bdf.mesh_utils.extract_bodies import _rsscon_node_ids
from pyNastran.gui.menus.contact_display.contact_display import (
    ContactRegion, ContactPair, NCORNERS, get_element_faces, merge_regions)
from pyNastran.gui.utils.vtk.vtk_utils import numpy_to_vtk_points, numpy_to_vtk
from .beams3d import create_3d_beams, faces_to_element_facelist, get_bar_type # update_3d_beams,
from pyNastran.femutils.utils import vstack_lists
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.gui import MainWindow
    from pyNastran.nptyping_interface import NDArray3float, NDArray33float
    from pyNastran.bdf.bdf import BDF, PBARL, PBEAML, PBEND, CROD, CBEND

from pyNastran.bdf.cards.materials import (
    MAT1, MAT2, MAT3, MAT4, MAT5, MAT8,
    MAT9, MAT10, MAT11, MAT3D)
StructuralMaterial = (MAT1 | MAT2 | MAT3 | MAT8 |
                      MAT9 | MAT10 | MAT11 | MAT3D)
ThermalMaterial = MAT4 | MAT5
Material = StructuralMaterial | ThermalMaterial


from pyNastran.gui.qt_files.colors import BLUE_FLOAT
BEAM_GEOM_TYPES = [
    'BAR', 'BEND', 'BOX', 'BOX1', 'CHAN', 'CHAN1', 'CHAN2', 'CROSS', 'DBOX',
    'H', 'HAT', 'HAT1', 'HEXA', 'I', 'I1', 'L', 'ROD',
    'T', 'T1', 'T2', 'TUBE', 'TUBE2', 'Z',
]
Bar = tuple[
    list[int], #eids
    list[tuple[np.ndarray, np.ndarray]], # (centroid, yaxis)
    list[tuple[np.ndarray, np.ndarray]], # (centroid, zaxis)
]
BarTypes = dict[str, Bar]
PinFlagRelaseMap = dict[int, list[tuple[int, int]]] # tuple(nid, dof)


def _gui_property(name: str, default: Any=None) -> property:
    """Property on NastranGuiAttributes that forwards to self._gui when attached."""
    private = f'_{name}'

    def fget(self):
        gui = getattr(self, '_gui', None)
        if gui is not None and gui is not self:
            return getattr(gui, name, default)
        return getattr(self, private, default)

    def fset(self, value) -> None:
        gui = getattr(self, '_gui', None)
        if gui is not None and gui is not self:
            setattr(gui, name, value)
        else:
            setattr(self, private, value)

    return property(fget, fset)


def _gui_dict_property(name: str, map_name: str) -> property:
    """Property for GuiAttributes dict-backed properties (model/nid_map/eid_map)."""
    private = f'_{name}'

    def fget(self):
        gui = getattr(self, '_gui', None)
        if gui is not None and gui is not self:
            maps = getattr(gui, map_name, None)
            if maps is not None:
                return maps.get(gui.name, None)
            return getattr(gui, name, None)
        return getattr(self, private, None)

    def fset(self, value) -> None:
        gui = getattr(self, '_gui', None)
        if gui is not None and gui is not self:
            setattr(gui, name, value)
        else:
            setattr(self, private, value)

    return property(fget, fset)


class NastranGuiAttributes:
    """GUI specific geometry functions that don't involve PyQt/VTK"""
    def __init__(self, gui=None):
        self._gui = gui
        self.stress = {}
        self.strain = {}

        # new options, no way to access them through the gui
        # they control results generation
        self.make_xyz = False
        self.make_offset_normals_dim = True # creates normals, which is required for loads
        self.make_nnodes_result = False  # make_offset_normals_dim must be True for this to work
        self.make_released_dofs1 = False
        self.make_released_dofs2 = False
        self.plot_applied_loads = True
        self.plot_pressures = True  # make_offset_normals_dim must be True for this to work

        # local backing fields (used when standalone without a gui)
        self._model = None
        self.model_results = None
        self.bar_lines = None
        self.bar_eids = None
        self._xyz_cid0 = None
        self._normals = None
        self.save_data = True # was False

        #: coordinate systems can be messy, so this is the
        #: list of coords to show
        self.show_cids = []

        self._element_ids = None
        self._node_ids = None
        self._nid_map = None
        self._eid_map = None
        self._nnodes = None
        self._nelements = None
        self._model_type = None
        self._isubcase_name_map = None
        self.has_caero = False
        self.dependents_nodes = set()
        self.icd_transform = {}

    @property
    def gui(self):
        return self if self._gui is None else self._gui

    @gui.setter
    def gui(self, value) -> None:
        self._gui = value

    model = _gui_dict_property('model', 'models')
    nid_map = _gui_dict_property('nid_map', 'nid_maps')
    eid_map = _gui_dict_property('eid_map', 'eid_maps')

    element_ids = _gui_property('element_ids')
    node_ids = _gui_property('node_ids')
    nnodes = _gui_property('nnodes')
    nelements = _gui_property('nelements')
    model_type = _gui_property('model_type')
    isubcase_name_map = _gui_property('isubcase_name_map')
    xyz_cid0 = _gui_property('xyz_cid0')
    normals = _gui_property('normals')


class NastranGeometryHelper(NastranGuiAttributes):
    """
    Defines VTK/PyQt-less methods used by NastranIO-Geometry
    """
    def __init__(self, gui=None):
        super().__init__(gui=gui)

    def _get_bar_yz_arrays(self, model: BDF,
                           bar_beam_eids: list[int],
                           bar_pid_to_eids: dict[int, list[int]],
                           scale: float, debug: bool) -> tuple[set[int],
                                                               BarTypes,
                                                               PinFlagRelaseMap]:
        """bar_nids, bar_types, nid_release_map"""
        log = model.log
        bar_types = _get_default_bar_types()
        if 0: # pragma: no cover
            node0 = len(bar_pid_to_eids)
            ugrid = None
            points_list = []
            bar_nids = []
            nid_release_map = {}
        else:
            node0, ugrid, points_list, bar_nids, nid_release_map = _create_bar_types_dict(
                model, bar_types, bar_beam_eids, self.eid_map, log, scale, debug=debug)

        self._create_bar_yz_update(model, node0, ugrid, points_list,
                                   bar_beam_eids, bar_pid_to_eids)
        #print('bar_types =', bar_types)
        for bar_type in list(bar_types):
            bars = bar_types[bar_type]
            if len(bars[0]) == 0:
                del bar_types[bar_type]
                continue
            #bar_types[bar_type][1] = np.array(bars[1], dtype='float32')  # lines_bar_y
            #bar_types[bar_type][2] = np.array(bars[2], dtype='float32')  # lines_bar_z

        debug = False
        if debug:  # pragma: no cover
            #np.set_printoptions(formatter={'float': '{: 0.3f}'.format})
            for bar_type, data in sorted(bar_types.items()):
                eids, lines_bar_y, lines_bar_z = data
                if len(eids):
                    #print('barsi =', barsi)
                    #print('bar_type = %r' % bar_type)
                    for eid, line_y, line_z  in zip(eids, lines_bar_y, lines_bar_z):
                        print('eid=%s centroid=%s cy=%s cz=%s' % (
                            eid, line_y[0], line_y[1], line_z[1]))
        return bar_nids, bar_types, nid_release_map

    def _create_bar_yz_update(self, model: BDF,
                              node0: int,
                              ugrid: vtkUnstructuredGrid,
                              points_list: list[np.ndarray],
                              bar_beam_eids: list[int],
                              bar_pid_to_eids: dict[int, list[int]]) -> None:
        if not node0:
            return

        if ugrid is None:
            ugrid = create_3d_beams(model, bar_pid_to_eids)
        else:
            assert len(points_list), points_list
            points_array = vstack_lists(points_list)
            points = numpy_to_vtk_points(points_array)
            ugrid.SetPoints(points)
        if ugrid is None:
            return

        gui: MainWindow = self.gui
        def update_grid_function(unused_nid_map,
                                 ugrid: vtkUnstructuredGrid,
                                 points: vtkPoints,
                                 nodes: np.ndarray) -> None:  # pragma: no cover
            """custom function to update the 3d bars"""
            if not gui.settings.nastran_settings.is_3d_bars_update:
                return
            points_list: list[np.ndarray] = []
            node0b = 0
            for eid in bar_beam_eids:
                elem = self.model.elements[eid]
                pid_ref = elem.pid_ref
                if pid_ref is None:
                    pid_ref = self.model.Property(elem.pid)
                assert not isinstance(pid_ref, integer_types), elem

                ptype = pid_ref.type
                bar_type = get_bar_type(ptype, pid_ref)

                #nids = elem.nodes
                (nid1, nid2) = elem.node_ids
                node1 = model.nodes[nid1]
                node2 = model.nodes[nid2]

                i1, i2 = np.searchsorted(self.node_ids, [nid1, nid2])
                xyz1 = nodes[i1, :]
                xyz2 = nodes[i2, :]
                #centroid = (xyz1 + xyz2) / 2.

                if elem.type == 'CBEND':
                    if pid_ref.is_pipe:
                        xyz_g0 = None
                        if elem.g0 is not None:
                            i0 = np.searchsorted(self.node_ids, elem.g0)
                            xyz_g0 = nodes[i0, :]
                        node0b = add_3d_bend_element(
                            elem, pid_ref, None, node0b, points_list,
                            add_to_ugrid=False, xyz1=xyz1, xyz2=xyz2, xyz_g0=xyz_g0)
                    continue

                i = xyz2 - xyz1
                Li = norm(i)
                ihat = i / Li
                if pid_ref.type == 'PROD':
                    xform = _rod_vector(elem, ihat)
                    wa = np.zeros(3, dtype=ihat.dtype)
                    wb = np.zeros(3, dtype=ihat.dtype)
                else:
                    unused_v, wa, wb, xform = rotate_v_wa_wb(
                        model, elem,
                        xyz1, xyz2, node1, node2,
                        ihat, i, eid, Li, model.log)
                    if wb is None:
                        # one or more of v, wa, wb are bad
                        continue

                ugridi = None
                node0b = add_3d_bar_element(
                    bar_type, ptype, pid_ref,
                    xyz1+wa, xyz2+wb, xform,
                    ugridi, node0b, points_list, add_to_ugrid=False)

            points_array = vstack_lists(points_list)
            points_array2 = numpy_to_vtk(
                num_array=points_array,
                deep=1,
                array_type=VTK_FLOAT,
            )
            points.SetData(points_array2)

            ugrid.SetPoints(points)
            points.Modified()
            ugrid.Modified()
            return

        #def update_grid_function(unused_nid_map, ugrid, points, nodes) -> None:  # pragma: no cover
            #"""custom function to update the 3d bars"""
            #if not gui.settings.nastran_settings.is_3d_bars_update:
                #return
            #update_3d_beams(ugrid, model, bar_pid_to_eids)

        gui.create_alternate_vtk_grid(
            '3d_bars', color=BLUE_FLOAT, opacity=0.2,
            representation='surface', is_visible=True,
            follower_function=update_grid_function,
            ugrid=ugrid,
        )

def _apply_points_list(points_list: list[np.ndarray],
                       ugrid: vtkUnstructuredGrid) -> None:
    if points_list:
        points_array = vstack_lists(points_list)
        points = numpy_to_vtk_points(points_array)
        ugrid.SetPoints(points)

#def get_bar_yz_transform(v, ihat, eid, n1, n2, nid1, nid2, i, Li):
    #"""helper method for _get_bar_yz_arrays"""
    #vhat = v / norm(v) # j
    #try:
        #z = np.cross(ihat, vhat) # k
    #except ValueError:
        #msg = 'Invalid vector length\n'
        #msg += 'n1  =%s\n' % str(n1)
        #msg += 'n2  =%s\n' % str(n2)
        #msg += 'nid1=%s\n' % str(nid1)
        #msg += 'nid2=%s\n' % str(nid2)
        #msg += 'i   =%s\n' % str(i)
        #msg += 'Li  =%s\n' % str(Li)
        #msg += 'ihat=%s\n' % str(ihat)
        #msg += 'v   =%s\n' % str(v)
        #msg += 'vhat=%s\n' % str(vhat)
        #msg += 'z=cross(ihat, vhat)'
        #print(msg)
        #raise ValueError(msg)

    #zhat = z / norm(z)
    #yhat = np.cross(zhat, ihat) # j

    #if norm(ihat) == 0.0 or norm(yhat) == 0.0 or norm(z) == 0.0:
        #print('  invalid_orientation - eid=%s yhat=%s zhat=%s v=%s i=%s n%s=%s n%s=%s' % (
            #eid, yhat, zhat, v, i, nid1, n1, nid2, n2))
    #elif not np.allclose(norm(yhat), 1.0) or not np.allclose(norm(zhat), 1.0) or Li == 0.0:
        #print('  length_error        - eid=%s Li=%s Lyhat=%s Lzhat=%s'
              #' v=%s i=%s n%s=%s n%s=%s' % (
                  #eid, Li, norm(yhat), norm(zhat), v, i, nid1, n1, nid2, n2))
    #return yhat, zhat

def get_suport_node_ids(model: BDF, suport_id: int) -> np.ndarray:
    """gets the nodes where SUPORTs and SUPORT1s are defined"""
    node_ids = []
    # list
    #for suport in model.suport:
        #node_ids += suport.IDs

    # dict
    if suport_id in model.suport1:
        suport1 = model.suport1[suport_id]
        node_ids += suport1.nodes
    else:
        # TODO: shouldn't this block always be included?
        for suport in model.suport:
            if suport_id in suport.nodes:
                node_ids.append(suport_id)
    return np.unique(node_ids)

def get_model_check_data(model: BDF) -> tuple[np.ndarray, list[np.ndarray]]:
    """
    Gets the data for the Model Check menu that isn't in the VTK cells

    Returns
    -------
    constrained_node_ids : (n, ) int ndarray
        nodes on an SPC/SPC1, GRID PS, SUPORT, or SUPORT1 (every set)
    node_links : list[(m, ) int ndarray]
        the nodes of each rigid element (RBAR, RBE2, RBE3, RSSCON, ...)
        and MPC equation (every set)

    Notes
    -----
    Cards without node ids (e.g., SPCADD) are skipped.
    """
    constrained = [nid for nid, node in model.nodes.items() if node.ps]
    for spcs in model.spcs.values():
        for spc in spcs:
            if spc.type in {'SPC', 'SPC1'}:
                constrained.extend(spc.node_ids)
    for suport in model.suport:
        constrained.extend(suport.node_ids)
    for suport1 in model.suport1.values():
        constrained.extend(suport1.node_ids)
    constrained_node_ids = np.unique(np.array(
        [nid for nid in constrained if nid is not None], dtype='int64'))

    node_links = []
    for elem in model.rigid_elements.values():
        if elem.type == 'RSSCON':
            node_ids = _rsscon_node_ids(model, elem)
        else:
            node_ids = elem.independent_nodes + elem.dependent_nodes
        node_links.append(np.array([nid for nid in node_ids if nid], dtype='int64'))
    for mpcs in model.mpcs.values():
        for mpc in mpcs:
            if mpc.type == 'MPC':
                node_links.append(np.unique(np.array(mpc.node_ids, dtype='int64')))
    return constrained_node_ids, node_links


def get_contact_data(model: BDF) -> tuple[dict[int, ContactRegion], list[ContactPair]]:
    """
    Gets the Contact/Glue menu regions and pairs

    Returns
    -------
    regions : dict[int, ContactRegion]
        BSURF (shells), BSURFS (solid faces through G1-G3), BCPROP (the
        shells of the properties)
    pairs : list[ContactPair]
        BCTSET (contact) and BGSET (glue) source/target pairs

    Notes
    -----
    Elements that aren't shells/solids (or are missing) are skipped.
    BCPROPS isn't read by the BDF reader, so it isn't drawn.
    """
    regions: dict[int, ContactRegion] = {}

    def _region(region_id: int, card_type: str, eids: list[int],
                face_nids: Optional[list] = None) -> None:
        faces = []
        used_eids = []
        for i, eid in enumerate(eids):
            elem = model.elements.get(eid)
            if elem is None or elem.type not in NCORNERS:
                continue
            corners = np.array(elem.node_ids[:NCORNERS[elem.type]], dtype='int64')
            face = None if face_nids is None else np.array(face_nids[i], dtype='int64')
            faces += get_element_faces(elem.type, corners, face)
            used_eids.append(eid)
        merge_regions(regions, ContactRegion(region_id, card_type, faces,
                                             np.array(used_eids, dtype='int64')))

    for sid, bsurf in sorted(model.bsurf.items()):
        _region(sid, 'BSURF', bsurf.eids)
    for sid, bsurfs in sorted(model.bsurfs.items()):
        _region(sid, 'BSURFS', bsurfs.eids,
                list(zip(bsurfs.g1s, bsurfs.g2s, bsurfs.g3s)))
    for sid, bcprop in sorted(model.bcprop.items()):
        pids = set(bcprop.pids)
        eids = [eid for eid, elem in sorted(model.elements.items())
                if getattr(elem, 'pid', None) in pids]
        _region(sid, 'BCPROP', eids)

    pairs = []
    for csid, bctset in sorted(model.bctsets.items()):
        pairs += [ContactPair('contact', csid, sid, tid)
                  for sid, tid in zip(bctset.sids, bctset.tids)]
    for glue_id, bgset in sorted(model.bgsets.items()):
        pairs += [ContactPair('glue', glue_id, sid, tid)
                  for sid, tid in zip(bgset.sids, bgset.tids)]
    return regions, pairs


def _get_material(materials: dict[int, StructuralMaterial],
                  thermal_materials: dict[int, ThermalMaterial],
                  mid: int) -> Material:
    """gets a structural or thermal material"""
    try:
        mat = materials[mid]
    except KeyError:
        mat = thermal_materials[mid]
    return mat

def get_material_arrays(model: BDF,
                        mids: np.ndarray) -> tuple[bool, bool,
                                                   np.ndarray, np.ndarray, np.ndarray]:
    """gets e11, e22, e33"""
    #e11 = np.zeros(mids.shape, dtype='float32')
    #e22 = np.zeros(mids.shape, dtype='float32')
    #e33 = np.zeros(mids.shape, dtype='float32')
    #rho = np.zeros(mids.shape, dtype='float32')
    #bulk = np.zeros(mids.shape, dtype='float32')
    #speed_of_sound = np.zeros(mids.shape, dtype='float32')

    e11 = np.full(mids.shape, np.nan, dtype='float32')
    e22 = np.full(mids.shape, np.nan, dtype='float32')
    e33 = np.full(mids.shape, np.nan, dtype='float32')
    rho = np.full(mids.shape, np.nan, dtype='float32')
    bulk = np.full(mids.shape, np.nan, dtype='float32')
    speed_of_sound = np.full(mids.shape, np.nan, dtype='float32')

    has_mat8 = False
    #has_mat10 = False
    has_mat11 = False
    materials = model.materials
    thermal_materials = model.thermal_materials
    for superelement in model.superelement_models.values():
        materials.update(superelement.materials)
        thermal_materials.update(superelement.thermal_materials)

    encoding = cast(str, model._encoding)
    for umid in np.unique(mids):
        if umid == 0:
            continue
        e11i = e22i = e33i = 0.
        rhoi = 0.
        bulki = 0.
        speed_of_soundi = 0.
        try:
            mat = _get_material(materials, thermal_materials, umid)
        except KeyError:
            print("can't find mid=%s" % umid)
            print('  mids = %s' % mids)
            print('  mids = %s' % materials.keys())
            continue

        if isinstance(mat, MAT1): #mat.type == 'MAT1':
            e11i = e22i = e33i = mat.e
            rhoi = mat.rho
        elif isinstance(mat, MAT8): #mat.type == 'MAT8':
            e11i = e33i = mat.e11
            e22i = mat.e22
            has_mat8 = True
            rhoi = mat.rho
        #elif mat.type == 'MAT9':
            # Defines the material properties for linear, temperature-independent,
            #anisotropic materials for solid isoparametric elements (PSOLID)
            #g11i = mat.G11
        elif isinstance(mat, (MAT11, MAT3D)): #mat.type in ['MAT11', 'MAT3D']:
            e11i = mat.e1
            e22i = mat.e2
            e33i = mat.e3
            has_mat11 = True
            rhoi = mat.rho
        elif isinstance(mat, MAT10): #mat.type == 'MAT10':
            bulki = mat.bulk
            rhoi = mat.rho
            speed_of_soundi = mat.c
            #has_mat10 = True
            #self.log.info('skipping\n%s' % mat)
            #continue
        else:
            msg = 'skipping\n%s' % mat
            #print(msg.encode('utf16'))
            print(msg.encode(encoding))
            continue
            #raise NotImplementedError(mat)
        #print('mid=%s e11=%e e22=%e' % (umid, e11i, e22i))
        i = np.where(umid == mids)[0]
        e11[i] = e11i
        e22[i] = e22i
        e33[i] = e33i
        rho[i] = rhoi
        bulk[i] = bulki
        speed_of_sound[i] = speed_of_soundi
    return has_mat8, has_mat11, e11, e22, e33


def add_3d_bar_element(bar_type: str,
                       ptype: str,
                       pid_ref: PBARL | PBEAML,
                       xyz1: NDArray3float,
                       xyz2: NDArray3float,
                       xform: NDArray33float,
                       ugrid: vtkUnstructuredGrid,
                       node0: int,
                       points_list: list[np.ndarray],
                       add_to_ugrid: bool=True) -> int:
    """adds a 3d bar element to the unstructured grid"""
    # the CBAR axis is the centroid; the CBEAM axis is the shear center
    origin = 'centroid'
    if ptype == 'PBARL':
        dim1 = dim2 = pid_ref.dim
    elif ptype == 'PBEAML':
        dim1 = pid_ref.dim[0, :]
        dim2 = pid_ref.dim[-1, :]
        origin = 'shear_center'
    elif ptype == 'PROD':
        # assume a square
        # it's fewer triangles to build a square rod than a circular rod
        bar_type = 'BAR'
        area = pid_ref.Area()
        dim1 = dim2 = np.sqrt(area)
    else:
        #dim1 = dim2 = None
        return node0

    if bar_type == 'BAR':
        pointsi = bar_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        elem = vtkHexahedron()
        point_ids = elem.GetPointIds()
        point_ids.SetId(0, node0 + 0)
        point_ids.SetId(1, node0 + 1)
        point_ids.SetId(2, node0 + 2)
        point_ids.SetId(3, node0 + 3)
        point_ids.SetId(4, node0 + 4)
        point_ids.SetId(5, node0 + 5)
        point_ids.SetId(6, node0 + 6)
        point_ids.SetId(7, node0 + 7)
        if add_to_ugrid:
            ugrid.InsertNextCell(12, point_ids)
        points_list.append(pointsi)
        node0 += 8
        return node0

    if bar_type == 'ROD':
        faces, pointsi, dnode = rod_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        node0 += dnode
    elif bar_type == 'TUBE':
        faces, pointsi, dnode = tube_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        node0 += dnode
    elif bar_type == 'BOX':
        faces, pointsi = box_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        assert pointsi.shape[0] == 16, pointsi.shape
        node0 += 16
    elif bar_type == 'L':
        faces, pointsi = l_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        assert pointsi.shape[0] == 12, pointsi.shape
        node0 += 12
    elif bar_type == 'CHAN':
        faces, pointsi = chan_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        assert pointsi.shape[0] == 16, pointsi.shape
        node0 += 16
    elif bar_type == 'CHAN1':
        faces, pointsi = chan1_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        assert pointsi.shape[0] == 16, pointsi.shape
        node0 += 16
    elif bar_type == 'T':
        faces, pointsi = t_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        assert pointsi.shape[0] == 16, pointsi.shape
        node0 += 16
    elif bar_type == 'T1':
        faces, pointsi = t1_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        assert pointsi.shape[0] == 16, pointsi.shape
        node0 += 16
    elif bar_type == 'T2':
        faces, pointsi = t2_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        assert pointsi.shape[0] == 16, pointsi.shape
        node0 += 16
    elif bar_type == 'I':
        faces, pointsi = i_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        assert pointsi.shape[0] == 24, pointsi.shape
        face_idlist = faces_to_element_facelist(faces, node0)
        node0 += 24
    elif bar_type == 'I1':
        faces, pointsi = i1_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        assert pointsi.shape[0] == 24, pointsi.shape
        face_idlist = faces_to_element_facelist(faces, node0)
        node0 += 24
    elif bar_type == 'H':
        faces, pointsi = h_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        assert pointsi.shape[0] == 24, pointsi.shape
        face_idlist = faces_to_element_facelist(faces, node0)
        node0 += 24
    elif bar_type == 'Z':
        faces, pointsi = z_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        node0 += 16
    elif bar_type == 'HEXA':
        faces, pointsi = hexa_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        node0 += 12
    elif bar_type == 'HAT':
        faces, pointsi = hat_faces(xyz1, xyz2, xform, dim1, dim2, origin=origin)
        face_idlist = faces_to_element_facelist(faces, node0)
        node0 += 24
    else:
        #print('skipping 3d bar_type = %r' % bar_type)
        return node0
    if add_to_ugrid:
        ugrid.InsertNextCell(VTK_POLYHEDRON, face_idlist)
    points_list.append(pointsi)
    return node0


def add_3d_bend_element(elem: CBEND,
                        pid_ref: PBEND,
                        ugrid: Optional[vtkUnstructuredGrid],
                        node0: int,
                        points_list: list[np.ndarray],
                        add_to_ugrid: bool=True,
                        xyz1: Optional[NDArray3float]=None,
                        xyz2: Optional[NDArray3float]=None,
                        xyz_g0: Optional[NDArray3float]=None,
                        arc_geometry: Optional[tuple]=None) -> int:
    """
    Adds a 3D curved pipe CBEND element (all PBEND pipe FSI=1-6 forms)
    to the unstructured grid.
    """
    if not pid_ref.is_pipe:
        return node0

    zc = pid_ref.zc if pid_ref.zc is not None else 0.0
    if arc_geometry is not None:
        center, r_a, z_axis, unused_radius, theta_b, radius_centroid = arc_geometry
    else:
        try:
            center, r_a, z_axis, unused_radius, theta_b, radius_centroid = elem.get_arc_geometry(
                xyz_a=xyz1, xyz_b=xyz2, xyz_g0=xyz_g0)
        except (RuntimeError, ZeroDivisionError):
            if add_to_ugrid:
                return node0
            # Deformed chord may exceed 2*(RB-RC) or flip GEOM=1 arc at large scale;
            # fall back to rigidly translating the undeformed arc by the mean displacement.
            try:
                center, r_a, z_axis, unused_radius, theta_b, radius_centroid = elem.get_arc_geometry()
            except (RuntimeError, ZeroDivisionError):
                return node0
            if xyz1 is not None and xyz2 is not None:
                dxyz = 0.5 * ((xyz1 - elem.ga_ref.get_position()) +
                              (xyz2 - elem.gb_ref.get_position()))
                center = center + dxyz

    faces, pointsi, dnode = bend_faces(
        center, r_a, z_axis, radius_centroid, theta_b,
        pid_ref.rm, pid_ref.t, zc=zc)
    if add_to_ugrid:
        face_idlist = faces_to_element_facelist(faces, node0)
        ugrid.InsertNextCell(VTK_POLYHEDRON, face_idlist)
    points_list.append(pointsi)
    return node0 + dnode

def _create_bar_types_dict(model: BDF,
                           bar_types: BarTypes,
                           bar_beam_eids: list[int],
                           eid_map: dict[int, int],
                           log: SimpleLogger,
                           scale: float,
                           debug: bool=False,
                           ) -> tuple[int,
                                      vtkUnstructuredGrid,
                                      list[np.ndarray],
                                      set[int],
                                      PinFlagRelaseMap]:
    """node0, ugrid, points_list, bar_nids, nid_release_map"""
    node0 = 0
    found_bar_types = set()
    nid_release_map = defaultdict(list)
    ugrid = vtkUnstructuredGrid()
    points_list: list[np.ndarray] = []

    allowed_types = [
        'BAR', 'BEND', 'BOX', 'BOX1', 'CHAN', 'CHAN1', 'CHAN2', 'CROSS', 'DBOX',
        'H', 'HAT', 'HAT1', 'HEXA', 'I', 'I1', 'L', 'ROD',
        'T', 'T1', 'T2', 'TUBE', 'TUBE2', 'Z',
        'rod', 'bar', 'beam', 'bend', 'pbcomp',
    ]

    #debug = True
    bar_nids = set()
    missing_properties_set = set()
    #print('bar_beam_eids = %s' % bar_beam_eids)
    for eid in bar_beam_eids:
        if eid not in eid_map:
            log.error('eid=%s is not a valid bar/beam element...' % eid)
            if debug:  # pragma: no cover
                print('eid=%s is not a valid bar/beam element...' % eid)
            continue
        #unused_ieid = self.eid_map[eid]
        elem = model.elements[eid]
        pid_ref = elem.pid_ref
        if pid_ref is None:
            pid = elem.pid
            if pid not in model.properties:
                missing_properties_set.add(pid)
                continue
            pid_ref = model.Property(pid)
        assert not isinstance(pid_ref, integer_types), elem

        ptype = pid_ref.type
        bar_type = get_bar_type(ptype, pid_ref)

        if debug:  # pragma: no cover
            print('%s' % elem)
            print('  bar_type = %s' % bar_type)
        found_bar_types.add(bar_type)

        (nid1, nid2) = elem.node_ids
        bar_nids.update([nid1, nid2])
        node1 = model.nodes[nid1]
        node2 = model.nodes[nid2]
        xyz1 = node1.get_position()
        xyz2 = node2.get_position()

        if elem.type == 'CBEND':
            try:
                arc_geometry = elem.get_arc_geometry()
            except RuntimeError as error:
                log.warning(f'skipping 3d CBEND eid={eid}: {error}')
                continue
            center, r_a, z_axis, unused_radius, theta_b, radius_centroid = arc_geometry
            t_a = np.cross(z_axis, r_a)
            half = theta_b / 2.
            yhat = np.cos(half) * r_a + np.sin(half) * t_a
            zhat = z_axis
            zc = pid_ref.zc if pid_ref.zc is not None else 0.0
            centroid = center + zc * z_axis + radius_centroid * yhat
            Li = radius_centroid * theta_b
            if bar_type == 'BEND':
                node0 = add_3d_bend_element(
                    elem, pid_ref, ugrid, node0, points_list,
                    add_to_ugrid=True, arc_geometry=arc_geometry)
            bari = bar_types[bar_type]
            bari[0].append(eid)
            bari[1].append((centroid, centroid + yhat * Li * scale))
            bari[2].append((centroid, centroid + zhat * Li * scale))
            continue

        # wa/wb are not considered in i_offset
        # they are considered in ihat
        i = xyz2 - xyz1
        Li = norm(i)
        ihat = i / Li

        if pid_ref.type == 'PROD':
            xform = _rod_vector(elem, ihat)
            wa = np.zeros(3, dtype=ihat.dtype)
            wb = np.zeros(3, dtype=ihat.dtype)
        else:
            if elem.pa != 0:
                nid_release_map[nid1].append((eid, elem.pa))
            if elem.pb != 0:
                nid_release_map[nid2].append((eid, elem.pb))

            if isinstance(elem.offt, int):
                continue
            unused_v, wa, wb, xform = rotate_v_wa_wb(
                model, elem,
                xyz1, xyz2, node1, node2,
                ihat, i, eid, Li, model.log)
            if wb is None:
                # one or more of v, wa, wb are bad
                continue

        yhat = xform[1, :]
        zhat = xform[2, :]

        ## concept has a GOO

        #if debug:  # pragma: no cover
            #print('  centroid = %s' % centroid)
            #print('  ihat = %s' % ihat)
            #print('  yhat = %s' % yhat)
            #print('  zhat = %s' % zhat)
            #print('  scale = %s' % scale)
        #if eid == 616211:
            #print('  check - eid=%s yhat=%s zhat=%s v=%s i=%s xyz%s=%s xyz%s=%s' % (
                  #eid, yhat, zhat, v, i, nid1, xyz1, nid2, xyz2))

            #print('adding bar %s' % bar_type)
            #print('   centroid=%s' % centroid)
            #print('   yhat=%s len=%s' % (yhat, np.linalg.norm(yhat)))
            #print('   zhat=%s len=%s' % (zhat, np.linalg.norm(zhat)))
            #print('   Li=%s scale=%s' % (Li, scale))
        if bar_type not in allowed_types:
            allowed_types_str = ', '.join(allowed_types)
            msg = f'bar_type={bar_type!r} allowed=[{allowed_types_str}]'
            raise RuntimeError(msg)

        if bar_type in BEAM_GEOM_TYPES:
            node0 = add_3d_bar_element(
                bar_type, ptype, pid_ref,
                xyz1+wa, xyz2+wb, xform,
                ugrid, node0, points_list, add_to_ugrid=True)

        centroid = (xyz1 + xyz2) / 2.
        bari = bar_types[bar_type]
        bari[0].append(eid)
        bari[1].append((centroid, centroid + yhat * Li * scale))
        bari[2].append((centroid, centroid + zhat * Li * scale))

    if missing_properties_set:
        missing_properties_list = list(missing_properties_set)
        missing_properties_list.sort()
        model.log.warning(f'The following CBAR/CBEAMs property ids are missing: {missing_properties_list}')

    return node0, ugrid, points_list, bar_nids, nid_release_map

def _get_default_bar_types() -> BarTypes:
    keys = [
        # PBEAML/PBARL/PBEND
        'ROD', 'TUBE', 'TUBE2', 'I', 'CHAN', 'T', 'BOX', 'BAR', 'CROSS', 'H',
        'T1', 'I1', 'CHAN1', 'Z', 'CHAN2', 'T2', 'BOX1', 'HEXA', 'HAT', 'HAT1',
        'DBOX',   # was 12
        'BEND',   # PBEND pipe (FSI=1-6)
        'rod',    # PROD
        'bar',    # PBAR
        'beam',   # PBEAM
        'bend',   # PBEND general section
        'pbcomp', # PBCOMP
        'L',      # PBEAML specific
    ]
    bar_types = {}
    for bar_type in keys:
        eids: list[int] = []
        lines_bar_y: list[tuple[np.ndarray, np.ndarray]] = []
        lines_bar_z: list[tuple[np.ndarray, np.ndarray]] = []
        bar_types[bar_type] = (eids, lines_bar_y, lines_bar_z)
        #bar_types[bar_type] = [eids, lines_bar_y, lines_bar_z]
    return bar_types

def _rod_vector(elem: CROD, ihat: np.ndarray) -> np.ndarray:
    """creates a vector normal to ihat"""
    j1 = np.array([1., 0., 0.])
    k1 = np.cross(ihat, j1)
    normi = np.linalg.norm(k1)
    if normi > 0.:
        k1 /= normi
        xform = np.vstack([ihat, j1, k1])
        return xform

    j2 = np.array([0., 1., 0.])
    k2 = np.cross(ihat, j2)
    normi = np.linalg.norm(k2)
    k2 /= normi
    assert normi > 0., k2
    xform = np.vstack([ihat, j2, k2])
    return xform
