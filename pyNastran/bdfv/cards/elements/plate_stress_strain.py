from __future__ import annotations
from abc import abstractmethod
from itertools import zip_longest
from typing import Optional, Any, TYPE_CHECKING

import numpy as np
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double,
    integer_or_blank, double_or_blank,
    integer_double_or_blank,
    blank,
)
from pyNastran.utils.numpy_utils import integer_types
#from pyNastran.bdf.cards.elements.bars import set_blank_if_default

from pyNastran.bdfv.bdf_interface.geom_check import geom_check
from pyNastran.bdfv.cards.base_card import (
    Element, Property, save_ifile_comment,
    #hslice_by_idim, make_idim, searchsorted_filter,
    parse_check)
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_float,
    array_default_int, array_default_float, array_float_nan,
    get_print_card_size)
from .utils import get_density_from_material, basic_mass_material_id

from .shell import (
    tri_centroid, tri_area, # tri_area_centroid_normal, tri_quality_xyz, tri_quality_nodes,
    quad_area, quad_centroid, # quad_area_centroid_normal, quad_quality_nodes,
    shell_thickness, shell_mass_per_area,
)
from .shell_properties import nonlinear_thickness
from .shell_quality import tri_quality_nodes, quad_quality_nodes

from pyNastran.bdfv.utils import hstack_msg

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.types import TextIOLike
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    #from pyNastran.bdf.cards.materials import MAT1, MAT8
    #from pyNastran.bdfv.cards.grid import GRID


class PlateStressElement(Element):
    _skip_equal_check = ['allowed_properties', 'all_properties']
    @Element.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')

    def set_used(self, used_dict: [dict[str, list[np.ndarray]]]) -> None:
        used_dict['property_id'].append(self.property_id)
        #used_dict['material_id'].append(self.material_id)
        used_dict['node_id'].append(self.nodes.ravel())

    @property
    def all_properties(self) -> list[Any]:
        model = self.model
        all_props = [model.pplane, model.plplane]
        return all_props
    @property
    def allowed_properties(self) -> list[Any]:
        all_props = self.all_properties
        props = [prop for prop in all_props if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_props}'
        return props

    @abstractmethod
    def area(self):
        ...

    def total_thickness(self) -> np.ndarray:
        #print(self.tflag)
        #print(self.T)
        tflag = None
        T = None
        thickness = shell_thickness(
            self.model,
            tflag, T,
            self.property_id, self.allowed_properties, self.type)
        #thickness = shell_thickness(self.property_id, self.allowed_properties)
        inan = np.isnan(thickness)
        if np.any(inan):
            log = self.model.log
            pids = np.unique(self.property_id[inan])
            log.warning(f'eids={self.element_id[inan]} with pids={pids} has nan thickness')
            #allowed_properties = self.allowed_properties
            #iprops = self.get_allowed_property_index(allowed_properties)
            #print('iprops =', iprops)
            ##print(self.type, '.properties', self.property_id)
            #uprops = np.unique(iprops)
            #for iprop in uprops:
                ##print('pids in pshell', self.model.pshell.property_id)
                #i = np.where(iprop == iprops)[0]
                #pids = self.property_id[i]
                #print('iprop =', iprop, type(iprop))
                #print('pids =', pids, type(pids))
                #propcard = allowed_properties[iprop]
                #prop = propcard.slice_card_by_property_id(pids)
                #log.warning(prop.write(size=8))
        return thickness

    def center_of_mass(self) -> np.ndarray:
        """center_of_mass considers density"""
        return self.centroid()

    def mass(self) -> np.ndarray:
        A = self.area()
        #t = self.total_thickness()
        #mass = rho * A * t
        tflag = None

        # If T is blank or zero then the thickness must be specified
        # for Ti on the CPLSTS3, CPLSTS4, CPLSTS6, and CPLSTS8 entries.
        # T is ignored for plane strain elements.
        T = self.T if hasattr(self, 'T') else self.thickness
        mass_per_area = shell_mass_per_area(
            self.model, tflag, T,
            self.property_id, self.allowed_properties)
        mass = mass_per_area * A
        return mass

    def mass_material_id(self) -> np.ndarray:
        material_id = basic_mass_material_id(
            self.property_id, self.allowed_properties, self.type)
        return material_id

    def volume(self) -> np.ndarray:
        A = self.area()
        t = self.total_thickness()
        volume = A * t
        inan = np.isnan(volume)
        if np.any(inan):
            msg = (f'{self.type} has nan volume; volume={volume[inan]}\n'
                   f'element_id={self.element_id[inan]}'
                   f'property_id={self.property_id[inan]}\n'
                   f'area={A[inan]}\n'
                   f't={t[inan]}')
            self.model.log.error(msg)
            raise RuntimeError(msg)
        return volume

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(), self.nodes.max())

    # @abstractmethod
    # def Centroid(self) -> np.ndarray:
    #     ...
    # @abstractmethod
    # def center_of_mass(self) -> np.ndarray:
    #     ...

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no shell properties for {self.type}')
        #for prop in self.allowed_properties:
            #print(prop.write(size=8))
        assert len(pids) > 0, self.allowed_properties
        pids.sort()

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes is not None
        #print(self.base_nodes)
        geom_check(self,
                   missing,
                   node=(nid, base_nodes), filter_node0=False,
                   property_id=(pids, self.property_id))
        if midside_nodes is not None:
            geom_check(self,
                       missing,
                       node=(nid, midside_nodes), filter_node0=True)


class CPLSTS3(PlateStressElement):
    """
    +---------+-------+-----+----+-------+----+-------+-------+-----+
    |    1    |   2   |  3  | 4  |    5  |  6 |   7   |   8   |  9  |
    +=========+=======+=====+====+=======+====+=======+=======+=====+
    | CPLSTS3 |  EID  | PID | N1 |   N2  | N3 |       | THETA |     |
    +---------+-------+-----+----+-------+----+-------+-------+-----+
    |         |       |     |    | TFLAG | T1 |   T2  |   T3  |     |
    +---------+-------+-----+----+-------+----+-------+-------+-----+

    per NX 2019.2
    """
    @Element.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 3), dtype='int32')
        self.tflag = np.array([], dtype='int32')
        self.T = np.zeros((0, 3), dtype=fdtype)
        self.theta = np.array([], dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int], theta: float=0.0,
            tflag: int=0, T1=None, T2=None, T3=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a CPLSTS3 card"""
        self.cards.append((eid, pid, nids, theta,
                           tflag, [T1, T2, T3],
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CPLSTS3 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #: Element ID
        eid = integer(card, 1, 'eid')
        #: Property ID
        pid = integer_or_blank(card, 2, 'pid', eid)

        nids = [
            integer(card, 3, 'n1'),
            integer(card, 4, 'n2'),
            integer(card, 5, 'n3'),
        ]
        if len(card) > 5:
            blank(card, 6, 'blank')
            theta = double_or_blank(card, 7, 'theta', default=0.0)
            blank(card, 8, 'blank')
            blank(card, 9, 'blank')
            blank(card, 10, 'blank')
            blank(card, 11, 'blank')
            tflag = integer_or_blank(card, 12, 'tflag', default=0)
            T1 = double_or_blank(card, 13, 'T1')
            T2 = double_or_blank(card, 14, 'T2')
            T3 = double_or_blank(card, 15, 'T3')
            assert len(card) <= 16, f'len(CPLSTS3 card) = {len(card):d}\ncard={card}'
        else:
            theta = 0.0
            tflag = 0
            T1 = 1.0
            T2 = 1.0
            T3 = 1.0
        self.cards.append((eid, pid, nids, theta,
                           tflag, [T1, T2, T3],
                           ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 3), dtype=idtype)
        theta = np.zeros(ncards, dtype=fdtype)

        tflag = np.zeros(ncards, dtype='int32')
        T = np.zeros((ncards, 3), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, thetai, tflagi, ti, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard] = nids
            theta[icard] = thetai
            tflag[icard] = tflagi
            T[icard] = ti
        self._save(element_id, property_id, nodes, theta, tflag, T)
        self.sort()
        self.cards = []

        #element._save(element_id, property_id, nodes, theta, tflag, T)

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, theta: np.ndarray,
              tflag: np.ndarray, T: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
            tflag = np.hstack([self.tflag, tflag])
            T = np.vstack([self.T, T])
        ncards = len(element_id)
        assert ncards > 0, element_id
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.theta = theta
        self.tflag = tflag
        self.T = T
        assert nodes.shape == (ncards, 3), nodes.shape
        assert T.shape == (ncards, 3), T.shape
        self.n = len(ifile)

    def __apply_slice__(self, element: CPLSTS3, i: np.ndarray) -> None:  # ignore[override]
        self._slice_comment(element, i)
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.tflag = self.tflag[i]
        element.theta = self.theta[i]
        element.T = self.T[i, :]
        element.n = len(self.element_id)

    @property
    def base_nodes(self):
        return self.nodes[:, :3]

    @property
    def midside_nodes(self):
        return None

    def area(self) -> np.ndarray:
        area = tri_area(self.model.grid, self.nodes)
        return area

    def centroid(self) -> np.ndarray:
        centroid = tri_centroid(self.model.grid, self.nodes)
        return centroid

    def quality(self):
        return tri_quality_nodes(self.model.grid, self.nodes)

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        thetas = array_default_float(self.theta, default=0.0, size=size, is_double=False)
        Ts = array_float_nan(self.T, size=size, is_double=False)

        for eid, pid, (n1, n2, n3), theta, tflag, (t1, t2, t3) in zip_longest(
            element_id, property_id, nodes, thetas, self.tflag, Ts):
            list_fields = ['CPLSTS3', eid, pid, n1, n2, n3, None, theta, None,
                            None, None, None, tflag, t1, t2, t3]
            bdf_file.write(print_card(list_fields))
        return


class CPLSTS4(PlateStressElement):
    """
    +---------+-------+-------+----+-------+----+-------+-------+------+
    |    1    |   2   |   3   |  4 |   5   |  6 |   7   |   8   |   9  |
    +=========+=======+=======+====+=======+====+=======+=======+======+
    | CPLSTS4 |  EID  |  PID  | N1 |   N2  | N3 |   N4  | THETA |      |
    +---------+-------+-------+----+-------+----+-------+-------+------+
    |         |       |       |    | TFLAG | T1 |   T2  |   T3  |  T4  |
    +---------+-------+-------+----+-------+----+-------+-------+------+

    ['CPLSTS4', '1', '5', '17', '18', '19', '20', '0.0']
    """
    @Element.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 4), dtype='int32')
        self.tflag = np.array([], dtype='int32')
        self.T = np.zeros((0, 4), dtype=fdtype)
        self.theta = np.array([], dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int], theta: float=0.0,
            tflag: int=0, T1=None, T2=None, T3=None, T4=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a CPLSTS4 card"""
        self.cards.append((eid, pid, nids, theta,
                           tflag, [T1, T2, T3, T4],
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CPLSTS4 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #: Element ID
        eid = integer(card, 1, 'eid')
        #: Property ID
        pid = integer_or_blank(card, 2, 'pid', eid)

        nids = [
            integer(card, 3, 'n1'),
            integer(card, 4, 'n2'),
            integer(card, 5, 'n3'),
            integer(card, 6, 'n4'),
        ]
        if len(card) > 6:
            theta = double_or_blank(card, 7, 'theta', default=0.0)
            blank(card, 8, 'blank')
            blank(card, 9, 'blank')

            tflag = integer_or_blank(card, 12, 'tflag', default=0)
            T1 = double_or_blank(card, 13, 'T1')
            T2 = double_or_blank(card, 14, 'T2')
            T3 = double_or_blank(card, 15, 'T3')
            T4 = double_or_blank(card, 16, 'T4')
            assert len(card) <= 17, f'len(CPLSTS4 card) = {len(card):d}\ncard={card}'
        else:
            theta = 0.0
            tflag = 0
            T1 = 1.0
            T2 = 1.0
            T3 = 1.0
            T4 = 1.0
        self.cards.append((eid, pid, nids, theta,
                           tflag, [T1, T2, T3, T4],
                           ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 4), dtype=idtype)
        theta = np.zeros(ncards, dtype=fdtype)

        tflag = np.zeros(ncards, dtype='int32')
        T = np.zeros((ncards, 4), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, thetai, tflagi, ti, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard] = nids
            theta[icard] = thetai
            tflag[icard] = tflagi
            T[icard] = ti
        self._save(element_id, property_id, nodes, theta, tflag, T)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, theta: np.ndarray,
              tflag: np.ndarray, T: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
            tflag = np.hstack([self.tflag, tflag])
            T = np.vstack([self.T, T])
        ncards = len(element_id)
        assert ncards > 0, element_id
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.theta = theta
        self.tflag = tflag
        self.T = T
        self.n = len(ifile)

    def __apply_slice__(self, element: CPLSTS4, i: np.ndarray) -> None:  # ignore[override]
        self._slice_comment(element, i)
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.tflag = self.tflag[i]
        element.theta = self.theta[i]
        element.T = self.T[i, :]
        element.n = len(self.element_id)

    @property
    def base_nodes(self):
        return self.nodes[:, :4]

    @property
    def midside_nodes(self):
        return None

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.nodes)
        return area

    def centroid(self) -> np.ndarray:
        centroid = quad_centroid(self.model.grid, self.nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def quality(self):
        return quad_quality_nodes(self.model.grid, self.nodes)

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)

        thetas = array_default_float(self.theta, default=0.0, size=size, is_double=False)
        Ts = array_float_nan(self.T, size=size, is_double=False)
        for eid, pid, (n1, n2, n3, n4), theta, tflag, (t1, t2, t3, t4) in zip_longest(
            element_id, property_id, nodes, thetas, self.tflag, Ts):
            list_fields = ['CPLSTS4', eid, pid, n1, n2, n3, n4, theta,
                            None, None, None, None, tflag, t1, t2, t3, t4]
            bdf_file.write(print_card(list_fields))
        return


class PPLANE(Property):
    """NX specific card"""
    _skip_equal_check = ['allowed_materials']
    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.coord_id = np.array([], dtype='int32')
        self.stress_strain_output_location = np.array([], dtype='|U4')
        self.thickness = np.array([], dtype=self.model.fdtype)

    #def add(self, pid: int, mid1: int=None, t: float=None,
            #mid2: int=None, twelveIt3: float=1.0,
            #mid3: int=None, tst: float=0.833333, nsm: float=0.0,
            #z1: float=None, z2: float=None, mid4: int=None,
            #ifile: int=0, comment: str='') -> PSHELL:
        #"""
        #Creates a PSHELL card

        #Parameters
        #----------
        #pid : int
            #property id
        #mid1 : int; default=None
            #defines membrane material
            #defines element density (unless blank)
        #mid2 : int; default=None
            #defines bending material
            #defines element density if mid1=None
        #mid3 : int; default=None
            #defines transverse shear material
        #mid4 : int; default=None
            #defines membrane-bending coupling material
        #twelveIt3 : float; default=1.0
            #Bending moment of inertia ratio, 12I/T^3. Ratio of the actual
            #bending moment inertia of the shell, I, to the bending
            #moment of inertia of a homogeneous shell, T^3/12. The default
            #value is for a homogeneous shell.
        #nsm : float; default=0.0
            #non-structural mass per unit area
        #z1 / z2 : float; default=None
            #fiber distance location 1/2 for stress/strain calculations
            #z1 default : -t/2 if thickness is defined
            #z2 default : t/2 if thickness is defined
        #comment : str; default=''
            #a comment for the card

        #"""
        #if z1 is None and t is not None:
            #z1 = -t / 2.
        #if z2 is None and t is not None:
            #z2 = t / 2.
        #t = np.nan if t is None else t

        #self.cards.append((pid, mid1, t,
                           #mid2, twelveIt3, mid3, tst, nsm, z1, z2, mid4,
                           #comment))
        #self.n += 1

    def add(self, pid: int, mid: int, t: float=0.0, nsm: float=0.0,
            formulation_option: int=0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, mid, t, nsm, formulation_option, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a PPLANE card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        if self.debug:
            self.model.log.debug(f'adding card {card}')
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')  # MATHE, MATHP
        t = double_or_blank(card, 3, 't', default=0.)
        nsm = double_or_blank(card, 4, 'nsm', default=0.)
        formulation_option = integer_or_blank(card, 5, 'formulation_option', default=0)
        self.cards.append((pid, mid, t, nsm, formulation_option, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        property_id = np.zeros(ncards, dtype='int32')
        material_id = np.zeros(ncards, dtype='int32')
        formulation_option = np.zeros(ncards, dtype='int32')
        thickness = np.zeros(ncards, dtype=fdtype)
        nsm = np.zeros(ncards, dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (pid, mid, t, nsmi, formulation_optioni, comment) = card
            property_id[icard] = pid
            material_id[icard] = mid
            thickness[icard] = t
            nsm[icard] = nsmi
            formulation_option[icard] = formulation_optioni

        thickness[(thickness == 0.)] = np.nan
        self._save(property_id, material_id, thickness, nsm, formulation_option)
        self.sort()
        self.cards = []

    def _save(self, property_id, material_id, thickness,
              nsm, formulation_option,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            material_id = np.hstack([self.material_id, material_id])
            thickness = np.hstack([self.thickness, thickness])
            nsm = np.hstack([self.nsm, nsm])
            formulation_option = np.hstack([self.formulation_option, formulation_option])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        self.thickness = thickness
        self.nsm = nsm
        self.formulation_option = formulation_option
        self.n = len(ifile)

    def set_used(self, used_dict: [str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)

    def __apply_slice__(self, prop: PPLANE, i: np.ndarray) -> None:  # ignore[override]
        prop.n = len(i)
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]
        prop.thickness = self.thickness[i]
        prop.nsm = self.nsm[i]
        prop.formulation_option = self.formulation_option[i]

    def write_file_8(self, bdf_file: TextIOLike,
                   write_card_header: bool=False) -> None:
        self.write_file(bdf_file, size=8, is_double=False,
                        write_card_header=write_card_header)

    def write_file_16(self, bdf_file: TextIOLike,
                      is_double: bool=False, write_card_header: bool=False) -> None:
        self.write_file(bdf_file, size=16, is_double=is_double,
                        write_card_header=write_card_header)

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.material_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        pids = array_str(self.property_id, size=size)
        mids = array_str(self.material_id, size=size)
        thicknesses = array_float(self.thickness, size=size, is_double=is_double)
        for pid, mid, thickness, nsm, formulation_option in zip_longest(
            pids, mids, thicknesses, self.nsm, self.formulation_option):
            list_fields = ['PPLANE', pid, mid, thickness, nsm, formulation_option]
            msg = print_card(list_fields)
            bdf_file.write(msg)
        return

    @property
    def all_materials(self) -> list[Any]:
        model = self.model
        return [model.mat1, model.mat2, model.mat8, model.mat11, model.mathe, model.mathp]

    @property
    def allowed_materials(self) -> list[Any]:
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        return materials

    def geom_check(self, missing: dict[str, np.ndarray]):
        mids = hstack_msg([mat.material_id for mat in self.allowed_materials],
                          msg=f'no pplane materials for {self.type}')
        mids.sort()
        material_ids = np.unique(self.material_id.ravel())
        geom_check(self,
                   missing,
                   material_id=(mids, material_ids))

    def mass_per_area(self, T: Optional[np.ndarray]) -> np.ndarray:
        #self.model.log.warning(f'faking mass/area for {self.type}')
        thickness = self.thickness.copy()
        #thickness = np.zeros(len(self.property_id))
        #nsm = self.nsm
        #mid = self.material_id
        if T is not None:
            # CPLSTS4
            tavg = T.mean(axis=1)
            assert len(tavg) == T.shape[0], len(tavg)
            inan = np.isnan(thickness)
            thickness[inan] = tavg[inan]
        else:
             # CPLSTN4
             inan = np.isnan(thickness)
             assert inan.sum() == 0, f'Plane Strain elements must have thickenss defined on PPLANE; pid={self.property_id[inan]}; thickness={thickness[inan]}'
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        mass_per_area = rho * thickness
        return mass_per_area

    @property
    def all_properties(self) -> list[Any]:
        model = self.model
        all_props = [model.pshln2]
        return all_props
    @property
    def allowed_properties(self) -> list[Any]:
        all_props = self.all_properties
        props = [prop for prop in all_props if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_props}'
        return props

    def total_thickness(self) -> np.ndarray:
        is_all_nan = np.all(np.isnan(self.thickness))
        if is_all_nan:
            allowed_properties = self.allowed_properties
            thickness = nonlinear_thickness(self.property_id, allowed_properties)
        else:
            thickness = self.thickness
        return thickness


class PGPLSN(Property):
    """
    Generalized Plane Strain Element Property for SOL 401 (NX Nastran)

    +--------+-----+-----+------+---+-----+-----+-----+
    |   1    |  2  |  3  |  4   | 5 |  6  |  7  |  8  |
    +========+=====+=====+======+===+=====+=====+=====+
    | PGPLSN | PID | MID | CGID | T | KN  | KR1 | KR2 |
    +--------+-----+-----+------+---+-----+-----+-----+
    """
    _skip_equal_check = ['allowed_materials', 'all_materials']

    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.control_grid_id = np.array([], dtype='int32')
        self.thickness = np.array([], dtype=fdtype)
        self.kn = np.array([], dtype=fdtype)
        self.kn_table = np.array([], dtype='int32')
        self.kr1 = np.array([], dtype=fdtype)
        self.kr1_table = np.array([], dtype='int32')
        self.kr2 = np.array([], dtype=fdtype)
        self.kr2_table = np.array([], dtype='int32')

    def add(self, pid: int, mid: int, cgid: int, t: float,
            kn: float | int=0.0, kr1: float | int=0.0, kr2: float | int=0.0,
            ifile: int=0, comment: str='') -> int:
        """Creates a PGPLSN card"""
        self.cards.append((pid, mid, cgid, t, kn, kr1, kr2, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a PGPLSN card from ``BDF.add_card(...)``"""
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')
        cgid = integer(card, 3, 'cgid')
        t = double(card, 4, 't')
        kn = integer_double_or_blank(card, 5, 'kn', default=0.0)
        kr1 = integer_double_or_blank(card, 6, 'kr1', default=0.0)
        kr2 = integer_double_or_blank(card, 7, 'kr2', default=0.0)
        assert len(card) <= 8, f'len(PGPLSN card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, mid, cgid, t, kn, kr1, kr2, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        material_id = np.zeros(ncards, dtype=idtype)
        control_grid_id = np.zeros(ncards, dtype=idtype)
        thickness = np.zeros(ncards, dtype=fdtype)
        kn = np.zeros(ncards, dtype=fdtype)
        kn_table = np.zeros(ncards, dtype=idtype)
        kr1 = np.zeros(ncards, dtype=fdtype)
        kr1_table = np.zeros(ncards, dtype=idtype)
        kr2 = np.zeros(ncards, dtype=fdtype)
        kr2_table = np.zeros(ncards, dtype=idtype)
        comment = {}

        for icard, card in enumerate(self.cards):
            (pid, mid, cgid, t, kni, kr1i, kr2i, ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            material_id[icard] = mid
            control_grid_id[icard] = cgid
            thickness[icard] = t
            if isinstance(kni, integer_types):
                kn[icard] = np.nan
                kn_table[icard] = kni
            else:
                kn[icard] = kni
            if isinstance(kr1i, integer_types):
                kr1[icard] = np.nan
                kr1_table[icard] = kr1i
            else:
                kr1[icard] = kr1i
            if isinstance(kr2i, integer_types):
                kr2[icard] = np.nan
                kr2_table[icard] = kr2i
            else:
                kr2[icard] = kr2i
            if commenti:
                comment[pid] = commenti

        self._save(
            property_id, material_id, control_grid_id, thickness,
            kn, kn_table, kr1, kr1_table, kr2, kr2_table,
            ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id: np.ndarray, material_id: np.ndarray,
              control_grid_id: np.ndarray, thickness: np.ndarray,
              kn: np.ndarray, kn_table: np.ndarray,
              kr1: np.ndarray, kr1_table: np.ndarray,
              kr2: np.ndarray, kr2_table: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            material_id = np.hstack([self.material_id, material_id])
            control_grid_id = np.hstack([self.control_grid_id, control_grid_id])
            thickness = np.hstack([self.thickness, thickness])
            kn = np.hstack([self.kn, kn])
            kn_table = np.hstack([self.kn_table, kn_table])
            kr1 = np.hstack([self.kr1, kr1])
            kr1_table = np.hstack([self.kr1_table, kr1_table])
            kr2 = np.hstack([self.kr2, kr2])
            kr2_table = np.hstack([self.kr2_table, kr2_table])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        self.control_grid_id = control_grid_id
        self.thickness = thickness
        self.kn = kn
        self.kn_table = kn_table
        self.kr1 = kr1
        self.kr1_table = kr1_table
        self.kr2 = kr2
        self.kr2_table = kr2_table
        self.n = len(ifile)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)
        used_dict['node_id'].append(self.control_grid_id)

    def __apply_slice__(self, prop: PGPLSN, i: np.ndarray) -> None:  # ignore[override]
        prop.n = len(i)
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]
        prop.control_grid_id = self.control_grid_id[i]
        prop.thickness = self.thickness[i]
        prop.kn = self.kn[i]
        prop.kn_table = self.kn_table[i]
        prop.kr1 = self.kr1[i]
        prop.kr1_table = self.kr1_table[i]
        prop.kr2 = self.kr2[i]
        prop.kr2_table = self.kr2_table[i]

    @property
    def all_materials(self) -> list[Any]:
        return [self.model.mat1, self.model.mat11]

    @property
    def allowed_materials(self) -> list[Any]:
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}'
        return materials

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = self.model.grid.node_id
        mids = hstack_msg([mat.material_id for mat in self.allowed_materials],
                          msg=f'no pgplsn materials for {self.type}')
        mids.sort()
        geom_check(self, missing,
                   node=(nid, self.control_grid_id),
                   material_id=(mids, np.unique(self.material_id)))

    def total_thickness(self) -> np.ndarray:
        return self.thickness

    def mass_per_area(self, T: Optional[np.ndarray]=None) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho * self.thickness

    @property
    def max_id(self) -> int:
        return max(
            self.property_id.max(),
            self.material_id.max(),
            self.control_grid_id.max(),
            self.kn_table.max(),
            self.kr1_table.max(),
            self.kr2_table.max(),
        )

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        pids = array_str(self.property_id, size=size)
        mids = array_str(self.material_id, size=size)
        cgids = array_str(self.control_grid_id, size=size)
        thicknesses = array_float(self.thickness, size=size, is_double=is_double)
        for pid, mid, cgid, t, kni, knti, kr1i, kr1ti, kr2i, kr2ti in zip_longest(
                pids, mids, cgids, thicknesses,
                self.kn, self.kn_table,
                self.kr1, self.kr1_table,
                self.kr2, self.kr2_table):
            kn_out = int(knti) if knti > 0 else float(kni)
            kr1_out = int(kr1ti) if kr1ti > 0 else float(kr1i)
            kr2_out = int(kr2ti) if kr2ti > 0 else float(kr2i)
            list_fields = ['PGPLSN', pid, mid, cgid, t, kn_out, kr1_out, kr2_out]
            bdf_file.write(print_card(list_fields))
        return


class PlateStrainElement(Element):
    _skip_equal_check = ['allowed_properties', 'all_properties']
    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')

    def set_used(self, used_dict: [dict[str, list[np.ndarray]]]) -> None:
        used_dict['property_id'].append(self.property_id)
        #used_dict['material_id'].append(self.material_id)
        used_dict['node_id'].append(self.nodes.ravel())

    def __apply_slice__(self, element: PlateStrainElement, i: np.ndarray) -> None:  # ignore[override]
        self._slice_comment(element, i)
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.theta = self.theta[i]
        element.n = len(i)

    @property
    def all_properties(self) -> list[Any]:
        model = self.model
        all_props = [model.pplane, model.plplane, model.pgplsn]
        return all_props

    @property
    def allowed_properties(self) -> list[Any]:
        all_props = self.all_properties
        props = [prop for prop in all_props if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_props}'
        return props

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no shell properties for {self.type}')
        #for prop in self.allowed_properties:
            #print(prop.write(size=8))
        assert len(pids) > 0, self.allowed_properties
        pids.sort()

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes is not None
        #print(self.base_nodes)
        geom_check(self,
                   missing,
                   node=(nid, base_nodes), filter_node0=False,
                   property_id=(pids, self.property_id))
        if midside_nodes is not None:
            geom_check(self,
                       missing,
                       node=(nid, midside_nodes), filter_node0=True)

    @abstractmethod
    def area(self):
        ...

    def total_thickness(self) -> np.ndarray:
        #print(self.tflag)
        #print(self.T)
        T = None
        tflag = None
        thickness = shell_thickness(
            self.model, tflag, T,
            self.property_id, self.allowed_properties, self.type)
        inan = np.isnan(thickness)
        if np.any(inan):
            log = self.model.log
            pids = np.unique(self.property_id[inan])
            log.warning(f'eids={self.element_id[inan]} with pids={pids} has nan thickness')
            #allowed_properties = self.allowed_properties
            #iprops = self.get_allowed_property_index(allowed_properties)
            #print('iprops =', iprops)
            ##print(self.type, '.properties', self.property_id)
            #uprops = np.unique(iprops)
            #for iprop in uprops:
                ##print('pids in pshell', self.model.pshell.property_id)
                #i = np.where(iprop == iprops)[0]
                #pids = self.property_id[i]
                #print('iprop =', iprop, type(iprop))
                #print('pids =', pids, type(pids))
                #propcard = allowed_properties[iprop]
                #prop = propcard.slice_card_by_property_id(pids)
                #log.warning(prop.write(size=8))
        return thickness

    def mass_material_id(self) -> np.ndarray:
        material_id = basic_mass_material_id(
            self.property_id, self.allowed_properties, self.type)
        return material_id

    def mass(self) -> np.ndarray:
        A = self.area()
        #t = self.total_thickness()
        #mass = rho * A * t
        mass_per_area = shell_mass_per_area(
            self.model, None, None,
            self.property_id, self.allowed_properties)
        mass = mass_per_area * A
        return mass

    def volume(self) -> np.ndarray:
        A = self.area()
        t = self.total_thickness()
        volume = A * t
        inan = np.isnan(volume)
        if np.any(inan):
            msg = (f'{self.type} has nan volume; volume={volume[inan]}\n'
                   f'element_id={self.element_id[inan]}'
                   f'property_id={self.property_id[inan]}\n'
                   f'area={A[inan]}\n'
                   f't={t[inan]}')
            self.model.log.error(msg)
            raise RuntimeError(msg)
        return volume

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(), self.nodes.max())


class CPLSTN3(PlateStrainElement):
    """
    +---------+-------+-------+----+----+----+-------+-------+-----+
    |    1    |   2   |   3   |  4 |  5 |  6 |   7   |   8   |  9  |
    +=========+=======+=======+=====+===+====+=======+=======+=====+
    | CPLSTN3 |  EID  |  PID  | N1 | N2 | N3 | THETA |       |     |
    +---------+-------+-------+----+----+----+-------+-------+-----+

    """
    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 3), dtype='int32')
        self.theta = np.array([], dtype=self.model.fdtype)

    def add(self, eid: int, pid: int, nids: list[int], theta: float=0.0,
            ifile: int=0, comment: str='') -> int:
        """Creates a CPLSTN3 card"""
        self.cards.append((eid, pid, nids, theta, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CPLSTS3 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #: Element ID
        eid = integer(card, 1, 'eid')
        #: Property ID
        pid = integer_or_blank(card, 2, 'pid', default=eid)

        nids = [
            integer(card, 3, 'n1'),
            integer(card, 4, 'n2'),
            integer(card, 5, 'n3'),
        ]
        theta = double_or_blank(card, 6, 'theta', default=0.0)
        self.cards.append((eid, pid, nids, theta, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 3), dtype=idtype)
        theta = np.zeros(ncards, dtype=self.model.fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, thetai, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard] = nids
            theta[icard] = thetai
        self._save(element_id, property_id, nodes, theta)
        self.sort()
        self.cards = []

        #element._save(element_id, property_id, nodes, theta, tflag, T)

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, theta: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
        assert ncards > 0, element_id
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.theta = theta
        self.n = len(ifile)

    @property
    def base_nodes(self):
        return self.nodes[:, :3]

    @property
    def midside_nodes(self):
        return None

    def area(self) -> np.ndarray:
        area = tri_area(self.model.grid, self.nodes)
        return area

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def centroid(self) -> np.ndarray:
        centroid = tri_centroid(self.model.grid, self.nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def quality(self):
        return tri_quality_nodes(self.model.grid, self.nodes)

    def flip_normal(self, i=None) -> None:
        """
        Flips normal of element.

        ::

               1           1            2
              * *   -->   * *    -->   * *
             *   *       *   *        *   *
            2-----3     3-----2      3-----1
            nominal     fast flip   perserve material orientation

        """
        if i is None:
            i = slice(len(self.element_id))
        #self.nodes[i, :] = self.nodes[i, [0, 2, 1]] # fast flip
        self.nodes[i, :] = self.nodes[i, [1, 0, 2]]  # preserve material orientation

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        for eid, pid, (n1, n2, n3), theta in zip_longest(
            element_id, property_id, nodes, self.theta):
            list_fields = ['CPLSTN3', eid, pid, n1, n2, n3, theta]
            bdf_file.write(print_card(list_fields))
        return

class CPLSTN4(PlateStrainElement):
    """
    +---------+-------+-------+----+-------+----+-------+-------+------+
    |    1    |   2   |   3   |  4 |   5   |  6 |   7   |   8   |   9  |
    +=========+=======+=======+====+=======+====+=======+=======+======+
    | CPLSTN4 |  EID  |  PID  | N1 |   N2  | N3 |   N4  | THETA |      |
    +---------+-------+-------+----+-------+----+-------+-------+------+

    ['CPLSTN4', '1', '5', '17', '18', '19', '20', '0.0']
    """
    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 4), dtype='int32')
        self.theta = np.array([], dtype=self.model.fdtype)

    def add(self, eid: int, pid: int, nids: list[int], theta: float=0.0,
            ifile: int=0, comment: str='') -> int:
        """Creates a CPLSTN4 card"""
        self.cards.append((eid, pid, nids, theta, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CPLSTN4 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #: Element ID
        eid = integer(card, 1, 'eid')
        #: Property ID
        pid = integer_or_blank(card, 2, 'pid', default=eid)

        nids = [
            integer(card, 3, 'n1'),
            integer(card, 4, 'n2'),
            integer(card, 5, 'n3'),
            integer(card, 6, 'n4'),
        ]
        theta = double_or_blank(card, 7, 'theta', default=0.0)
        assert len(card) <= 8, f'len(CPLSTN4 card) = {len(card):d}\ncard={card}'
        self.cards.append((eid, pid, nids, theta, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 4), dtype=idtype)
        theta = np.zeros(ncards, dtype=self.model.fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, thetai, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard] = nids
            theta[icard] = thetai
        self._save(element_id, property_id, nodes, theta)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, theta: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
        assert ncards > 0, element_id
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.theta = theta
        self.n = len(ifile)

    @property
    def base_nodes(self):
        return self.nodes[:, :4]

    @property
    def midside_nodes(self):
        return None

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.nodes)
        return area

    def centroid(self) -> np.ndarray:
        centroid = quad_centroid(self.model.grid, self.nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def quality(self):
        return quad_quality_nodes(self.model.grid, self.nodes)

    def flip_normal(self, i=None):
        """
        1-2-3-4
        2-1-4-3
        """
        if i is None:
            i = slice(len(self.element_id))
        self.nodes[i, :] = self.nodes[i, [1, 0, 3, 2]]

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        for eid, pid, (n1, n2, n3, n4), theta in zip_longest(
            element_id, property_id, nodes, self.theta):
            list_fields = ['CPLSTN4', eid, pid, n1, n2, n3, n4, theta]
            bdf_file.write(print_card(list_fields))
        return


class CPLSTN6(PlateStrainElement):
    """
    +---------+-------+-------+----+----+----+----+----+----+
    |    1    |   2   |   3   |  4 |  5 |  6 |  7 | 8  | 9  |
    +=========+=======+=======+=====+===+====+====+====+====+
    | CPLSTN6 |  EID  |  PID  | N1 | N2 | N3 | N4 | N5 | N6 |
    +---------+-------+-------+----+----+----+----+----+----+
    |         | THETA |       |    |    |    |    |    |    |
    +---------+-------+-------+----+----+----+----+----+----+

    """
    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 6), dtype='int32')
        self.theta = np.array([], dtype=self.model.fdtype)

    def add(self, eid: int, pid: int, nids: list[int], theta: float=0.0,
            ifile: int=0, comment: str='') -> int:
        """Creates a CPLSTN6 card"""
        self.cards.append((eid, pid, nids, theta, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CPLSTN6 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #: Element ID
        eid = integer(card, 1, 'eid')
        #: Property ID
        pid = integer_or_blank(card, 2, 'pid', default=eid)

        nids = [
            integer(card, 3, 'n1'),
            integer(card, 4, 'n2'),
            integer(card, 5, 'n3'),
            integer_or_blank(card, 6, 'n4', default=0),
            integer_or_blank(card, 7, 'n5', default=0),
            integer_or_blank(card, 8, 'n6', default=0),
        ]
        theta = double_or_blank(card, 9, 'theta', default=0.0)
        self.cards.append((eid, pid, nids, theta, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 6), dtype=idtype)
        theta = np.zeros(ncards, dtype=self.model.fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, thetai, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard] = nids
            theta[icard] = thetai
        self._save(element_id, property_id, nodes, theta)
        self.sort()
        self.cards = []

        #element._save(element_id, property_id, nodes, theta, tflag, T)

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, theta: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
        assert ncards > 0, element_id
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.theta = theta
        self.n = len(ifile)

    def area(self) -> np.ndarray:
        area = tri_area(self.model.grid, self.base_nodes)
        return area

    def centroid(self) -> np.ndarray:
        centroid = tri_centroid(self.model.grid, self.base_nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def quality(self):
        return tri_quality_nodes(self.model.grid, self.base_nodes)

    @property
    def base_nodes(self):
        return self.nodes[:, :3]

    @property
    def midside_nodes(self):
        return self.nodes[:, 3:]

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        for eid, pid, (n1, n2, n3, n4, n5, n6), theta in zip_longest(
            element_id, property_id, nodes, self.theta):
            list_fields = ['CPLSTN6', eid, pid, n1, n2, n3, n4, n5, n6,
                           theta]
            bdf_file.write(print_card(list_fields))
        return


class CPLSTN8(PlateStrainElement):
    """
    +---------+-------+-------+-------+----+----+----+----+----+
    |    1    |   2   |   3   |   4   |  5 |  6 |  7 | 8  | 9  |
    +=========+=======+=======+=======+===+====+====+====+====+
    | CPLSTN6 |  EID  |  PID  |  N1   | N2 | N3 | N4 | N5 | N6 |
    +---------+-------+-------+-------+----+----+----+----+----+
    |         |  N7   |  N8   | THETA |    |    |    |    |    |
    +---------+-------+-------+-------+----+----+----+----+----+

    """
    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 8), dtype='int32')
        self.theta = np.array([], dtype=self.model.fdtype)

    def add(self, eid: int, pid: int, nids: list[int], theta: float=0.0,
            ifile: int=0, comment: str='') -> int:
        """Creates a CPLSTN8 card"""
        self.cards.append((eid, pid, nids, theta, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CPLSTN8 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #: Element ID
        eid = integer(card, 1, 'eid')
        #: Property ID
        pid = integer_or_blank(card, 2, 'pid', default=eid)

        nids = [
            integer(card, 3, 'n1'),
            integer(card, 4, 'n2'),
            integer(card, 5, 'n3'),
            integer(card, 6, 'n4'),
            integer_or_blank(card, 7, 'n5', default=0),
            integer_or_blank(card, 8, 'n6', default=0),
            integer_or_blank(card, 9, 'n7', default=0),
            integer_or_blank(card, 10, 'n8', default=0),
        ]
        theta = double_or_blank(card, 11, 'theta', default=0.0)
        self.cards.append((eid, pid, nids, theta, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 8), dtype=idtype)
        theta = np.zeros(ncards, dtype=self.model.fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, thetai, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard] = nids
            theta[icard] = thetai
        self._save(element_id, property_id, nodes, theta)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, theta: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
        assert ncards > 0, element_id
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.theta = theta
        self.n = len(ifile)

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.base_nodes)
        return area

    def centroid(self) -> np.ndarray:
        centroid = quad_centroid(self.model.grid, self.base_nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def quality(self):
        return quad_quality_nodes(self.model.grid, self.base_nodes)

    @property
    def base_nodes(self):
        return self.nodes[:, :4]

    @property
    def midside_nodes(self):
        return self.nodes[:, 4:]

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        for eid, pid, (n1, n2, n3, n4, n5, n6, n7, n8), theta in zip_longest(
            element_id, property_id, nodes, self.theta):
            list_fields = ['CPLSTN8', eid, pid, n1, n2, n3, n4, n5, n6, n7, n8,
                           theta]
            bdf_file.write(print_card(list_fields))
        return


class CPLSTS6(PlateStrainElement):
    """
    +---------+-------+-----+-------+-------+----+----+----+----+
    |    1    |   2   |  3  |   4   |    5  |  6 |  7 |  8 |  9 |
    +=========+=======+=====+=======+=======+====+====+====+====+
    | CPLSTS6 |  EID  | PID |  G1   |   G2  | G3 | G4 | G5 | G6 |
    +---------+-------+-----+-------+-------+----+----+----+----+
    |         |       |     | THETA | TFLAG | T1 | T2 | T3 |    |
    +---------+-------+-----+-------+-------+----+----+----+----+
    |         |       |     |       |       | T4 | T5 | T6 |    |
    +---------+-------+-----+-------+-------+----+----+----+----+

    """
    @Element.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 6), dtype='int32')
        self.theta = np.array([], dtype=fdtype)
        self.tflag = np.array([], dtype='int32')
        self.thickness = np.zeros((0, 6), dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int], theta: float=0.0,
            tflag: int=0, thickness=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a CPLSTS6 card"""
        if thickness is None:
            thickness = np.full(6, np.nan, dtype=self.model.fdtype)
        self.cards.append((eid, pid, nids, theta, tflag, thickness, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CPLSTS6 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = [integer(card, 3, 'n1'),
                integer(card, 4, 'n2'),
                integer(card, 5, 'n3'),
                integer(card, 6, 'n4'),
                integer_or_blank(card, 7, 'n5', default=0),
                integer_or_blank(card, 8, 'n6', default=0),]
        # 9, 10
        if len(card) > 11:
            theta = double_or_blank(card, 11, 'theta', default=0.0)
            tflag = integer_or_blank(card, 12, 'tflag', default=0)
            thickness = [
                double_or_blank(card, 13, 't1', default=np.nan),
                double_or_blank(card, 14, 't2', default=np.nan),
                double_or_blank(card, 15, 't3', default=np.nan),
                #double_or_blank(card, 16, 't4', default=np.nan),
                #17, 18, 19, 20
                double_or_blank(card, 21, 't4', default=np.nan),
                double_or_blank(card, 22, 't5', default=np.nan),
                double_or_blank(card, 23, 't6', default=np.nan),
            ]
            assert len(card) <= 23, f'len(CPLSTS6 card) = {len(card):d}\ncard={card}'
        else:
            theta = 0.0
            tflag = 0
            thickness = np.full(6, np.nan, dtype=self.model.fdtype)
        self.cards.append((eid, pid, nids, theta, tflag, thickness, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 6), dtype=idtype)
        theta = np.zeros(ncards, dtype=fdtype)
        tflag = np.zeros(ncards, dtype='int32')
        thickness = np.zeros((ncards, 6), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, thetai, tflagi, thicknessi, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard] = nids
            theta[icard] = thetai
            tflag[icard] = tflagi
            thickness[icard, :] = thicknessi
        self._save(element_id, property_id, nodes, theta, tflag, thickness)
        self.sort()
        self.cards = []

        #element._save(element_id, property_id, nodes, theta, tflag, T)

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, theta: np.ndarray, tflag: np.ndarray, thickness: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id):
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
            tflag = np.hstack([self.tflag, tflag])
            thickness = np.vstack([self.thickness, thickness])
        assert ncards > 0, element_id
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.theta = theta
        self.tflag = tflag
        self.thickness = thickness
        self.n = len(ifile)

    def area(self) -> np.ndarray:
        area = tri_area(self.model.grid, self.base_nodes)
        return area

    def centroid(self) -> np.ndarray:
        centroid = tri_centroid(self.model.grid, self.base_nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def quality(self):
        return tri_quality_nodes(self.model.grid, self.base_nodes)

    @property
    def base_nodes(self):
        return self.nodes[:, :3]

    @property
    def midside_nodes(self):
        return self.nodes[:, 3:]

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        tflags = array_default_int(self.tflag, size=size, default=0)
        thicknesses = array_float_nan(self.thickness, size=size, is_double=False)
        for eid, pid, (n1, n2, n3, n4, n5, n6), theta, tflag, thickness in zip_longest(
            element_id, property_id, nodes, self.theta, tflags, thicknesses):
            list_fields = ['CPLSTS6', eid, pid, n1, n2, n3, n4, n5, n6, '', '',
                           theta, tflag]
            if not np.all(thickness == ''):
                t1, t2, t3, t4, t5, t6 = thickness
                list_fields.extend([t1, t2, t3, '', '', '', '', '', t4, t5, t6])
            bdf_file.write(print_card(list_fields))
        return


class CPLSTS8(PlateStrainElement):
    """
    +---------+-------+-----+-------+-------+----+----+----+----+
    |    1    |   2   |  3  |   4   |    5  |  6 |  7 |  8 |  9 |
    +=========+=======+=====+=======+=======+====+====+====+====+
    | CPLSTS8 |  EID  | PID |  G1   |   G2  | G3 | G4 | G5 | G6 |
    +---------+-------+-----+-------+-------+----+----+----+----+
    |         |   G7  | G8  | THETA | TFLAG | T1 | T2 | T3 | T4 |
    +---------+-------+-----+-------+-------+----+----+----+----+
    |         |       |     |       |       | T5 | T6 | T7 | T8 |
    +---------+-------+-----+-------+-------+----+----+----+----+

    """
    @Element.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 8), dtype='int32')
        self.theta = np.array([], dtype=fdtype)
        self.tflag = np.array([], dtype='int32')
        self.thickness = np.zeros((0, 8), dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int], theta: float=0.0,
            tflag: int=0, thickness=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a CPLSTS8 card"""
        if thickness is None:
            thickness = np.full(8, np.nan, dtype=self.model.fdtype)
        self.cards.append((eid, pid, nids, theta, tflag, thickness, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CPLSTS8 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = [integer(card, 3, 'n1'),
                integer(card, 4, 'n2'),
                integer(card, 5, 'n3'),
                integer(card, 6, 'n4'),
                integer_or_blank(card, 7, 'n5', default=0),
                integer_or_blank(card, 8, 'n6', default=0),
                integer_or_blank(card, 9, 'n7', default=0),
                integer_or_blank(card, 10, 'n8', default=0),]
        if len(card) > 11:
            theta = double_or_blank(card, 11, 'theta', default=0.0)
            tflag = integer_or_blank(card, 12, 'tflag', default=0)
            thickness = [
                double_or_blank(card, 13, 't1', default=np.nan),
                double_or_blank(card, 14, 't2', default=np.nan),
                double_or_blank(card, 15, 't3', default=np.nan),
                double_or_blank(card, 16, 't4', default=np.nan),
                #17, 18, 19, 20
                double_or_blank(card, 21, 't5', default=np.nan),
                double_or_blank(card, 22, 't6', default=np.nan),
                double_or_blank(card, 23, 't7', default=np.nan),
                double_or_blank(card, 24, 't8', default=np.nan),
            ]
            assert len(card) <= 25, f'len(CPLSTS8 card) = {len(card):d}\ncard={card}'
        else:
            theta = 0.0
            tflag = 0
            thickness = np.full(8, np.nan, dtype=self.model.fdtype)
        self.cards.append((eid, pid, nids, theta, tflag, thickness, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 8), dtype=idtype)
        theta = np.zeros(ncards, dtype=fdtype)
        tflag = np.zeros(ncards, dtype='int32')
        thickness = np.zeros((ncards, 8), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, thetai, tflagi, thicknessi, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard] = nids
            theta[icard] = thetai
            tflag[icard] = tflagi
            thickness[icard] = thicknessi
        self._save(element_id, property_id, nodes, theta, tflag, thickness)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, theta: np.ndarray,
              tflag: np.ndarray, thickness: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
            tflag = np.hstack([self.tflag, tflag])
            thickness = np.vstack([self.thickness, thickness])
        assert ncards > 0, element_id
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.theta = theta
        self.tflag = tflag
        self.thickness = thickness
        self.n = len(ifile)

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.base_nodes)
        return area

    def centroid(self) -> np.ndarray:
        centroid = quad_centroid(self.model.grid, self.base_nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def quality(self):
        return quad_quality_nodes(self.model.grid, self.base_nodes)

    @property
    def base_nodes(self):
        return self.nodes[:, :4]

    @property
    def midside_nodes(self):
        return self.nodes[:, 4:]

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        tflags = array_default_int(self.tflag, size=size, default=0)
        thicknesses = array_float_nan(self.thickness, size=size)
        for eid, pid, (n1, n2, n3, n4, n5, n6, n7, n8), theta, tflag, thickness, in zip_longest(
            element_id, property_id, nodes, self.theta, tflags, thicknesses):
            list_fields = ['CPLSTS8', eid, pid, n1, n2, n3, n4, n5, n6, n7, n8,
                           theta, tflag]
            if not np.all(thickness == ''):
                t1, t2, t3, t4, t5, t6, t7, t8 = thickness
                list_fields.extend([t1, t2, t3, t4, '', '', '', '', t5, t6, t7, t8])
            bdf_file.write(print_card(list_fields))
        return
